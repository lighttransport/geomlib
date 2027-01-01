/*
 * geomlib - One call from a broken mesh to a clean one (see geomlib_clean_mesh.h and
 * docs/contracts/clean_mesh.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_clean_mesh.h"
#include "geomlib/geomlib_anisotropic.h"
#include "geomlib/geomlib_topology.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_clean_params geomlib_clean_params_default(void)
{
    geomlib_clean_params p;
    memset(&p, 0, sizeof(p));
    p.surface = geomlib_surface_repair_params_default();
    p.volume = geomlib_volume_repair_params_default();
    p.allow_volume = true;
    return p;
}

/* Positions and faces only */
static int copy_mesh(const geomlib_trimesh *m, geomlib_trimesh *out)
{
    int rc = geomlib_trimesh_init(out, m->vertex_count, m->triangle_count);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memcpy(out->vertices, m->vertices, m->vertex_count * sizeof(*m->vertices));
    memcpy(out->indices, m->indices, 3 * m->triangle_count * sizeof(*m->indices));
    out->vertex_count = m->vertex_count;
    out->triangle_count = m->triangle_count;
    return GEOMLIB_MESH_SUCCESS;
}

/* For open meshes, which are never clean */
static bool no_worse(const geomlib_surface_report *a, const geomlib_surface_report *b)
{
    return a->parts <= b->parts && a->crowded_edges <= b->crowded_edges && a->turned_edges <= b->turned_edges &&
           a->pinched_vertices <= b->pinched_vertices && a->crossing_pairs <= b->crossing_pairs;
}

#define UNTANGLE_ROUNDS 20

/* Smooth the vertices of faces that cross, and more around those that keep crossing. Vertices
 * of rims stay. Only for remeshed surfaces, where few small faces cross in tight folds. */
static int untangle(geomlib_trimesh *m, size_t *pairs)
{
    size_t vertices = m->vertex_count, corners = 3 * m->triangle_count;
    uint8_t *near = (uint8_t *)malloc(vertices + 1), *times = (uint8_t *)calloc(m->triangle_count + 1, 1);
    uint32_t *turn = (uint32_t *)calloc(vertices + 1, sizeof(uint32_t));
    uint32_t *count = (uint32_t *)malloc((vertices + 1) * sizeof(uint32_t));
    geomlib_vec3 *sum = (geomlib_vec3 *)malloc((vertices + 1) * sizeof(geomlib_vec3));
    uint8_t *rim = (uint8_t *)calloc(vertices + 1, 1);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *pairs = 0;
    if (!near || !times || !turn || !count || !sum || !rim) goto done;
    /* Around an inner vertex every neighbor comes once as the next and once as the last one,
     * so these cancel out; at a rim two different ones are left. */
    for (size_t c = 0; c < corners; ++c) {
        turn[m->indices[c]] += m->indices[c % 3 == 2 ? c - 2 : c + 1] * 2654435761u;
        turn[m->indices[c]] -= m->indices[c % 3 == 0 ? c + 2 : c - 1] * 2654435761u;
    }
    for (size_t v = 0; v < vertices; ++v) rim[v] = turn[v] != 0;
    for (int round = 0; round < UNTANGLE_ROUNDS; ++round) {
        geomlib_self_intersection x = geomlib_detect_self_intersections(m);
        size_t n = x.pair_count;
        uint8_t widest = 0;
        if (!round) *pairs = n;
        memset(near, 0, vertices);
        /* near: how many more rings of neighbors to take along, plus one */
        for (size_t i = 0; i < 2 * n; ++i) {
            uint32_t f = i % 2 ? x.pairs[i / 2].face1 : x.pairs[i / 2].face0;
            uint8_t rings;
            if (times[f] < 12) ++times[f];
            rings = (uint8_t)(1 + times[f] / 4);
            if (rings > widest) widest = rings;
            for (int k = 0; k < 3; ++k)
                if (near[m->indices[3 * f + k]] < rings) near[m->indices[3 * f + k]] = rings;
        }
        geomlib_self_intersection_free(&x);
        if (!n) break;
        for (uint8_t ring = widest; ring > 1; --ring)
            for (size_t c = 0; c < corners; ++c)
                if (near[m->indices[c]] == ring)
                    for (size_t k = 3 * (c / 3); k < 3 * (c / 3) + 3; ++k)
                        if (near[m->indices[k]] < ring - 1) near[m->indices[k]] = (uint8_t)(ring - 1);
        for (int step = 0; step < 2; ++step) {
            memset(count, 0, vertices * sizeof(uint32_t));
            memset(sum, 0, vertices * sizeof(geomlib_vec3));
            for (size_t c = 0; c < corners; ++c) {
                uint32_t v = m->indices[c];
                if (!near[v] || rim[v]) continue;
                sum[v] = geomlib_vec3_add(sum[v], m->vertices[m->indices[c % 3 == 2 ? c - 2 : c + 1]]);
                count[v]++;
            }
            for (size_t v = 0; v < vertices; ++v)
                if (count[v])
                    m->vertices[v] = geomlib_vec3_lerp(m->vertices[v], geomlib_vec3_mul(sum[v], 1.0f / (float)count[v]), 0.5f);
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(near); free(times); free(turn); free(count); free(sum); free(rim);
    return rc;
}

int geomlib_make_clean_mesh(geomlib_trimesh *mesh, const geomlib_clean_params *params,
                            geomlib_clean_stats *stats)
{
    geomlib_clean_params p = params ? *params : geomlib_clean_params_default();
    geomlib_clean_stats local;
    geomlib_trimesh work, next;
    int rc;

    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    if (!(p.target_length >= 0.0f) || !isfinite(p.target_length) || !(p.max_error >= 0.0f) ||
        !isfinite(p.max_error) || !(p.max_tunnel >= 0.0f) || !isfinite(p.max_tunnel)) return GEOMLIB_MESH_ERROR_INVALID;
    if (p.keep_open) {
        p.surface.max_hole_edges = 0;
        p.allow_volume = false;
    }
    rc = geomlib_report_surface(mesh, true, &stats->before);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if ((rc = copy_mesh(mesh, &work)) != GEOMLIB_MESH_SUCCESS) return rc;

    /* Runs on clean meshes too: parts may be hidden or too small. */
    rc = geomlib_repair_surface(&work, &p.surface, &stats->surface);
    if (rc == GEOMLIB_MESH_ERROR_MEMORY || (rc != GEOMLIB_MESH_SUCCESS && !p.allow_volume)) goto fail;
    if ((rc = geomlib_report_surface(&work, true, &stats->after)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if (p.allow_cut && stats->after.crossing_pairs && !stats->after.open_edges && !stats->after.crowded_edges &&
        !stats->after.turned_edges && !stats->after.pinched_vertices) {
        geomlib_surface_report report;
        size_t smoothed;
        rc = geomlib_resolve_crossings(&work, &next, &stats->cut);
        if (rc == GEOMLIB_MESH_ERROR_MEMORY) goto fail;
        if (rc == GEOMLIB_MESH_SUCCESS) {
            /* Rounding can make thin faces along the cut cross. */
            if (stats->cut.crossing_pairs) rc = untangle(&next, &smoothed);
            if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_report_surface(&next, true, &report);
            if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(&next); goto fail; }
            if (geomlib_surface_is_clean(&report)) {
                geomlib_trimesh_free(&work);
                work = next;
                stats->after = report;
                stats->used_cut = true;
            } else {
                geomlib_trimesh_free(&next);
            }
        }
    }
    if (p.allow_volume && !geomlib_surface_is_clean(&stats->after)) {
        rc = geomlib_repair_volume(&work, &p.volume, &next, &stats->volume);
        if (rc != GEOMLIB_MESH_SUCCESS) goto fail;
        geomlib_trimesh_free(&work);
        work = next;
        stats->used_volume = true;
        if ((rc = geomlib_report_surface(&work, true, &stats->after)) != GEOMLIB_MESH_SUCCESS) goto fail;
    }
    if (p.max_tunnel > 0.0f && !stats->after.crowded_edges && !stats->after.turned_edges &&
        !stats->after.pinched_vertices) {
        geomlib_tunnel_params t = {p.max_tunnel, p.volume.num_threads, p.preserve_regular_tunnels,
                                   p.protected_tunnel_regions, p.protected_tunnel_region_count};
        rc = geomlib_remove_tunnels(&work, &t, &stats->tunnels);
        if (rc != GEOMLIB_MESH_SUCCESS) goto fail;
        if (stats->tunnels.removed &&
            (rc = geomlib_report_surface(&work, true, &stats->after)) != GEOMLIB_MESH_SUCCESS) goto fail;
    }
    if (p.target_length > 0.0f) {
        geomlib_anisotropic_params a = geomlib_anisotropic_params_default(p.target_length);
        geomlib_surface_report report;
        a.isotropic = true;
        a.curvature_scale = 0.0f;
        a.max_error = p.max_error;
        a.min_length = 0.1f * p.target_length;
        if ((rc = copy_mesh(&work, &next)) != GEOMLIB_MESH_SUCCESS) goto fail;
        rc = geomlib_remesh_anisotropic(&next, &a);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_report_surface(&next, true, &report);
        if (rc == GEOMLIB_MESH_SUCCESS && report.crossing_pairs) {
            rc = untangle(&next, &stats->untangled);
            if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_report_surface(&next, true, &report);
        }
        if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(&next); goto fail; }
        if (p.keep_open ? no_worse(&report, &stats->after)
                        : geomlib_surface_is_clean(&report) || !geomlib_surface_is_clean(&stats->after)) {
            geomlib_trimesh_free(&work);
            work = next;
            stats->after = report;
            stats->remeshed = true;
        } else {
            stats->untangled = 0;
            geomlib_trimesh_free(&next);
        }
    }
    geomlib_trimesh_free(mesh);
    *mesh = work;
    return GEOMLIB_MESH_SUCCESS;
fail:
    geomlib_trimesh_free(&work);
    return rc;
}
