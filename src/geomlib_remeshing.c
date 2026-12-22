/*
 * geomlib - Remeshing Module
 *
 * The Botsch-Kobbelt incremental remesher that originally lived here was
 * removed. Its split/collapse loop could fail to terminate (it hung for small
 * target edge lengths), it did not preserve topology (a watertight sphere came
 * out with hundreds of boundary edges), and it leaked vertices on every pass
 * because split_edge() appends and nothing ever compacts.
 *
 * The geomlib_remesh*() entry points are now thin adapters over the tested,
 * topology-preserving primitives geomlib_refine_edges() (edge split) and
 * geomlib_coarsen_edges() (edge collapse), using the classical 4/3 and 4/5
 * split/collapse thresholds. New code should call those two directly; the
 * adapters exist only so existing callers of geomlib_remesh*() keep working.
 *
 * The utility functions (target/mean edge length, statistics) are unchanged.
 */

#include "geomlib/geomlib_remeshing.h"
#include "geomlib/geomlib_remesh_split.h"
#include "geomlib/geomlib_remesh_collapse.h"
#include "geomlib/geomlib_healing.h"
#include "geomlib/geomlib_bvh.h"
#include "geomlib_corners.h"
#include "geomlib_remesh_internal.h"
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Helper: Compute edge length */
static float edge_length(const geomlib_trimesh *mesh, uint32_t v0, uint32_t v1) {
    geomlib_vec3 p0 = mesh->vertices[v0];
    geomlib_vec3 p1 = mesh->vertices[v1];
    geomlib_vec3 diff = geomlib_vec3_sub(p1, p0);
    return geomlib_vec3_length(diff);
}

/* Helper: Get vertex valence (number of incident edges) */
static int get_vertex_valence(const geomlib_halfedge_mesh *hemesh, uint32_t vertex_idx) {
    int valence = 0;

    /* Find a half-edge starting from this vertex */
    uint32_t he_start = UINT32_MAX;
    for (size_t i = 0; i < hemesh->halfedge_count; i++) {
        if (hemesh->halfedges[i].vertex == vertex_idx) {
            he_start = i;
            break;
        }
    }

    if (he_start == UINT32_MAX) return 0;

    /* Count edges in one-ring */
    uint32_t he_current = he_start;
    do {
        valence++;

        /* Move to twin->next */
        uint32_t twin = hemesh->halfedges[he_current].twin;
        if (twin == UINT32_MAX) {
            /* Boundary vertex - count incoming edge too */
            return valence + 1;
        }
        he_current = hemesh->halfedges[twin].next;

        if (he_current == he_start) break;
    } while (he_current != UINT32_MAX && valence < 100);

    return valence;
}

/* Default parameters */
geomlib_remeshing_params geomlib_remeshing_params_default(
    geomlib_remeshing_mode mode,
    float target_edge_length
) {
    geomlib_remeshing_params params;
    params.mode = mode;
    params.target_edge_length = target_edge_length;
    params.min_edge_length = target_edge_length * 0.5f;
    params.max_edge_length = target_edge_length * 2.0f;
    params.iterations = 10;
    params.feature_angle = 30.0f;
    params.preserve_boundaries = true;
    params.project_to_surface = false;
    params.split_threshold = 4.0f / 3.0f;
    params.collapse_threshold = 4.0f / 5.0f;
    params.smoothing_iterations = 0;
    return params;
}

/* Helper: longest edge in the mesh */
static float max_edge_length(const geomlib_trimesh *mesh) {
    float mx = 0.0f;
    size_t i;
    int k;
    for (i = 0; i < mesh->triangle_count; i++) {
        for (k = 0; k < 3; k++) {
            uint32_t a = mesh->indices[i * 3 + k];
            uint32_t b = mesh->indices[i * 3 + (k + 1) % 3];
            float l = edge_length(mesh, a, b);
            if (l > mx) mx = l;
        }
    }
    return mx;
}

static geomlib_vec3 face_normal(const geomlib_trimesh *mesh, uint32_t t, uint32_t moved,
                                geomlib_vec3 position)
{
    geomlib_vec3 p[3];
    int k;
    for (k = 0; k < 3; k++) {
        uint32_t v = mesh->indices[t * 3 + k];
        p[k] = v == moved ? position : mesh->vertices[v];
    }
    return geomlib_vec3_cross(geomlib_vec3_sub(p[1], p[0]), geomlib_vec3_sub(p[2], p[0]));
}

/* Move v to `position`, unless that would turn one of its triangles over. */
static void move_vertex(geomlib_trimesh *mesh, const geomlib_corners *table, uint32_t v,
                        geomlib_vec3 position)
{
    uint32_t c;
    for (c = table->first[v]; c != GEOMLIB_NO_CORNER; c = table->next[c]) {
        geomlib_vec3 before = face_normal(mesh, c / 3, v, mesh->vertices[v]);
        geomlib_vec3 after = face_normal(mesh, c / 3, v, position);
        if (geomlib_vec3_length(before) > 0.0f && !(geomlib_vec3_dot(before, after) > 0.0f)) return;
    }
    mesh->vertices[v] = position;
}

/* Where the average of the neighbors pulls v within its tangent plane. */
static geomlib_vec3 smoothed_position(const geomlib_trimesh *mesh, const geomlib_corners *table,
                                      uint32_t v)
{
    geomlib_vec3 p = mesh->vertices[v], sum = {0, 0, 0}, normal = {0, 0, 0}, pull;
    uint32_t c, count = 0;
    for (c = table->first[v]; c != GEOMLIB_NO_CORNER; c = table->next[c]) {
        sum = geomlib_vec3_add(sum, mesh->vertices[mesh->indices[geomlib_corner_next(c)]]);
        sum = geomlib_vec3_add(sum, mesh->vertices[mesh->indices[geomlib_corner_prev(c)]]);
        normal = geomlib_vec3_add(normal, face_normal(mesh, c / 3, v, p));
        count += 2;
    }
    if (!count || !(geomlib_vec3_length(normal) > 0.0f)) return p;
    normal = geomlib_vec3_normalize(normal);
    pull = geomlib_vec3_sub(geomlib_vec3_mul(sum, 1.0f / (float)count), p);
    pull = geomlib_vec3_sub(pull, geomlib_vec3_mul(normal, geomlib_vec3_dot(pull, normal)));
    return geomlib_vec3_add(p, geomlib_vec3_mul(pull, 0.5f));
}

enum { ON_BORDER = 1, ON_FEATURE = 2 };

/* Smooth within the surface, keeping borders and sharp edges in place, and put
 * the vertices back on the original surface if bvh is given. */
static int relax_vertices(geomlib_trimesh *mesh, const geomlib_remeshing_params *params,
                          const geomlib_bvh *bvh)
{
    geomlib_corners table;
    unsigned char *kind;
    float limit = params->feature_angle > 0.0f
        ? cosf(params->feature_angle * (float)M_PI / 180.0f) : -2.0f;
    uint32_t c, v;
    int i;

    if (mesh->triangle_count == 0) return GEOMLIB_MESH_SUCCESS;
    memset(&table, 0, sizeof(table));
    kind = (unsigned char*)calloc(mesh->vertex_count, 1);
    if (!kind || !geomlib_corners_build(&table, mesh->indices, mesh->triangle_count,
                                        mesh->vertex_count)) {
        free(kind);
        geomlib_corners_free(&table);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (c = 0; c < mesh->triangle_count * 3; c++) {
        uint32_t a = mesh->indices[c], b = mesh->indices[geomlib_corner_next(c)], halves[2];
        unsigned char edge = 0;
        if (a == b) continue;
        if (geomlib_corners_edge(&table, mesh->indices, a, b, halves) != 2) {
            edge = ON_BORDER;
        } else {
            geomlib_vec3 n0 = face_normal(mesh, halves[0] / 3, a, mesh->vertices[a]);
            geomlib_vec3 n1 = face_normal(mesh, halves[1] / 3, a, mesh->vertices[a]);
            if (geomlib_vec3_dot(geomlib_vec3_normalize(n0), geomlib_vec3_normalize(n1)) < limit)
                edge = ON_FEATURE;
        }
        kind[a] |= edge;
        kind[b] |= edge;
    }
    /* One more round than asked for only projects. */
    for (i = 0; i < params->smoothing_iterations || (bvh && i <= params->smoothing_iterations); i++) {
        int smooth = i < params->smoothing_iterations;
        for (v = 0; v < mesh->vertex_count; v++) {
            geomlib_vec3 position = mesh->vertices[v], closest;
            float distance;
            if (smooth && kind[v]) continue;
            if ((kind[v] & ON_BORDER) && params->preserve_boundaries) continue;
            if (smooth) position = smoothed_position(mesh, &table, v);
            if (bvh && geomlib_bvh_closest_point(bvh, position, &closest, &distance, NULL))
                position = closest;
            move_vertex(mesh, &table, v, position);
        }
        if (!smooth) break;
    }
    free(kind);
    geomlib_corners_free(&table);
    return GEOMLIB_MESH_SUCCESS;
}

/* Positions and triangles only. */
static int copy_surface(const geomlib_trimesh *mesh, geomlib_trimesh *copy)
{
    int rc = geomlib_trimesh_init(copy, mesh->vertex_count, mesh->triangle_count);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memcpy(copy->vertices, mesh->vertices, mesh->vertex_count * sizeof(*mesh->vertices));
    memcpy(copy->indices, mesh->indices, mesh->triangle_count * 3 * sizeof(*mesh->indices));
    copy->vertex_count = mesh->vertex_count;
    copy->triangle_count = mesh->triangle_count;
    return GEOMLIB_MESH_SUCCESS;
}

/* Adapter: uniform-or-adaptive remesh via the split/coarsen primitives.
 *
 * Splits edges longer than split_threshold * target (4/3 by default) and
 * collapses edges shorter than collapse_threshold * target (4/5), the standard
 * incremental-remeshing band. For
 * GEOMLIB_REMESH_ADAPTIVE the target is approximated by the midpoint of the
 * requested [min, max] range; the primitives have no per-region sizing, so the
 * result is uniform. Both primitives bound their work by a pass budget and
 * preserve manifoldness and closedness, so this terminates and keeps topology.
 *
 * The primitives perform one operation per pass, so the pass budget is derived
 * from the size of the mesh and the requested target: to reach a target edge
 * length t from the current longest edge L0, the triangle count grows by about
 * (L0/t)^2, i.e. roughly tri0 * ((L0/t)^2 - 1) splits are needed. The budget is
 * that estimate (plus a floor and a hard cap), and refine_edges() stops early
 * once no edge exceeds its threshold, so overshooting is harmless.
 *
 * Smoothing and projection follow at the end, if asked for. Splitting needs no
 * care around sharp edges, as it leaves the surface as it is. */
int geomlib_remesh(
    geomlib_trimesh *mesh,
    const geomlib_remeshing_params *params
) {
    float target, l0, refine_target;
    double ratio, need;
    double budget;
    int passes;
    float split, collapse;
    geomlib_trimesh original;
    geomlib_bvh bvh;
    int project, rc = GEOMLIB_MESH_SUCCESS;

    if (!mesh || !params) return GEOMLIB_MESH_ERROR_INVALID;
    if (mesh->vertex_count == 0 || mesh->triangle_count == 0) return GEOMLIB_MESH_ERROR_INVALID;

    if (params->mode == GEOMLIB_REMESH_ADAPTIVE) {
        target = (params->min_edge_length + params->max_edge_length) * 0.5f;
    } else {
        target = params->target_edge_length;
    }
    if (!(target > 0.0f)) return GEOMLIB_MESH_ERROR_INVALID;

    split = params->split_threshold > 0.0f ? params->split_threshold : 4.0f / 3.0f;
    collapse = params->collapse_threshold > 0.0f ? params->collapse_threshold : 4.0f / 5.0f;
    if (!(collapse < split)) return GEOMLIB_MESH_ERROR_INVALID;

    refine_target = target * split;
    l0 = max_edge_length(mesh);
    ratio = (l0 > refine_target) ? (double)l0 / (double)refine_target : 1.0;
    need = (ratio * ratio - 1.0) * (double)mesh->triangle_count;
    if (need < 0.0) need = 0.0;

    /* iterations acts as a work multiplier on top of the geometric estimate. */
    budget = (need * (params->iterations > 0 ? params->iterations : 1))
             + 1.5 * (double)mesh->triangle_count + 64.0;
    if (budget > 4000000.0) budget = 4000000.0;   /* hard cap: keeps this bounded */
    passes = (int)budget;
    if (passes < 1) passes = 1;

    project = params->project_to_surface;
    memset(&original, 0, sizeof(original));
    memset(&bvh, 0, sizeof(bvh));
    if (project) {
        rc = copy_surface(mesh, &original);
        if (rc == GEOMLIB_MESH_SUCCESS &&
            geomlib_bvh_build(&bvh, &original, GEOMLIB_BVH_QUALITY_MEDIUM) != GEOMLIB_MESH_SUCCESS)
            rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_refine_edges(mesh, refine_target, passes);
        geomlib_coarsen_edges_features(mesh, target * collapse, passes,
                                       params->preserve_boundaries ? 1 : 0, params->feature_angle);
        if (project || params->smoothing_iterations > 0)
            rc = relax_vertices(mesh, params, project ? &bvh : NULL);
    }
    if (project) {
        geomlib_bvh_free(&bvh);
        geomlib_trimesh_free(&original);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    geomlib_trimesh_compute_normals(mesh);

    return GEOMLIB_MESH_SUCCESS;
}

/* Simplified interfaces */
int geomlib_remesh_uniform(
    geomlib_trimesh *mesh,
    float target_edge_length,
    int iterations
) {
    geomlib_remeshing_params params = geomlib_remeshing_params_default(
        GEOMLIB_REMESH_UNIFORM, target_edge_length
    );
    params.iterations = iterations;
    return geomlib_remesh(mesh, &params);
}

int geomlib_remesh_adaptive(
    geomlib_trimesh *mesh,
    float min_edge_length,
    float max_edge_length,
    int iterations
) {
    geomlib_remeshing_params params = geomlib_remeshing_params_default(
        GEOMLIB_REMESH_ADAPTIVE, (min_edge_length + max_edge_length) * 0.5f
    );
    params.min_edge_length = min_edge_length;
    params.max_edge_length = max_edge_length;
    params.iterations = iterations;
    return geomlib_remesh(mesh, &params);
}

/* Compute target edge length */
float geomlib_compute_target_edge_length(
    const geomlib_trimesh *mesh,
    size_t target_vertex_count
) {
    if (!mesh || target_vertex_count == 0) return 0.0f;

    /* Compute surface area */
    float area = 0.0f;
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        uint32_t i0 = mesh->indices[i * 3 + 0];
        uint32_t i1 = mesh->indices[i * 3 + 1];
        uint32_t i2 = mesh->indices[i * 3 + 2];

        geomlib_vec3 p0 = mesh->vertices[i0];
        geomlib_vec3 p1 = mesh->vertices[i1];
        geomlib_vec3 p2 = mesh->vertices[i2];

        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 cross = geomlib_vec3_cross(e1, e2);
        area += geomlib_vec3_length(cross) * 0.5f;
    }

    /* Estimate edge length from area and target vertex count */
    /* For equilateral triangles: A = sqrt(3)/4 * L^2 */
    /* For mesh: total_area ≈ num_triangles * sqrt(3)/4 * L^2 */
    /* Euler: V - E + F = 2, E ≈ 3V, F ≈ 2V for large meshes */
    float num_triangles = target_vertex_count * 2.0f;
    float L_squared = area / (num_triangles * 0.433f); /* sqrt(3)/4 ≈ 0.433 */

    return sqrtf(L_squared);
}

/* Compute mean edge length */
float geomlib_compute_mean_edge_length(const geomlib_trimesh *mesh) {
    if (!mesh || mesh->triangle_count == 0) return 0.0f;

    float total_length = 0.0f;
    int edge_count = 0;

    for (size_t i = 0; i < mesh->triangle_count; i++) {
        uint32_t i0 = mesh->indices[i * 3 + 0];
        uint32_t i1 = mesh->indices[i * 3 + 1];
        uint32_t i2 = mesh->indices[i * 3 + 2];

        total_length += edge_length(mesh, i0, i1);
        total_length += edge_length(mesh, i1, i2);
        total_length += edge_length(mesh, i2, i0);
        edge_count += 3;
    }

    return total_length / edge_count;
}

/* Compute mesh quality statistics */
void geomlib_compute_remeshing_stats(
    const geomlib_trimesh *mesh,
    geomlib_remeshing_stats *stats
) {
    if (!mesh || !stats) return;

    memset(stats, 0, sizeof(geomlib_remeshing_stats));
    stats->min_edge_length = FLT_MAX;
    stats->min_angle = 180.0f;
    stats->max_angle = 0.0f;

    float total_length = 0.0f;
    int edge_count = 0;

    /* Analyze triangles */
    for (size_t i = 0; i < mesh->triangle_count; i++) {
        uint32_t i0 = mesh->indices[i * 3 + 0];
        uint32_t i1 = mesh->indices[i * 3 + 1];
        uint32_t i2 = mesh->indices[i * 3 + 2];

        /* Edge lengths */
        float l01 = edge_length(mesh, i0, i1);
        float l12 = edge_length(mesh, i1, i2);
        float l20 = edge_length(mesh, i2, i0);

        if (l01 < stats->min_edge_length) stats->min_edge_length = l01;
        if (l12 < stats->min_edge_length) stats->min_edge_length = l12;
        if (l20 < stats->min_edge_length) stats->min_edge_length = l20;

        if (l01 > stats->max_edge_length) stats->max_edge_length = l01;
        if (l12 > stats->max_edge_length) stats->max_edge_length = l12;
        if (l20 > stats->max_edge_length) stats->max_edge_length = l20;

        total_length += l01 + l12 + l20;
        edge_count += 3;

        /* Triangle angles using law of cosines */
        float angle0 = acosf((l01*l01 + l20*l20 - l12*l12) / (2.0f * l01 * l20)) * 180.0f / M_PI;
        float angle1 = acosf((l01*l01 + l12*l12 - l20*l20) / (2.0f * l01 * l12)) * 180.0f / M_PI;
        float angle2 = acosf((l12*l12 + l20*l20 - l01*l01) / (2.0f * l12 * l20)) * 180.0f / M_PI;

        if (angle0 < stats->min_angle) stats->min_angle = angle0;
        if (angle1 < stats->min_angle) stats->min_angle = angle1;
        if (angle2 < stats->min_angle) stats->min_angle = angle2;

        if (angle0 > stats->max_angle) stats->max_angle = angle0;
        if (angle1 > stats->max_angle) stats->max_angle = angle1;
        if (angle2 > stats->max_angle) stats->max_angle = angle2;
    }

    stats->mean_edge_length = total_length / edge_count;

    /* Count irregular vertices */
    geomlib_halfedge_mesh hemesh;
    if (geomlib_halfedge_build(&hemesh, mesh) == GEOMLIB_MESH_SUCCESS) {
        for (size_t v = 0; v < mesh->vertex_count; v++) {
            int valence = get_vertex_valence(&hemesh, v);
            if (valence != 6) stats->irregular_vertices++;
        }
        geomlib_halfedge_free(&hemesh);
    }
}
