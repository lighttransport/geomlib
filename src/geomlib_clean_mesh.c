/*
 * geomlib - One call from a broken mesh to a clean one (see geomlib_clean_mesh.h and
 * docs/contracts/clean_mesh.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_clean_mesh.h"
#include "geomlib/geomlib_anisotropic.h"

#include <math.h>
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
        !isfinite(p.max_error)) return GEOMLIB_MESH_ERROR_INVALID;
    rc = geomlib_report_surface(mesh, true, &stats->before);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if ((rc = copy_mesh(mesh, &work)) != GEOMLIB_MESH_SUCCESS) return rc;

    /* Runs on clean meshes too: parts may be hidden or too small. */
    rc = geomlib_repair_surface(&work, &p.surface, &stats->surface);
    if (rc == GEOMLIB_MESH_ERROR_MEMORY || (rc != GEOMLIB_MESH_SUCCESS && !p.allow_volume)) goto fail;
    if ((rc = geomlib_report_surface(&work, true, &stats->after)) != GEOMLIB_MESH_SUCCESS) goto fail;
    if (p.allow_volume && !geomlib_surface_is_clean(&stats->after)) {
        rc = geomlib_repair_volume(&work, &p.volume, &next, &stats->volume);
        if (rc != GEOMLIB_MESH_SUCCESS) goto fail;
        geomlib_trimesh_free(&work);
        work = next;
        stats->used_volume = true;
        if ((rc = geomlib_report_surface(&work, true, &stats->after)) != GEOMLIB_MESH_SUCCESS) goto fail;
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
        if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(&next); goto fail; }
        if (geomlib_surface_is_clean(&report) || !geomlib_surface_is_clean(&stats->after)) {
            geomlib_trimesh_free(&work);
            work = next;
            stats->after = report;
            stats->remeshed = true;
        } else {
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
