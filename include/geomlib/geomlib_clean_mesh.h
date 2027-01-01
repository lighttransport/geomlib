/*
 * geomlib - One call from a broken mesh to a clean one
 *
 * Repairs the surface, goes through a grid only if that is not enough, and remeshes if asked
 * to. The result is ready for quad remeshing, atlases and baking. See
 * docs/contracts/clean_mesh.md.
 */

#ifndef GEOMLIB_CLEAN_MESH_H
#define GEOMLIB_CLEAN_MESH_H

#include "geomlib_mesh_cut.h"
#include "geomlib_surface_repair.h"
#include "geomlib_tunnels.h"
#include "geomlib_volume_repair.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_clean_params {
    geomlib_surface_repair_params surface;
    geomlib_volume_repair_params volume;
    bool allow_volume;       /* rebuild through a grid where needed (default true) */
    bool allow_cut;          /* merge closed parts that cross by exact cutting, which keeps
                              * edges, before trying the grid (default false) */
    bool keep_open;          /* for open scans: fill no holes and do not use the grid
                              * (default false) */
    float max_tunnel;        /* remove tunnels and handles with loops up to this long, see
                              * geomlib_tunnels.h (default 0 = none) */
    float target_length;     /* longest edge to ask for when remeshing (default 0 = do not remesh) */
    float max_error;         /* shorter edges where the surface bends, to stay this close
                              * (default 0 = even length) */
    bool preserve_regular_tunnels; /* also used before cleanup for points and splats (default false) */
    const geomlib_aabb *protected_tunnel_regions; /* borrowed, only for tunnel cutting */
    size_t protected_tunnel_region_count;
} geomlib_clean_params;

typedef struct geomlib_clean_stats {
    geomlib_surface_report before, after;
    geomlib_surface_repair_stats surface;
    geomlib_volume_repair_stats volume;
    geomlib_tunnel_stats tunnels;
    geomlib_cut_stats cut;
    bool used_cut;
    bool used_volume;
    size_t untangled;        /* crossing pairs after remeshing that smoothing went over */
    bool remeshed;           /* false also when remeshing would have broken the mesh */
} geomlib_clean_stats;

geomlib_clean_params geomlib_clean_params_default(void);

/* Clean the mesh in place. params and stats may be NULL. The mesh is unchanged on failure.
 * Success means that the best result was stored: whether it has any defects left, for
 * example with allow_volume off, tells geomlib_surface_is_clean(&stats.after). */
int geomlib_make_clean_mesh(geomlib_trimesh *mesh, const geomlib_clean_params *params,
                            geomlib_clean_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_CLEAN_MESH_H */
