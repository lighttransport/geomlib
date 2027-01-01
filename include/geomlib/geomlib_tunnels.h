/*
 * geomlib - Removal of small tunnels and handles
 *
 * Noisy scans and grids leave holes and thin handles that no one sees but that keep a mesh
 * from being simplified. See docs/contracts/tunnels.md.
 */

#ifndef GEOMLIB_TUNNELS_H
#define GEOMLIB_TUNNELS_H

#include "geomlib_mesh.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_tunnel_params {
    float max_length;        /* cut along loops of edges up to this long. Needed. */
    unsigned num_threads;    /* 0 = all */
    bool preserve_regular;   /* keep well-sampled circular loops (default false) */
    const geomlib_aabb *protected_regions; /* borrowed boxes in mesh coordinates */
    size_t protected_region_count;         /* 0 = no protected regions */
} geomlib_tunnel_params;

typedef struct geomlib_tunnel_stats {
    size_t before;           /* tunnels of all sizes, that is the genus of all parts together */
    size_t removed;
    size_t blocked;          /* small ones that stay, as caps would cross other faces */
    float longest;           /* loop that was cut */
    int rounds;
} geomlib_tunnel_stats;

/* Cut the surface along short loops that do not split it, and cap both sides: thin handles are
 * cut off and small holes filled. The mesh must be manifold and oriented and may have open
 * rims. Normals and texture coordinates are dropped. The mesh is unchanged on failure, and if
 * there is nothing to remove. stats may be NULL. */
int geomlib_remove_tunnels(geomlib_trimesh *mesh, const geomlib_tunnel_params *params,
                           geomlib_tunnel_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_TUNNELS_H */
