/*
 * geomlib - One call from scanned points or Gaussian splats to a mesh
 *
 * Prepares the points, reconstructs the surface, remeshes if asked to, and carries colors or
 * other values over to the vertices. See docs/contracts/mesh_from_points.md.
 */

#ifndef GEOMLIB_MESH_FROM_POINTS_H
#define GEOMLIB_MESH_FROM_POINTS_H

#include "geomlib_clean_mesh.h"
#include "geomlib_point_prepare.h"
#include "geomlib_screened_poisson.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Average `channels` floats per point over the nearest points of each target, the closer the
 * more. If both kinds of normals are given, points that face away from the target do not count
 * unless all of them do. neighbors: 1 to 64 (0 = 8). */
int geomlib_transfer_point_attributes(const geomlib_vec3 *points, const geomlib_vec3 *normals, size_t count,
                                      const float *values, uint32_t channels, const geomlib_vec3 *targets,
                                      const geomlib_vec3 *target_normals, size_t target_count, int neighbors,
                                      unsigned num_threads, float *out);

typedef struct geomlib_from_points_params {
    bool crop;                         /* use only points and centers of splats in `region`, for
                                        * an object in a captured scene (default false) */
    geomlib_aabb region;
    geomlib_splat_params splats;       /* for geomlib_mesh_from_splats only */
    geomlib_prepare_params prepare;
    geomlib_screened_poisson_params poisson;
    float max_tunnel;                  /* remove tunnels with loops up to this many cells
                                        * (default 10, 0 = none) */
    geomlib_clean_params clean;        /* used when it has a target_length, or faces cross */
    bool adapt_to_noise;               /* cells of at least 3 times the noise found, and at most
                                        * 1 for the screening of noisy points and splats
                                        * (default true) */
    int neighbors;                     /* for the values of a vertex (default 8) */
    unsigned num_threads;              /* for all steps; 0 = all */
    int smoothing_iterations;          /* smoothing passes before cleanup, default 0 */
} geomlib_from_points_params;

typedef struct geomlib_from_points_stats {
    geomlib_prepare_stats prepare;
    geomlib_screened_poisson_stats poisson;
    geomlib_tunnel_stats tunnels;
    geomlib_clean_stats clean;         /* zero if that step was not needed */
    size_t points_used;
} geomlib_from_points_stats;

geomlib_from_points_params geomlib_from_points_params_default(void);

/* values: `channels` floats per point, such as colors, or NULL. If out_values is not NULL, it
 * gets a malloc'd array of `channels` floats per vertex of `out`. params and stats may be NULL.
 * The mesh is closed unless params->poisson.trim is set. */
int geomlib_mesh_from_points(const geomlib_pointcloud *cloud, const float *values, uint32_t channels,
                             const geomlib_from_points_params *params, geomlib_trimesh *out, float **out_values,
                             geomlib_from_points_stats *stats);

/* The same for splats, as geomlib_splats_to_points takes them. */
int geomlib_mesh_from_splats(const float *positions, const float *scales, const float *rotations,
                             const float *opacities, size_t count, const float *values, uint32_t channels,
                             const geomlib_from_points_params *params, geomlib_trimesh *out, float **out_values,
                             geomlib_from_points_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_MESH_FROM_POINTS_H */
