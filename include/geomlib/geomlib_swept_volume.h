/**
 * @file geomlib_swept_volume.h
 * @brief Swept volume of a closed mesh along a sampled rigid trajectory.
 *
 * The swept solid is the union of the posed solids, so its signed distance is
 * bounded by  S(x) = min_k  d(T_k^{-1} x),  with d the mesh SDF in the local
 * frame (exact outside the swept solid, conservative inside). Consecutive
 * poses are subdivided (linear translation + quaternion slerp) until every
 * point of the mesh's bounding sphere moves by less than half a voxel, then S
 * is evaluated on a dense grid and contoured with marching cubes.
 *
 * Poses are local-to-world rigid transforms (column-major geomlib_mat4).
 */
#ifndef GEOMLIB_SWEPT_VOLUME_H
#define GEOMLIB_SWEPT_VOLUME_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mesh.h"
#include "geomlib_sdf.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_SWEPT_SUCCESS           0
#define GEOMLIB_SWEPT_ERROR_MEMORY      1
#define GEOMLIB_SWEPT_ERROR_INVALID     2
#define GEOMLIB_SWEPT_ERROR_UNAVAILABLE 4 /* optional backend not compiled in */

typedef struct geomlib_swept_volume_params {
    float voxel_size;       /* > 0 */
    float padding;          /* extra margin around the swept bounds, in voxels (default 2) */
    float max_step;         /* max motion between evaluated poses, in voxels (default 0.5) */
    size_t max_poses;       /* cap on subdivided poses (0 = 1e6) */
    unsigned num_threads;   /* 0 = all hardware threads */
} geomlib_swept_volume_params;

geomlib_swept_volume_params geomlib_swept_volume_params_default(void);

/**
 * Evaluate S on a dense grid (geomlib_sdf, voxel centers) covering the swept
 * bounds. out owns its values; free with geomlib_sdf_free. Optionally reports
 * the number of poses after adaptive subdivision.
 */
int geomlib_swept_volume_sdf(const geomlib_trimesh *mesh, const geomlib_mat4 *poses, size_t pose_count,
                             const geomlib_swept_volume_params *params, geomlib_sdf *out,
                             size_t *evaluated_poses);

/**
 * Swept-volume surface mesh (zero isosurface of geomlib_swept_volume_sdf).
 * With GEOMLIB_HAVE_TINYVDB, falls back to geomlib_swept_volume_mesh_sparse
 * when the dense grid would not fit (over 5e8 cells or allocation failure).
 */
int geomlib_swept_volume_mesh(const geomlib_trimesh *mesh, const geomlib_mat4 *poses, size_t pose_count,
                              const geomlib_swept_volume_params *params, geomlib_trimesh *out);

/**
 * Swept-volume surface computed on tinyvdb sparse grids, with no dense
 * bounding-box array: the posed copies form one triangle soup, whose
 * faces seed tvdb_mesh_to_level_set's narrow band, whose voxel values are the
 * exact min over poses of the local mesh SDF (the same S as the dense path),
 * and tvdb_grid_volume_to_mesh contours it. Memory follows the swept
 * surface, not its bounding box. The band is (max(padding,1) + 1) voxels.
 * Returns GEOMLIB_SWEPT_ERROR_UNAVAILABLE without GEOMLIB_HAVE_TINYVDB.
 */
int geomlib_swept_volume_mesh_sparse(const geomlib_trimesh *mesh, const geomlib_mat4 *poses,
                                     size_t pose_count, const geomlib_swept_volume_params *params,
                                     geomlib_trimesh *out, size_t *evaluated_poses);

/**
 * Narrow band (|S| <= band_width) of a swept-volume SDF into a tinyvdb
 * tvdb_sparse_grid (void*, initialized by the caller). Returns
 * GEOMLIB_SWEPT_ERROR_UNAVAILABLE when built without GEOMLIB_HAVE_TINYVDB.
 */
int geomlib_swept_volume_to_vdb_sparse(const geomlib_sdf *swept_sdf, float band_width,
                                       void *tvdb_sparse_grid_out);

#ifdef __cplusplus
}
#endif
#endif
