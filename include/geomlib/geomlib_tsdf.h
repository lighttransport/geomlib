/**
 * @file geomlib_tsdf.h
 * @brief Truncated signed distance fusion of depth images (Curless & Levoy
 *        1996; KinectFusion, Newcombe et al. 2011) on voxel-hashed blocks.
 *
 * Voxels live in 8x8x8 blocks addressed by a spatial hash (Niessner et al.
 * 2013), so memory follows the observed surface. A bounded mode clips (and
 * optionally pre-allocates) blocks to an axis-aligned box.
 *
 * Conventions: voxel (i,j,k) has its center at ((i,j,k) + 0.5) * voxel_size in
 * world space. Cameras follow the pinhole/OpenCV frame (x right, y down, z
 * forward); the pose maps camera to world (column-major geomlib_mat4). Depth is
 * the z coordinate in the camera frame (not the ray length); values <= 0 or
 * non-finite mean "no measurement". Stored distances are metric, clamped to
 * [-truncation, truncation], positive in front of the surface.
 */
#ifndef GEOMLIB_TSDF_H
#define GEOMLIB_TSDF_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mesh.h"
#include "geomlib_sdf.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_TSDF_SUCCESS            0
#define GEOMLIB_TSDF_ERROR_MEMORY       1
#define GEOMLIB_TSDF_ERROR_INVALID      2
#define GEOMLIB_TSDF_ERROR_EMPTY        3
#define GEOMLIB_TSDF_ERROR_UNAVAILABLE  4 /* optional backend not compiled in */

#define GEOMLIB_TSDF_BLOCK_DIM 8

typedef struct geomlib_tsdf_intrinsics {
    float fx, fy, cx, cy;
    uint32_t width, height;
} geomlib_tsdf_intrinsics;

typedef struct geomlib_tsdf_params {
    float voxel_size;     /* > 0 */
    float truncation;     /* > 0, typically 3-5 voxels */
    float max_weight;     /* running-average weight cap (> 0) */
    float max_depth;      /* ignore depth beyond this (0 = unlimited) */
    bool use_bounds;      /* clip integration to bounds */
    bool dense;           /* pre-allocate every block in bounds (needs use_bounds) */
    geomlib_aabb bounds;
    unsigned num_threads; /* 0 = all hardware threads */
} geomlib_tsdf_params;

typedef struct geomlib_tsdf {
    geomlib_tsdf_params params;
    size_t block_count;
    size_t block_capacity;
    int32_t *block_coords;  /* 3 per block */
    float *tsdf;            /* 512 per block, x fastest */
    float *weight;          /* 512 per block */
    uint32_t *table;        /* hash slots: block index + 1, 0 = empty */
    size_t table_capacity;  /* power of two */
    uint32_t *stamp;        /* per-block frame stamp (internal) */
    uint32_t frame;
} geomlib_tsdf;

geomlib_tsdf_params geomlib_tsdf_params_default(void);

int geomlib_tsdf_init(geomlib_tsdf *tsdf, const geomlib_tsdf_params *params);
void geomlib_tsdf_free(geomlib_tsdf *tsdf);

/** Fuse one depth image (row-major, width*height floats). */
int geomlib_tsdf_integrate(geomlib_tsdf *tsdf, const geomlib_tsdf_intrinsics *intr,
                           const geomlib_mat4 *camera_to_world, const float *depth);

/** Raw voxel lookup by global index. Returns false when unallocated. */
bool geomlib_tsdf_get_voxel(const geomlib_tsdf *tsdf, int32_t i, int32_t j, int32_t k,
                            float *value, float *weight);

/** Trilinear sample; false unless all 8 neighbours have weight >= min_weight. */
bool geomlib_tsdf_sample(const geomlib_tsdf *tsdf, geomlib_vec3 p, float min_weight,
                         float *value);

/**
 * March a ray (direction need not be normalized; t is metric along the
 * normalized direction) to the first +/- zero crossing in [0, t_max].
 * Outputs may be NULL. normal is the normalized TSDF gradient.
 */
bool geomlib_tsdf_raycast(const geomlib_tsdf *tsdf, geomlib_vec3 origin, geomlib_vec3 direction,
                          float t_max, float min_weight, float *t_out,
                          geomlib_vec3 *position_out, geomlib_vec3 *normal_out);

/** Bounds (voxel-center domain) of allocated blocks. False when empty. */
bool geomlib_tsdf_bounds(const geomlib_tsdf *tsdf, geomlib_aabb *bounds);

/**
 * Dense geomlib_sdf over the allocated blocks. Voxels with weight < min_weight
 * get +truncation. If observed is not NULL it receives a malloc'd mask
 * (total_voxels bytes, 1 = observed) that the caller frees.
 */
int geomlib_tsdf_to_sdf(const geomlib_tsdf *tsdf, float min_weight, geomlib_sdf *out,
                        uint8_t **observed);

/**
 * Marching-cubes zero set (via geomlib_sdf_to_mesh). Cells with any corner
 * weight < min_weight (use > 0) are dropped, so no surface is invented between
 * observed and unobserved space.
 */
int geomlib_tsdf_extract_mesh(const geomlib_tsdf *tsdf, float min_weight,
                              geomlib_trimesh *out);

/**
 * As geomlib_tsdf_extract_mesh, without densifying the bounding box: the
 * observed voxels become a tinyvdb float tree (unobserved = +truncation)
 * contoured by tvdb_grid_volume_to_mesh, with the same unobserved-cell
 * filter. geomlib_tsdf_extract_mesh falls back to it when the dense box is
 * too large. Returns GEOMLIB_TSDF_ERROR_UNAVAILABLE without
 * GEOMLIB_HAVE_TINYVDB.
 */
int geomlib_tsdf_extract_mesh_sparse(const geomlib_tsdf *tsdf, float min_weight,
                                     geomlib_trimesh *out);

/**
 * Export voxels with weight >= min_weight into a tinyvdb tvdb_sparse_grid
 * (passed as void*, must be initialized; global voxel indices, origin 0).
 * Returns GEOMLIB_TSDF_ERROR_UNAVAILABLE when built without GEOMLIB_HAVE_TINYVDB.
 */
int geomlib_tsdf_to_vdb_sparse(const geomlib_tsdf *tsdf, float min_weight,
                               void *tvdb_sparse_grid_out);

#ifdef __cplusplus
}
#endif
#endif
