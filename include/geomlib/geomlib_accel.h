/**
 * @file geomlib_accel.h
 * @brief Ray-query acceleration facade with an optional lightrt backend.
 *
 * A geomlib_accel wraps a triangle mesh for ray queries. When geomlib is built
 * with GEOMLIB_WITH_LIGHTRT the rays go through lightrt's wide (BVH4/BVH8) SIMD
 * tree; otherwise, or when GEOMLIB_ACCEL_BUILTIN is requested, through the
 * built-in binary geomlib_bvh. Closest-point queries also use lightrt
 * (lrt_tri_closest_point) when it is active; the built-in BVH is always built
 * alongside and exposed through geomlib_accel_bvh().
 *
 * Queries are thread-safe. The mesh is referenced, not copied by the built-in
 * path, so it must outlive the accel and must not be modified.
 */
#ifndef GEOMLIB_ACCEL_H
#define GEOMLIB_ACCEL_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_bvh.h"
#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum geomlib_accel_backend {
    GEOMLIB_ACCEL_AUTO = 0,    /* lightrt when available, else built-in */
    GEOMLIB_ACCEL_BUILTIN = 1, /* geomlib_bvh */
    GEOMLIB_ACCEL_LIGHTRT = 2  /* fails to create when not compiled in */
} geomlib_accel_backend;

typedef struct geomlib_accel geomlib_accel;

/** True when the lightrt backend was compiled in. */
bool geomlib_accel_has_lightrt(void);

/** Build. Returns NULL on failure or if the requested backend is unavailable. */
geomlib_accel *geomlib_accel_create(const geomlib_trimesh *mesh,
                                    geomlib_accel_backend backend);
void geomlib_accel_free(geomlib_accel *accel);

/** Backend actually used for ray queries. */
geomlib_accel_backend geomlib_accel_get_backend(const geomlib_accel *accel);

/** The built-in BVH (always present; for point queries). */
const geomlib_bvh *geomlib_accel_bvh(const geomlib_accel *accel);

/**
 * Closest hit. ray->direction need not be normalized; t is in units of
 * |direction|. hit is filled like geomlib_bvh_trace_ray (position, normal
 * interpolated from vertex normals if present, barycentric, primitive_id).
 */
bool geomlib_accel_trace_ray(const geomlib_accel *accel, const geomlib_ray *ray,
                             geomlib_ray_hit *hit);

/** Any hit in [t_min, t_max]. */
bool geomlib_accel_occluded(const geomlib_accel *accel, const geomlib_ray *ray);

/** Batched closest hit over n rays on up to num_threads threads (0 = all). */
void geomlib_accel_trace_batch(const geomlib_accel *accel, const geomlib_ray *rays,
                               size_t n, geomlib_ray_hit *hits, unsigned num_threads);

/** Batched occlusion; occluded[i] = 1 if ray i hits anything. */
void geomlib_accel_occluded_batch(const geomlib_accel *accel, const geomlib_ray *rays,
                                  size_t n, uint8_t *occluded, unsigned num_threads);

/** Closest surface point (lightrt when active, else built-in BVH). */
bool geomlib_accel_closest_point(const geomlib_accel *accel, geomlib_vec3 query,
                                 geomlib_vec3 *closest_out, float *distance_out,
                                 uint32_t *primitive_id_out);

/**
 * Conservative distance to the surface for distance-bounded algorithms such
 * as Walk on Spheres: returns d with ratio * d_true <= d <= d_true, stopping
 * the search early once every unexplored node is at least ratio times as far
 * as the best triangle found. ratio >= 1 gives the exact distance. Returns
 * FLT_MAX when the accel is NULL.
 */
float geomlib_accel_distance_lower_bound(const geomlib_accel *accel, geomlib_vec3 query,
                                         float ratio);

#ifdef __cplusplus
}
#endif
#endif
