/*
 * geomlib - Scanned points and Gaussian splats made ready for surface reconstruction
 *
 * Drops outliers, estimates and orients normals, and turns splats into points. See
 * docs/contracts/point_prepare.md.
 */

#ifndef GEOMLIB_POINT_PREPARE_H
#define GEOMLIB_POINT_PREPARE_H

#include "geomlib_surface.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum geomlib_point_normals {
    GEOMLIB_POINT_NORMALS_AUTO,      /* keep them if the cloud has them, else estimate */
    GEOMLIB_POINT_NORMALS_ESTIMATE,
    GEOMLIB_POINT_NORMALS_ORIENT     /* keep the directions but not the signs */
} geomlib_point_normals;

typedef struct geomlib_prepare_params {
    geomlib_point_normals normals;
    int neighbors;           /* per point (default 16, 4 to 64); more for noisy points */
    float outlier;           /* drop points with this many times the spacing of their
                              * neighbors (default 3, 0 = keep all) */
    float min_group;         /* drop groups with a smaller share of the points
                              * (default 0.01, 0 = keep all) */
    unsigned num_threads;    /* 0 = all */
    const geomlib_vec3 *viewpoint; /* optional scanner position for estimated or reoriented
                                    * normals, borrowed during the call. With NULL (default),
                                    * aligned sheets face the positive dominant axis. */
    const geomlib_vec3 *point_viewpoints; /* optional per-point scanner positions, same count
                                           * as the cloud, borrowed during the call. Takes the
                                           * place of viewpoint for multi-view scans. */
} geomlib_prepare_params;

typedef struct geomlib_prepare_stats {
    size_t repeated;         /* points not finite or at the place of another */
    size_t outliers;         /* points dropped for their spacing */
    size_t small_groups;     /* points dropped with their group */
    float spacing;           /* median */
    float noise;             /* median scatter of the points about the surface, bends included */
    float disagreement;      /* share of neighbors with opposite normals: 0 is best */
} geomlib_prepare_stats;

typedef struct geomlib_splat_params {
    float min_opacity;       /* default 0.1 */
    float max_size;          /* longest axis over the size of the scene (default 0.1) */
    float min_width;         /* second axis over the first (default 0.05) */
    float density;           /* points for a splat of median size (default 4) */
    unsigned num_threads;    /* 0 = all */
} geomlib_splat_params;

geomlib_prepare_params geomlib_prepare_params_default(void);
geomlib_splat_params geomlib_splat_params_default(void);

/* Distance of every point to its k nearest neighbors, as the root of the mean square. */
int geomlib_point_spacing(const geomlib_vec3 *points, size_t count, int k, unsigned num_threads,
                          float *out);

/* Fill `out`, which must be empty, from `cloud`. params and stats may be NULL. If kept is not
 * NULL, it gets the index in `cloud` of every point of `out` and needs room for all points of
 * `cloud`. */
int geomlib_prepare_points(const geomlib_pointcloud *cloud, const geomlib_prepare_params *params,
                           geomlib_pointcloud *out, uint32_t *kept, geomlib_prepare_stats *stats);

/* Points on the surface that the splats show, with unsigned normals: go on with
 * geomlib_prepare_points and GEOMLIB_POINT_NORMALS_ORIENT. Per splat: positions and scales
 * (standard deviations, not logarithms) 3 floats, rotations w, x, y, z, and opacities from 0 to
 * 1 (may be NULL). `out` must be empty. If source is not NULL, it gets a malloc'd array with
 * the splat of every point. */
int geomlib_splats_to_points(const float *positions, const float *scales, const float *rotations,
                             const float *opacities, size_t count, const geomlib_splat_params *params,
                             geomlib_pointcloud *out, uint32_t **source);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_POINT_PREPARE_H */
