/*
 * geomlib - Screened Poisson surface reconstruction on an octree
 *
 * A closed surface near oriented points of any density, without faces that cross. See
 * docs/contracts/screened_poisson.md.
 */

#ifndef GEOMLIB_SCREENED_POISSON_H
#define GEOMLIB_SCREENED_POISSON_H

#include "geomlib_surface.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_screened_poisson_params {
    int depth;               /* the finest grid has 2^depth cells per side (default 8, 5 to 10) */
    float min_cell;          /* no cells smaller than this, for noisy points (default 0 = none) */
    float samples_per_cell;  /* points that a cell should hold before it is split
                              * (default 1.5); more smooths more */
    float screening;         /* pull of the surface towards the points (default 4; about 1
                              * for noisy points and splats; 0 = none) */
    float scale;             /* side of the grid over that of the points (default 1.2, up to 4) */
    float trim;              /* cut the surface where the next point is further away than this
                              * many spacings, to keep scans open (default 0 = closed) */
    float min_part;          /* drop closed specks with a smaller diagonal, in cells (default 4) */
    size_t max_memory;       /* bytes for the grid (default 0 = 2 GiB) */
    unsigned num_threads;    /* 0 = all */
} geomlib_screened_poisson_params;

typedef struct geomlib_screened_poisson_stats {
    int depth;               /* reached: sparse points do not fill the finest grid */
    float cell_size;
    size_t unknowns;
    int iterations;          /* of all levels */
    float point_error;       /* mean distance of the points from the surface, in cells */
    size_t crossing_pairs;   /* faces that still cross */
    size_t peak_memory;
} geomlib_screened_poisson_stats;

geomlib_screened_poisson_params geomlib_screened_poisson_params_default(void);

/* Reconstruct from points with outward normals; see geomlib_prepare_points. Confidences weigh a
 * point against its neighbors. params and stats may be NULL. If distance is not NULL, it gets a
 * malloc'd array with the distance of every vertex of `out` to the nearest point. */
int geomlib_reconstruct_screened_poisson(const geomlib_pointcloud *cloud,
                                         const geomlib_screened_poisson_params *params,
                                         geomlib_trimesh *out, float **distance,
                                         geomlib_screened_poisson_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_SCREENED_POISSON_H */
