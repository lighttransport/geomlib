/**
 * @file geomlib_delaunay3d.h
 * @brief 3D Delaunay tetrahedralization (incremental Bowyer-Watson, exact).
 *
 * References (papers only):
 *  - A. Bowyer, "Computing Dirichlet tessellations", Computer J. 24(2), 1981.
 *  - D. F. Watson, "Computing the n-dimensional Delaunay tessellation with
 *    application to Voronoi polytopes", Computer J. 24(2), 1981.
 *  - N. Amenta, D. Attali, O. Devillers, "Complexity of Delaunay
 *    triangulation for points on lower-dimensional polyhedra" (BRIO), SODA 2007.
 *  - O. Devillers, S. Pion, M. Teillaud, "Walking in a triangulation", 2002.
 *  - J. R. Shewchuk, "Adaptive precision floating-point arithmetic and fast
 *    robust geometric predicates", DCG 1997.
 *
 * Points are inserted in a Biased Randomized Insertion Order whose rounds are
 * Morton-sorted with geomlib_spatial_sort3; each point is located by a
 * stochastic visibility walk and its cavity is grown by BFS. The convex hull
 * is closed with "ghost" tetrahedra sharing a vertex at infinity, so no
 * bounding super-tetrahedron is needed. All decisions use exact
 * geomlib_pred_orient3d / geomlib_pred_insphere.
 *
 * Degeneracy rule (no symbolic perturbation): a tetrahedron is in conflict
 * with a new point only if the point is STRICTLY inside its circumsphere; for
 * ghost tetrahedra, if the point is strictly beyond the hull face, or exactly
 * on its plane and strictly inside its circumcircle. With this rule the
 * cavity is star-shaped from the point and never yields a flat tetrahedron,
 * so cospherical inputs (grids) give a valid -- not canonical -- Delaunay
 * tetrahedralization: every tetrahedron has positive volume and no input
 * point lies strictly inside any circumsphere. Exact duplicate points are
 * merged into the first inserted copy.
 */
#ifndef GEOMLIB_DELAUNAY3D_H
#define GEOMLIB_DELAUNAY3D_H

#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_DELAUNAY3D_SUCCESS 0
#define GEOMLIB_DELAUNAY3D_ERROR_MEMORY 1
#define GEOMLIB_DELAUNAY3D_ERROR_INVALID 2
#define GEOMLIB_DELAUNAY3D_ERROR_DEGENERATE 3 /* all points coplanar */
#define GEOMLIB_DELAUNAY3D_ERROR_INTERNAL 4   /* topology invariant violated */

typedef struct geomlib_delaunay3d {
    uint32_t *tets;       /* 4 * tet_count input indices; orient3d(t0,t1,t2,t3) > 0 */
    int32_t *neighbors;   /* 4 * tet_count; neighbour opposite tets[4t+i], -1 on hull */
    size_t tet_count;
    uint32_t *vertex_of;  /* point_count: inserted point index each input maps to
                             (itself, or the earlier copy of an exact duplicate) */
    size_t point_count;
} geomlib_delaunay3d;

void geomlib_delaunay3d_init(geomlib_delaunay3d *dt);
void geomlib_delaunay3d_free(geomlib_delaunay3d *dt);

/**
 * Tetrahedralize `count` points. `seed` drives the randomized insertion order
 * (the output is a valid Delaunay tetrahedralization for any seed; with
 * cospherical points the chosen tetrahedra may depend on it). `dt` must be
 * initialised; previous contents are released.
 */
int geomlib_delaunay3d_build(const geomlib_vec3 *points, size_t count, uint64_t seed,
                             geomlib_delaunay3d *dt);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_DELAUNAY3D_H */
