/*
 * geomlib - 2D Delaunay triangulation
 *
 * Randomized incremental construction with exact predicates, returning the
 * triangle index list in O(n log n) expected time. The result does not depend
 * on the scale of the points.
 */

#ifndef GEOMLIB_DELAUNAY2D_H
#define GEOMLIB_DELAUNAY2D_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint32_t *triangles;   /* 3 indices per triangle */
    size_t triangle_count;
} geomlib_delaunay2d_result;

geomlib_delaunay2d_result geomlib_delaunay2d_result_create(void);
void geomlib_delaunay2d_result_free(geomlib_delaunay2d_result *r);

/* Triangulate a set of 2D points. Triangles are counterclockwise, tile the convex
 * hull, and refer to `points`; of equal points only the first is used. Collinear
 * points give no triangles. Fewer than 3 different points, or a coordinate that is
 * not finite, is INVALID. */
int geomlib_delaunay2d(const geomlib_vec2 *points, size_t count,
                       geomlib_delaunay2d_result *out);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_DELAUNAY2D_H */
