/*
 * geomlib - Internal: sorted edges of a mesh, and the filling of one closed loop
 *
 * Not part of the public API. Implemented in geomlib_surface_repair.c.
 */

#ifndef GEOMLIB_LOOP_FILL_H
#define GEOMLIB_LOOP_FILL_H

#include "geomlib/geomlib_mesh.h"

#include <stdbool.h>

/* A corner stands for the edge from its vertex to the next one of its face. */
typedef struct { uint32_t a, b, corner; } geomlib_side;   /* a < b */

/* By a, b and corner, for qsort */
int geomlib_compare_sides(const void *pa, const void *pb);

/* Triangulate the loop with the least bending, then the least area. *done is false when that is
 * not possible without using an edge twice. New faces run along v; `sides` holds, sorted, at
 * least the edges between vertices of the loop. outer holds the third vertex of the face behind
 * each edge of the loop. Returns an error without memory. */
int geomlib_fill_loop(geomlib_trimesh *m, const geomlib_side *sides, size_t side_count, const uint32_t *v,
                      const uint32_t *outer, size_t n, bool *done);

#endif /* GEOMLIB_LOOP_FILL_H */
