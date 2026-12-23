/*
 * geomlib - 2D constrained Delaunay triangulation
 *
 * Builds a Delaunay triangulation that is forced to contain a set of input
 * segments. A point is added only where two segments cross.
 */

#ifndef GEOMLIB_CDT2D_H
#define GEOMLIB_CDT2D_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    geomlib_vec2 *vertices;      /* owned: the input points, then crossings */
    size_t vertex_count;
    uint32_t *triangles;         /* 3 indices per triangle */
    size_t triangle_count;
    uint32_t *constraints;       /* 2 indices per constrained edge */
    size_t constraint_count;     /* number of edges */
} geomlib_cdt2d;

geomlib_cdt2d geomlib_cdt2d_create(void);
void geomlib_cdt2d_free(geomlib_cdt2d *c);

/* Triangulate `points` while preserving every segment in `segments`.
 * vertices[k] is points[k] for every input point; of equal points only the first
 * occurs in triangles and constraints. A segment that passes through points, or
 * crosses another one, becomes a chain of edges. Crossings are rounded to float,
 * which can bend a chain by a few units in the last place. `constraints` lists
 * each constrained edge once, in the order and direction of the segments.
 * Segments with equal or out-of-range ends are skipped.
 * INVALID: non-finite, collinear or fewer than 3 points. DEGENERATE: rounded
 * crossings kept making new ones (not observed). */
int geomlib_cdt2d_build(const geomlib_vec2 *points, size_t count,
                        const uint32_t *segments, size_t segment_count,
                        geomlib_cdt2d *out);

/* Is (a,b) an edge of the triangulation? */
int geomlib_cdt2d_has_edge(const geomlib_cdt2d *c, uint32_t a, uint32_t b);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_CDT2D_H */
