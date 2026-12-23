/*
 * geomlib - Internal 2D triangulation core, shared by the Delaunay, constrained
 * Delaunay, polygon-with-holes and Voronoi modules.
 *
 * Not part of the public API. Triangle t owns the half-edges 3t, 3t+1 and 3t+2
 * in counterclockwise order. Half-edge h starts at org[h], and twin[h] is the
 * same edge seen from the other side. The outside of the hull is covered by
 * ghost triangles that have one corner at infinity, so every half-edge has a
 * twin. Predicates are exact, so results do not depend on the scale.
 */

#ifndef GEOMLIB_TRI2D_H
#define GEOMLIB_TRI2D_H

#include "geomlib/geomlib_mesh.h"

#define GEOMLIB_TRI2D_NONE UINT32_MAX   /* no value; as org[h], infinity */

typedef struct geomlib_tri2d {
    geomlib_vec2 *points;    /* the input, then points added at crossings */
    size_t point_count, point_cap;
    size_t input_count;
    uint32_t *same;          /* per input point, the lowest index at its position;
                              * only these occur in triangles */
    uint32_t *org, *twin;
    size_t edge_count, edge_cap;
    uint32_t *line;          /* collinear input: distinct points along the line */
    size_t line_count;
    uint32_t *seg;           /* per half-edge, the first segment that covers it, or
                              * NONE; NULL before geomlib_tri2d_constrain() */
    uint32_t *out;           /* per point, a half-edge that starts there */
    uint32_t last, walk;     /* where point location starts, and its random state */
    uint32_t *stack;         /* half-edges to check */
    size_t stack_count, stack_cap;
} geomlib_tri2d;

static inline uint32_t geomlib_tri2d_next(uint32_t h)
{
    return h % 3u == 2u ? h - 2u : h + 1u;
}

static inline uint32_t geomlib_tri2d_prev(uint32_t h)
{
    return h % 3u == 0u ? h + 2u : h - 1u;
}

/* Is the triangle of half-edge h a ghost? */
static inline int geomlib_tri2d_ghost(const geomlib_tri2d *t, uint32_t h)
{
    uint32_t b = h - h % 3u;
    return t->org[b] == GEOMLIB_TRI2D_NONE || t->org[b + 1u] == GEOMLIB_TRI2D_NONE ||
           t->org[b + 2u] == GEOMLIB_TRI2D_NONE;
}

/* Delaunay triangulation. Collinear input succeeds with no triangles and fills
 * `line`; non-finite input is INVALID. Overwrites *t, also on failure, after
 * which it is empty. */
int geomlib_tri2d_build(const geomlib_vec2 *points, size_t count, geomlib_tri2d *t);

/* Force every segment (pairs of input indices) into a triangulation that has
 * triangles, and keep all other edges Delaunay. Segments with equal or
 * out-of-range ends are skipped. Where two segments cross, the rounded crossing
 * becomes a point of both. Call once; on failure only free *t. */
int geomlib_tri2d_constrain(geomlib_tri2d *t, const uint32_t *segments, size_t count);

/* The real triangles as a new array, which is NULL when there are none. */
int geomlib_tri2d_triangles(const geomlib_tri2d *t, uint32_t **triangles, size_t *count);

void geomlib_tri2d_free(geomlib_tri2d *t);

#endif /* GEOMLIB_TRI2D_H */
