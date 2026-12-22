/*
 * geomlib - Internal exact k-nearest-neighbor search
 *
 * Returns the same neighbors in the same order as comparing the query with every
 * point: sorted by distance, and by point index where distances are equal.
 * Not part of the public API; geomlib_kdtree.h leaves the order of ties open.
 */

#ifndef GEOMLIB_NEAREST_H
#define GEOMLIB_NEAREST_H

#include "geomlib/geomlib_mesh.h"

typedef struct geomlib_neighbor {
    uint32_t index;
    double distance; /* Squared */
} geomlib_neighbor;

typedef struct geomlib_nearest_item {
    geomlib_vec3 point;
    uint32_t index;
} geomlib_nearest_item;

typedef struct geomlib_nearest_tree {
    geomlib_nearest_item *items;
    size_t count;
    /* Of each range, stored at the position of its middle item: */
    uint8_t *axes;      /* Split axis */
    uint32_t *smallest; /* Smallest point index */
} geomlib_nearest_tree;

/* Precision in which squared distances are computed and compared. */
typedef enum geomlib_nearest_precision {
    GEOMLIB_NEAREST_DOUBLE,
    GEOMLIB_NEAREST_FLOAT
} geomlib_nearest_precision;

/* Index the finite points of an array of at most UINT32_MAX; others are left
 * out. The points are copied. On failure there is nothing to free. */
int geomlib_nearest_build(geomlib_nearest_tree *tree, const geomlib_vec3 *points, size_t count);

/* As above, keeping only the first `copies` > 0 of points at the same place. */
int geomlib_nearest_build_limited(geomlib_nearest_tree *tree, const geomlib_vec3 *points,
                                  size_t count, size_t copies);

void geomlib_nearest_free(geomlib_nearest_tree *tree);

/* Find the `capacity` > 0 points nearest to a finite query, leaving out point
 * `self` and those at a squared distance below `minimum`. Returns the number
 * found. */
size_t geomlib_nearest_find(const geomlib_nearest_tree *tree, geomlib_vec3 query, uint32_t self,
                            geomlib_nearest_precision precision, double minimum,
                            geomlib_neighbor *nearest, size_t capacity);

#endif /* GEOMLIB_NEAREST_H */
