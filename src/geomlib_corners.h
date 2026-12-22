/*
 * geomlib - Internal corner table and priority queue for local mesh edits
 *
 * Lets edge splits and collapses update a triangle list in place instead of
 * rebuilding its adjacency after every edit. Not part of the public API.
 */

#ifndef GEOMLIB_CORNERS_H
#define GEOMLIB_CORNERS_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define GEOMLIB_NO_CORNER UINT32_MAX

/* Corner c is entry c of the index array: vertex c % 3 of triangle c / 3. It
 * also names the half-edge to the next corner of its triangle. The corners of
 * every vertex are linked. */
typedef struct {
    uint32_t *first;            /* per vertex */
    uint32_t *degree;           /* per vertex: number of corners */
    uint32_t *next, *prev;      /* per corner */
    size_t vertex_capacity, corner_capacity;
} geomlib_corners;

static inline uint32_t geomlib_corner_next(uint32_t c) { return c % 3 == 2 ? c - 2 : c + 1; }
static inline uint32_t geomlib_corner_prev(uint32_t c) { return c % 3 == 0 ? c + 2 : c - 1; }

/* All indices must be below vertex_count, and there may be at most
 * GEOMLIB_CORNERS_MAX_TRIANGLES triangles. Return false when out of memory. */
#define GEOMLIB_CORNERS_MAX_TRIANGLES (UINT32_MAX / 3 - 1)
bool geomlib_corners_build(geomlib_corners *table, const uint32_t *indices,
                           size_t triangle_count, size_t vertex_count);
bool geomlib_corners_reserve(geomlib_corners *table, size_t vertices, size_t triangles);
void geomlib_corners_free(geomlib_corners *table);

/* Link or unlink corner c, which belongs to `vertex`. */
void geomlib_corners_link(geomlib_corners *table, uint32_t c, uint32_t vertex);
void geomlib_corners_unlink(geomlib_corners *table, uint32_t c, uint32_t vertex);

/* Number of half-edges between a and b in either direction. The two lowest
 * are stored in ascending order, GEOMLIB_NO_CORNER where there are fewer. Takes
 * time proportional to the smaller degree. */
size_t geomlib_corners_edge(const geomlib_corners *table, const uint32_t *indices,
                            uint32_t a, uint32_t b, uint32_t half_edges[2]);

/* Whether vertex v lies on an edge with a single half-edge. */
bool geomlib_corners_on_boundary(const geomlib_corners *table, const uint32_t *indices, uint32_t v);

/* Binary heap that returns the smallest key first, then the smallest tie. */
typedef struct {
    double key;
    uint64_t tie;
    uint32_t data[2];
} geomlib_heap_entry;

typedef struct {
    geomlib_heap_entry *entries;
    size_t count, capacity;
} geomlib_heap;

bool geomlib_heap_push(geomlib_heap *heap, geomlib_heap_entry entry);
bool geomlib_heap_pop(geomlib_heap *heap, geomlib_heap_entry *entry);

#endif
