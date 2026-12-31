/*
 * geomlib - Closed manifold surfaces from an inside test on a sparse grid (internal)
 *
 * The caller seeds `cells` near the surface and answers for the points of the grid; the surface
 * is followed from there. See docs/contracts/volume_repair.md for the method. Usage: fill in
 * the first part of a zeroed contour, add cells, contour_follow, contour_cross, contour_build,
 * contour_free.
 */

#ifndef GEOMLIB_SPARSE_CONTOUR_H
#define GEOMLIB_SPARSE_CONTOUR_H

#include "geomlib/geomlib_mesh.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX
#define BITS 20            /* of a key per axis; the rest holds what belongs to a point */

enum { OUTSIDE = 0, INSIDE = 1, THIN = 2 };

/* ---------------------------------------------------------------- memory */

typedef struct { size_t used, peak, limit; bool failed; } budget;

static inline void *take(budget *b, void *old, size_t old_bytes, size_t bytes)
{
    void *p = NULL;
    /* While growing, both blocks may exist. */
    if (bytes <= b->limit && b->used <= b->limit - bytes) p = realloc(old, bytes ? bytes : 1);
    if (!p) { b->failed = true; return NULL; }
    if (b->used + bytes > b->peak) b->peak = b->used + bytes;
    b->used += bytes - old_bytes;
    return p;
}

static inline void give(budget *b, void *p, size_t bytes)
{
    if (!p) return;
    free(p);
    b->used -= bytes;
}

/* Keys in the order they came, and a table to find them. */
typedef struct { uint64_t *key; uint32_t *slot; size_t count, capacity, slots; } key_set;

static inline void set_free(budget *b, key_set *s)
{
    give(b, s->key, s->capacity * sizeof(uint64_t));
    give(b, s->slot, s->slots * sizeof(uint32_t));
    memset(s, 0, sizeof(*s));
}

static inline size_t key_slot(const key_set *s, uint64_t key)
{
    uint64_t h = key * 0x9e3779b97f4a7c15u;
    h ^= h >> 32;
    return (size_t)h & (s->slots - 1);
}

static inline uint32_t set_find(const key_set *s, uint64_t key)
{
    if (!s->slots) return NONE;
    for (size_t i = key_slot(s, key);; i = (i + 1) & (s->slots - 1)) {
        if (s->slot[i] == NONE) return NONE;
        if (s->key[s->slot[i]] == key) return s->slot[i];
    }
}

/* Index of the key, new or not; NONE without memory. */
static inline uint32_t set_add(budget *b, key_set *s, uint64_t key)
{
    uint32_t at = set_find(s, key);
    size_t i;
    if (at != NONE) return at;
    if (s->count == s->capacity) {
        size_t n = s->capacity ? s->capacity + s->capacity / 2 : 4096;
        uint64_t *k = (uint64_t *)take(b, s->key, s->capacity * sizeof(uint64_t), n * sizeof(uint64_t));
        if (!k || n >= NONE) { if (k) { s->key = k; s->capacity = n; } b->failed = true; return NONE; }
        s->key = k;
        s->capacity = n;
    }
    if (s->slots < 2 * (s->count + 1)) {
        size_t n = s->slots ? 2 * s->slots : 16384;
        uint32_t *t = (uint32_t *)take(b, NULL, 0, n * sizeof(uint32_t));
        if (!t) return NONE;
        give(b, s->slot, s->slots * sizeof(uint32_t));
        memset(t, 0xff, n * sizeof(uint32_t));
        s->slot = t;
        s->slots = n;
        for (size_t k = 0; k < s->count; ++k) {
            for (i = key_slot(s, s->key[k]); t[i] != NONE; i = (i + 1) & (n - 1)) {}
            t[i] = (uint32_t)k;
        }
    }
    for (i = key_slot(s, key); s->slot[i] != NONE; i = (i + 1) & (s->slots - 1)) {}
    s->slot[i] = (uint32_t)s->count;
    s->key[s->count] = key;
    return (uint32_t)s->count++;
}

/* ------------------------------------------------------------------ grid */

typedef struct contour contour;
struct contour {
    double origin[3], h;
    uint32_t size[3];             /* cells per axis */
    unsigned num_threads;
    budget mem;
    /* Is this point of the grid inside? */
    bool (*inside)(const contour *g, uint64_t key);
    /* Set cross_t and cross_tag of the crossings from begin to end. The tag is the caller's own,
     * or NONE where nothing is known about the surface. */
    void (*cross)(contour *g, size_t begin, size_t end);
    /* Unit normal of the surface at a crossing with a tag, of either sign */
    geomlib_vec3 (*normal)(const contour *g, uint32_t crossing);
    /* A better place for a vertex on a smooth spot, and its normal; may be NULL */
    bool (*snap)(const contour *g, geomlib_vec3 at, geomlib_vec3 *place, geomlib_vec3 *normal);
    double sharp_reach;           /* vertices on sharp edges may leave their cell by this much */

    key_set nodes, cells;
    uint8_t *state;               /* per node */
    size_t state_capacity, known; /* nodes with a state */
    key_set crossings;            /* node key and axis of its edge */
    float *cross_t;
    uint32_t *cross_tag;
    size_t surface_cells, crossing_pairs;
};

static inline uint64_t make_key(uint32_t x, uint32_t y, uint32_t z)
{
    return (uint64_t)x | (uint64_t)y << BITS | (uint64_t)z << (2 * BITS);
}

static inline uint64_t axis_step(int axis) { return (uint64_t)1 << (BITS * axis); }

static inline uint32_t key_axis(uint64_t key, int axis)
{
    return (uint32_t)(key >> (BITS * axis)) & ((1u << BITS) - 1);
}

static inline geomlib_vec3 node_position(const contour *g, uint64_t key)
{
    return geomlib_vec3_create((float)(g->origin[0] + g->h * key_axis(key, 0)),
                               (float)(g->origin[1] + g->h * key_axis(key, 1)),
                               (float)(g->origin[2] + g->h * key_axis(key, 2)));
}

/* Corner c of a cell: bit k is the step along axis k. */
static inline uint64_t corner_key(uint64_t cell, int c)
{
    return cell + (c & 1 ? axis_step(0) : 0) + (c & 2 ? axis_step(1) : 0) + (c & 4 ? axis_step(2) : 0);
}

static inline int state_of(const contour *g, uint64_t key)
{
    uint32_t i = set_find(&g->nodes, key);
    return i == NONE ? -1 : g->state[i];
}

/* Bit c: corner c is not outside */
static inline unsigned cell_mask(const contour *g, uint64_t cell)
{
    unsigned mask = 0;
    for (int c = 0; c < 8; ++c) mask |= (unsigned)(state_of(g, corner_key(cell, c)) > 0) << c;
    return mask;
}

/* Follow the surface from the cells at `from` on. False without memory. */
bool contour_follow(contour *g, size_t from);
/* Find all crossings. */
bool contour_cross(contour *g);
int contour_build(contour *g, geomlib_trimesh *out);
void contour_free(contour *g);

#endif /* GEOMLIB_SPARSE_CONTOUR_H */
