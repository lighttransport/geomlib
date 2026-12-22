/*
 * geomlib - Internal exact k-nearest-neighbor search (see geomlib_nearest.h)
 *
 * Balanced k-d tree stored in place: the middle item of a range splits it.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_nearest.h"

#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#define NEAREST_LEAF 8

typedef geomlib_nearest_item nearest_item;

static int compare_index(const nearest_item *a, const nearest_item *b) {
    return (a->index > b->index) - (a->index < b->index);
}

static int compare_items_x(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.x != b->point.x) return a->point.x < b->point.x ? -1 : 1;
    return compare_index(a, b);
}

static int compare_items_y(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.y != b->point.y) return a->point.y < b->point.y ? -1 : 1;
    return compare_index(a, b);
}

static int compare_items_z(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.z != b->point.z) return a->point.z < b->point.z ? -1 : 1;
    return compare_index(a, b);
}

static int compare_items_xyz(const void *left, const void *right) {
    const nearest_item *a = left, *b = right;
    if (a->point.x != b->point.x) return a->point.x < b->point.x ? -1 : 1;
    if (a->point.y != b->point.y) return a->point.y < b->point.y ? -1 : 1;
    return compare_items_z(left, right);
}

static void nearest_split(geomlib_nearest_tree *tree, size_t begin, size_t end) {
    static int (*const compare[3])(const void *, const void *) = {
        compare_items_x, compare_items_y, compare_items_z};
    if (begin == end) return;
    size_t middle = begin + (end - begin) / 2;
    uint32_t smallest = tree->items[begin].index;
    geomlib_vec3 lo = tree->items[begin].point, hi = lo;
    for (size_t i = begin + 1; i < end; i++) {
        geomlib_vec3 p = tree->items[i].point;
        lo = geomlib_vec3_create(fminf(lo.x, p.x), fminf(lo.y, p.y), fminf(lo.z, p.z));
        hi = geomlib_vec3_create(fmaxf(hi.x, p.x), fmaxf(hi.y, p.y), fmaxf(hi.z, p.z));
        if (tree->items[i].index < smallest) smallest = tree->items[i].index;
    }
    tree->smallest[middle] = smallest;
    if (end - begin <= NEAREST_LEAF) return;
    /* Halve first: the extent of finite floats may overflow. */
    float x = hi.x * 0.5f - lo.x * 0.5f, y = hi.y * 0.5f - lo.y * 0.5f;
    float z = hi.z * 0.5f - lo.z * 0.5f;
    uint8_t axis = x >= y ? (x >= z ? 0 : 2) : (y >= z ? 1 : 2);
    qsort(tree->items + begin, end - begin, sizeof(*tree->items), compare[axis]);
    tree->axes[middle] = axis;
    nearest_split(tree, begin, middle);
    nearest_split(tree, middle + 1, end);
}

static int nearest_create(geomlib_nearest_tree *tree, const geomlib_vec3 *points, size_t count,
                          size_t copies) {
    memset(tree, 0, sizeof(*tree));
    if (count == 0 || count > UINT32_MAX) return GEOMLIB_MESH_ERROR_INVALID;
    if (count > SIZE_MAX / sizeof(*tree->items)) return GEOMLIB_MESH_ERROR_MEMORY;
    tree->items = malloc(count * sizeof(*tree->items));
    tree->axes = malloc(count);
    tree->smallest = malloc(count * sizeof(*tree->smallest));
    if (!tree->items || !tree->axes || !tree->smallest) {
        geomlib_nearest_free(tree);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < count; i++) {
        geomlib_vec3 p = points[i];
        if (isfinite(p.x) && isfinite(p.y) && isfinite(p.z))
            tree->items[tree->count++] = (nearest_item){p, (uint32_t)i};
    }
    if (copies) {
        size_t kept = 0;
        qsort(tree->items, tree->count, sizeof(*tree->items), compare_items_xyz);
        for (size_t i = 0; i < tree->count; i++) {
            geomlib_vec3 p = tree->items[i].point;
            if (kept >= copies) {
                geomlib_vec3 q = tree->items[kept - copies].point;
                if (p.x == q.x && p.y == q.y && p.z == q.z) continue;
            }
            tree->items[kept++] = tree->items[i];
        }
        tree->count = kept;
    }
    nearest_split(tree, 0, tree->count);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_nearest_build(geomlib_nearest_tree *tree, const geomlib_vec3 *points, size_t count) {
    return nearest_create(tree, points, count, 0);
}

int geomlib_nearest_build_limited(geomlib_nearest_tree *tree, const geomlib_vec3 *points,
                                  size_t count, size_t copies) {
    return nearest_create(tree, points, count, copies);
}

void geomlib_nearest_free(geomlib_nearest_tree *tree) {
    free(tree->items);
    free(tree->axes);
    free(tree->smallest);
    memset(tree, 0, sizeof(*tree));
}

typedef struct nearest_query {
    geomlib_vec3 point;
    uint32_t self;
    bool single;
    double minimum;
    geomlib_neighbor *nearest;
    size_t used, capacity;
} nearest_query;

/* Keep the closest `capacity` points, ordered by distance and then index. */
static void nearest_offer(nearest_query *q, uint32_t index, double distance) {
    geomlib_neighbor *nearest = q->nearest;
    if (distance < q->minimum) return;
    if (q->used == q->capacity) {
        const geomlib_neighbor *last = &nearest[q->capacity - 1];
        if (distance > last->distance || (distance == last->distance && index > last->index))
            return;
    }
    size_t at = q->used < q->capacity ? q->used++ : q->capacity - 1;
    while (at > 0 && (distance < nearest[at - 1].distance ||
                      (distance == nearest[at - 1].distance && index < nearest[at - 1].index))) {
        nearest[at] = nearest[at - 1];
        at--;
    }
    nearest[at] = (geomlib_neighbor){index, distance};
}

static double nearest_distance(const nearest_query *q, geomlib_vec3 p) {
    if (q->single) {
        geomlib_vec3 delta = geomlib_vec3_sub(p, q->point);
        return geomlib_vec3_dot(delta, delta);
    }
    double x = (double)p.x - q->point.x, y = (double)p.y - q->point.y;
    double z = (double)p.z - q->point.z;
    return x * x + y * y + z * z;
}

static void nearest_search(const geomlib_nearest_tree *tree, size_t begin, size_t end,
                           nearest_query *q) {
    while (begin < end) {
        bool leaf = end - begin <= NEAREST_LEAF;
        size_t middle = begin + (end - begin) / 2;
        for (size_t i = leaf ? begin : middle; i < (leaf ? end : middle + 1); i++)
            if (tree->items[i].index != q->self)
                nearest_offer(q, tree->items[i].index, nearest_distance(q, tree->items[i].point));
        if (leaf) return;
        int axis = tree->axes[middle];
        float at = (&q->point.x)[axis], split = (&tree->items[middle].point.x)[axis];
        bool below = at <= split;
        nearest_search(tree, below ? begin : middle + 1, below ? middle : end, q);
        if (below) begin = middle + 1;
        else end = middle;
        /* Rounding is monotonic, so in the same precision the gap to the plane is
         * never larger than the distance to a point behind it. At an equal
         * distance a point may still win by its index. */
        double gap;
        if (q->single) {
            float offset = at - split;
            gap = offset * offset;
        } else {
            double offset = (double)at - split;
            gap = offset * offset;
        }
        const geomlib_neighbor *last = &q->nearest[q->capacity - 1];
        if (q->used == q->capacity && begin < end &&
            (gap > last->distance ||
             (gap == last->distance &&
              tree->smallest[begin + (end - begin) / 2] > last->index))) return;
    }
}

size_t geomlib_nearest_find(const geomlib_nearest_tree *tree, geomlib_vec3 query, uint32_t self,
                            geomlib_nearest_precision precision, double minimum,
                            geomlib_neighbor *nearest, size_t capacity) {
    nearest_query q = {query, self, precision == GEOMLIB_NEAREST_FLOAT, minimum, nearest, 0,
                       capacity};
    nearest_search(tree, 0, tree->count, &q);
    return q.used;
}
