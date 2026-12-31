/*
 * geomlib - Repair of badly broken meshes through a sparse grid (see
 * geomlib_volume_repair.h and docs/contracts/volume_repair.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_volume_repair.h"
#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_fast_winding.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib/geomlib_tri_aabb.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX
#define BITS 20            /* of a key per axis; the rest holds what belongs to a point */
#define PAD 4              /* empty cells around the input */
#define VIEWS 8            /* places of the ball that a point looks at */

enum { OUTSIDE = 0, INSIDE = 1, THIN = 2 };

/* ---------------------------------------------------------------- memory */

typedef struct { size_t used, peak, limit; bool failed; } budget;

static void *take(budget *b, void *old, size_t old_bytes, size_t bytes)
{
    void *p = NULL;
    /* While growing, both blocks may exist. */
    if (bytes <= b->limit && b->used <= b->limit - bytes) p = realloc(old, bytes ? bytes : 1);
    if (!p) { b->failed = true; return NULL; }
    if (b->used + bytes > b->peak) b->peak = b->used + bytes;
    b->used += bytes - old_bytes;
    return p;
}

static void give(budget *b, void *p, size_t bytes)
{
    if (!p) return;
    free(p);
    b->used -= bytes;
}

/* Keys in the order they came, and a table to find them. */
typedef struct { uint64_t *key; uint32_t *slot; size_t count, capacity, slots; } key_set;

static void set_free(budget *b, key_set *s)
{
    give(b, s->key, s->capacity * sizeof(uint64_t));
    give(b, s->slot, s->slots * sizeof(uint32_t));
    memset(s, 0, sizeof(*s));
}

static size_t key_slot(const key_set *s, uint64_t key)
{
    uint64_t h = key * 0x9e3779b97f4a7c15u;
    h ^= h >> 32;
    return (size_t)h & (s->slots - 1);
}

static uint32_t set_find(const key_set *s, uint64_t key)
{
    if (!s->slots) return NONE;
    for (size_t i = key_slot(s, key);; i = (i + 1) & (s->slots - 1)) {
        if (s->slot[i] == NONE) return NONE;
        if (s->key[s->slot[i]] == key) return s->slot[i];
    }
}

/* Index of the key, new or not; NONE without memory. */
static uint32_t set_add(budget *b, key_set *s, uint64_t key)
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

typedef struct {
    const geomlib_trimesh *mesh;
    geomlib_volume_repair_params p;
    geomlib_volume_repair_stats *stats;
    budget mem;
    double origin[3], h;
    uint32_t size[3];             /* cells per axis */
    geomlib_accel *accel;
    geomlib_winding_tree *winding;
    geomlib_kdtree *views;        /* places of the ball at the edge of its reach */
    geomlib_vec3 *view;
    size_t view_count;
    double reach;                 /* how far a point may be from such a place */
    key_set nodes, cells;
    uint8_t *state;               /* per node */
    size_t state_capacity, known; /* nodes with a state */
    key_set crossings;            /* node key and axis of its edge */
    float *cross_t;
    uint32_t *cross_face;         /* input face, or NONE where the surface is new */
} volume;

static uint64_t make_key(uint32_t x, uint32_t y, uint32_t z)
{
    return (uint64_t)x | (uint64_t)y << BITS | (uint64_t)z << (2 * BITS);
}

static uint64_t axis_step(int axis) { return (uint64_t)1 << (BITS * axis); }

static uint32_t key_axis(uint64_t key, int axis)
{
    return (uint32_t)(key >> (BITS * axis)) & ((1u << BITS) - 1);
}

static geomlib_vec3 node_position(const volume *g, uint64_t key)
{
    return geomlib_vec3_create((float)(g->origin[0] + g->h * key_axis(key, 0)),
                               (float)(g->origin[1] + g->h * key_axis(key, 1)),
                               (float)(g->origin[2] + g->h * key_axis(key, 2)));
}

/* Corner c of a cell: bit k is the step along axis k. */
static uint64_t corner_key(uint64_t cell, int c)
{
    return cell + (c & 1 ? axis_step(0) : 0) + (c & 2 ? axis_step(1) : 0) + (c & 4 ? axis_step(2) : 0);
}

static geomlib_vec3 face_normal(const geomlib_trimesh *m, uint32_t t)
{
    const uint32_t *v = &m->indices[3 * (size_t)t];
    return geomlib_vec3_normalize(geomlib_vec3_cross(
        geomlib_vec3_sub(m->vertices[v[1]], m->vertices[v[0]]),
        geomlib_vec3_sub(m->vertices[v[2]], m->vertices[v[0]])));
}

/* ----------------------------------------------------- inside or outside */

static bool blocked(const volume *g, geomlib_vec3 a, geomlib_vec3 b)
{
    geomlib_vec3 d = geomlib_vec3_sub(b, a);
    float l = geomlib_vec3_length(d);
    geomlib_ray ray;
    if (!(l > 0.0f)) return false;
    ray = geomlib_ray_create(a, geomlib_vec3_mul(d, 1.0f / l));
    ray.t_min = 0.0f;
    ray.t_max = l;
    return geomlib_accel_occluded(g->accel, &ray);
}

static bool is_inside(const volume *g, geomlib_vec3 p)
{
    uint32_t near[VIEWS];
    float d[VIEWS];
    size_t n;
    if (g->winding) return geomlib_fast_winding_number_with(g->winding, p, 2.0f) > 0.5f;
    n = geomlib_kdtree_knn(g->views, p, VIEWS, near, d);
    for (size_t i = 0; i < n; ++i) {
        geomlib_vec3 q = g->view[near[i]];
        if (geomlib_vec3_length(geomlib_vec3_sub(q, p)) <= g->reach && !blocked(g, p, q)) return false;
    }
    return true;
}

static float input_distance(const volume *g, geomlib_vec3 p)
{
    geomlib_vec3 q;
    float d = INFINITY;
    uint32_t t;
    return geomlib_accel_closest_point(g->accel, p, &q, &d, &t) ? d : INFINITY;
}

/* Coarse grid for the center of the ball */
typedef struct {
    const volume *g;
    double origin[3], h;
    size_t size[3];
    float alpha;
    uint8_t *free_space;
} ball_grid;

static geomlib_vec3 ball_position(const ball_grid *b, size_t x, size_t y, size_t z)
{
    return geomlib_vec3_create((float)(b->origin[0] + b->h * (double)x), (float)(b->origin[1] + b->h * (double)y),
                               (float)(b->origin[2] + b->h * (double)z));
}

static void ball_rows(size_t begin, size_t end, unsigned worker, void *user)
{
    ball_grid *b = (ball_grid *)user;
    (void)worker;
    for (size_t row = begin; row < end; ++row) {
        size_t y = row % b->size[1], z = row / b->size[1], x = 0;
        while (x < b->size[0]) {
            /* The distance changes no faster than the point moves. */
            float d = input_distance(b->g, ball_position(b, x, y, z));
            size_t skip = (size_t)(fabsf(d - b->alpha) / b->h * 0.999) + 1;
            for (; skip && x < b->size[0]; --skip, ++x) b->free_space[row * b->size[0] + x] = d > b->alpha;
        }
    }
}

static int place_ball(volume *g)
{
    ball_grid b;
    geomlib_aabb box = geomlib_trimesh_compute_aabb(g->mesh);
    geomlib_vec3 size = geomlib_aabb_size(box);
    double longest = fmax(size.x, fmax(size.y, size.z)), extent[3];
    size_t total, head = 0, tail = 0, capacity = 0;
    uint32_t *queue = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    b.g = g;
    b.alpha = g->p.alpha > 0.0f ? g->p.alpha : 0.02f * geomlib_vec3_length(size);
    b.alpha = fmaxf(b.alpha, (float)fmax(longest / 250.0, 1.5 * g->h));
    b.h = b.alpha / 3.0;
    if (b.h < longest / 400.0) b.h = longest / 400.0;
    extent[0] = size.x; extent[1] = size.y; extent[2] = size.z;
    b.origin[0] = box.min.x; b.origin[1] = box.min.y; b.origin[2] = box.min.z;
    for (int k = 0; k < 3; ++k) {
        b.origin[k] -= b.alpha + 2.2 * b.h;
        b.size[k] = (size_t)((extent[k] + 2.0 * (b.alpha + 2.2 * b.h)) / b.h) + 2;
    }
    total = b.size[0] * b.size[1] * b.size[2];
    b.free_space = (uint8_t *)take(&g->mem, NULL, 0, total);
    queue = (uint32_t *)take(&g->mem, NULL, 0, total * sizeof(uint32_t));
    if (!b.free_space || !queue) goto done;
    geomlib_parallel_for(b.size[1] * b.size[2], 16, g->p.num_threads, ball_rows, &b);

    /* Flood from a corner, which is free. Reached points get 2. */
    b.free_space[0] = 2;
    queue[tail++] = 0;
    while (head < tail) {
        size_t at = queue[head++], c[3];
        c[0] = at % b.size[0]; c[1] = at / b.size[0] % b.size[1]; c[2] = at / b.size[0] / b.size[1];
        for (int k = 0; k < 6; ++k) {
            size_t step = k / 2 == 0 ? 1 : k / 2 == 1 ? b.size[0] : b.size[0] * b.size[1], to;
            if (k % 2 ? c[k / 2] + 1 == b.size[k / 2] : c[k / 2] == 0) continue;
            to = k % 2 ? at + step : at - step;
            if (b.free_space[to] != 1) continue;
            b.free_space[to] = 2;
            queue[tail++] = (uint32_t)to;
        }
    }
    /* Reached points next to others, moved until the ball touches the input. */
    for (size_t z = 1; z + 1 < b.size[2]; ++z)
        for (size_t y = 1; y + 1 < b.size[1]; ++y)
            for (size_t x = 1; x + 1 < b.size[0]; ++x) {
                size_t at = (z * b.size[1] + y) * b.size[0] + x, sy = b.size[0], sz = sy * b.size[1];
                geomlib_vec3 p, q;
                float d = INFINITY;
                uint32_t t;
                if (b.free_space[at] != 2 ||
                    (b.free_space[at - 1] == 2 && b.free_space[at + 1] == 2 && b.free_space[at - sy] == 2 &&
                     b.free_space[at + sy] == 2 && b.free_space[at - sz] == 2 && b.free_space[at + sz] == 2))
                    continue;
                p = ball_position(&b, x, y, z);
                if (!geomlib_accel_closest_point(g->accel, p, &q, &d, &t) || !(d > 0.0f)) continue;
                if (g->view_count == capacity) {
                    size_t n = capacity ? 2 * capacity : 4096;
                    geomlib_vec3 *v = (geomlib_vec3 *)take(&g->mem, g->view, capacity * sizeof(*v), n * sizeof(*v));
                    if (!v) goto done;
                    g->view = v;
                    capacity = n;
                }
                g->view[g->view_count++] =
                    geomlib_vec3_add(q, geomlib_vec3_mul(geomlib_vec3_sub(p, q), b.alpha / d));
            }
    if (!g->view_count) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    g->views = geomlib_kdtree_build(g->view, g->view_count);
    /* The places are samples about b.h apart, so allow a little more than the radius. */
    g->reach = 1.01 * sqrt((double)b.alpha * b.alpha + 0.6 * b.h * b.h);
    if (g->views) rc = GEOMLIB_MESH_SUCCESS;
done:
    give(&g->mem, b.free_space, total);
    give(&g->mem, queue, total * sizeof(uint32_t));
    return rc;
}

/* Do winding numbers next to the faces tell the sides apart? */
static bool winding_works(const volume *g)
{
    size_t n = g->mesh->triangle_count < 1000 ? g->mesh->triangle_count : 1000, bad = 0, all = 0;
    for (size_t i = 0; i < n; ++i) {
        uint32_t t = (uint32_t)(i * g->mesh->triangle_count / n);
        geomlib_vec3 a, b, c, o = geomlib_vec3_mul(face_normal(g->mesh, t), 0.5f * (float)g->h);
        geomlib_trimesh_get_triangle_vertices(g->mesh, t, &a, &b, &c);
        a = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(a, b), c), 1.0f / 3.0f);
        for (int k = 0; k < 2; ++k) {
            float w = geomlib_fast_winding_number(g->winding, k ? geomlib_vec3_add(a, o) : geomlib_vec3_sub(a, o));
            all++;
            bad += fabsf(w - roundf(w)) > 0.25f || w < -0.5f;
        }
    }
    return bad * 20 <= all;
}

/* ------------------------------------------------------------ which cells */

static bool add_cells_of_face(volume *g, uint32_t t)
{
    geomlib_vec3 v[3];
    struct { uint32_t lo[3], hi[3]; } stack[64], b, c;
    int top = 0;
    double lo[3], hi[3];
    float e = (float)(1e-4 * g->h);
    geomlib_trimesh_get_triangle_vertices(g->mesh, t, &v[0], &v[1], &v[2]);
    lo[0] = fminf(v[0].x, fminf(v[1].x, v[2].x)); hi[0] = fmaxf(v[0].x, fmaxf(v[1].x, v[2].x));
    lo[1] = fminf(v[0].y, fminf(v[1].y, v[2].y)); hi[1] = fmaxf(v[0].y, fmaxf(v[1].y, v[2].y));
    lo[2] = fminf(v[0].z, fminf(v[1].z, v[2].z)); hi[2] = fmaxf(v[0].z, fmaxf(v[1].z, v[2].z));
    for (int k = 0; k < 3; ++k) {
        b.lo[k] = (uint32_t)((lo[k] - g->origin[k]) / g->h - 1e-3);
        b.hi[k] = (uint32_t)((hi[k] - g->origin[k]) / g->h + 1e-3) + 1;
    }
    stack[top++] = b;
    while (top) {
        geomlib_vec3 min, max;
        int axis = 0;
        uint32_t mid;
        b = stack[--top];
        min = node_position(g, make_key(b.lo[0], b.lo[1], b.lo[2]));
        max = node_position(g, make_key(b.hi[0], b.hi[1], b.hi[2]));
        min = geomlib_vec3_sub(min, geomlib_vec3_create(e, e, e));
        max = geomlib_vec3_add(max, geomlib_vec3_create(e, e, e));
        if (!geomlib_triangle_aabb_overlap(v[0], v[1], v[2], min, max)) continue;
        for (int k = 1; k < 3; ++k) if (b.hi[k] - b.lo[k] > b.hi[axis] - b.lo[axis]) axis = k;
        if (b.hi[axis] - b.lo[axis] == 1) {
            if (set_add(&g->mem, &g->cells, make_key(b.lo[0], b.lo[1], b.lo[2])) == NONE) return false;
            continue;
        }
        /* Halving 1024 cells on three axes takes 30 levels, one waiting box each. */
        mid = (b.lo[axis] + b.hi[axis]) / 2;
        c = b;
        b.hi[axis] = mid;
        c.lo[axis] = mid;
        stack[top++] = c;
        stack[top++] = b;
    }
    return true;
}

static void state_range(size_t begin, size_t end, unsigned worker, void *user)
{
    volume *g = (volume *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        size_t n = g->known + i;
        g->state[n] = is_inside(g, node_position(g, g->nodes.key[n])) ? INSIDE : OUTSIDE;
    }
}

static int state_of(const volume *g, uint64_t key)
{
    uint32_t i = set_find(&g->nodes, key);
    return i == NONE ? -1 : g->state[i];
}

/* Bit c: corner c is not outside */
static unsigned cell_mask(const volume *g, uint64_t cell)
{
    unsigned mask = 0;
    for (int c = 0; c < 8; ++c) mask |= (unsigned)(state_of(g, corner_key(cell, c)) > 0) << c;
    return mask;
}

/* Corners of the face of a cell across `axis`, on its near or far side, in a ring that is
 * counterclockwise seen from the far end of the axis. */
static void face_ring(int axis, int far_side, int ring[4])
{
    int u = 1 << ((axis + 1) % 3), v = 1 << ((axis + 2) % 3), s = far_side ? 1 << axis : 0;
    ring[0] = s; ring[1] = s | u; ring[2] = s | u | v; ring[3] = s | v;
}

/* Follow the surface from the cells at `from` on. */
static bool follow_surface(volume *g, size_t from)
{
    while (from < g->cells.count) {
        size_t to = g->cells.count;
        for (size_t i = from; i < to; ++i)
            for (int c = 0; c < 8; ++c)
                if (set_add(&g->mem, &g->nodes, corner_key(g->cells.key[i], c)) == NONE) return false;
        if (g->nodes.count > g->state_capacity) {
            size_t n = g->nodes.capacity;
            uint8_t *s = (uint8_t *)take(&g->mem, g->state, g->state_capacity, n);
            if (!s) return false;
            g->state = s;
            g->state_capacity = n;
        }
        geomlib_parallel_for(g->nodes.count - g->known, 256, g->p.num_threads, state_range, g);
        g->known = g->nodes.count;
        for (size_t i = from; i < to; ++i) {
            uint64_t cell = g->cells.key[i];
            unsigned mask = cell_mask(g, cell);
            if (mask == 0 || mask == 255) continue;
            for (int f = 0; f < 6; ++f) {
                int ring[4], in = 0;
                face_ring(f / 2, f % 2, ring);
                for (int k = 0; k < 4; ++k) in += mask >> ring[k] & 1;
                if (in == 0 || in == 4) continue;
                if (f % 2 ? key_axis(cell, f / 2) + 1 >= g->size[f / 2] : key_axis(cell, f / 2) == 0) continue;
                if (set_add(&g->mem, &g->cells, f % 2 ? cell + axis_step(f / 2) : cell - axis_step(f / 2)) == NONE)
                    return false;
            }
        }
        from = to;
    }
    return true;
}

/* ------------------------------------------------------------- thin parts */

typedef struct { volume *g; uint8_t *mark; } thin_job;   /* mark: bit per axis */

/* Does the input run between two outside points as a sheet or a thin wall? One crossing is a
 * sheet. Two are a wall if both faces lie across the segment the same way; where the segment
 * only clips a corner or a bump, they tilt against each other. */
static bool thin_between(const volume *g, geomlib_vec3 a, geomlib_vec3 b)
{
    geomlib_vec3 d = geomlib_vec3_sub(b, a), normal[2];
    float l = geomlib_vec3_length(d);
    geomlib_ray ray;
    int n = 0;
    d = geomlib_vec3_mul(d, 1.0f / l);
    ray = geomlib_ray_create(a, d);
    ray.t_min = 0.0f;
    ray.t_max = l;
    while (n < 8 && ray.t_min < l) {
        geomlib_ray_hit hit;
        if (!geomlib_accel_trace_ray(g->accel, &ray, &hit)) break;
        if (n < 2) {
            normal[n] = face_normal(g->mesh, hit.primitive_id);
            if (geomlib_vec3_dot(normal[n], d) < 0.0f) normal[n] = geomlib_vec3_mul(normal[n], -1.0f);
        }
        ray.t_min = hit.t + 1e-4f * l;
        ++n;
    }
    return n % 2 || (n && geomlib_vec3_dot(normal[0], normal[1]) > 0.7f);
}

static void thin_range(size_t begin, size_t end, unsigned worker, void *user)
{
    thin_job *j = (thin_job *)user;
    const volume *g = j->g;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        uint64_t key = g->nodes.key[i];
        if (g->state[i] != OUTSIDE) continue;
        for (int k = 0; k < 3; ++k)
            if (state_of(g, key + axis_step(k)) == OUTSIDE &&
                thin_between(g, node_position(g, key), node_position(g, key + axis_step(k))))
                j->mark[i] |= (uint8_t)(1 << k);
    }
}

static bool keep_thin_parts(volume *g)
{
    thin_job j;
    size_t count = g->nodes.count, from = g->cells.count;
    bool ok = true;
    j.g = g;
    j.mark = (uint8_t *)take(&g->mem, NULL, 0, count);
    if (!j.mark) return false;
    memset(j.mark, 0, count);
    geomlib_parallel_for(count, 256, g->p.num_threads, thin_range, &j);
    for (size_t i = 0; i < count && ok; ++i)
        for (int k = 0; k < 3 && ok; ++k) {
            if (!(j.mark[i] >> k & 1)) continue;
            /* Both ends, so that the points along a sheet hang together */
            for (int end = 0; end < 2; ++end) {
                uint64_t a = g->nodes.key[i] + (end ? axis_step(k) : 0);
                uint32_t at = set_find(&g->nodes, a);
                if (g->state[at] == THIN) continue;
                g->state[at] = THIN;
                g->stats->thin_points++;
                for (int c = 0; c < 8 && ok; ++c)
                    ok = set_add(&g->mem, &g->cells, a - (corner_key(a, c) - a)) != NONE;
            }
        }
    give(&g->mem, j.mark, count);
    return ok && follow_surface(g, from);
}

/* -------------------------------------------------------------- crossings */

static void cross_range(size_t begin, size_t end, unsigned worker, void *user)
{
    volume *g = (volume *)user;
    float h = (float)g->h;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        uint64_t key = g->crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1);
        int axis = (int)(g->crossings.key[i] >> (3 * BITS));
        int here = state_of(g, key), there = state_of(g, key + axis_step(axis));
        geomlib_vec3 out = node_position(g, here == OUTSIDE ? key : key + axis_step(axis));
        geomlib_vec3 d = geomlib_vec3_create(axis == 0, axis == 1, axis == 2), p;
        float t = 0.5f, hit_t[8];
        uint32_t hit_face[8], face = NONE;
        int hits = 0;
        if (here != OUTSIDE) d = geomlib_vec3_mul(d, -1.0f);
        if (here == THIN || there == THIN) {
            /* At an even distance from the sheet, where that is on this edge */
            float level = 0.75f * h, lo = 0.0f, hi = 1.0f;
            if (input_distance(g, out) > level) {
                for (int k = 0; k < 8; ++k) {
                    t = 0.5f * (lo + hi);
                    p = geomlib_vec3_add(out, geomlib_vec3_mul(d, t * h));
                    if (input_distance(g, p) > level) lo = t; else hi = t;
                }
            }
        } else {
            geomlib_ray ray = geomlib_ray_create(out, d);
            ray.t_min = 0.0f;
            ray.t_max = h;
            while (hits < 8) {
                geomlib_ray_hit hit;
                if (!geomlib_accel_trace_ray(g->accel, &ray, &hit)) break;
                hit_t[hits] = hit.t / h;
                hit_face[hits++] = hit.primitive_id;
                ray.t_min = hit.t + 1e-4f * h;
                if (!(ray.t_min < h)) break;
            }
            if (hits == 1) {
                t = hit_t[0];
                face = hit_face[0];
            } else {
                float lo = 0.0f, hi = 1.0f, best = 0.1f;
                for (int k = 0; k < 8; ++k) {
                    t = 0.5f * (lo + hi);
                    if (is_inside(g, geomlib_vec3_add(out, geomlib_vec3_mul(d, t * h)))) hi = t; else lo = t;
                }
                for (int k = 0; k < hits; ++k)
                    if (fabsf(hit_t[k] - 0.5f * (lo + hi)) < best) {
                        best = fabsf(hit_t[k] - 0.5f * (lo + hi));
                        t = hit_t[k];
                        face = hit_face[k];
                    }
            }
        }
        t = t < 0.0f ? 0.0f : t > 1.0f ? 1.0f : t;
        g->cross_t[i] = here == OUTSIDE ? t : 1.0f - t;
        g->cross_face[i] = face;
    }
}

/* Two known points may differ although no stored cell holds the edge between them. Add the
 * cells around such edges and go on from there. */
static bool close_surface(volume *g)
{
    size_t from;
    do {
        from = g->cells.count;
        for (size_t i = 0; i < g->nodes.count; ++i)
            for (int k = 0; k < 3; ++k) {
                uint64_t key = g->nodes.key[i], u = axis_step((k + 1) % 3), v = axis_step((k + 2) % 3);
                int other = state_of(g, key + axis_step(k));
                if (other < 0 || (other > 0) == (g->state[i] > 0)) continue;
                for (int c = 0; c < 4; ++c)
                    if (set_add(&g->mem, &g->cells, key - (c & 1 ? u : 0) - (c & 2 ? v : 0)) == NONE) return false;
            }
        if (!follow_surface(g, from)) return false;
    } while (g->cells.count > from);
    return true;
}

static bool find_crossings(volume *g)
{
    if (!close_surface(g)) return false;
    for (size_t i = 0; i < g->nodes.count; ++i)
        for (int k = 0; k < 3; ++k) {
            int other = state_of(g, g->nodes.key[i] + axis_step(k));
            if (other < 0 || (other > 0) == (g->state[i] > 0)) continue;
            if (set_add(&g->mem, &g->crossings, g->nodes.key[i] | (uint64_t)k << (3 * BITS)) == NONE) return false;
        }
    g->cross_t = (float *)take(&g->mem, NULL, 0, g->crossings.count * sizeof(float));
    g->cross_face = (uint32_t *)take(&g->mem, NULL, 0, g->crossings.count * sizeof(uint32_t));
    if (!g->cross_t || !g->cross_face) return false;
    geomlib_parallel_for(g->crossings.count, 64, g->p.num_threads, cross_range, g);
    for (size_t i = 0; i < g->crossings.count; ++i) g->stats->closed_edges += g->cross_face[i] == NONE;
    return true;
}

/* --------------------------------------------------------------- surface */

/* Edge e of a cell: axis e / 4, from this corner */
static int edge_corner(int e)
{
    int a = e / 4, u = (a + 1) % 3, v = (a + 2) % 3;
    return (e & 1 ? 1 << u : 0) | (e & 2 ? 1 << v : 0);
}

static int edge_between(int c, int d)
{
    int low = c < d ? c : d, bit = c ^ d, a = bit == 1 ? 0 : bit == 2 ? 1 : 2;
    int u = (a + 1) % 3, v = (a + 2) % 3;
    return 4 * a + (low >> u & 1) + 2 * (low >> v & 1);
}

/* Sheet of every crossed edge of a cell, 15 for the others. Returns the number of sheets.
 * On a face with four crossings each inside corner is cut off by itself, a rule that both
 * cells of the face agree on. */
static int cell_sheets(unsigned mask, uint8_t sheet[12])
{
    int up[12], count = 0;
    for (int e = 0; e < 12; ++e) {
        int c = edge_corner(e), d = c | 1 << (e / 4);
        sheet[e] = 15;
        up[e] = (mask >> c & 1) != (mask >> d & 1) ? e : -1;
    }
    for (int f = 0; f < 6; ++f) {
        int ring[4], edge[4], cut[4], n = 0;
        face_ring(f / 2, f % 2, ring);
        for (int k = 0; k < 4; ++k) {
            edge[k] = edge_between(ring[k], ring[(k + 1) % 4]);
            if (up[edge[k]] >= 0) cut[n++] = edge[k];
        }
        for (int k = 0; k < 4; ++k) {
            int a, b;
            if (n == 4 && (mask >> ring[k] & 1)) { a = edge[(k + 3) % 4]; b = edge[k]; }
            else if (n == 2 && k == 0) { a = cut[0]; b = cut[1]; }
            else continue;
            while (up[a] != a) a = up[a];
            while (up[b] != b) b = up[b];
            up[a] = b;
        }
    }
    for (int e = 0; e < 12; ++e) {
        int r = e;
        if (up[e] < 0) continue;
        while (up[r] != r) r = up[r];
        if (sheet[r] == 15) sheet[r] = (uint8_t)count++;
        sheet[e] = sheet[r];
    }
    return count;
}

typedef struct {
    volume *g;
    uint32_t *first;       /* per cell: its first vertex */
    uint32_t *vertex_cell; /* per vertex */
    uint8_t *back_off;     /* per vertex: 0 best place ... 3 middle of the crossings */
    geomlib_vec3 *position;
} sheet_job;

/* Eigenvectors of a symmetric matrix by Jacobi rotations: columns of v */
static void eigen(double a[3][3], double v[3][3])
{
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) v[i][j] = i == j;
    for (int sweep = 0; sweep < 12; ++sweep)
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q) {
                double t, c, s, theta;
                if (fabs(a[p][q]) < 1e-15) continue;
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
                c = 1.0 / sqrt(t * t + 1.0);
                s = t * c;
                for (int k = 0; k < 3; ++k) {
                    double x = a[k][p], y = a[k][q];
                    a[k][p] = c * x - s * y; a[k][q] = s * x + c * y;
                }
                for (int k = 0; k < 3; ++k) {
                    double x = a[p][k], y = a[q][k];
                    a[p][k] = c * x - s * y; a[q][k] = s * x + c * y;
                }
                for (int k = 0; k < 3; ++k) {
                    double x = v[k][p], y = v[k][q];
                    v[k][p] = c * x - s * y; v[k][q] = s * x + c * y;
                }
            }
}

#define EDGE_OF_CELL 0.01   /* vertices keep this far from the sides of their cell, in cells */
#define SHARP_REACH 0.5     /* those on sharp edges may leave it by this much */

/* Is x in the unit cell, made smaller by `inset`? Move it there along `along` if that is
 * possible. */
static bool fit_cell(double x[3], const double *along, double inset)
{
    double lo = -INFINITY, hi = INFINITY, s;
    bool in = true;
    for (int k = 0; k < 3; ++k) {
        double a = inset - x[k], b = 1.0 - inset - x[k];
        if (a <= 0.0 && b >= 0.0) { if (!along) continue; } else in = false;
        if (!along) return false;
        if (fabs(along[k]) < 1e-9) { if (a > 0.0 || b < 0.0) return false; continue; }
        a /= along[k]; b /= along[k];
        lo = fmax(lo, fmin(a, b));
        hi = fmin(hi, fmax(a, b));
    }
    if (in) return true;
    if (!along || lo > hi) return false;
    s = lo > 0.0 ? lo : hi < 0.0 ? hi : 0.0;
    for (int k = 0; k < 3; ++k) x[k] += s * along[k];
    return true;
}

static void place_vertex(const sheet_job *j, uint32_t vertex)
{
    const volume *g = j->g;
    uint32_t cell_index = j->vertex_cell[vertex];
    uint64_t cell = g->cells.key[cell_index];
    int sheet = (int)(vertex - j->first[cell_index]), n = 0, rank;
    uint8_t sheets[12];
    double p[12][3], normal[12][3], mean[3] = {0, 0, 0}, x[3];
    double a[3][3] = {{0}}, v[3][3], b[3] = {0, 0, 0}, largest;
    bool planes = true, placed = false;
    int order[3] = {0, 1, 2};
    geomlib_vec3 corner = node_position(g, cell);
    (void)cell_sheets(cell_mask(g, cell), sheets);
    for (int e = 0; e < 12; ++e) {
        int c = edge_corner(e), axis = e / 4;
        uint32_t i;
        double t;
        geomlib_vec3 f = {0, 0, 0};
        if (sheets[e] != sheet) continue;
        i = set_find(&g->crossings, corner_key(cell, c) | (uint64_t)axis << (3 * BITS));
        t = g->cross_t[i];
        if (j->back_off[vertex] >= 3) t = 0.5;
        for (int k = 0; k < 3; ++k) p[n][k] = k == axis ? t : (c >> k & 1);
        if (g->cross_face[i] == NONE) planes = false;
        else f = face_normal(g->mesh, g->cross_face[i]);
        normal[n][0] = f.x; normal[n][1] = f.y; normal[n][2] = f.z;
        for (int k = 0; k < 3; ++k) mean[k] += p[n][k];
        ++n;
    }
    for (int k = 0; k < 3; ++k) {
        mean[k] /= n;
        mean[k] = fmin(1.0 - EDGE_OF_CELL, fmax(EDGE_OF_CELL, mean[k]));
        x[k] = mean[k];
    }
    if (planes && j->back_off[vertex] < 2) {
        for (int i = 0; i < n; ++i) {
            double d = 0.0;
            for (int k = 0; k < 3; ++k) d += normal[i][k] * (p[i][k] - mean[k]);
            for (int k = 0; k < 3; ++k) {
                b[k] += d * normal[i][k];
                for (int l = 0; l < 3; ++l) a[k][l] += normal[i][k] * normal[i][l];
            }
        }
        eigen(a, v);
        for (int i = 0; i < 2; ++i)
            for (int l = 0; l < 2 - i; ++l)
                if (a[order[l]][order[l]] < a[order[l + 1]][order[l + 1]]) {
                    int s = order[l]; order[l] = order[l + 1]; order[l + 1] = s;
                }
        largest = a[order[0]][order[0]];
        for (rank = 3; rank > 1 && a[order[rank - 1]][order[rank - 1]] < 0.05 * largest; --rank) {}
        /* Fewer planes when they do not meet in this cell */
        for (; rank > 0 && !placed; --rank) {
            double along[3];
            for (int k = 0; k < 3; ++k) { x[k] = mean[k]; along[k] = v[k][order[2]]; }
            for (int r = 0; r < rank; ++r) {
                int o = order[r];
                double s = (v[0][o] * b[0] + v[1][o] * b[1] + v[2][o] * b[2]) / a[o][o];
                for (int k = 0; k < 3; ++k) x[k] += s * v[k][o];
            }
            placed = fit_cell(x, rank == 2 ? along : NULL, rank > 1 ? -SHARP_REACH : EDGE_OF_CELL);
            if (placed) break;
        }
        if (!placed) for (int k = 0; k < 3; ++k) x[k] = mean[k];
        if (rank <= 1) {
            /* A smooth spot: the closest point of the input is better still. */
            geomlib_vec3 q, at = geomlib_vec3_add(corner, geomlib_vec3_mul(
                geomlib_vec3_create((float)x[0], (float)x[1], (float)x[2]), (float)g->h));
            float d;
            uint32_t t;
            if (geomlib_accel_closest_point(g->accel, at, &q, &d, &t) && d < 0.5f * (float)g->h) {
                geomlib_vec3 f = face_normal(g->mesh, t);
                double y[3], agree = 0.0;
                y[0] = (q.x - corner.x) / g->h; y[1] = (q.y - corner.y) / g->h; y[2] = (q.z - corner.z) / g->h;
                for (int i = 0; i < n; ++i)
                    agree += fabs(f.x * normal[i][0] + f.y * normal[i][1] + f.z * normal[i][2]) / n;
                if (agree > 0.8 && fit_cell(y, NULL, EDGE_OF_CELL)) memcpy(x, y, sizeof(x));
            }
        }
        if (j->back_off[vertex] == 1) for (int k = 0; k < 3; ++k) x[k] = 0.5 * (x[k] + mean[k]);
    }
    j->position[vertex] = geomlib_vec3_add(corner, geomlib_vec3_mul(
        geomlib_vec3_create((float)x[0], (float)x[1], (float)x[2]), (float)g->h));
}

static void place_range(size_t begin, size_t end, unsigned worker, void *user)
{
    (void)worker;
    for (size_t i = begin; i < end; ++i) place_vertex((const sheet_job *)user, (uint32_t)i);
}

static geomlib_vec3 crossing_position(const volume *g, uint32_t i)
{
    uint64_t key = g->crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1);
    int axis = (int)(g->crossings.key[i] >> (3 * BITS));
    float t = g->cross_t[i] * (float)g->h;
    return geomlib_vec3_add(node_position(g, key), geomlib_vec3_create(axis == 0 ? t : 0, axis == 1 ? t : 0,
                                                                       axis == 2 ? t : 0));
}

/* How well two triangles face along d: the worse of both cosines */
static float facing(const geomlib_vec3 *p, uint32_t a, uint32_t b, uint32_t c, uint32_t e, geomlib_vec3 d)
{
    geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p[b], p[a]), geomlib_vec3_sub(p[c], p[a]));
    geomlib_vec3 m = geomlib_vec3_cross(geomlib_vec3_sub(p[c], p[a]), geomlib_vec3_sub(p[e], p[a]));
    float x = geomlib_vec3_length(n), y = geomlib_vec3_length(m);
    x = x > 0.0f ? geomlib_vec3_dot(n, d) / x : -1.0f;
    y = y > 0.0f ? geomlib_vec3_dot(m, d) / y : -1.0f;
    return x < y ? x : y;
}

/* The faces around each crossing. Vertices of cells come first in the mesh. */
static int connect_sheets(volume *g, const sheet_job *j, size_t vertices, geomlib_trimesh *out)
{
    key_set links;    /* faces of the grid with a vertex of their own */
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&links, 0, sizeof(links));
    for (size_t i = 0; i < g->crossings.count; ++i) {
        uint64_t key = g->crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1), cell[4];
        int axis = (int)(g->crossings.key[i] >> (3 * BITS)), u = (axis + 1) % 3, v = (axis + 2) % 3;
        bool up = state_of(g, key) > 0;
        uint32_t ring[8], corner[4];
        uint8_t sheets[4][12];
        int n = 0, start = -1;
        geomlib_vec3 d = geomlib_vec3_create(axis == 0, axis == 1, axis == 2);
        cell[0] = key - axis_step(u) - axis_step(v);
        cell[1] = key - axis_step(v);
        cell[2] = key;
        cell[3] = key - axis_step(u);
        for (int k = 0; k < 4; ++k) {
            uint32_t c = set_find(&g->cells, cell[k]);
            int from = (k == 0 || k == 3 ? 1 << u : 0) | (k < 2 ? 1 << v : 0);
            if (c == NONE) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
            cell_sheets(cell_mask(g, cell[k]), sheets[k]);
            corner[k] = j->first[c] + sheets[k][edge_between(from, from | 1 << axis)];
        }
        for (int k = 0; k < 4; ++k) {
            /* The face between this cell and the next one. Both sheets of a face with four
             * crossings may belong together on both sides. */
            int next = (k + 1) % 4, side_axis = k % 2 == 0 ? u : v, mine[4], theirs[4], crossed = 0;
            bool far_side = k == 0 || k == 1;
            unsigned mask = cell_mask(g, cell[k]);
            ring[n++] = corner[k];
            face_ring(side_axis, far_side, mine);
            face_ring(side_axis, !far_side, theirs);
            for (int s = 0; s < 4; ++s) crossed += (mask >> mine[s] & 1) != (mask >> mine[(s + 1) % 4] & 1);
            if (crossed == 4) {
                int in = mask >> mine[0] & 1 ? 0 : 1;   /* corners in and in + 2 are inside */
                int e0 = edge_between(mine[in], mine[in + 1]), e1 = edge_between(mine[in + 2], mine[(in + 3) % 4]);
                int f0 = edge_between(theirs[in], theirs[in + 1]);
                int f1 = edge_between(theirs[in + 2], theirs[(in + 3) % 4]);
                if (sheets[k][e0] == sheets[k][e1] && sheets[next][f0] == sheets[next][f1]) {
                    uint64_t inside = up ? key : key + axis_step(axis);
                    for (int s = in; s < 4; s += 2) {
                        uint64_t c = corner_key(cell[k], mine[s]);
                        uint32_t link;
                        size_t had = links.count;
                        if (c != inside) continue;
                        /* The point, and which of the faces around it: three normals, four quarters */
                        {
                            int a = (side_axis + 1) % 3, b = (side_axis + 2) % 3;
                            uint64_t quarter = (uint64_t)(mine[s] >> a & 1) | (uint64_t)(mine[s] >> b & 1) << 1;
                            link = set_add(&g->mem, &links,
                                           c | (uint64_t)side_axis << (3 * BITS) | quarter << (3 * BITS + 2));
                        }
                        if (link == NONE) goto done;
                        if (links.count > had) {
                            geomlib_vec3 sum = {0, 0, 0};
                            for (int w = 1; w < 4; w += 2) {
                                uint64_t o = corner_key(cell[k], mine[(s + w) % 4]);
                                uint64_t low = o < c ? o : c;
                                int edge_axis = (o < c ? c - o : o - c) == axis_step(0) ? 0
                                              : (o < c ? c - o : o - c) == axis_step(1) ? 1 : 2;
                                sum = geomlib_vec3_add(sum, crossing_position(g, set_find(&g->crossings,
                                                       low | (uint64_t)edge_axis << (3 * BITS))));
                            }
                            if (geomlib_trimesh_add_vertex(out, geomlib_vec3_mul(sum, 0.5f), NULL, NULL)) goto done;
                        }
                        start = n;
                        ring[n++] = (uint32_t)(vertices + link);
                    }
                }
            }
        }
        if (!up) {
            for (int a = 0, b = n - 1; a < b; ++a, --b) { uint32_t s = ring[a]; ring[a] = ring[b]; ring[b] = s; }
            d = geomlib_vec3_mul(d, -1.0f);
            if (start >= 0) start = n - 1 - start;
        }
        if (start < 0) {
            if (g->cross_face[i] != NONE) {
                geomlib_vec3 f = face_normal(g->mesh, g->cross_face[i]);
                float s = geomlib_vec3_dot(f, d);
                if (s != 0.0f) d = s < 0.0f ? geomlib_vec3_mul(f, -1.0f) : f;
            }
            start = facing(out->vertices, ring[1], ring[2], ring[3], ring[0], d) >
                    facing(out->vertices, ring[0], ring[1], ring[2], ring[3], d) + 1e-5f;
        }
        for (int k = 1; k + 1 < n; ++k)
            if (geomlib_trimesh_add_triangle(out, ring[start], ring[(start + k) % n], ring[(start + k + 1) % n]))
                goto done;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    set_free(&g->mem, &links);
    return rc;
}

static int build_surface(volume *g, geomlib_trimesh *out)
{
    sheet_job j;
    size_t vertices = 0, cells = g->cells.count, at = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&j, 0, sizeof(j));
    memset(out, 0, sizeof(*out));
    j.g = g;
    j.first = (uint32_t *)take(&g->mem, NULL, 0, cells * sizeof(uint32_t));
    if (!j.first) return rc;
    for (size_t i = 0; i < cells; ++i) {
        uint8_t sheets[12];
        int n = cell_sheets(cell_mask(g, g->cells.key[i]), sheets);
        j.first[i] = (uint32_t)vertices;
        vertices += (size_t)n;
        g->stats->surface_cells += n > 0;
    }
    if (!vertices) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    j.vertex_cell = (uint32_t *)take(&g->mem, NULL, 0, vertices * sizeof(uint32_t));
    j.back_off = (uint8_t *)take(&g->mem, NULL, 0, vertices);
    if (!j.vertex_cell || !j.back_off) goto done;
    memset(j.back_off, 0, vertices);
    for (size_t i = 0; i < cells; ++i)
        for (size_t end = i + 1 < cells ? j.first[i + 1] : vertices; at < end; ++at) j.vertex_cell[at] = (uint32_t)i;
    /* The mesh counts as well: a vertex takes 12 bytes and belongs to two faces of 12. */
    if (vertices > (g->mem.limit - g->mem.used) / 48) goto done;
    rc = geomlib_trimesh_init(out, vertices, 2 * vertices + 16);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (g->mem.used + 48 * vertices > g->mem.peak) g->mem.peak = g->mem.used + 48 * vertices;
    out->vertex_count = vertices;
    j.position = out->vertices;
    geomlib_parallel_for(vertices, 64, g->p.num_threads, place_range, &j);
    rc = connect_sheets(g, &j, vertices, out);
    for (int round = 0; round < 8 && rc == GEOMLIB_MESH_SUCCESS; ++round) {
        geomlib_self_intersection x = geomlib_detect_self_intersections(out);
        size_t moved = 0;
        g->stats->crossing_pairs = x.pair_count;
        j.position = out->vertices;
        if (round < 7)
            for (size_t i = 0; i < x.pair_count; ++i)
                for (int k = 0; k < 6; ++k) {
                    uint32_t v = out->indices[3 * (size_t)(k < 3 ? x.pairs[i].face0 : x.pairs[i].face1) + k % 3];
                    /* At most one step a round: the top bit marks those done. */
                    if (v >= vertices || j.back_off[v] >= 3) continue;
                    j.back_off[v] = (uint8_t)((j.back_off[v] + 1) | 128);
                    moved++;
                }
        geomlib_self_intersection_free(&x);
        if (!moved) break;
        for (size_t v = 0; v < vertices; ++v)
            if (j.back_off[v] & 128) {
                j.back_off[v] &= 127;
                place_vertex(&j, (uint32_t)v);
            }
    }
done:
    give(&g->mem, j.first, cells * sizeof(uint32_t));
    give(&g->mem, j.vertex_cell, vertices * sizeof(uint32_t));
    give(&g->mem, j.back_off, vertices);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_trimesh_free(out);
    return rc;
}

/* -------------------------------------------------------------- cavities */

static double solid_angle(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    double la = geomlib_vec3_length(a), lb = geomlib_vec3_length(b), lc = geomlib_vec3_length(c);
    double n = geomlib_vec3_dot(a, geomlib_vec3_cross(b, c));
    double d = la * lb * lc + geomlib_vec3_dot(a, b) * lc + geomlib_vec3_dot(b, c) * la + geomlib_vec3_dot(c, a) * lb;
    return 2.0 * atan2(n, d);
}

/* Drop the walls of cavities and what floats in them. */
static int fill_cavities(geomlib_trimesh *m, size_t *cavities)
{
    geomlib_component_info info = geomlib_find_connected_components(m);
    size_t parts = info.component_count, w = 0;
    double *volume_of = (double *)calloc(parts + 1, sizeof(double)), *angle = NULL;
    uint32_t *some = (uint32_t *)malloc((parts + 1) * sizeof(uint32_t));
    uint8_t *drop = (uint8_t *)calloc(parts + 1, 1);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    geomlib_vec3 o = m->vertices[0];
    if (!info.face_labels || !volume_of || !some || !drop) goto done;
    rc = GEOMLIB_MESH_SUCCESS;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        const uint32_t *v = &m->indices[3 * t];
        volume_of[info.face_labels[t]] += geomlib_vec3_dot(geomlib_vec3_sub(m->vertices[v[0]], o),
            geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[v[1]], o), geomlib_vec3_sub(m->vertices[v[2]], o)));
        some[info.face_labels[t]] = v[0];
    }
    for (size_t i = 0; i < parts; ++i) if (volume_of[i] < 0.0) { drop[i] = 1; ++*cavities; }
    if (!*cavities) goto done;
    angle = (double *)malloc((parts + 1) * sizeof(double));
    if (!angle) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (size_t i = 0; i < parts; ++i) {
        if (drop[i]) continue;
        memset(angle, 0, parts * sizeof(double));
        for (size_t t = 0; t < m->triangle_count; ++t) {
            const uint32_t *v = &m->indices[3 * t];
            uint32_t k = info.face_labels[t];
            if (k == i || volume_of[k] < volume_of[i]) continue;
            angle[k] += solid_angle(geomlib_vec3_sub(m->vertices[v[0]], m->vertices[some[i]]),
                                    geomlib_vec3_sub(m->vertices[v[1]], m->vertices[some[i]]),
                                    geomlib_vec3_sub(m->vertices[v[2]], m->vertices[some[i]]));
        }
        for (size_t k = 0; k < parts; ++k) if (angle[k] > 6.0) drop[i] = 1;   /* around 4 pi inside */
    }
    for (size_t t = 0; t < m->triangle_count; ++t)
        if (!drop[info.face_labels[t]]) memmove(&m->indices[3 * w++], &m->indices[3 * t], 3 * sizeof(uint32_t));
    m->triangle_count = w;
    geomlib_remove_isolated_vertices(m);
done:
    geomlib_component_info_free(&info);
    free(volume_of); free(angle); free(some); free(drop);
    return rc;
}

/* ------------------------------------------------------------------- all */

geomlib_volume_repair_params geomlib_volume_repair_params_default(void)
{
    geomlib_volume_repair_params p;
    memset(&p, 0, sizeof(p));
    p.mode = GEOMLIB_VOLUME_AUTO;
    p.cells = 256;
    p.keep_thin = true;
    return p;
}

static bool usable(const geomlib_trimesh *m)
{
    if (!m || !m->vertices || !m->indices || !m->triangle_count || m->triangle_count > INT32_MAX / 3) return false;
    for (size_t c = 0; c < 3 * m->triangle_count; ++c) {
        geomlib_vec3 p;
        if (m->indices[c] >= m->vertex_count) return false;
        p = m->vertices[m->indices[c]];
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) return false;
    }
    return true;
}

/* The faces with an area, on vertices that are all in use */
static int copy_faces(const geomlib_trimesh *m, geomlib_trimesh *out)
{
    uint32_t *map = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    int rc = geomlib_trimesh_init(out, m->vertex_count, m->triangle_count);
    if (!map || rc != GEOMLIB_MESH_SUCCESS) {
        free(map);
        if (rc == GEOMLIB_MESH_SUCCESS) geomlib_trimesh_free(out);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(map, 0xff, m->vertex_count * sizeof(uint32_t));
    for (size_t t = 0; t < m->triangle_count; ++t) {
        const uint32_t *v = &m->indices[3 * t];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[v[1]], m->vertices[v[0]]),
                                            geomlib_vec3_sub(m->vertices[v[2]], m->vertices[v[0]]));
        if (!(geomlib_vec3_length(n) > 0.0f)) continue;
        for (int k = 0; k < 3; ++k) {
            if (map[v[k]] == NONE) {
                map[v[k]] = (uint32_t)out->vertex_count;
                out->vertices[out->vertex_count++] = m->vertices[v[k]];
            }
            out->indices[3 * out->triangle_count + k] = map[v[k]];
        }
        out->triangle_count++;
    }
    free(map);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_repair_volume(const geomlib_trimesh *mesh, const geomlib_volume_repair_params *params,
                          geomlib_trimesh *out, geomlib_volume_repair_stats *stats)
{
    volume g;
    geomlib_volume_repair_stats local;
    geomlib_trimesh input;
    geomlib_aabb box;
    double extent[3], longest;
    int rc;

    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    memset(&g, 0, sizeof(g));
    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    g.p = params ? *params : geomlib_volume_repair_params_default();
    if (!usable(mesh) || g.p.cells < 8 || g.p.cells > 1024 || !(g.p.alpha >= 0.0f) || !isfinite(g.p.alpha) ||
        (g.p.mode != GEOMLIB_VOLUME_AUTO && g.p.mode != GEOMLIB_VOLUME_WINDING && g.p.mode != GEOMLIB_VOLUME_WRAP))
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = copy_faces(mesh, &input);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (!input.triangle_count) goto done;
    g.mesh = &input;
    g.stats = stats;
    g.mem.limit = g.p.max_memory ? g.p.max_memory : (size_t)1 << 30;
    box = geomlib_trimesh_compute_aabb(&input);
    extent[0] = (double)box.max.x - box.min.x;
    extent[1] = (double)box.max.y - box.min.y;
    extent[2] = (double)box.max.z - box.min.z;
    longest = fmax(extent[0], fmax(extent[1], extent[2]));
    if (!(longest > 0.0) || !isfinite(longest)) goto done;
    g.h = longest / g.p.cells;
    /* Odd shifts keep faces along the axes off the points of the grid. */
    g.origin[0] = box.min.x - (PAD + 0.3819) * g.h;
    g.origin[1] = box.min.y - (PAD + 0.4142) * g.h;
    g.origin[2] = box.min.z - (PAD + 0.2361) * g.h;
    for (int k = 0; k < 3; ++k) g.size[k] = (uint32_t)(extent[k] / g.h) + 2 * PAD + 3;
    stats->cell_size = (float)g.h;

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    g.accel = geomlib_accel_create(&input, GEOMLIB_ACCEL_AUTO);
    if (!g.accel) goto done;
    if (g.p.mode != GEOMLIB_VOLUME_WRAP) {
        g.winding = geomlib_winding_tree_build(&input, 8);
        if (!g.winding) goto done;
        if (g.p.mode == GEOMLIB_VOLUME_AUTO)
            g.p.mode = winding_works(&g) ? GEOMLIB_VOLUME_WINDING : GEOMLIB_VOLUME_WRAP;
    }
    stats->mode = g.p.mode;
    if (g.p.mode == GEOMLIB_VOLUME_WRAP) {
        geomlib_winding_tree_free(g.winding);
        g.winding = NULL;
        if ((rc = place_ball(&g)) != GEOMLIB_MESH_SUCCESS) goto done;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t t = 0; t < input.triangle_count; ++t) if (!add_cells_of_face(&g, (uint32_t)t)) goto done;
    if (!follow_surface(&g, 0) || (g.p.keep_thin && !keep_thin_parts(&g)) || !find_crossings(&g)) goto done;
    rc = build_surface(&g, out);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (!g.p.keep_cavities) rc = fill_cavities(out, &stats->cavities);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_trimesh_compute_normals(out);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_trimesh_free(out);
done:
    stats->peak_memory = g.mem.peak;
    geomlib_accel_free(g.accel);
    geomlib_winding_tree_free(g.winding);
    geomlib_kdtree_free(g.views);
    set_free(&g.mem, &g.nodes);
    set_free(&g.mem, &g.cells);
    set_free(&g.mem, &g.crossings);
    free(g.view); free(g.state); free(g.cross_t); free(g.cross_face);
    geomlib_trimesh_free(&input);
    return rc;
}
