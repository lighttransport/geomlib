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
#include "geomlib_sparse_contour.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PAD 4              /* empty cells around the input */
#define VIEWS 8            /* places of the ball that a point looks at */
#define SHARP_REACH 0.5    /* vertices on sharp edges may leave their cell by this much */

/* ------------------------------------------------------------------ grid */

typedef struct {
    contour c;                    /* first, so that its callbacks can get back here */
    const geomlib_trimesh *mesh;
    geomlib_volume_repair_params p;
    geomlib_volume_repair_stats *stats;
    geomlib_accel *accel;
    geomlib_winding_tree *winding;
    geomlib_kdtree *views;        /* places of the ball at the edge of its reach */
    geomlib_vec3 *view;
    size_t view_count;
    double reach;                 /* how far a point may be from such a place */
} volume;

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
    b.alpha = fmaxf(b.alpha, (float)fmax(longest / 250.0, 1.5 * g->c.h));
    b.h = b.alpha / 3.0;
    if (b.h < longest / 400.0) b.h = longest / 400.0;
    extent[0] = size.x; extent[1] = size.y; extent[2] = size.z;
    b.origin[0] = box.min.x; b.origin[1] = box.min.y; b.origin[2] = box.min.z;
    for (int k = 0; k < 3; ++k) {
        b.origin[k] -= b.alpha + 2.2 * b.h;
        b.size[k] = (size_t)((extent[k] + 2.0 * (b.alpha + 2.2 * b.h)) / b.h) + 2;
    }
    total = b.size[0] * b.size[1] * b.size[2];
    b.free_space = (uint8_t *)take(&g->c.mem, NULL, 0, total);
    queue = (uint32_t *)take(&g->c.mem, NULL, 0, total * sizeof(uint32_t));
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
                    geomlib_vec3 *v = (geomlib_vec3 *)take(&g->c.mem, g->view, capacity * sizeof(*v), n * sizeof(*v));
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
    give(&g->c.mem, b.free_space, total);
    give(&g->c.mem, queue, total * sizeof(uint32_t));
    return rc;
}

/* Do winding numbers next to the faces tell the sides apart? */
static bool winding_works(const volume *g)
{
    size_t n = g->mesh->triangle_count < 1000 ? g->mesh->triangle_count : 1000, bad = 0, all = 0;
    for (size_t i = 0; i < n; ++i) {
        uint32_t t = (uint32_t)(i * g->mesh->triangle_count / n);
        geomlib_vec3 a, b, c, o = geomlib_vec3_mul(face_normal(g->mesh, t), 0.5f * (float)g->c.h);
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
    float e = (float)(1e-4 * g->c.h);
    geomlib_trimesh_get_triangle_vertices(g->mesh, t, &v[0], &v[1], &v[2]);
    lo[0] = fminf(v[0].x, fminf(v[1].x, v[2].x)); hi[0] = fmaxf(v[0].x, fmaxf(v[1].x, v[2].x));
    lo[1] = fminf(v[0].y, fminf(v[1].y, v[2].y)); hi[1] = fmaxf(v[0].y, fmaxf(v[1].y, v[2].y));
    lo[2] = fminf(v[0].z, fminf(v[1].z, v[2].z)); hi[2] = fmaxf(v[0].z, fmaxf(v[1].z, v[2].z));
    for (int k = 0; k < 3; ++k) {
        b.lo[k] = (uint32_t)((lo[k] - g->c.origin[k]) / g->c.h - 1e-3);
        b.hi[k] = (uint32_t)((hi[k] - g->c.origin[k]) / g->c.h + 1e-3) + 1;
    }
    stack[top++] = b;
    while (top) {
        geomlib_vec3 min, max;
        int axis = 0;
        uint32_t mid;
        b = stack[--top];
        min = node_position(&g->c, make_key(b.lo[0], b.lo[1], b.lo[2]));
        max = node_position(&g->c, make_key(b.hi[0], b.hi[1], b.hi[2]));
        min = geomlib_vec3_sub(min, geomlib_vec3_create(e, e, e));
        max = geomlib_vec3_add(max, geomlib_vec3_create(e, e, e));
        if (!geomlib_triangle_aabb_overlap(v[0], v[1], v[2], min, max)) continue;
        for (int k = 1; k < 3; ++k) if (b.hi[k] - b.lo[k] > b.hi[axis] - b.lo[axis]) axis = k;
        if (b.hi[axis] - b.lo[axis] == 1) {
            if (set_add(&g->c.mem, &g->c.cells, make_key(b.lo[0], b.lo[1], b.lo[2])) == NONE) return false;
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
        uint64_t key = g->c.nodes.key[i];
        if (g->c.state[i] != OUTSIDE) continue;
        for (int k = 0; k < 3; ++k)
            if (state_of(&g->c, key + axis_step(k)) == OUTSIDE &&
                thin_between(g, node_position(&g->c, key), node_position(&g->c, key + axis_step(k))))
                j->mark[i] |= (uint8_t)(1 << k);
    }
}

static bool keep_thin_parts(volume *g)
{
    thin_job j;
    size_t count = g->c.nodes.count, from = g->c.cells.count;
    bool ok = true;
    j.g = g;
    j.mark = (uint8_t *)take(&g->c.mem, NULL, 0, count);
    if (!j.mark) return false;
    memset(j.mark, 0, count);
    geomlib_parallel_for(count, 256, g->p.num_threads, thin_range, &j);
    for (size_t i = 0; i < count && ok; ++i)
        for (int k = 0; k < 3 && ok; ++k) {
            if (!(j.mark[i] >> k & 1)) continue;
            /* Both ends, so that the points along a sheet hang together */
            for (int end = 0; end < 2; ++end) {
                uint64_t a = g->c.nodes.key[i] + (end ? axis_step(k) : 0);
                uint32_t at = set_find(&g->c.nodes, a);
                if (g->c.state[at] == THIN) continue;
                g->c.state[at] = THIN;
                g->stats->thin_points++;
                for (int c = 0; c < 8 && ok; ++c)
                    ok = set_add(&g->c.mem, &g->c.cells, a - (corner_key(a, c) - a)) != NONE;
            }
        }
    give(&g->c.mem, j.mark, count);
    return ok && contour_follow(&g->c, from);
}

/* -------------------------------------------------------------- crossings */

static bool node_inside(const contour *c, uint64_t key)
{
    return is_inside((const volume *)c, node_position(c, key));
}

static geomlib_vec3 crossing_normal(const contour *c, uint32_t crossing)
{
    return face_normal(((const volume *)c)->mesh, c->cross_tag[crossing]);
}

/* The closest point of the input */
static bool snap_to_input(const contour *c, geomlib_vec3 at, geomlib_vec3 *place, geomlib_vec3 *normal)
{
    const volume *g = (const volume *)c;
    float d;
    uint32_t t;
    if (!geomlib_accel_closest_point(g->accel, at, place, &d, &t) || !(d < 0.5f * (float)c->h)) return false;
    *normal = face_normal(g->mesh, t);
    return true;
}

static void find_crossings(contour *c, size_t begin, size_t end)
{
    volume *g = (volume *)c;
    float h = (float)g->c.h;
    for (size_t i = begin; i < end; ++i) {
        uint64_t key = g->c.crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1);
        int axis = (int)(g->c.crossings.key[i] >> (3 * BITS));
        int here = state_of(&g->c, key), there = state_of(&g->c, key + axis_step(axis));
        geomlib_vec3 out = node_position(&g->c, here == OUTSIDE ? key : key + axis_step(axis));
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
        g->c.cross_t[i] = here == OUTSIDE ? t : 1.0f - t;
        g->c.cross_tag[i] = face;
    }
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
    g.c.mem.limit = g.p.max_memory ? g.p.max_memory : (size_t)1 << 30;
    box = geomlib_trimesh_compute_aabb(&input);
    extent[0] = (double)box.max.x - box.min.x;
    extent[1] = (double)box.max.y - box.min.y;
    extent[2] = (double)box.max.z - box.min.z;
    longest = fmax(extent[0], fmax(extent[1], extent[2]));
    if (!(longest > 0.0) || !isfinite(longest)) goto done;
    g.c.h = longest / g.p.cells;
    /* Odd shifts keep faces along the axes off the points of the grid. */
    g.c.origin[0] = box.min.x - (PAD + 0.3819) * g.c.h;
    g.c.origin[1] = box.min.y - (PAD + 0.4142) * g.c.h;
    g.c.origin[2] = box.min.z - (PAD + 0.2361) * g.c.h;
    for (int k = 0; k < 3; ++k) g.c.size[k] = (uint32_t)(extent[k] / g.c.h) + 2 * PAD + 3;
    stats->cell_size = (float)g.c.h;
    g.c.num_threads = g.p.num_threads;
    g.c.inside = node_inside;
    g.c.cross = find_crossings;
    g.c.normal = crossing_normal;
    g.c.snap = snap_to_input;
    g.c.sharp_reach = SHARP_REACH;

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
    if (!contour_follow(&g.c, 0) || (g.p.keep_thin && !keep_thin_parts(&g)) || !contour_cross(&g.c)) goto done;
    for (size_t i = 0; i < g.c.crossings.count; ++i) stats->closed_edges += g.c.cross_tag[i] == NONE;
    rc = contour_build(&g.c, out);
    stats->surface_cells = g.c.surface_cells;
    stats->crossing_pairs = g.c.crossing_pairs;
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (!g.p.keep_cavities) rc = fill_cavities(out, &stats->cavities);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_trimesh_compute_normals(out);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_trimesh_free(out);
done:
    stats->peak_memory = g.c.mem.peak;
    geomlib_accel_free(g.accel);
    geomlib_winding_tree_free(g.winding);
    geomlib_kdtree_free(g.views);
    contour_free(&g.c);
    free(g.view);
    geomlib_trimesh_free(&input);
    return rc;
}
