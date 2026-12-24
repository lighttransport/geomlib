/*
 * geomlib - Internal 2D triangulation core (see geomlib_tri2d.h)
 *
 * Clean-room implementation from published papers:
 *   Lawson, "Software for C1 surface interpolation", 1977 (edge flips);
 *   Amenta, Choi, Rote, "Incremental constructions con BRIO", 2003;
 *   Devillers, Pion, Teillaud, "Walking in a triangulation", 2002;
 *   Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust
 *   Geometric Predicates", 1997;
 *   Anglada, "An improved incremental algorithm for constructing restricted
 *   Delaunay triangulations", 1997 (segment insertion).
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_tri2d.h"
#include "geomlib/geomlib_predicates.h"
#include "geomlib/geomlib_random.h"
#include "geomlib/geomlib_spatial_sort.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE GEOMLIB_TRI2D_NONE
#define INF GEOMLIB_TRI2D_NONE
#define next geomlib_tri2d_next
#define prev geomlib_tri2d_prev

/* ------------------------------------------------------------------------- */
/* Growable arrays                                                           */
/* ------------------------------------------------------------------------- */

/* Make room for `want` entries of `size` bytes. */
static int reserve(void **a, size_t *cap, size_t want, size_t size)
{
    size_t n = *cap ? *cap : 32;
    void *grown;
    if (want <= *cap) return 1;
    if (want > SIZE_MAX / 2 / size) return 0;
    while (n < want) n *= 2;
    grown = realloc(*a, n * size);
    if (!grown) return 0;
    *a = grown;
    *cap = n;
    return 1;
}

typedef struct { uint32_t *a; size_t n, cap; } u32s;

static int push(u32s *v, uint32_t x)
{
    void *a = v->a;
    if (v->n == v->cap) {
        if (!reserve(&a, &v->cap, v->n + 1, sizeof(*v->a))) return 0;
        v->a = (uint32_t *)a;
    }
    v->a[v->n++] = x;
    return 1;
}

static int push_check(geomlib_tri2d *t, uint32_t h)
{
    void *a = t->stack;
    if (t->stack_count == t->stack_cap) {
        if (!reserve(&a, &t->stack_cap, t->stack_count + 1, sizeof(*t->stack))) return 0;
        t->stack = (uint32_t *)a;
    }
    t->stack[t->stack_count++] = h;
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Predicates. Coordinates are floats, so products of two are exact doubles. */
/* ------------------------------------------------------------------------- */

/* Add b to the exact sum e (n parts, smallest first); returns the new n. */
static int grow(double *e, int n, double b)
{
    int i, k = 0;
    if (b == 0.0) return n;
    for (i = 0; i < n; ++i) {
        double s = b + e[i], v = s - b;
        double err = (b - (s - v)) + (e[i] - v);
        if (err != 0.0) e[k++] = err;
        b = s;
    }
    if (b != 0.0) e[k++] = b;
    return k;
}

/* Add the exact product a * b. */
static int grow_product(double *e, int n, double a, double b)
{
    double p = a * b;
    n = grow(e, n, fma(a, b, -p));
    return grow(e, n, p);
}

static int sum_sign(const double *e, int n)
{
    return n == 0 ? 0 : (e[n - 1] > 0.0 ? 1 : -1);
}

static int orient(const geomlib_vec2 *a, const geomlib_vec2 *b, const geomlib_vec2 *c)
{
    double ax = a->x, ay = a->y, bx = b->x, by = b->y, cx = c->x, cy = c->y;
    double l = (ax - cx) * (by - cy), r = (ay - cy) * (bx - cx);
    double det = l - r, bound = 2.0 * DBL_EPSILON * (fabs(l) + fabs(r));
    double e[6];
    int n = 0;
    if (det > bound) return 1;
    if (det < -bound) return -1;
    n = grow(e, n, ax * by);
    n = grow(e, n, -(ay * bx));
    n = grow(e, n, bx * cy);
    n = grow(e, n, -(by * cx));
    n = grow(e, n, cx * ay);
    n = grow(e, n, -(cy * ax));
    return sum_sign(e, n);
}

/* > 0 if d lies inside the circle through the counterclockwise a, b, c. */
static int in_circle(const geomlib_vec2 *a, const geomlib_vec2 *b, const geomlib_vec2 *c,
                     const geomlib_vec2 *d)
{
    const geomlib_vec2 *p[3] = {a, b, c};
    double x[3], y[3], lift[3], det = 0.0, bound = 0.0, sum[96];
    int i, n = 0, exact = 1;
    for (i = 0; i < 3; ++i) {
        x[i] = (double)p[i]->x - d->x;
        y[i] = (double)p[i]->y - d->y;
        lift[i] = x[i] * x[i] + y[i] * y[i];
    }
    for (i = 0; i < 3; ++i) {
        int j = (i + 1) % 3, k = (i + 2) % 3;
        double l = x[j] * y[k], r = y[j] * x[k];
        det += lift[i] * (l - r);
        bound += lift[i] * (fabs(l) + fabs(r));
    }
    bound *= 6.0 * DBL_EPSILON;
    if (det > bound) return 1;
    if (det < -bound) return -1;

    for (i = 0; i < 3; ++i)
        if ((double)p[i]->x - x[i] != d->x || x[i] + d->x != p[i]->x ||
            (double)p[i]->y - y[i] != d->y || y[i] + d->y != p[i]->y) exact = 0;
    if (!exact)
        return geomlib_pred_incircle(a->x, a->y, b->x, b->y, c->x, c->y, d->x, d->y);
    for (i = 0; i < 3; ++i) {
        int j = (i + 1) % 3, k = (i + 2) % 3, nm, nl, u, v;
        double minor[4], len[4];
        nm = grow_product(minor, 0, x[j], y[k]);
        nm = grow_product(minor, nm, -y[j], x[k]);
        nl = grow_product(len, 0, x[i], x[i]);
        nl = grow_product(len, nl, y[i], y[i]);
        for (u = 0; u < nm; ++u)
            for (v = 0; v < nl; ++v) n = grow_product(sum, n, minor[u], len[v]);
    }
    return sum_sign(sum, n);
}

static int same_point(const geomlib_vec2 *a, const geomlib_vec2 *b)
{
    return a->x == b->x && a->y == b->y;
}

/* ------------------------------------------------------------------------- */
/* Topology                                                                  */
/* ------------------------------------------------------------------------- */

static void link_edges(geomlib_tri2d *t, uint32_t a, uint32_t b)
{
    t->twin[a] = b;
    t->twin[b] = a;
}

static void set_out(geomlib_tri2d *t, uint32_t h)
{
    if (t->out && t->org[h] != INF) t->out[t->org[h]] = h;
}

/* Room for `extra` more triangles. */
static int reserve_triangles(geomlib_tri2d *t, size_t extra)
{
    size_t want = t->edge_count + 3 * extra, cap;
    uint32_t **a[3];
    int i;
    if (want <= t->edge_cap) return 1;
    if (want > UINT32_MAX / 2) return 0;
    a[0] = &t->org; a[1] = &t->twin; a[2] = &t->seg;
    cap = t->edge_cap;
    for (i = 0; i < (t->seg ? 3 : 2); ++i) {
        void *p = *a[i];
        cap = t->edge_cap;
        if (!reserve(&p, &cap, want, sizeof(uint32_t))) return 0;
        *a[i] = (uint32_t *)p;
    }
    t->edge_cap = cap;
    return 1;
}

static uint32_t add_triangle(geomlib_tri2d *t, uint32_t a, uint32_t b, uint32_t c)
{
    uint32_t h = (uint32_t)t->edge_count;
    t->edge_count += 3;
    t->org[h] = a; t->org[h + 1] = b; t->org[h + 2] = c;
    if (t->seg) t->seg[h] = t->seg[h + 1] = t->seg[h + 2] = NONE;
    return h;
}

/* Give half-edge h the outside of half-edge `from`. */
static void take_side(geomlib_tri2d *t, uint32_t h, uint32_t from)
{
    link_edges(t, h, t->twin[from]);
    if (t->seg) t->seg[h] = t->seg[from];
}

/* Replace the edge between two triangles by the other diagonal. */
static void flip(geomlib_tri2d *t, uint32_t h)
{
    uint32_t g = t->twin[h], hp = prev(h), gp = prev(g);
    uint32_t c = t->org[hp], d = t->org[gp];
    take_side(t, h, gp);
    take_side(t, g, hp);
    t->org[h] = d;
    t->org[g] = c;
    link_edges(t, hp, gp);
    if (t->seg) t->seg[hp] = t->seg[gp] = NONE;
    set_out(t, h); set_out(t, g); set_out(t, next(h)); set_out(t, next(g));
}

/* Must the edge h be flipped? A ghost triangle's circle is the open half-plane
 * outside its hull edge. */
static int must_flip(const geomlib_tri2d *t, uint32_t h)
{
    const geomlib_vec2 *p = t->points;
    uint32_t a = t->org[h], b = t->org[next(h)], c = t->org[prev(h)];
    uint32_t d = t->org[prev(t->twin[h])];
    if (t->seg && t->seg[h] != NONE) return 0;
    if (c == INF || d == INF) return 0;
    if (a == INF) return orient(&p[d], &p[b], &p[c]) > 0;
    if (b == INF) return orient(&p[c], &p[a], &p[d]) > 0;
    return in_circle(&p[a], &p[b], &p[c], &p[d]) > 0;
}

/* Flip until every edge on the stack is Delaunay. Edges around a new point only
 * need checks on the side away from it: `around` is the point, or NONE. */
static int legalize(geomlib_tri2d *t, uint32_t around)
{
    while (t->stack_count) {
        uint32_t h = t->stack[--t->stack_count], g;
        if (!must_flip(t, h)) continue;
        g = t->twin[h];
        flip(t, h);
        if (!push_check(t, h) || !push_check(t, next(g))) return 0;
        if (around == NONE && (!push_check(t, g) || !push_check(t, next(h)))) return 0;
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Point insertion                                                           */
/* ------------------------------------------------------------------------- */

enum { ON_POINT, ON_EDGE, IN_TRIANGLE, NOT_FOUND };

/* Walk to point p. *h receives a half-edge that starts at the equal point, or
 * that contains p, or whose triangle contains p (a ghost triangle contains the
 * open half-plane outside its hull edge). */
static int locate(geomlib_tri2d *t, uint32_t p, uint32_t *h)
{
    const geomlib_vec2 *q = t->points;
    uint32_t came = NONE, cur = t->last;
    size_t step, limit = t->edge_count + 64;
    if (geomlib_tri2d_ghost(t, cur)) {
        while (t->org[prev(cur)] != INF) cur = next(cur);
        cur = t->twin[cur];
    }
    /* The start order varies because a fixed one could walk in a circle once
     * segments make the triangulation non-Delaunay. */
    for (step = 0; step < limit; ++step) {
        uint32_t zero = NONE, moved = NONE;
        int i, zeros = 0;
        t->walk = t->walk * 1664525u + 1013904223u;
        for (i = (int)((t->walk >> 16) % 3u); i > 0; --i) cur = next(cur);
        for (i = 0; i < 3; ++i, cur = next(cur)) {
            int o;
            if (cur == came) continue;
            o = orient(&q[t->org[cur]], &q[t->org[next(cur)]], &q[p]);
            if (o < 0) { moved = cur; break; }
            if (o == 0) { zero = cur; zeros++; }
        }
        if (moved == NONE) {
            *h = zeros ? zero : cur;
            if (zeros == 0) return IN_TRIANGLE;
            if (zeros == 1) return ON_EDGE;
            for (i = 0; i < 3; ++i, cur = next(cur))
                if (same_point(&q[t->org[cur]], &q[p])) { *h = cur; return ON_POINT; }
            return NOT_FOUND;
        }
        cur = came = t->twin[moved];
        if (t->org[prev(cur)] == INF) { *h = cur; return IN_TRIANGLE; }
    }
    return NOT_FOUND;
}

/* Insert point p; *at receives p, or the equal point that is already there. */
static int insert_point(geomlib_tri2d *t, uint32_t p, uint32_t *at)
{
    uint32_t h, h1, h2, a, b, c, m, n;
    int where = locate(t, p, &h);
    if (where == NOT_FOUND) return GEOMLIB_MESH_ERROR_DEGENERATE;
    *at = p;
    if (where == ON_POINT) { *at = t->org[h]; return GEOMLIB_MESH_SUCCESS; }
    if (!reserve_triangles(t, 2)) return GEOMLIB_MESH_ERROR_MEMORY;

    h1 = next(h); h2 = prev(h);
    a = t->org[h]; b = t->org[h1]; c = t->org[h2];
    if (where == IN_TRIANGLE) {
        m = add_triangle(t, b, c, p);
        n = add_triangle(t, c, a, p);
        take_side(t, m, h1);
        take_side(t, n, h2);
        t->org[h2] = p;
        if (t->seg) t->seg[h1] = t->seg[h2] = NONE;
        link_edges(t, h1, m + 2); link_edges(t, m + 1, n + 2); link_edges(t, n + 1, h2);
        if (!push_check(t, h) || !push_check(t, m) || !push_check(t, n))
            return GEOMLIB_MESH_ERROR_MEMORY;
    } else {
        uint32_t g = t->twin[h], g1 = next(g), d = t->org[prev(g)];
        m = add_triangle(t, p, b, c);
        n = add_triangle(t, p, a, d);
        take_side(t, m + 1, h1);
        take_side(t, n + 1, g1);
        t->org[h1] = p; t->org[g1] = p;
        if (t->seg) {
            t->seg[h1] = t->seg[g1] = NONE;
            t->seg[m] = t->seg[n] = t->seg[h];
        }
        link_edges(t, h1, m + 2); link_edges(t, g1, n + 2);
        link_edges(t, h, n); link_edges(t, g, m);
        set_out(t, g);
        if (!push_check(t, h2) || !push_check(t, m + 1) || !push_check(t, prev(g)) ||
            !push_check(t, n + 1)) return GEOMLIB_MESH_ERROR_MEMORY;
    }
    set_out(t, h); set_out(t, m); set_out(t, m + 1); set_out(t, m + 2); set_out(t, n + 1);
    t->last = m;
    return legalize(t, p) ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;
}

/* Biased randomized insertion order: shuffle, then sort rounds of doubling size
 * along a Hilbert curve. */
static int insertion_order(const geomlib_vec2 *points, size_t n, uint32_t *order)
{
    geomlib_vec2 *sub = (geomlib_vec2 *)malloc(n * sizeof(*sub));
    uint32_t *perm = (uint32_t *)malloc(n * sizeof(*perm));
    uint32_t *tmp = (uint32_t *)malloc(n * sizeof(*tmp));
    geomlib_pcg32 rng;
    size_t i, end = n;
    int ok = sub && perm && tmp;
    geomlib_pcg32_init(&rng, 0x2d2du, 0x5eedu);
    for (i = 0; i < n; ++i) order[i] = (uint32_t)i;
    for (i = n; i > 1; --i) {
        size_t j = (size_t)(((uint64_t)geomlib_pcg32_next(&rng) * (uint64_t)i) >> 32);
        uint32_t s = order[i - 1]; order[i - 1] = order[j]; order[j] = s;
    }
    while (ok && end > 0) {
        size_t begin = end > 64 ? end / 2 : 0, m = end - begin;
        for (i = 0; i < m; ++i) sub[i] = points[order[begin + i]];
        ok = geomlib_spatial_sort2(sub, m, perm) == GEOMLIB_MESH_SUCCESS;
        if (!ok) break;
        for (i = 0; i < m; ++i) tmp[i] = order[begin + perm[i]];
        memcpy(order + begin, tmp, m * sizeof(*tmp));
        end = begin;
    }
    free(sub); free(perm); free(tmp);
    return ok;
}

typedef struct { geomlib_vec2 p; uint32_t id; } placed;

static int cmp_placed(const void *pa, const void *pb)
{
    const placed *a = (const placed *)pa, *b = (const placed *)pb;
    if (a->p.x != b->p.x) return a->p.x < b->p.x ? -1 : 1;
    if (a->p.y != b->p.y) return a->p.y < b->p.y ? -1 : 1;
    return a->id < b->id ? -1 : a->id > b->id;
}

/* Collinear input: sort it along the line and merge equal points. */
static int build_line(geomlib_tri2d *t, size_t n)
{
    placed *s = (placed *)malloc(n * sizeof(*s));
    size_t i;
    t->line = (uint32_t *)malloc(n * sizeof(uint32_t));
    if (!s || !t->line) { free(s); return 0; }
    for (i = 0; i < n; ++i) { s[i].p = t->points[i]; s[i].id = (uint32_t)i; }
    qsort(s, n, sizeof(*s), cmp_placed);
    for (i = 0; i < n; ++i) {
        if (i == 0 || !same_point(&s[i].p, &s[i - 1].p)) t->line[t->line_count++] = s[i].id;
        t->same[s[i].id] = t->line[t->line_count - 1];
    }
    free(s);
    return 1;
}

int geomlib_tri2d_build(const geomlib_vec2 *points, size_t count, geomlib_tri2d *t)
{
    uint32_t *order = NULL, *low = NULL, tri[3] = {0, NONE, NONE}, h, g[3];
    size_t i;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, k;

    memset(t, 0, sizeof(*t));
    if (!points || !count || count > UINT32_MAX / 16 || count > SIZE_MAX / 64)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < count; ++i)
        if (!isfinite(points[i].x) || !isfinite(points[i].y)) return GEOMLIB_MESH_ERROR_INVALID;

    t->points = (geomlib_vec2 *)malloc(count * sizeof(*t->points));
    t->same = (uint32_t *)malloc(count * sizeof(*t->same));
    order = (uint32_t *)malloc(count * sizeof(*order));
    if (!t->points || !t->same || !order) goto done;
    memcpy(t->points, points, count * sizeof(*points));
    t->point_count = t->point_cap = t->input_count = count;
    if (!insertion_order(points, count, order)) goto done;

    tri[0] = order[0];
    for (i = 1; i < count && tri[2] == NONE; ++i) {
        const geomlib_vec2 *p = &points[order[i]];
        if (tri[1] == NONE) {
            if (!same_point(&points[tri[0]], p)) tri[1] = order[i];
        } else if (orient(&points[tri[0]], &points[tri[1]], p) != 0) {
            tri[2] = order[i];
        }
    }
    if (tri[2] == NONE) {
        if (build_line(t, count)) rc = GEOMLIB_MESH_SUCCESS;
        goto done;
    }
    if (orient(&points[tri[0]], &points[tri[1]], &points[tri[2]]) < 0) {
        uint32_t s = tri[0]; tri[0] = tri[1]; tri[1] = s;
    }

    /* n points and infinity make 2n - 2 triangles */
    if (!reserve_triangles(t, 2 * count - 2)) goto done;
    h = add_triangle(t, tri[0], tri[1], tri[2]);
    for (k = 0; k < 3; ++k) {
        g[k] = add_triangle(t, tri[(k + 1) % 3], tri[k], INF);
        link_edges(t, h + (uint32_t)k, g[k]);
    }
    for (k = 0; k < 3; ++k) link_edges(t, g[k] + 1, g[(k + 2) % 3] + 2);

    for (i = 0; i < count; ++i) {
        uint32_t p = order[i];
        t->same[p] = p;
        if (p == tri[0] || p == tri[1] || p == tri[2]) continue;
        rc = insert_point(t, p, &t->same[p]);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    rc = GEOMLIB_MESH_ERROR_MEMORY;

    /* name each position by its lowest index */
    low = order;
    for (i = 0; i < count; ++i) low[i] = NONE;
    for (i = 0; i < count; ++i)
        if (low[t->same[i]] == NONE) low[t->same[i]] = (uint32_t)i;
    for (i = 0; i < count; ++i) t->same[i] = low[t->same[i]];
    for (i = 0; i < t->edge_count; ++i)
        if (t->org[i] != INF) t->org[i] = low[t->org[i]];
    rc = GEOMLIB_MESH_SUCCESS;

done:
    free(order);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_tri2d_free(t);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* Segments                                                                  */
/* ------------------------------------------------------------------------- */

typedef struct {
    const uint32_t *segments;
    u32s work;               /* pieces to insert: from, to, segment */
    u32s side[2];            /* points to the left and right of the piece */
    u32s inner[2];           /* half-edges between them, inside the cavity */
    u32s outer, fence, pair; /* what lay behind each of these */
    u32s tris, todo;
} cutter;

static int push_piece(cutter *c, uint32_t a, uint32_t b, uint32_t id)
{
    return a == b || (push(&c->work, a) && push(&c->work, b) && push(&c->work, id));
}

/* For u on the line through a and b: is it on the side of b, seen from a? */
static int ahead(const geomlib_vec2 *a, const geomlib_vec2 *b, const geomlib_vec2 *u)
{
    if (a->x != b->x) return (b->x > a->x) == (u->x > a->x) && u->x != a->x;
    return (b->y > a->y) == (u->y > a->y) && u->y != a->y;
}

static double cross(geomlib_vec2 a, geomlib_vec2 b, geomlib_vec2 c)
{
    return ((double)b.x - a.x) * ((double)c.y - a.y) -
           ((double)b.y - a.y) * ((double)c.x - a.x);
}

/* Position of q along a segment, in arbitrary units. */
static double along(const geomlib_tri2d *t, const uint32_t *segment, geomlib_vec2 q)
{
    geomlib_vec2 a = t->points[segment[0]], b = t->points[segment[1]];
    return ((double)b.x - a.x) * ((double)q.x - a.x) + ((double)b.y - a.y) * ((double)q.y - a.y);
}

/* May a piece between points a and b of a segment be led through q? */
static int may_pass(const geomlib_tri2d *t, const uint32_t *segment, geomlib_vec2 a,
                    geomlib_vec2 b, geomlib_vec2 q)
{
    double from = along(t, segment, a), to = along(t, segment, b), at = along(t, segment, q);
    return same_point(&q, &a) || same_point(&q, &b) || (from < at && at < to) ||
           (to < at && at < from);
}

/* The point nearest to a + s (b - a), for s between 0 and 1. */
static geomlib_vec2 point_between(geomlib_vec2 a, geomlib_vec2 b, double s)
{
    geomlib_vec2 q;
    s = s < 0.0 ? 0.0 : (s > 1.0 ? 1.0 : s);
    q.x = (float)(a.x + s * ((double)b.x - a.x));
    q.y = (float)(a.y + s * ((double)b.y - a.y));
    return q;
}

/* Distance from q to the line through a segment. */
static double off_line(const geomlib_tri2d *t, const uint32_t *segment, geomlib_vec2 q)
{
    geomlib_vec2 a = t->points[segment[0]], b = t->points[segment[1]];
    return fabs(cross(a, b, q)) / hypot((double)b.x - a.x, (double)b.y - a.y);
}

/* Where to join the piece a-b of segment id with the edge u-v of segment `other`
 * that it crosses. Rounding moves this point off both lines, which can make new
 * crossings. Two rules make that end: a piece only passes points between its
 * ends, so that a segment meets no point twice, and an end that lies on the other
 * segment, within the rounding error, is used instead of a new point. */
static geomlib_vec2 join_point(const geomlib_tri2d *t, const uint32_t *segments, uint32_t id,
                               uint32_t other, uint32_t a, uint32_t b, uint32_t u, uint32_t v)
{
    const geomlib_vec2 *p = t->points;
    const uint32_t *si = segments + 2 * (size_t)id, *so = segments + 2 * (size_t)other;
    double f, g, best = DBL_MAX;
    geomlib_vec2 q, end;
    uint32_t ends[4];
    int i;

    ends[0] = a; ends[1] = b; ends[2] = u; ends[3] = v;
    end = p[a];
    for (i = 0; i < 4; ++i) {
        geomlib_vec2 e = p[ends[i]];
        double d = off_line(t, i < 2 ? so : si, e);
        double error = FLT_EPSILON * fmax(fabs(e.x), fabs(e.y));
        if (d / error < best && may_pass(t, si, p[a], p[b], e) &&
            may_pass(t, so, p[u], p[v], e)) { best = d / error; end = e; }
    }
    if (best <= 1.0) return end;

    /* The whole segments give the most accurate point. */
    f = cross(p[si[0]], p[si[1]], p[so[0]]);
    g = cross(p[si[0]], p[si[1]], p[so[1]]);
    if (f != g) {
        q = point_between(p[so[0]], p[so[1]], f / (f - g));
        if (q.x >= fminf(p[u].x, p[v].x) && q.x <= fmaxf(p[u].x, p[v].x) &&
            q.y >= fminf(p[u].y, p[v].y) && q.y <= fmaxf(p[u].y, p[v].y) &&
            may_pass(t, si, p[a], p[b], q) && may_pass(t, so, p[u], p[v], q)) return q;
    }
    f = cross(p[a], p[b], p[u]);
    g = cross(p[a], p[b], p[v]);
    q = point_between(p[u], p[v], f != g ? f / (f - g) : 0.5);
    if (may_pass(t, si, p[a], p[b], q) && may_pass(t, so, p[u], p[v], q)) return q;
    return end;
}

/* Add a point where a-b crosses the constrained edge e, and queue the pieces of
 * both segments. Rounding can bend them, so none is taken for granted. */
static int split_at_crossing(geomlib_tri2d *t, cutter *c, uint32_t e, uint32_t a, uint32_t b,
                             uint32_t id)
{
    uint32_t u = t->org[e], v = t->org[next(e)], other = t->seg[e], s;
    geomlib_vec2 q = join_point(t, c->segments, id, other, a, b, u, v);
    size_t cap = t->point_cap;
    void *p = t->points, *o = t->out;
    int rc;
    if (t->point_count >= UINT32_MAX / 16) return GEOMLIB_MESH_ERROR_MEMORY;
    if (!reserve(&o, &cap, t->point_count + 1, sizeof(*t->out))) return GEOMLIB_MESH_ERROR_MEMORY;
    t->out = (uint32_t *)o;
    cap = t->point_cap;
    if (!reserve(&p, &cap, t->point_count + 1, sizeof(*t->points))) return GEOMLIB_MESH_ERROR_MEMORY;
    t->points = (geomlib_vec2 *)p;
    t->point_cap = cap;

    t->seg[e] = t->seg[t->twin[e]] = NONE;
    if (!push_check(t, e) || !legalize(t, NONE)) return GEOMLIB_MESH_ERROR_MEMORY;
    t->points[t->point_count] = q;
    t->last = t->out[u];
    rc = insert_point(t, (uint32_t)t->point_count, &s);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (s == t->point_count) t->point_count++;
    return push_piece(c, s, b, id) && push_piece(c, a, s, id) && push_piece(c, s, v, other) &&
           push_piece(c, u, s, other) ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;
}

/* Triangulate the area between the edge v[0]-v[m] and the points v[1..m-1] on its
 * left with triangles from the pool c->tris. inner[i] receives the new half-edge
 * from v[i+1] to v[i], and *base the one from v[0] to v[m]. Each triangle takes
 * the point whose circle with the edge is empty. */
static int fill_side(geomlib_tri2d *t, cutter *c, const uint32_t *v, uint32_t m,
                     uint32_t *inner, uint32_t *base)
{
    const geomlib_vec2 *p = t->points;
    *base = NONE;
    c->todo.n = 0;
    if (!push(&c->todo, 0) || !push(&c->todo, m) || !push(&c->todo, NONE)) return 0;
    while (c->todo.n) {
        uint32_t behind = c->todo.a[--c->todo.n];
        uint32_t hi = c->todo.a[--c->todo.n], lo = c->todo.a[--c->todo.n];
        uint32_t k = lo + 1, h;
        if (hi == k) { inner[lo] = behind; continue; }
        /* The apex must lie inside the circle through v[lo], v[hi] and the
         * current candidate. On lined-up rows a full scan of hi-lo-1 candidates
         * is quadratic, so sample every sqrt(n)-th candidate and walk outward
         * from the best seed while the in-circle predicate improves. The
         * predicate along a convex cavity chain is unimodal, so this visits
         * O(sqrt(hi-lo)) candidates per split and preserves the smallest-index
         * tie-break on equal circles. */
        {
            uint32_t n = hi - lo - 1;
            uint32_t step = (uint32_t)sqrt((double)n);
            uint32_t i, best = lo + 1, left, right;
            if (step < 1) step = 1;
            for (i = lo + 1; i < hi; i += step)
                if (in_circle(&p[v[lo]], &p[v[hi]], &p[v[best]], &p[v[i]]) > 0) best = i;
            k = best;
            left = best; right = best;
            for (;;) {
                int moved = 0;
                while (left > lo + 1) {
                    i = left - 1;
                    if (in_circle(&p[v[lo]], &p[v[hi]], &p[v[k]], &p[v[i]]) <= 0) break;
                    k = i; left = i; moved = 1;
                }
                while (right + 1 < hi) {
                    i = right + 1;
                    int o = in_circle(&p[v[lo]], &p[v[hi]], &p[v[k]], &p[v[i]]);
                    if (o < 0) break;
                    if (o > 0) { k = i; right = i; moved = 1; }
                    else right = i; /* equal circle: keep smallest index */
                }
                if (!moved) break;
            }
        }
        h = c->tris.a[--c->tris.n];
        t->org[h] = v[lo]; t->org[h + 1] = v[hi]; t->org[h + 2] = v[k];
        t->seg[h] = t->seg[h + 1] = t->seg[h + 2] = NONE;
        set_out(t, h); set_out(t, h + 1); set_out(t, h + 2);
        if (behind == NONE) *base = h; else link_edges(t, h, behind);
        if (!push(&c->todo, k) || !push(&c->todo, hi) || !push(&c->todo, h + 1) ||
            !push(&c->todo, lo) || !push(&c->todo, k) || !push(&c->todo, h + 2)) return 0;
    }
    return 1;
}

static void reverse(u32s *v)
{
    size_t i;
    for (i = 0; i < v->n / 2; ++i) {
        uint32_t x = v->a[i]; v->a[i] = v->a[v->n - 1 - i]; v->a[v->n - 1 - i] = x;
    }
}

/* Replace the triangles that the edge a-w crosses, which are in c->tris with
 * their borders in side[] and inner[], by a triangulation with that edge. */
static int replace_cavity(geomlib_tri2d *t, cutter *c, uint32_t id)
{
    uint32_t base[2], *in;
    size_t i, n, left = c->inner[0].n;
    /* the right side is the left side of w-a */
    reverse(&c->side[1]); reverse(&c->inner[1]);
    for (i = 0; i < c->inner[1].n; ++i)
        if (!push(&c->inner[0], c->inner[1].a[i])) return 0;
    n = c->inner[0].n;
    in = c->inner[0].a;
    c->outer.n = c->fence.n = c->pair.n = 0;
    for (i = 0; i < n; ++i)
        if (!push(&c->outer, t->twin[in[i]]) || !push(&c->fence, t->seg[in[i]])) return 0;
    /* An edge with the cavity on both sides is its own outside: find its twin. */
    for (i = 0; i < n; ++i) t->twin[in[i]] = (uint32_t)i;
    for (i = 0; i < n; ++i) {
        uint32_t x = c->outer.a[i], j = t->twin[x];
        if (!push(&c->pair, j < n && in[j] == x ? j : NONE)) return 0;
    }
    if (!fill_side(t, c, c->side[0].a, (uint32_t)left, in, &base[0]) ||
        !fill_side(t, c, c->side[1].a, (uint32_t)(n - left), in + left, &base[1])) return 0;
    link_edges(t, base[0], base[1]);
    t->seg[base[0]] = t->seg[base[1]] = id;
    for (i = 0; i < n; ++i) {
        uint32_t j = c->pair.a[i];
        link_edges(t, in[i], j == NONE ? c->outer.a[i] : in[j]);
        t->seg[in[i]] = c->fence.a[i];
    }
    return 1;
}

/* Insert the piece a-b of segment id. *splits counts added crossings. */
static int insert_piece(geomlib_tri2d *t, cutter *c, uint32_t a, uint32_t b, uint32_t id,
                        size_t *splits)
{
    const geomlib_vec2 *p = t->points;
    while (a != b) {
        uint32_t start = t->out[a], h = start, e = NONE, w = NONE;
        int i;
        /* the edge or the triangle at a that leads to b */
        do {
            uint32_t u = t->org[next(h)], v = t->org[prev(h)];
            if (u != INF) {
                int o = orient(&p[a], &p[b], &p[u]);
                if (o == 0 && ahead(&p[a], &p[b], &p[u])) { w = u; break; }
                if (o < 0 && v != INF && orient(&p[a], &p[b], &p[v]) > 0) { e = next(h); break; }
            }
            h = t->twin[prev(h)];
        } while (h != start);
        if (w != NONE) {
            if (t->seg[h] == NONE) t->seg[h] = t->seg[t->twin[h]] = id;
            t->out[a] = h;
            a = w;
            continue;
        }
        if (e == NONE) return GEOMLIB_MESH_ERROR_DEGENERATE;

        /* collect the crossed triangles up to the next point on a-b */
        c->tris.n = 0;
        for (i = 0; i < 2; ++i) {
            c->side[i].n = c->inner[i].n = 0;
            if (!push(&c->side[i], a)) return GEOMLIB_MESH_ERROR_MEMORY;
        }
        if (!push(&c->tris, h - h % 3u) || !push(&c->side[0], t->org[prev(h)]) ||
            !push(&c->inner[0], prev(h)) || !push(&c->side[1], t->org[next(h)]) ||
            !push(&c->inner[1], h)) return GEOMLIB_MESH_ERROR_MEMORY;
        while (w == NONE) {
            uint32_t g = t->twin[e], x = t->org[prev(g)];
            int o;
            if (t->seg[e] != NONE) {
                ++*splits;
                return split_at_crossing(t, c, e, a, b, id);
            }
            if (x == INF) return GEOMLIB_MESH_ERROR_DEGENERATE;
            o = orient(&p[a], &p[b], &p[x]);
            if (!push(&c->tris, g - g % 3u)) return GEOMLIB_MESH_ERROR_MEMORY;
            if (o >= 0 && (!push(&c->side[0], x) || !push(&c->inner[0], prev(g))))
                return GEOMLIB_MESH_ERROR_MEMORY;
            if (o <= 0 && (!push(&c->side[1], x) || !push(&c->inner[1], next(g))))
                return GEOMLIB_MESH_ERROR_MEMORY;
            if (o == 0) w = x;
            e = o > 0 ? next(g) : prev(g);
        }
        if (!replace_cavity(t, c, id)) return GEOMLIB_MESH_ERROR_MEMORY;
        a = w;
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_tri2d_constrain(geomlib_tri2d *t, const uint32_t *segments, size_t count)
{
    cutter c;
    size_t i;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&c, 0, sizeof(c));
    c.segments = segments;
    if (!t->edge_count || t->seg || (count && !segments) || count >= UINT32_MAX / 2 ||
        count > SIZE_MAX / 2 / sizeof(uint32_t)) return GEOMLIB_MESH_ERROR_INVALID;
    t->seg = (uint32_t *)malloc(t->edge_cap * sizeof(uint32_t));
    t->out = (uint32_t *)malloc(t->point_cap * sizeof(uint32_t));
    if (!t->seg || !t->out) goto done;
    for (i = 0; i < t->edge_count; ++i) t->seg[i] = NONE;
    for (i = 0; i < t->point_count; ++i) t->out[i] = NONE;
    for (i = 0; i < t->edge_count; ++i) set_out(t, (uint32_t)i);

    for (i = 0; i < count; ++i) {
        uint32_t a = segments[2 * i], b = segments[2 * i + 1];
        size_t splits = 0;
        if (a >= t->input_count || b >= t->input_count) continue;
        if (!push_piece(&c, t->same[a], t->same[b], (uint32_t)i)) goto done;
        while (c.work.n) {
            uint32_t *w = c.work.a + (c.work.n -= 3);
            rc = insert_piece(t, &c, w[0], w[1], w[2], &splits);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
            /* A segment crosses each other one once. Rounding can add a few
             * crossings; far more would mean that it never settles. */
            if (splits / 8 > count + 8) { rc = GEOMLIB_MESH_ERROR_DEGENERATE; goto done; }
        }
        rc = GEOMLIB_MESH_ERROR_MEMORY;
    }
    rc = GEOMLIB_MESH_SUCCESS;

done:
    free(c.work.a); free(c.outer.a); free(c.fence.a); free(c.pair.a);
    free(c.tris.a); free(c.todo.a);
    for (i = 0; i < 2; ++i) { free(c.side[i].a); free(c.inner[i].a); }
    return rc;
}

int geomlib_tri2d_triangles(const geomlib_tri2d *t, uint32_t **triangles, size_t *count)
{
    size_t i, n = 0;
    *triangles = NULL;
    *count = 0;
    for (i = 0; i < t->edge_count; i += 3) n += !geomlib_tri2d_ghost(t, (uint32_t)i);
    if (!n) return GEOMLIB_MESH_SUCCESS;
    *triangles = (uint32_t *)malloc(n * 3 * sizeof(uint32_t));
    if (!*triangles) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < t->edge_count; i += 3)
        if (!geomlib_tri2d_ghost(t, (uint32_t)i))
            memcpy(*triangles + 3 * (*count)++, t->org + i, 3 * sizeof(uint32_t));
    return GEOMLIB_MESH_SUCCESS;
}

void geomlib_tri2d_free(geomlib_tri2d *t)
{
    if (!t) return;
    free(t->points); free(t->same); free(t->org); free(t->twin); free(t->line);
    free(t->seg); free(t->out); free(t->stack);
    memset(t, 0, sizeof(*t));
}
