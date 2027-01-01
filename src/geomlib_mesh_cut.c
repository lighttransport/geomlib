/*
 * geomlib - Exact cutting (see geomlib_mesh_cut.h and docs/contracts/mesh_cut.md)
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_mesh_cut.h"
#include "geomlib/geomlib_predicates.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib/geomlib_surface_repair.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX
#define GRID_BITS 23          /* coordinates are at most 2^23 either way */

/* -------------------------------------------------------- 512-bit integers */

#define LIMBS 16
typedef struct { uint32_t w[LIMBS]; } big;   /* two's complement */

static big big_from(int64_t v)
{
    big r;
    r.w[0] = (uint32_t)((uint64_t)v & 0xffffffffu);
    r.w[1] = (uint32_t)((uint64_t)v >> 32);
    for (int i = 2; i < LIMBS; ++i) r.w[i] = v < 0 ? 0xffffffffu : 0;
    return r;
}

static big big_add(const big *a, const big *b)
{
    big r;
    uint64_t c = 0;
    for (int i = 0; i < LIMBS; ++i) { c += (uint64_t)a->w[i] + b->w[i]; r.w[i] = (uint32_t)c; c >>= 32; }
    return r;
}

static big big_negative(const big *a)
{
    big r;
    uint64_t c = 1;
    for (int i = 0; i < LIMBS; ++i) { c += (uint32_t)~a->w[i]; r.w[i] = (uint32_t)c; c >>= 32; }
    return r;
}

static big big_sub(const big *a, const big *b)
{
    big n = big_negative(b);
    return big_add(a, &n);
}

static int big_sign(const big *a)
{
    if (a->w[LIMBS - 1] >> 31) return -1;
    for (int i = 0; i < LIMBS; ++i) if (a->w[i]) return 1;
    return 0;
}

static big big_mul(const big *pa, const big *pb)
{
    big r = {{0}}, a = *pa, b = *pb;
    int negative = 0, na = LIMBS, nb = LIMBS;
    if (a.w[LIMBS - 1] >> 31) { a = big_negative(&a); negative ^= 1; }
    if (b.w[LIMBS - 1] >> 31) { b = big_negative(&b); negative ^= 1; }
    while (na && !a.w[na - 1]) --na;
    while (nb && !b.w[nb - 1]) --nb;
    for (int i = 0; i < na; ++i) {
        uint64_t c = 0;
        int j = 0;
        for (; j < nb && i + j < LIMBS; ++j) {
            c += (uint64_t)a.w[i] * b.w[j] + r.w[i + j];
            r.w[i + j] = (uint32_t)c;
            c >>= 32;
        }
        if (i + j < LIMBS) r.w[i + j] = (uint32_t)c;
    }
    return negative ? big_negative(&r) : r;
}

static double big_to_double(const big *pa)
{
    big a = *pa;
    double r = 0;
    int negative = (int)(a.w[LIMBS - 1] >> 31), top = LIMBS - 1;
    if (negative) a = big_negative(&a);
    while (top > 0 && !a.w[top]) --top;
    for (int i = top; i >= 0 && i > top - 4; --i) r += ldexp((double)a.w[i], 32 * i);
    return negative ? -r : r;
}

/* ------------------------------------------------------- points and planes */

typedef struct { int32_t c[3]; } grid_point;
typedef struct { big x[3], w; double at[3]; } cross_point;   /* x / w, w > 0 */
typedef struct { int64_t n[3]; grid_point p; } plane;

typedef struct {
    uint32_t v[3];
    uint8_t group, axis;        /* axis of the largest part of the normal */
    plane pl;                   /* normal of integers, not unit */
} face;

typedef struct { uint32_t face, p, q; plane through; } line;   /* p == q: only a point */

typedef struct { uint32_t u, v, cell; int32_t way; } side;     /* u < v; way 1 if the cell runs u to v */
typedef struct {
    uint32_t face, first, count, side_first, side_count;       /* triangles and sides */
    int32_t jump[2];            /* winding from the front to the back */
    uint64_t hash;
    uint32_t same;              /* cell it coincides with, or itself */
} cell;

typedef struct {
    grid_point *vertex;         /* points below `vertices` */
    uint32_t vertices;
    cross_point *extra;         /* and from there on */
    size_t extra_count, extra_room;
    uint32_t *bucket, *chain;   /* hash of extra points and of vertices */
    size_t bucket_count, chain_room;
    face *faces;
    size_t face_count;
    line *lines;
    size_t line_count, line_room;
    uint32_t (*tris)[3];
    size_t tri_count, tri_room;
    side *sides;
    size_t side_count, side_room;
    cell *cells;
    size_t cell_count, cell_room;
    size_t cut_faces;
} scene;

static bool grow(void **data, size_t *room, size_t need, size_t size)
{
    size_t n = *room ? *room : 256;
    void *p;
    if (need <= *room) return true;
    while (n < need) n *= 2;
    p = realloc(*data, n * size);
    if (!p) return false;
    *data = p;
    *room = n;
    return true;
}

static void approximate(const scene *s, uint32_t id, double x[3])
{
    if (id < s->vertices) for (int k = 0; k < 3; ++k) x[k] = s->vertex[id].c[k];
    else memcpy(x, s->extra[id - s->vertices].at, 3 * sizeof(double));
}

static cross_point exact_vertex(const grid_point *p)
{
    cross_point r;
    for (int k = 0; k < 3; ++k) { r.x[k] = big_from(p->c[k]); r.at[k] = p->c[k]; }
    r.w = big_from(1);
    return r;
}

static cross_point exact(const scene *s, uint32_t id)
{
    return id < s->vertices ? exact_vertex(&s->vertex[id]) : s->extra[id - s->vertices];
}

static void finish_point(cross_point *p)
{
    double w;
    if (big_sign(&p->w) < 0) {
        p->w = big_negative(&p->w);
        for (int k = 0; k < 3; ++k) p->x[k] = big_negative(&p->x[k]);
    }
    w = big_to_double(&p->w);
    for (int k = 0; k < 3; ++k) p->at[k] = big_to_double(&p->x[k]) / w;
}

/* n . (q - p), which is up to 2^76 */
static big along(const int64_t n[3], const grid_point *p, const grid_point *q)
{
    big r = big_from(0);
    for (int k = 0; k < 3; ++k) {
        big a = big_from(n[k]), b = big_from((int64_t)q->c[k] - p->c[k]), c = big_mul(&a, &b);
        r = big_add(&r, &c);
    }
    return r;
}

static int plane_side(const plane *pl, const grid_point *q)
{
    double r = 0, size = 0;
    big b;
    for (int k = 0; k < 3; ++k) {
        double x = (double)pl->n[k] * ((double)q->c[k] - pl->p.c[k]);
        r += x;
        size += fabs(x);
    }
    if (fabs(r) > size * 1e-15) return r > 0 ? 1 : -1;
    b = along(pl->n, &pl->p, q);
    return big_sign(&b);
}

/* Where the line from p to q meets a plane that does not hold it */
static cross_point line_and_plane(const grid_point *p, const grid_point *q, const plane *pl)
{
    cross_point r;
    big t = along(pl->n, p, &pl->p);
    r.w = along(pl->n, p, q);
    for (int k = 0; k < 3; ++k) {
        big a = big_from(p->c[k]), b = big_from((int64_t)q->c[k] - p->c[k]);
        a = big_mul(&a, &r.w);
        b = big_mul(&b, &t);
        r.x[k] = big_add(&a, &b);
    }
    finish_point(&r);
    return r;
}

static big cross_part(const int64_t a[3], const int64_t b[3], int k)
{
    big p = big_from(a[(k + 1) % 3]), q = big_from(b[(k + 2) % 3]), r = big_from(a[(k + 2) % 3]), s = big_from(b[(k + 1) % 3]);
    p = big_mul(&p, &q);
    r = big_mul(&r, &s);
    return big_sub(&p, &r);
}

/* Common point of three planes in general position */
static cross_point three_planes(const plane *a, const plane *b, const plane *c)
{
    const plane *pl[3] = {a, b, c};
    const grid_point origin = {{0, 0, 0}};
    cross_point r;
    r.w = big_from(0);
    for (int k = 0; k < 3; ++k) r.x[k] = big_from(0);
    for (int i = 0; i < 3; ++i) {
        big d = along(pl[i]->n, &origin, &pl[i]->p);
        for (int k = 0; k < 3; ++k) {
            big m = cross_part(pl[(i + 1) % 3]->n, pl[(i + 2) % 3]->n, k), x = big_mul(&d, &m);
            r.x[k] = big_add(&r.x[k], &x);
            if (i == 0) {
                big n = big_from(a->n[k]);
                x = big_mul(&n, &m);
                r.w = big_add(&r.w, &x);
            }
        }
    }
    finish_point(&r);
    return r;
}

static int compare_points(const cross_point *a, const cross_point *b, int k)
{
    double d = a->at[k] - b->at[k];
    big x, y;
    if (fabs(d) > 1e-6) return d > 0 ? 1 : -1;   /* the error is below 2^-27 */
    x = big_mul(&a->x[k], &b->w);
    y = big_mul(&b->x[k], &a->w);
    x = big_sub(&x, &y);
    return big_sign(&x);
}

static bool same_point(const cross_point *a, const cross_point *b)
{
    for (int k = 0; k < 3; ++k) if (fabs(a->at[k] - b->at[k]) > 1e-6) return false;
    for (int k = 0; k < 3; ++k) if (compare_points(a, b, k)) return false;
    return true;
}

static size_t bucket_of(const scene *s, const int64_t c[3])
{
    uint64_t h = (uint64_t)c[0] * 0x9e3779b97f4a7c15u ^ (uint64_t)c[1] * 0xc2b2ae3d27d4eb4fu ^
                 (uint64_t)c[2] * 0x165667b19e3779f9u;
    h ^= h >> 31;
    return (size_t)(h % s->bucket_count);
}

/* Cells of the hash are as large as the grid, with borders halfway between vertices. */
static uint32_t find_point(const scene *s, const cross_point *p)
{
    int64_t lo[3], hi[3], c[3];
    for (int k = 0; k < 3; ++k) {
        lo[k] = (int64_t)floor(p->at[k] + 0.5 - 1e-6);
        hi[k] = (int64_t)floor(p->at[k] + 0.5 + 1e-6);
    }
    for (c[0] = lo[0]; c[0] <= hi[0]; ++c[0])
        for (c[1] = lo[1]; c[1] <= hi[1]; ++c[1])
            for (c[2] = lo[2]; c[2] <= hi[2]; ++c[2])
                for (uint32_t i = s->bucket[bucket_of(s, c)]; i != NONE; i = s->chain[i]) {
                    cross_point q = exact(s, i);
                    if (same_point(p, &q)) return i;
                }
    return NONE;
}

/* Number of a point, new or not; NONE without memory */
static uint32_t add_point(scene *s, const cross_point *p)
{
    uint32_t id = find_point(s, p);
    size_t b;
    int64_t c[3];
    if (id != NONE) return id;
    if (s->extra_count >= (size_t)(NONE - 1) - s->vertices ||
        !grow((void **)&s->extra, &s->extra_room, s->extra_count + 1, sizeof(cross_point)) ||
        !grow((void **)&s->chain, &s->chain_room, s->vertices + s->extra_count + 1, sizeof(uint32_t))) return NONE;
    id = (uint32_t)(s->vertices + s->extra_count);
    s->extra[s->extra_count++] = *p;
    for (int k = 0; k < 3; ++k) c[k] = (int64_t)floor(p->at[k] + 0.5);
    b = bucket_of(s, c);
    s->chain[id] = s->bucket[b];
    s->bucket[b] = id;
    return id;
}

/* Turn of three points in the plane of a face, 1 if they run as it does */
static int turn(const scene *s, const face *f, uint32_t a, uint32_t b, uint32_t c)
{
    int i = (f->axis + 1) % 3, j = (f->axis + 2) % 3, flip = f->pl.n[f->axis] < 0 ? -1 : 1, sign;
    double p[3], q[3], r[3], abx, aby, acx, acy, det, sum;
    approximate(s, a, p); approximate(s, b, q); approximate(s, c, r);
    abx = q[i] - p[i]; aby = q[j] - p[j]; acx = r[i] - p[i]; acy = r[j] - p[j];
    det = abx * acy - aby * acx;
    if (a < s->vertices && b < s->vertices && c < s->vertices) return flip * ((det > 0) - (det < 0));
    sum = fabs(abx) + fabs(aby) + fabs(acx) + fabs(acy);
    if (fabs(det) > sum * 0x1p-23 + 0x1p-40) return det > 0 ? flip : -flip;
    {
        cross_point e[3];
        big d = big_from(0);
        e[0] = exact(s, a); e[1] = exact(s, b); e[2] = exact(s, c);
        for (int k = 0; k < 3; ++k) {
            const cross_point *m = &e[(k + 1) % 3], *n = &e[(k + 2) % 3];
            big x = big_mul(&m->x[i], &n->x[j]), y = big_mul(&n->x[i], &m->x[j]);
            x = big_sub(&x, &y);
            x = big_mul(&x, &e[k].w);
            d = big_add(&d, &x);
        }
        sign = big_sign(&d);
    }
    return flip * sign;
}

/* Order of two points of one line, by any coordinate in which they differ */
static int compare_ids(const scene *s, uint32_t a, uint32_t b, int k)
{
    cross_point p, q;
    if (a == b) return 0;
    if (a < s->vertices && b < s->vertices)
        return (s->vertex[a].c[k] > s->vertex[b].c[k]) - (s->vertex[a].c[k] < s->vertex[b].c[k]);
    p = exact(s, a);
    q = exact(s, b);
    return compare_points(&p, &q, k);
}

static int axis_of_line(const scene *s, uint32_t a, uint32_t b)
{
    double p[3], q[3];
    int k = 0;
    approximate(s, a, p); approximate(s, b, q);
    for (int i = 1; i < 3; ++i) if (fabs(p[i] - q[i]) > fabs(p[k] - q[k])) k = i;
    for (int i = 0; i < 3 && !compare_ids(s, a, b, k); ++i) k = (k + 1) % 3;
    return k;
}

/* The plane through an edge in the plane of a face, along the axis that the face is seen from */
static plane upright(const scene *s, const face *f, uint32_t a, uint32_t b)
{
    plane r;
    int i = (f->axis + 1) % 3, j = (f->axis + 2) % 3;
    const grid_point *p = &s->vertex[a], *q = &s->vertex[b];
    r.n[f->axis] = 0;
    r.n[i] = -((int64_t)q->c[j] - p->c[j]);
    r.n[j] = (int64_t)q->c[i] - p->c[i];
    r.p = *p;
    return r;
}

/* --------------------------------------------------------- pairs of faces */

static bool add_line(scene *s, uint32_t f, uint32_t p, uint32_t q, const plane *through)
{
    const uint32_t *v = s->faces[f].v;
    bool corner_p = p == v[0] || p == v[1] || p == v[2], corner_q = q == v[0] || q == v[1] || q == v[2];
    line *l;
    if (corner_p && corner_q) return true;   /* a corner or an edge of it */
    if (!grow((void **)&s->lines, &s->line_room, s->line_count + 1, sizeof(line))) return false;
    l = &s->lines[s->line_count++];
    l->face = f; l->p = p; l->q = q; l->through = *through;
    return true;
}

/* The part of edge ab, in the plane of face f, that lies in f. Goes to both faces. */
static bool coplanar_edge(scene *s, uint32_t fi, uint32_t other, uint32_t a, uint32_t b)
{
    const face *f = &s->faces[fi];
    uint32_t hit[8], lo, hi;
    int n = 0, sa[3], sb[3], axis;
    plane pl = upright(s, f, a, b);
    for (int i = 0; i < 3; ++i) {
        uint32_t c = f->v[i], d = f->v[(i + 1) % 3];
        sa[i] = turn(s, f, c, d, a);
        sb[i] = turn(s, f, c, d, b);
        if (sa[i] < 0 && sb[i] < 0) return true;
    }
    if (sa[0] >= 0 && sa[1] >= 0 && sa[2] >= 0) hit[n++] = a;
    if (sb[0] >= 0 && sb[1] >= 0 && sb[2] >= 0) hit[n++] = b;
    axis = axis_of_line(s, a, b);
    for (int i = 0; i < 3; ++i) {
        uint32_t c = f->v[i], d = f->v[(i + 1) % 3];
        int tc = turn(s, f, a, b, c), td = turn(s, f, a, b, d);
        if (tc == 0 && c != a && c != b && compare_ids(s, c, a, axis) * compare_ids(s, c, b, axis) < 0) hit[n++] = c;
        if (tc * td < 0 && sa[i] * sb[i] < 0) {
            plane edge = upright(s, f, c, d);
            cross_point p = three_planes(&f->pl, &pl, &edge);
            uint32_t id = add_point(s, &p);
            if (id == NONE) return false;
            hit[n++] = id;
        }
    }
    if (!n) return true;
    lo = hi = hit[0];
    for (int i = 1; i < n; ++i) {
        if (compare_ids(s, hit[i], lo, axis) < 0) lo = hit[i];
        if (compare_ids(s, hit[i], hi, axis) > 0) hi = hit[i];
    }
    return add_line(s, fi, lo, hi, &pl) && add_line(s, other, lo, hi, &pl);
}

/* Ends of what a plane cuts out of a face, given the sides of its corners */
static int cut_by_plane(const scene *s, const face *f, const int side_of[3], const plane *pl, cross_point out[2])
{
    int n = 0;
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3;
        if (side_of[i] == 0 && n < 2) out[n++] = exact_vertex(&s->vertex[f->v[i]]);
        if (side_of[i] * side_of[j] < 0 && n < 2)
            out[n++] = line_and_plane(&s->vertex[f->v[i]], &s->vertex[f->v[j]], pl);
    }
    if (n == 1) out[1] = out[0];
    return n;
}

static bool cross_faces(scene *s, uint32_t i, uint32_t j)
{
    const face *f = &s->faces[i], *g = &s->faces[j];
    int sf[3], sg[3], common = 0, axis = 0;
    cross_point pf[2], pg[2], *lo, *hi;
    double dir[3];
    uint32_t a, b;
    for (int k = 0; k < 3; ++k) {
        sf[k] = sg[k] = 2;
        for (int l = 0; l < 3; ++l) {
            if (f->v[k] == g->v[l]) { sf[k] = 0; ++common; }
            if (g->v[k] == f->v[l]) sg[k] = 0;
        }
    }
    if (common == 3) return true;
    for (int k = 0; k < 3; ++k) if (sg[k]) sg[k] = plane_side(&f->pl, &s->vertex[g->v[k]]);
    if (!sg[0] && !sg[1] && !sg[2]) {
        for (int k = 0; k < 3; ++k)
            if (!coplanar_edge(s, i, j, s->faces[j].v[k], s->faces[j].v[(k + 1) % 3]) ||
                !coplanar_edge(s, j, i, s->faces[i].v[k], s->faces[i].v[(k + 1) % 3])) return false;
        return true;
    }
    if (common == 2) return true;
    if (common == 1 ? sg[0] + sg[1] + sg[2] == 2 || sg[0] + sg[1] + sg[2] == -2
                    : (sg[0] > 0 && sg[1] > 0 && sg[2] > 0) || (sg[0] < 0 && sg[1] < 0 && sg[2] < 0)) return true;
    for (int k = 0; k < 3; ++k) if (sf[k]) sf[k] = plane_side(&g->pl, &s->vertex[f->v[k]]);
    if (common == 1 ? sf[0] + sf[1] + sf[2] == 2 || sf[0] + sf[1] + sf[2] == -2
                    : (sf[0] > 0 && sf[1] > 0 && sf[2] > 0) || (sf[0] < 0 && sf[1] < 0 && sf[2] < 0)) return true;
    if (!cut_by_plane(s, f, sf, &g->pl, pf) || !cut_by_plane(s, g, sg, &f->pl, pg)) return true;
    for (int k = 0; k < 3; ++k)
        dir[k] = fabs((double)f->pl.n[(k + 1) % 3] * (double)g->pl.n[(k + 2) % 3] -
                      (double)f->pl.n[(k + 2) % 3] * (double)g->pl.n[(k + 1) % 3]);
    for (int k = 1; k < 3; ++k) if (dir[k] > dir[axis]) axis = k;
    if (!(dir[axis] > 0x1p52)) {   /* nearly parallel: make sure it is not 0 */
        for (int k = 0; k < 3; ++k) {
            big c = cross_part(f->pl.n, g->pl.n, k);
            if (big_sign(&c)) { axis = k; break; }
        }
    }
    if (compare_points(&pf[0], &pf[1], axis) > 0) { cross_point t = pf[0]; pf[0] = pf[1]; pf[1] = t; }
    if (compare_points(&pg[0], &pg[1], axis) > 0) { cross_point t = pg[0]; pg[0] = pg[1]; pg[1] = t; }
    lo = compare_points(&pf[0], &pg[0], axis) >= 0 ? &pf[0] : &pg[0];
    hi = compare_points(&pf[1], &pg[1], axis) <= 0 ? &pf[1] : &pg[1];
    if (compare_points(lo, hi, axis) > 0) return true;
    a = add_point(s, lo);
    b = add_point(s, hi);
    if (a == NONE || b == NONE) return false;
    return add_line(s, i, a, b, &s->faces[j].pl) && add_line(s, j, a, b, &s->faces[i].pl);
}

/* ------------------------------------------------- finding pairs of faces */

typedef struct { int32_t lo[3], hi[3]; } range;
typedef struct { range box; uint32_t first, count, right; } node;   /* leaf if count; left is next */

typedef struct { const range *box; uint32_t *order; node *nodes; uint32_t count; } tree;

static void range_add(range *r, const range *b)
{
    for (int k = 0; k < 3; ++k) {
        if (b->lo[k] < r->lo[k]) r->lo[k] = b->lo[k];
        if (b->hi[k] > r->hi[k]) r->hi[k] = b->hi[k];
    }
}

static bool range_meets(const range *a, const range *b)
{
    for (int k = 0; k < 3; ++k) if (a->lo[k] > b->hi[k] || a->hi[k] < b->lo[k]) return false;
    return true;
}

static int64_t middle(const tree *t, uint32_t i, int k)
{
    return (int64_t)t->box[t->order[i]].lo[k] + t->box[t->order[i]].hi[k];
}

static uint32_t build_tree(tree *t, uint32_t first, uint32_t count)
{
    uint32_t id = t->count++, lo = first, hi = first + count - 1, mid = first + count / 2;
    node *n = &t->nodes[id];
    int axis = 0;
    n->box = t->box[t->order[first]];
    for (uint32_t i = 1; i < count; ++i) range_add(&n->box, &t->box[t->order[first + i]]);
    n->first = first;
    n->count = count;
    if (count <= 4) return id;
    for (int k = 1; k < 3; ++k)
        if ((int64_t)n->box.hi[k] - n->box.lo[k] > (int64_t)n->box.hi[axis] - n->box.lo[axis]) axis = k;
    while (lo < hi) {   /* select the median */
        int64_t pivot = middle(t, lo + (hi - lo) / 2, axis);
        uint32_t i = lo, j = hi;
        for (;;) {
            while (middle(t, i, axis) < pivot) ++i;
            while (middle(t, j, axis) > pivot) --j;
            if (i >= j) break;
            { uint32_t x = t->order[i]; t->order[i] = t->order[j]; t->order[j] = x; }
            ++i;
            --j;
        }
        /* [lo, j] <= pivot <= [i, hi] */
        if (i == j) { if (mid == i) break; if (mid < i) hi = i - 1; else lo = i + 1; }
        else if (mid <= j) hi = j;
        else if (mid >= i) lo = i;
        else break;
    }
    n->count = 0;
    build_tree(t, first, mid - first);
    lo = build_tree(t, mid, first + count - mid);
    t->nodes[id].right = lo;
    return id;
}

static int find_pairs(scene *s)
{
    tree t;
    range *box = (range *)malloc((s->face_count + 1) * sizeof(range));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    t.order = (uint32_t *)malloc((s->face_count + 1) * sizeof(uint32_t));
    t.nodes = (node *)malloc((2 * s->face_count + 1) * sizeof(node));
    t.box = box;
    t.count = 0;
    if (!box || !t.order || !t.nodes) goto done;
    for (size_t f = 0; f < s->face_count; ++f) {
        for (int i = 0; i < 3; ++i) {
            const grid_point *p = &s->vertex[s->faces[f].v[i]];
            range r;
            for (int k = 0; k < 3; ++k) r.lo[k] = r.hi[k] = p->c[k];
            if (i) range_add(&box[f], &r); else box[f] = r;
        }
        t.order[f] = (uint32_t)f;
    }
    if (s->face_count) build_tree(&t, 0, (uint32_t)s->face_count);
    for (size_t f = 0; f < s->face_count; ++f) {
        uint32_t stack[64], depth = 0;
        stack[depth++] = 0;
        while (depth) {
            uint32_t id = stack[--depth];
            const node *n = &t.nodes[id];
            if (!range_meets(&n->box, &box[f])) continue;
            if (!n->count) { stack[depth++] = n->right; stack[depth++] = id + 1; continue; }
            for (uint32_t i = n->first; i < n->first + n->count; ++i)
                if (t.order[i] > f && range_meets(&box[t.order[i]], &box[f]) &&
                    !cross_faces(s, (uint32_t)f, t.order[i])) goto done;
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(box); free(t.order); free(t.nodes);
    return rc;
}

/* ------------------------------------------------- triangulation of a face */

typedef struct { uint32_t v[3], next[3]; uint8_t fixed[3]; uint32_t region; } patch_tri;   /* next[i]: across v[i] v[i+1] */

typedef struct {
    const scene *s;
    const face *f;
    uint32_t *id;               /* points, as numbers of the scene */
    size_t points, point_room;
    uint32_t *at;               /* a triangle of each point */
    size_t at_room;
    patch_tri *t;
    size_t count, room;
    uint32_t last;
    uint32_t *queue;
    size_t queue_room;
} patch;

static int patch_turn(const patch *p, uint32_t a, uint32_t b, uint32_t c)
{
    return turn(p->s, p->f, p->id[a], p->id[b], p->id[c]);
}

static void set_tri(patch *p, uint32_t t, uint32_t a, uint32_t b, uint32_t c)
{
    p->t[t].v[0] = a; p->t[t].v[1] = b; p->t[t].v[2] = c;
    p->at[a] = p->at[b] = p->at[c] = t;
}

/* Join edge i of t with triangle o, or with nothing */
static void join(patch *p, uint32_t t, int i, uint32_t o, uint8_t fixed)
{
    p->t[t].next[i] = o;
    p->t[t].fixed[i] = fixed;
    if (o == NONE) return;
    for (int j = 0; j < 3; ++j)
        if (p->t[o].v[j] == p->t[t].v[(i + 1) % 3] && p->t[o].v[(j + 1) % 3] == p->t[t].v[i]) {
            p->t[o].next[j] = t;
            p->t[o].fixed[j] = fixed;
        }
}

/* Put point x on edge i of t */
static void split_edge(patch *p, uint32_t t, int i, uint32_t x)
{
    patch_tri old = p->t[t];
    uint32_t a = old.v[i], b = old.v[(i + 1) % 3], c = old.v[(i + 2) % 3], o = old.next[i];
    uint32_t n = (uint32_t)p->count++, m;
    set_tri(p, t, a, x, c);
    set_tri(p, n, x, b, c);
    join(p, t, 2, old.next[(i + 2) % 3], old.fixed[(i + 2) % 3]);
    join(p, n, 1, old.next[(i + 1) % 3], old.fixed[(i + 1) % 3]);
    join(p, t, 1, n, 0);
    join(p, t, 0, NONE, old.fixed[i]);
    join(p, n, 0, NONE, old.fixed[i]);
    if (o == NONE) return;
    for (int j = 0; j < 3; ++j)
        if (p->t[o].v[j] == b && p->t[o].v[(j + 1) % 3] == a) {
            patch_tri far = p->t[o];
            uint32_t d = far.v[(j + 2) % 3];
            m = (uint32_t)p->count++;
            set_tri(p, o, b, x, d);
            set_tri(p, m, x, a, d);
            join(p, o, 2, far.next[(j + 2) % 3], far.fixed[(j + 2) % 3]);
            join(p, m, 1, far.next[(j + 1) % 3], far.fixed[(j + 1) % 3]);
            join(p, o, 1, m, 0);
            join(p, o, 0, n, old.fixed[i]);
            join(p, m, 0, t, old.fixed[i]);
            return;
        }
}

static bool insert_point(patch *p, uint32_t x)
{
    uint32_t t = p->last;
    size_t steps = 0;
    int sign[3];
    if (!grow((void **)&p->t, &p->room, p->count + 2, sizeof(patch_tri))) return false;
    for (;;) {
        int out = -1;
        for (int i = 0; i < 3; ++i) {
            int k = (int)((i + steps) % 3);
            sign[k] = patch_turn(p, p->t[t].v[k], p->t[t].v[(k + 1) % 3], x);
            if (sign[k] < 0 && (out < 0 || p->t[t].next[out] == NONE)) out = k;
        }
        if (out < 0) break;
        /* Walk; if that runs in circles, try all. */
        if (++steps <= p->count && p->t[t].next[out] != NONE) t = p->t[t].next[out];
        else {
            if (steps <= p->count) steps = p->count + 1;
            if (steps - p->count - 1 >= p->count) return false;
            t = (uint32_t)(steps - p->count - 1);
        }
    }
    p->last = t;
    for (int i = 0; i < 3; ++i)
        if (!sign[i]) {
            if (!sign[(i + 1) % 3] || !sign[(i + 2) % 3]) return false;   /* on a corner */
            split_edge(p, t, i, x);
            return true;
        }
    {
        patch_tri old = p->t[t];
        uint32_t n = (uint32_t)p->count, m = n + 1;
        p->count += 2;
        set_tri(p, t, old.v[0], old.v[1], x);
        set_tri(p, n, old.v[1], old.v[2], x);
        set_tri(p, m, old.v[2], old.v[0], x);
        join(p, t, 0, old.next[0], old.fixed[0]);
        join(p, n, 0, old.next[1], old.fixed[1]);
        join(p, m, 0, old.next[2], old.fixed[2]);
        join(p, t, 1, n, 0);
        join(p, n, 1, m, 0);
        join(p, m, 1, t, 0);
    }
    return true;
}

/* Replace edge i of t by the other diagonal, if the two triangles form a convex shape */
static bool flip(patch *p, uint32_t t, int i)
{
    uint32_t o = p->t[t].next[i], a = p->t[t].v[i], b = p->t[t].v[(i + 1) % 3], c = p->t[t].v[(i + 2) % 3], d;
    patch_tri x = p->t[t], y;
    int j = 0;
    if (o == NONE || x.fixed[i]) return false;
    y = p->t[o];
    while (j < 3 && !(y.v[j] == b && y.v[(j + 1) % 3] == a)) ++j;
    d = y.v[(j + 2) % 3];
    if (patch_turn(p, c, a, d) <= 0 || patch_turn(p, d, b, c) <= 0) return false;
    set_tri(p, t, c, a, d);
    set_tri(p, o, d, b, c);
    join(p, t, 0, x.next[(i + 2) % 3], x.fixed[(i + 2) % 3]);
    join(p, t, 1, y.next[(j + 1) % 3], y.fixed[(j + 1) % 3]);
    join(p, o, 0, y.next[(j + 2) % 3], y.fixed[(j + 2) % 3]);
    join(p, o, 1, x.next[(i + 1) % 3], x.fixed[(i + 1) % 3]);
    join(p, t, 2, o, 0);
    return true;
}

/* Triangle and edge from a to b, either way around; false if there is none */
static bool find_edge(const patch *p, uint32_t a, uint32_t b, uint32_t *t, int *i)
{
    uint32_t start = p->at[a], c = start;
    for (int way = 0; way < 2; ++way) {
        c = start;
        do {
            const patch_tri *x = &p->t[c];
            int k = x->v[0] == a ? 0 : x->v[1] == a ? 1 : 2;
            if (x->v[(k + 1) % 3] == b) { *t = c; *i = k; return true; }
            if (x->v[(k + 2) % 3] == b) { *t = c; *i = (k + 2) % 3; return true; }
            c = x->next[way ? k : (k + 2) % 3];
        } while (c != NONE && c != start);
        if (c == start) return false;
    }
    return false;
}

static void fix_edge(patch *p, uint32_t t, int i) { join(p, t, i, p->t[t].next[i], 1); }

/* Make a to b an edge. No point and no other fixed edge lies in between. */
static int force_edge(patch *p, uint32_t a, uint32_t b)
{
    uint32_t t, start;
    int i;
    size_t head = 0, tail = 0, tries;
    if (find_edge(p, a, b, &t, &i)) { fix_edge(p, t, i); return GEOMLIB_MESH_SUCCESS; }
    /* The triangle at a that b is seen through */
    start = t = p->at[a];
    for (int way = 0, found = 0; !found; ) {
        const patch_tri *x = &p->t[t];
        int k = x->v[0] == a ? 0 : x->v[1] == a ? 1 : 2;
        if (patch_turn(p, a, x->v[(k + 1) % 3], b) > 0 && patch_turn(p, a, x->v[(k + 2) % 3], b) < 0) {
            i = (k + 1) % 3;
            found = 1;
            break;
        }
        t = x->next[way ? k : (k + 2) % 3];
        if (t == start) return GEOMLIB_MESH_ERROR_INVALID;
        if (t == NONE) {
            if (way++) return GEOMLIB_MESH_ERROR_INVALID;
            t = start;
        }
    }
    /* Edges on the way */
    for (;;) {
        uint32_t u = p->t[t].v[i], v = p->t[t].v[(i + 1) % 3], o = p->t[t].next[i], c;
        int j = 0;
        if (p->t[t].fixed[i] || o == NONE) return GEOMLIB_MESH_ERROR_INVALID;
        if (!grow((void **)&p->queue, &p->queue_room, 2 * tail + 2, sizeof(uint32_t))) return GEOMLIB_MESH_ERROR_MEMORY;
        p->queue[2 * tail] = u;
        p->queue[2 * tail++ + 1] = v;
        while (p->t[o].v[j] != v) ++j;
        c = p->t[o].v[(j + 2) % 3];
        if (c == b) break;
        /* u lies on the right of a b, v on the left */
        {
            int side_of = patch_turn(p, a, b, c);
            if (!side_of) return GEOMLIB_MESH_ERROR_INVALID;
            i = (side_of == patch_turn(p, a, b, u)) ? (j + 2) % 3 : (j + 1) % 3;
        }
        t = o;
    }
    tries = 16 + 8 * tail * tail;
    while (head < tail) {
        uint32_t u = p->queue[2 * head], v = p->queue[2 * head + 1], c, d;
        ++head;
        if (!tries--) return GEOMLIB_MESH_ERROR_INVALID;
        if (!find_edge(p, u, v, &t, &i)) return GEOMLIB_MESH_ERROR_INVALID;
        if (flip(p, t, i)) {
            c = p->t[t].v[0]; d = p->t[t].v[2];
            if (c == a || c == b || d == a || d == b || patch_turn(p, a, b, c) * patch_turn(p, a, b, d) > 0) continue;
            u = c;
            v = d;
        }
        if (!grow((void **)&p->queue, &p->queue_room, 2 * tail + 2, sizeof(uint32_t))) return GEOMLIB_MESH_ERROR_MEMORY;
        p->queue[2 * tail] = u;
        p->queue[2 * tail++ + 1] = v;
    }
    if (!find_edge(p, a, b, &t, &i)) return GEOMLIB_MESH_ERROR_INVALID;
    fix_edge(p, t, i);
    return GEOMLIB_MESH_SUCCESS;
}

/* Better shapes where that is clear in floating point; any valid triangulation will do. */
static void improve(patch *p)
{
    for (int round = 0; round < 20; ++round) {
        bool any = false;
        for (uint32_t t = 0; t < p->count; ++t)
            for (int e = 0; e < 3; ++e) {
                uint32_t o = p->t[t].next[e], d = NONE;
                double x[4][3], cosine[2];
                if (o == NONE || o < t || p->t[t].fixed[e]) continue;
                for (int q = 0; q < 3; ++q)
                    if (p->t[o].v[q] != p->t[t].v[e] && p->t[o].v[q] != p->t[t].v[(e + 1) % 3]) d = p->t[o].v[q];
                for (int q = 0; q < 3; ++q) approximate(p->s, p->id[p->t[t].v[(e + q) % 3]], x[q]);
                approximate(p->s, p->id[d], x[3]);
                /* Delaunay: the angles opposite to the edge add up to less than 180 degrees. */
                for (int q = 0; q < 2; ++q) {
                    const double *tip = x[2 + q];
                    double uu = 0, vv = 0, uv = 0;
                    for (int r = 0; r < 3; ++r) {
                        double u = x[0][r] - tip[r], v = x[1][r] - tip[r];
                        uu += u * u; vv += v * v; uv += u * v;
                    }
                    cosine[q] = uu > 0 && vv > 0 ? uv / sqrt(uu * vv) : 1;
                }
                if (cosine[0] + cosine[1] < -1e-9 && flip(p, t, e)) any = true;
            }
        if (!any) break;
    }
}

typedef struct { uint32_t *local, *stamp; size_t room; uint32_t now; } numbering;

static bool numbering_reserve(numbering *n, size_t need)
{
    size_t old = n->room, room = n->room;
    if (need <= old) return true;
    if (!grow((void **)&n->local, &room, need, sizeof(uint32_t))) return false;
    room = old;
    if (!grow((void **)&n->stamp, &room, need, sizeof(uint32_t))) return false;
    memset(n->stamp + old, 0, (room - old) * sizeof(uint32_t));
    n->room = room;
    return true;
}

static bool patch_point(patch *p, numbering *n, uint32_t id, uint32_t *out)
{
    if (!numbering_reserve(n, (size_t)id + 1)) return false;
    *out = n->stamp[id] == n->now ? n->local[id] : NONE;
    if (*out != NONE) return true;
    if (!grow((void **)&p->id, &p->point_room, p->points + 1, sizeof(uint32_t)) ||
        !grow((void **)&p->at, &p->at_room, p->points + 1, sizeof(uint32_t))) return false;
    *out = (uint32_t)p->points;
    p->id[p->points++] = id;
    n->local[id] = *out;
    n->stamp[id] = n->now;
    return true;
}

static uint64_t mix(uint64_t z)
{
    z += 0x9e3779b97f4a7c15u;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9u;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebu;
    return z ^ (z >> 31);
}

static bool begin_cell(scene *s, uint32_t f)
{
    cell *c;
    if (!grow((void **)&s->cells, &s->cell_room, s->cell_count + 1, sizeof(cell))) return false;
    c = &s->cells[s->cell_count++];
    memset(c, 0, sizeof(*c));
    c->face = f;
    c->first = (uint32_t)s->tri_count;
    c->side_first = (uint32_t)s->side_count;
    c->jump[s->faces[f].group] = 1;
    c->same = (uint32_t)s->cell_count - 1;
    return true;
}

static bool cell_tri(scene *s, uint32_t a, uint32_t b, uint32_t c)
{
    if (!grow((void **)&s->tris, &s->tri_room, s->tri_count + 1, sizeof(*s->tris))) return false;
    s->tris[s->tri_count][0] = a; s->tris[s->tri_count][1] = b; s->tris[s->tri_count++][2] = c;
    s->cells[s->cell_count - 1].count++;
    return true;
}

static bool cell_side(scene *s, uint32_t a, uint32_t b)
{
    side *e;
    cell *c = &s->cells[s->cell_count - 1];
    if (!grow((void **)&s->sides, &s->side_room, s->side_count + 1, sizeof(side))) return false;
    e = &s->sides[s->side_count++];
    e->u = a < b ? a : b;
    e->v = a < b ? b : a;
    e->way = a < b ? 1 : -1;
    e->cell = (uint32_t)s->cell_count - 1;
    c->side_count++;
    c->hash += mix((uint64_t)e->u << 32 | e->v);
    return true;
}

/* Divide one face along its lines, and add the cells. */
static int divide(scene *s, patch *p, numbering *n, uint32_t fi, const line *lines, size_t count)
{
    const face *f = &s->faces[fi];
    uint32_t x;
    size_t corner = 0;
    int rc;
    double (*box)[4] = (double (*)[4])malloc((count + 1) * sizeof(*box));
    uint32_t *on = NULL;
    size_t on_room = 0;
    int i = (f->axis + 1) % 3, j = (f->axis + 2) % 3;
    if (!box) return GEOMLIB_MESH_ERROR_MEMORY;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    p->s = s; p->f = f;
    p->points = p->count = 0;
    p->last = 0;
    n->now++;
    for (int k = 0; k < 3; ++k) if (!patch_point(p, n, f->v[k], &x)) goto done;
    for (size_t l = 0; l < count; ++l) {
        double a[3], b[3];
        if (!patch_point(p, n, lines[l].p, &x) || !patch_point(p, n, lines[l].q, &x)) goto done;
        approximate(s, lines[l].p, a); approximate(s, lines[l].q, b);
        box[l][0] = fmin(a[i], b[i]) - 1e-5; box[l][1] = fmax(a[i], b[i]) + 1e-5;
        box[l][2] = fmin(a[j], b[j]) - 1e-5; box[l][3] = fmax(a[j], b[j]) + 1e-5;
    }
    /* Where lines cross each other */
    for (size_t l = 0; l < count; ++l) {
        if (lines[l].p == lines[l].q) continue;
        for (size_t m = l + 1; m < count; ++m) {
            cross_point c;
            uint32_t a = lines[l].p, b = lines[l].q, d = lines[m].p, e = lines[m].q, id;
            if (d == e || box[l][0] > box[m][1] || box[l][1] < box[m][0] || box[l][2] > box[m][3] ||
                box[l][3] < box[m][2]) continue;
            if (a == d || a == e || b == d || b == e) continue;
            if (turn(s, f, a, b, d) * turn(s, f, a, b, e) >= 0 || turn(s, f, d, e, a) * turn(s, f, d, e, b) >= 0) continue;
            c = three_planes(&f->pl, &lines[l].through, &lines[m].through);
            id = add_point(s, &c);
            if (id == NONE || !patch_point(p, n, id, &x)) goto done;
        }
    }
    if (!grow((void **)&p->t, &p->room, 1, sizeof(patch_tri))) goto done;
    p->count = 1;
    set_tri(p, 0, 0, 1, 2);
    for (int k = 0; k < 3; ++k) { p->t[0].next[k] = NONE; p->t[0].fixed[k] = 1; }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (corner = 3; corner < p->points; ++corner) if (!insert_point(p, (uint32_t)corner)) goto done;
    /* Lines, from one point on them to the next */
    for (size_t l = 0; l < count; ++l) {
        size_t hits = 0;
        int axis;
        if (lines[l].p == lines[l].q) continue;
        axis = axis_of_line(s, lines[l].p, lines[l].q);
        for (uint32_t q = 0; q < p->points; ++q) {
            double a[3];
            uint32_t id = p->id[q];
            size_t at;
            if (id != lines[l].p && id != lines[l].q) {
                approximate(s, id, a);
                if (a[i] < box[l][0] || a[i] > box[l][1] || a[j] < box[l][2] || a[j] > box[l][3]) continue;
                if (turn(s, f, lines[l].p, lines[l].q, id)) continue;
                if (compare_ids(s, id, lines[l].p, axis) * compare_ids(s, id, lines[l].q, axis) >= 0) continue;
            }
            if (!grow((void **)&on, &on_room, hits + 1, sizeof(uint32_t))) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            for (at = hits++; at > 0 && compare_ids(s, p->id[on[at - 1]], id, axis) > 0; --at) on[at] = on[at - 1];
            on[at] = q;
        }
        for (size_t h = 0; h + 1 < hits; ++h) {
            rc = force_edge(p, on[h], on[h + 1]);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        }
        rc = GEOMLIB_MESH_ERROR_INVALID;
    }
    improve(p);
    /* Cells */
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t t = 0; t < p->count; ++t) p->t[t].region = NONE;
    if (!grow((void **)&p->queue, &p->queue_room, p->count, sizeof(uint32_t))) goto done;
    for (uint32_t t = 0; t < p->count; ++t) {
        size_t head = 0, tail = 0;
        if (p->t[t].region != NONE) continue;
        if (!begin_cell(s, fi)) goto done;
        p->t[t].region = 0;
        p->queue[tail++] = t;
        while (head < tail) {
            const patch_tri *q = &p->t[p->queue[head++]];
            if (!cell_tri(s, p->id[q->v[0]], p->id[q->v[1]], p->id[q->v[2]])) goto done;
            for (int k = 0; k < 3; ++k) {
                if (q->fixed[k]) {
                    if (!cell_side(s, p->id[q->v[k]], p->id[q->v[(k + 1) % 3]])) goto done;
                } else if (p->t[q->next[k]].region == NONE) {
                    p->t[q->next[k]].region = 0;
                    p->queue[tail++] = q->next[k];
                }
            }
        }
    }
    if (p->points > 3) s->cut_faces++;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(box); free(on);
    return rc;
}

static int cmp_line(const void *pa, const void *pb)
{
    const line *a = (const line *)pa, *b = (const line *)pb;
    if (a->face != b->face) return a->face < b->face ? -1 : 1;
    if (a->p != b->p) return a->p < b->p ? -1 : 1;
    return a->q < b->q ? -1 : a->q > b->q;
}

static int make_cells(scene *s)
{
    patch p;
    numbering n;
    size_t at = 0;
    int rc = GEOMLIB_MESH_SUCCESS;
    memset(&p, 0, sizeof(p));
    memset(&n, 0, sizeof(n));
    /* The same line may come from two faces that meet in it; either way, it is the same. */
    for (size_t i = 0; i < s->line_count; ++i)
        if (s->lines[i].p > s->lines[i].q) { uint32_t t = s->lines[i].p; s->lines[i].p = s->lines[i].q; s->lines[i].q = t; }
    if (s->line_count) qsort(s->lines, s->line_count, sizeof(line), cmp_line);
    {
        size_t k = 0;
        for (size_t i = 0; i < s->line_count; ++i)
            if (!k || cmp_line(&s->lines[k - 1], &s->lines[i])) s->lines[k++] = s->lines[i];
        s->line_count = k;
    }
    for (uint32_t f = 0; f < s->face_count && rc == GEOMLIB_MESH_SUCCESS; ++f) {
        size_t end = at;
        while (end < s->line_count && s->lines[end].face == f) ++end;
        if (end > at) rc = divide(s, &p, &n, f, &s->lines[at], end - at);
        else {
            const uint32_t *v = s->faces[f].v;
            if (!begin_cell(s, f) || !cell_tri(s, v[0], v[1], v[2]) || !cell_side(s, v[0], v[1]) ||
                !cell_side(s, v[1], v[2]) || !cell_side(s, v[2], v[0])) rc = GEOMLIB_MESH_ERROR_MEMORY;
        }
        at = end;
    }
    free(p.id); free(p.at); free(p.t); free(p.queue); free(n.local); free(n.stamp);
    return rc;
}

/* --------------------------------------------------------- spaces between */

static int cmp_side(const void *pa, const void *pb)
{
    const side *a = (const side *)pa, *b = (const side *)pb;
    if (a->u != b->u) return a->u < b->u ? -1 : 1;
    if (a->v != b->v) return a->v < b->v ? -1 : 1;
    if (a->cell != b->cell) return a->cell < b->cell ? -1 : 1;
    return a->way - b->way;
}

typedef struct { uint64_t hash; uint32_t cell; } hashed;

static int cmp_hashed(const void *pa, const void *pb)
{
    const hashed *a = (const hashed *)pa, *b = (const hashed *)pb;
    if (a->hash != b->hash) return a->hash < b->hash ? -1 : 1;
    return a->cell < b->cell ? -1 : a->cell > b->cell;
}

/* Cells with the same outline lie in the same place: join them in the first one. */
static int join_same(scene *s)
{
    hashed *h = (hashed *)malloc((s->cell_count + 1) * sizeof(hashed));
    size_t kept = 0;
    if (!h) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t c = 0; c < s->cell_count; ++c) { h[c].hash = s->cells[c].hash; h[c].cell = (uint32_t)c; }
    if (s->cell_count) qsort(h, s->cell_count, sizeof(hashed), cmp_hashed);
    for (size_t i = 0, j; i < s->cell_count; i = j) {
        for (j = i + 1; j < s->cell_count && h[j].hash == h[i].hash; ++j) {
            cell *a = &s->cells[h[i].cell], *b = &s->cells[h[j].cell];
            const int64_t *n = s->faces[a->face].pl.n, *m = s->faces[b->face].pl.n;
            double d = (double)n[0] * (double)m[0] + (double)n[1] * (double)m[1] + (double)n[2] * (double)m[2];
            if (a->side_count != b->side_count) { free(h); return GEOMLIB_MESH_ERROR_INVALID; }
            b->same = h[i].cell;
            for (int g = 0; g < 2; ++g) a->jump[g] += d > 0 ? b->jump[g] : -b->jump[g];
        }
    }
    free(h);
    for (size_t i = 0; i < s->side_count; ++i)
        if (s->cells[s->sides[i].cell].same == s->sides[i].cell) s->sides[kept++] = s->sides[i];
    s->side_count = kept;
    return GEOMLIB_MESH_SUCCESS;
}

static uint32_t find_root(uint32_t *up, uint32_t i)
{
    while (up[i] != i) i = up[i] = up[up[i]];
    return i;
}

static void unite(uint32_t *up, uint32_t a, uint32_t b)
{
    a = find_root(up, a);
    b = find_root(up, b);
    if (a < b) up[b] = a; else up[a] = b;
}

/* Sign of (a x b) . d for normals of planes that share the line u v, which runs along d */
static int around_edge(const scene *s, const side *a, const side *b)
{
    const int64_t *n = s->faces[s->cells[a->cell].face].pl.n, *m = s->faces[s->cells[b->cell].face].pl.n;
    for (int k = 0; k < 3; ++k) {
        double x = (double)n[(k + 1) % 3] * (double)m[(k + 2) % 3], y = (double)n[(k + 2) % 3] * (double)m[(k + 1) % 3];
        int sign = fabs(x - y) > (fabs(x) + fabs(y)) * 1e-15 ? (x > y ? 1 : -1) : 0;
        if (!sign) { big c = cross_part(n, m, k); sign = big_sign(&c); }
        if (sign) return sign * a->way * b->way * compare_ids(s, a->v, a->u, k);
    }
    return 0;
}

static bool opposite(const scene *s, const side *a, const side *b)
{
    const int64_t *n = s->faces[s->cells[a->cell].face].pl.n, *m = s->faces[s->cells[b->cell].face].pl.n;
    double d = (double)n[0] * (double)m[0] + (double)n[1] * (double)m[1] + (double)n[2] * (double)m[2];
    return d * a->way * b->way < 0;
}

/* Is b before c, going around from a? */
static bool sooner(const scene *s, const side *a, const side *b, const side *c)
{
    int ab = around_edge(s, a, b), ac = around_edge(s, a, c);
    int hb = ab > 0 ? 0 : ab == 0 ? (opposite(s, a, b) ? 1 : -1) : 2;
    int hc = ac > 0 ? 0 : ac == 0 ? (opposite(s, a, c) ? 1 : -1) : 2;
    if (hb != hc) return hb < hc;
    return around_edge(s, b, c) > 0;
}

/* Winding of the two groups at a point far from faces of `part`, from all others. False if the
 * point lies on one of them. */
static bool winding_at(const scene *s, const double p[3], const uint32_t *part, uint32_t own, int32_t w[2])
{
    uint64_t seed = 7;
    for (int attempt = 0; attempt < 50; ++attempt) {
        double t[3] = {p[0] + 0x1p25, 0, 0}, lo[3], hi[3];
        bool again = false;
        t[1] = p[1] + (double)(int64_t)((seed = mix(seed)) % 0x200000u) - 0x100000;
        t[2] = p[2] + (double)(int64_t)((seed = mix(seed)) % 0x200000u) - 0x100000;
        for (int k = 0; k < 3; ++k) { lo[k] = fmin(p[k], t[k]); hi[k] = fmax(p[k], t[k]); }
        w[0] = w[1] = 0;
        for (size_t f = 0; f < s->face_count && !again; ++f) {
            const grid_point *v[3];
            int sign[3], from, to;
            bool out = false;
            if (part[f] == own) continue;
            for (int i = 0; i < 3; ++i) v[i] = &s->vertex[s->faces[f].v[i]];
            for (int k = 0; k < 3 && !out; ++k)
                out = (v[0]->c[k] < lo[k] && v[1]->c[k] < lo[k] && v[2]->c[k] < lo[k]) ||
                      (v[0]->c[k] > hi[k] && v[1]->c[k] > hi[k] && v[2]->c[k] > hi[k]);
            if (out) continue;
            for (int i = 0; i < 3; ++i) {
                const grid_point *a = v[i], *b = v[(i + 1) % 3];
                sign[i] = geomlib_pred_orient3d(p[0], p[1], p[2], t[0], t[1], t[2], a->c[0], a->c[1], a->c[2],
                                                b->c[0], b->c[1], b->c[2]);
            }
            if ((sign[0] > 0 || sign[1] > 0 || sign[2] > 0) && (sign[0] < 0 || sign[1] < 0 || sign[2] < 0)) continue;
            from = geomlib_pred_orient3d(v[0]->c[0], v[0]->c[1], v[0]->c[2], v[1]->c[0], v[1]->c[1], v[1]->c[2],
                                         v[2]->c[0], v[2]->c[1], v[2]->c[2], p[0], p[1], p[2]);
            to = geomlib_pred_orient3d(v[0]->c[0], v[0]->c[1], v[0]->c[2], v[1]->c[0], v[1]->c[1], v[1]->c[2],
                                       v[2]->c[0], v[2]->c[1], v[2]->c[2], t[0], t[1], t[2]);
            if (from && from == to) continue;
            if (!from && to && !(sign[0] && sign[1] && sign[2])) return false;   /* on its border */
            if (!sign[0] || !sign[1] || !sign[2] || !to) { again = true; break; }
            if (!from) return false;
            /* Leaving through a front means it was inside. orient3d > 0 is the side of the normal. */
            w[s->faces[f].group] += to > 0 ? 1 : -1;
        }
        if (!again) return true;
    }
    return false;
}

typedef struct { uint32_t cell; int32_t way; } kept_cell;   /* way -1: turn over */

static bool is_inside(const int32_t w[2], int op)
{
    bool a = w[0] > 0, b = w[1] > 0;
    return op == GEOMLIB_BOOLEAN_UNION ? a || b : op == GEOMLIB_BOOLEAN_INTERSECTION ? a && b : a && !b;
}

/* Spaces: side 2c is the front of cell c and 2c + 1 its back. */
static int sort_out(scene *s, int op, kept_cell *keep, size_t *kept, size_t *open)
{
    size_t n = s->cell_count;
    uint32_t *up = (uint32_t *)malloc((2 * n + 1) * sizeof(uint32_t)), *part = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *face_part = (uint32_t *)malloc((s->face_count + 1) * sizeof(uint32_t));
    uint32_t *queue = (uint32_t *)malloc((2 * n + 1) * sizeof(uint32_t)), *first = NULL, *list = NULL;
    int32_t (*w)[2] = (int32_t (*)[2])calloc(2 * n + 1, sizeof(*w));
    double *volume = (double *)calloc(2 * n + 1, sizeof(double));
    uint8_t *known = (uint8_t *)calloc(2 * n + 1, 1);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *kept = *open = 0;
    first = (uint32_t *)calloc(2 * n + 2, sizeof(uint32_t));
    list = (uint32_t *)malloc((2 * n + 1) * sizeof(uint32_t));
    if (!up || !part || !face_part || !queue || !w || !volume || !known || !first || !list) goto done;
    for (size_t i = 0; i < 2 * n; ++i) up[i] = (uint32_t)i;
    for (size_t i = 0; i < n; ++i) part[i] = (uint32_t)i;
    if (s->side_count) qsort(s->sides, s->side_count, sizeof(side), cmp_side);
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0, j; i < s->side_count; i = j) {
        side *e = &s->sides[i];
        int32_t sum[2] = {0, 0};
        size_t m;
        for (j = i; j < s->side_count && s->sides[j].u == e->u && s->sides[j].v == e->v; ++j) {
            for (int g = 0; g < 2; ++g) sum[g] += s->sides[j].way * s->cells[s->sides[j].cell].jump[g];
            unite(part, e->cell, s->sides[j].cell);
        }
        m = j - i;
        if (sum[0] || sum[1]) { ++*open; continue; }
        for (size_t a = 2; a < m; ++a) {
            side x = e[a];
            size_t b = a;
            for (; b > 1 && sooner(s, &e[0], &x, &e[b - 1]); --b) e[b] = e[b - 1];
            e[b] = x;
        }
        for (size_t a = 0; a < m; ++a) {
            const side *x = &e[a], *y = &e[(a + 1) % m];
            unite(up, 2 * x->cell + (x->way < 0), 2 * y->cell + (y->way > 0));
        }
    }
    if (*open) goto done;
    /* Volumes of spaces tell which one is outside. */
    for (size_t c = 0; c < n; ++c) {
        double v = 0;
        if (s->cells[c].same != c) continue;
        for (uint32_t t = s->cells[c].first; t < s->cells[c].first + s->cells[c].count; ++t) {
            double x[3][3];
            for (int k = 0; k < 3; ++k) approximate(s, s->tris[t][k], x[k]);
            v += x[0][0] * (x[1][1] * x[2][2] - x[1][2] * x[2][1]) + x[0][1] * (x[1][2] * x[2][0] - x[1][0] * x[2][2]) +
                 x[0][2] * (x[1][0] * x[2][1] - x[1][1] * x[2][0]);
        }
        volume[find_root(up, (uint32_t)(2 * c))] -= v;
        volume[find_root(up, (uint32_t)(2 * c + 1))] += v;
    }
    /* Cells at each space */
    for (size_t i = 0; i < 2 * n; ++i) if (s->cells[i / 2].same == i / 2) first[find_root(up, (uint32_t)i) + 1]++;
    for (size_t i = 0; i < 2 * n; ++i) first[i + 1] += first[i];
    for (size_t i = 0; i < 2 * n; ++i) if (s->cells[i / 2].same == i / 2) list[first[find_root(up, (uint32_t)i)]++] = (uint32_t)i;
    for (size_t i = 2 * n; i > 0; --i) first[i] = first[i - 1];
    first[0] = 0;
    for (size_t c = 0; c < n; ++c) face_part[s->cells[c].face] = find_root(part, s->cells[c].same);
    for (size_t c = 0; c < n; ++c) {
        size_t head = 0, tail = 0;
        uint32_t outer = NONE, own = find_root(part, (uint32_t)c);
        int32_t base[2] = {0, 0};
        bool sure = false;
        if (s->cells[c].same != c || own != c) continue;
        /* All spaces of this part, from one of them */
        queue[tail++] = find_root(up, (uint32_t)(2 * c));
        known[queue[0]] = 1;
        while (head < tail) {
            uint32_t r = queue[head++];
            for (uint32_t i = first[r]; i < first[r + 1]; ++i) {
                uint32_t here = list[i], there = find_root(up, here ^ 1u);
                const int32_t *jump = s->cells[here / 2].jump;
                int32_t sign = here & 1 ? -1 : 1, next[2] = {w[r][0] + sign * jump[0], w[r][1] + sign * jump[1]};
                if (!known[there]) {
                    known[there] = 1;
                    memcpy(w[there], next, sizeof(next));
                    queue[tail++] = there;
                } else if (w[there][0] != next[0] || w[there][1] != next[1]) goto done;
            }
        }
        for (size_t i = 0; i < tail; ++i)
            if (outer == NONE || volume[queue[i]] < volume[outer] || (volume[queue[i]] == volume[outer] && queue[i] < outer))
                outer = queue[i];
        /* What other parts are around: from a vertex that lies on none of them, or a face */
        for (size_t i = 0; i < tail && !sure; ++i)
            for (uint32_t q = first[queue[i]]; q < first[queue[i] + 1] && !sure; ++q) {
                const cell *x = &s->cells[list[q] / 2];
                const uint32_t *v = s->faces[x->face].v;
                double at[3], sum[3] = {0, 0, 0};
                if (q - first[queue[i]] > 20) break;
                for (int k = 0; k < 3 && !sure; ++k) {
                    approximate(s, v[k], at);
                    sure = winding_at(s, at, face_part, own, base);
                }
                for (int k = 0; k < 3 && !sure; ++k) {
                    approximate(s, s->tris[x->first][k], at);
                    for (int d = 0; d < 3; ++d) sum[d] += at[d] / 3;
                }
                if (!sure) sure = winding_at(s, sum, face_part, own, base);
            }
        if (!sure) goto done;
        base[0] -= w[outer][0];
        base[1] -= w[outer][1];
        for (size_t i = 0; i < tail; ++i) { w[queue[i]][0] += base[0]; w[queue[i]][1] += base[1]; }
    }
    for (size_t c = 0; c < n; ++c) {
        bool front, back;
        if (s->cells[c].same != c) continue;
        front = is_inside(w[find_root(up, (uint32_t)(2 * c))], op);
        back = is_inside(w[find_root(up, (uint32_t)(2 * c + 1))], op);
        if (front == back) continue;
        keep[*kept].cell = (uint32_t)c;
        keep[(*kept)++].way = back ? 1 : -1;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(up); free(part); free(face_part); free(queue); free(w); free(volume); free(known); free(first); free(list);
    return rc;
}

/* ---------------------------------------------------------- start and end */

typedef struct { int32_t c[3]; uint32_t v; } grid_vertex;

static int cmp_grid(const void *pa, const void *pb)
{
    const grid_vertex *a = (const grid_vertex *)pa, *b = (const grid_vertex *)pb;
    for (int k = 0; k < 3; ++k) if (a->c[k] != b->c[k]) return a->c[k] < b->c[k] ? -1 : 1;
    return a->v < b->v ? -1 : a->v > b->v;
}

typedef struct { float x[3]; uint32_t v; } float_vertex;

static int cmp_float(const void *pa, const void *pb)
{
    const float_vertex *a = (const float_vertex *)pa, *b = (const float_vertex *)pb;
    for (int k = 0; k < 3; ++k) if (a->x[k] != b->x[k]) return a->x[k] < b->x[k] ? -1 : 1;
    return a->v < b->v ? -1 : a->v > b->v;
}

typedef struct { uint32_t key[3], v[3], cell; int32_t way; } out_tri;

static int cmp_tri(const void *pa, const void *pb)
{
    const out_tri *a = (const out_tri *)pa, *b = (const out_tri *)pb;
    for (int k = 0; k < 3; ++k) if (a->key[k] != b->key[k]) return a->key[k] < b->key[k] ? -1 : 1;
    return a->way - b->way;
}

static float cut_coordinate(double origin, double step, double value, int subdivisions)
{
    return (float)(origin + step * (subdivisions ? round(value * subdivisions) / subdivisions : value));
}

static double grid_distance_squared(const scene *s, uint32_t a, uint32_t b)
{
    double x[3], y[3], dist = 0.0;
    approximate(s, a, x);
    approximate(s, b, y);
    for (int j = 0; j < 3; ++j) dist += (x[j] - y[j]) * (x[j] - y[j]);
    return dist;
}

/* Triangles of the result, with points rounded. Those that collapse go, and so do pairs that
 * lie back to back. */
static int write_out(const scene *s, const kept_cell *keep, size_t kept, const geomlib_vec3 *position,
                     const double center[3], double step, int subdivisions, double collapse, geomlib_trimesh *out,
                     uint32_t **tri_cell, uint32_t **vertex_point)
{
    size_t points = s->vertices + s->extra_count, n = 0, used = 0, tris = 0, out_vertices = 0;
    uint32_t *number = (uint32_t *)malloc((points + 1) * sizeof(uint32_t));
    float_vertex *v = (float_vertex *)malloc((points + 1) * sizeof(float_vertex));
    out_tri *t = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(out, 0, sizeof(*out));
    if (tri_cell) *tri_cell = NULL;
    if (vertex_point) *vertex_point = NULL;
    if (!number || !v) goto done;
    memset(number, 0xff, (points + 1) * sizeof(uint32_t));
    for (size_t i = 0; i < kept; ++i) {
        const cell *c = &s->cells[keep[i].cell];
        tris += c->count;
        for (uint32_t q = c->first; q < c->first + c->count; ++q) for (int k = 0; k < 3; ++k) number[s->tris[q][k]] = 0;
    }
    for (size_t i = 0; i < points; ++i) {
        if (number[i] == NONE) continue;
        if (i < s->vertices) { v[n].x[0] = position[i].x; v[n].x[1] = position[i].y; v[n].x[2] = position[i].z; }
        else for (int k = 0; k < 3; ++k) v[n].x[k] = cut_coordinate(center[k], step, s->extra[i - s->vertices].at[k], subdivisions);
        for (int k = 0; k < 3; ++k) v[n].x[k] += 0.0f;
        v[n++].v = (uint32_t)i;
    }
    if (n) qsort(v, n, sizeof(*v), cmp_float);
    for (size_t i = 0; i < n; ++i) {
        bool same = i && v[i].x[0] == v[i - 1].x[0] && v[i].x[1] == v[i - 1].x[1] && v[i].x[2] == v[i - 1].x[2];
        number[v[i].v] = same ? number[v[i - 1].v] : v[i].v;
    }
    /* A sub-grid edge can leave the two incident slivers crossing a third
     * face. Join only edge endpoints, never two original input vertices. */
    if (collapse > 0.0) {
        for (size_t i = 0; i < kept; ++i) {
            const cell *c = &s->cells[keep[i].cell];
            for (uint32_t q = c->first; q < c->first + c->count; ++q) {
                for (int k = 0; k < 3; ++k) {
                    uint32_t a = find_root(number, s->tris[q][k]);
                    uint32_t b = find_root(number, s->tris[q][(k + 1) % 3]);
                    if (a == b || (a < s->vertices && b < s->vertices)) continue;
                    if (grid_distance_squared(s, a, b) <= collapse * collapse) unite(number, a, b);
                }
            }
        }
        /* Reject chains of short edges whose endpoints are far apart. */
        for (size_t i = 0; i < points; ++i) {
            if (number[i] == NONE) continue;
            number[i] = find_root(number, (uint32_t)i);
            if (number[i] != i && grid_distance_squared(s, (uint32_t)i, number[i]) > collapse * collapse) {
                rc = GEOMLIB_MESH_ERROR_DEGENERATE;
                goto done;
            }
        }
    }
    t = (out_tri *)malloc((tris + 1) * sizeof(*t));
    if (!t) goto done;
    tris = 0;
    for (size_t i = 0; i < kept; ++i) {
        const cell *c = &s->cells[keep[i].cell];
        for (uint32_t q = c->first; q < c->first + c->count; ++q) {
            uint32_t a = number[s->tris[q][0]], b = number[s->tris[q][1]], d = number[s->tris[q][2]];
            out_tri *o = &t[tris];
            if (keep[i].way < 0) { uint32_t x = b; b = d; d = x; }
            if (a == b || b == d || d == a) continue;
            while (a > b || a > d) { uint32_t x = a; a = b; b = d; d = x; }
            o->v[0] = a; o->v[1] = b; o->v[2] = d;
            o->way = b < d ? 1 : -1;
            o->cell = keep[i].cell;
            o->key[0] = a; o->key[1] = b < d ? b : d; o->key[2] = b < d ? d : b;
            ++tris;
        }
    }
    if (tris) qsort(t, tris, sizeof(*t), cmp_tri);
    {
        size_t k = 0;
        for (size_t i = 0, j; i < tris; i = j) {
            int32_t sum = 0;
            for (j = i; j < tris && !memcmp(t[j].key, t[i].key, sizeof(t[i].key)); ++j) sum += t[j].way;
            for (size_t q = i; q < j && sum; ++q)
                if ((sum > 0) == (t[q].way > 0)) { out_tri x = t[q]; t[k++] = x; sum -= x.way; }
        }
        tris = k;
    }
    rc = geomlib_trimesh_init(out, n, tris);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (tri_cell && tris) {
        *tri_cell = (uint32_t *)malloc(tris * sizeof(uint32_t));
        if (!*tri_cell) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    }
    memset(number, 0xff, (points + 1) * sizeof(uint32_t));
    for (size_t i = 0; i < tris; ++i) for (int k = 0; k < 3; ++k) number[t[i].v[k]] = 0;
    for (size_t i = 0; i < points; ++i) if (number[i] != NONE) ++out_vertices;
    if (vertex_point && out_vertices) {
        *vertex_point = (uint32_t *)malloc(out_vertices * sizeof(uint32_t));
        if (!*vertex_point) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    }
    for (size_t i = 0; i < points; ++i) {
        if (number[i] == NONE) continue;
        number[i] = (uint32_t)used;
        if (i < s->vertices) out->vertices[used++] = position[i];
        else out->vertices[used++] = geomlib_vec3_create(cut_coordinate(center[0], step, s->extra[i - s->vertices].at[0], subdivisions),
                                                         cut_coordinate(center[1], step, s->extra[i - s->vertices].at[1], subdivisions),
                                                         cut_coordinate(center[2], step, s->extra[i - s->vertices].at[2], subdivisions));
        if (vertex_point) (*vertex_point)[used - 1] = (uint32_t)i;
    }
    if (tri_cell) for (size_t i = 0; i < tris; ++i) (*tri_cell)[i] = t[i].cell;
    for (size_t i = 0; i < tris; ++i) for (int k = 0; k < 3; ++k) out->indices[3 * i + k] = number[t[i].v[k]];
    out->vertex_count = used;
    out->triangle_count = tris;
done:
    free(number); free(v); free(t);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        geomlib_trimesh_free(out);
        memset(out, 0, sizeof(*out));
        if (tri_cell) { free(*tri_cell); *tri_cell = NULL; }
        if (vertex_point) { free(*vertex_point); *vertex_point = NULL; }
    }
    return rc;
}

static bool rounded_result_ok(const geomlib_surface_report *base, const geomlib_surface_report *candidate)
{
    return candidate->parts == base->parts && candidate->open_edges == 0 && candidate->turned_edges == 0 &&
           candidate->crowded_edges <= base->crowded_edges && candidate->pinched_vertices <= base->pinched_vertices &&
           candidate->volume > 0.0 && fabs(candidate->volume - base->volume) <= 1e-7 * base->volume;
}

static int cmp_repair_u32(const void *pa, const void *pb)
{
    uint32_t a = *(const uint32_t *)pa, b = *(const uint32_t *)pb;
    return a < b ? -1 : a > b;
}

typedef struct { uint32_t u, v, f0, f1; } repair_edge;

static int cmp_repair_edge(const void *pa, const void *pb)
{
    const repair_edge *a = (const repair_edge *)pa, *b = (const repair_edge *)pb;
    if (a->u != b->u) return a->u < b->u ? -1 : 1;
    if (a->v != b->v) return a->v < b->v ? -1 : 1;
    return 0;
}

static float vertex_coord(const geomlib_trimesh *m, uint32_t v, int axis)
{
    const geomlib_vec3 *p = &m->vertices[v];
    return axis == 0 ? p->x : axis == 1 ? p->y : p->z;
}

static void set_vertex_coord(geomlib_trimesh *m, uint32_t v, int axis, float x)
{
    geomlib_vec3 *p = &m->vertices[v];
    if (axis == 0) p->x = x;
    else if (axis == 1) p->y = x;
    else p->z = x;
}

static void face_normal_double(const geomlib_trimesh *m, uint32_t f, double n[3])
{
    geomlib_vec3 p0 = m->vertices[m->indices[3 * f]], p1 = m->vertices[m->indices[3 * f + 1]],
                 p2 = m->vertices[m->indices[3 * f + 2]];
    double ax = (double)p1.x - p0.x, ay = (double)p1.y - p0.y, az = (double)p1.z - p0.z;
    double bx = (double)p2.x - p0.x, by = (double)p2.y - p0.y, bz = (double)p2.z - p0.z;
    n[0] = ay * bz - az * by;
    n[1] = az * bx - ax * bz;
    n[2] = ax * by - ay * bx;
}

static bool new_normal_valid(const geomlib_trimesh *m, uint32_t v0, uint32_t v1, uint32_t v2, const double old_n[3])
{
    geomlib_vec3 p0 = m->vertices[v0], p1 = m->vertices[v1], p2 = m->vertices[v2];
    double ax = (double)p1.x - p0.x, ay = (double)p1.y - p0.y, az = (double)p1.z - p0.z;
    double bx = (double)p2.x - p0.x, by = (double)p2.y - p0.y, bz = (double)p2.z - p0.z;
    double nx = ay * bz - az * by, ny = az * bx - ax * bz, nz = ax * by - ay * bx;
    double len2 = nx * nx + ny * ny + nz * nz;
    if (!(len2 > 0.0) || !isfinite(len2)) return false;
    return nx * old_n[0] + ny * old_n[1] + nz * old_n[2] > 0.0;
}

/* Evaluate the current mesh against the baseline gates and the stronger pair bound. */
static int evaluate_rounded(geomlib_trimesh *mesh, const geomlib_surface_report *base, size_t *pairs,
                           size_t *budget, uint32_t reject_f0, uint32_t reject_f1, bool *accepted)
{
    *accepted = false;
    if (!*budget) return GEOMLIB_MESH_SUCCESS;
    --*budget;
    geomlib_self_intersection x;
    int rc = geomlib_detect_self_intersections_checked(mesh, &x);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    bool rejected = false;
    for (size_t i = 0; i < x.pair_count && reject_f0 != NONE; ++i) {
        uint32_t a = x.pairs[i].face0, b = x.pairs[i].face1;
        if ((a == reject_f0 && b == reject_f1) || (a == reject_f1 && b == reject_f0)) { rejected = true; break; }
    }
    size_t count = x.pair_count;
    geomlib_self_intersection_free(&x);
    if (rejected || count >= *pairs) return GEOMLIB_MESH_SUCCESS;
    geomlib_surface_report rep;
    rc = geomlib_report_surface(mesh, false, &rep);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (!rounded_result_ok(base, &rep)) return GEOMLIB_MESH_SUCCESS;
    *pairs = count;
    *accepted = true;
    return GEOMLIB_MESH_SUCCESS;
}

static void repair_rounded_crossings(geomlib_trimesh *mesh, const uint32_t *tri_cell, const uint32_t *vertex_point,
                                     uint32_t input_vertices, const geomlib_surface_report *base, size_t *pairs)
{
    size_t budget = 512;
    /* Pass A: flip internal diagonals of arrangement cells touching crossing faces. */
    while (*pairs > 0 && budget > 0) {
        geomlib_self_intersection x;
        if (geomlib_detect_self_intersections_checked(mesh, &x) != GEOMLIB_MESH_SUCCESS) break;
        if (!x.pair_count) { geomlib_self_intersection_free(&x); *pairs = 0; break; }
        uint32_t *faces = NULL;
        size_t nfaces = 0, faces_room = 0;
        bool oom = false;
        for (size_t pi = 0; pi < x.pair_count && !oom; ++pi) {
            uint32_t pair_faces[2] = {x.pairs[pi].face0, x.pairs[pi].face1};
            for (int k = 0; k < 2; ++k) {
                if (!grow((void **)&faces, &faces_room, nfaces + 1, sizeof(*faces))) { oom = true; break; }
                faces[nfaces++] = pair_faces[k];
            }
        }
        geomlib_self_intersection_free(&x);
        if (oom) { free(faces); break; }
        if (nfaces > 1) qsort(faces, nfaces, sizeof(*faces), cmp_repair_u32);
        size_t unique = 0;
        for (size_t i = 0; i < nfaces; ++i)
            if (!unique || faces[i] != faces[unique - 1]) faces[unique++] = faces[i];
        nfaces = unique;

        geomlib_face_adjacency adj = geomlib_build_face_adjacency(mesh);
        if (!adj.neighbors) { geomlib_face_adjacency_free(&adj); free(faces); break; }
        repair_edge *edges = NULL;
        size_t nedges = 0, edges_room = 0;
        for (size_t fi = 0; fi < nfaces && !oom; ++fi) {
            uint32_t f = faces[fi];
            for (int i = 0; i < 3; ++i) {
                uint32_t g = adj.neighbors[3 * f + (size_t)i];
                if (g == UINT32_MAX || g == f) continue;
                if (tri_cell[f] != tri_cell[g]) {
                    double nf[3], ng[3];
                    face_normal_double(mesh, f, nf);
                    face_normal_double(mesh, g, ng);
                    double lf = nf[0] * nf[0] + nf[1] * nf[1] + nf[2] * nf[2];
                    double lg = ng[0] * ng[0] + ng[1] * ng[1] + ng[2] * ng[2];
                    double dot = nf[0] * ng[0] + nf[1] * ng[1] + nf[2] * ng[2];
                    if (!(lf > 0.0 && lg > 0.0) || dot <= sqrt(lf * lg) * (1.0 - 1e-12)) continue;
                }
                uint32_t p = mesh->indices[3 * f + (size_t)i];
                uint32_t q = mesh->indices[3 * f + (size_t)((i + 1) % 3)];
                repair_edge e;
                e.u = p < q ? p : q;
                e.v = p < q ? q : p;
                e.f0 = f;
                e.f1 = g;
                if (!grow((void **)&edges, &edges_room, nedges + 1, sizeof(*edges))) { oom = true; break; }
                edges[nedges++] = e;
            }
        }
        geomlib_face_adjacency_free(&adj);
        free(faces);
        if (oom) { free(edges); break; }
        if (nedges > 1) qsort(edges, nedges, sizeof(*edges), cmp_repair_edge);
        unique = 0;
        for (size_t i = 0; i < nedges; ++i)
            if (!unique || edges[i].u != edges[unique - 1].u || edges[i].v != edges[unique - 1].v) edges[unique++] = edges[i];
        nedges = unique;

        bool improved = false, failed = false;
        for (size_t ei = 0; ei < nedges && budget > 0 && !improved && !failed; ++ei) {
            uint32_t u = edges[ei].u, v = edges[ei].v, f0 = edges[ei].f0, f1 = edges[ei].f1;
            if (f0 == f1) continue;
            int i0 = -1;
            for (int i = 0; i < 3; ++i) {
                uint32_t p = mesh->indices[3 * f0 + (size_t)i];
                uint32_t q = mesh->indices[3 * f0 + (size_t)((i + 1) % 3)];
                if ((p == u && q == v) || (p == v && q == u)) { i0 = i; break; }
            }
            if (i0 < 0) continue;
            uint32_t a = mesh->indices[3 * f0 + (size_t)i0];
            uint32_t b = mesh->indices[3 * f0 + (size_t)((i0 + 1) % 3)];
            uint32_t c = mesh->indices[3 * f0 + (size_t)((i0 + 2) % 3)];
            int i1 = -1;
            for (int i = 0; i < 3; ++i)
                if (mesh->indices[3 * f1 + (size_t)i] == b && mesh->indices[3 * f1 + (size_t)((i + 1) % 3)] == a) { i1 = i; break; }
            if (i1 < 0) continue;
            uint32_t d = mesh->indices[3 * f1 + (size_t)((i1 + 2) % 3)];
            if (c == d) continue;
            double n0[3], n1[3];
            face_normal_double(mesh, f0, n0);
            face_normal_double(mesh, f1, n1);
            if (!new_normal_valid(mesh, c, a, d, n0) || !new_normal_valid(mesh, d, b, c, n1)) continue;
            uint32_t old[6];
            for (int k = 0; k < 3; ++k) {
                old[k] = mesh->indices[3 * f0 + (size_t)k];
                old[3 + k] = mesh->indices[3 * f1 + (size_t)k];
            }
            mesh->indices[3 * f0] = c; mesh->indices[3 * f0 + 1] = a; mesh->indices[3 * f0 + 2] = d;
            mesh->indices[3 * f1] = d; mesh->indices[3 * f1 + 1] = b; mesh->indices[3 * f1 + 2] = c;
            bool accepted = false;
            int rc = evaluate_rounded(mesh, base, pairs, &budget, f0, f1, &accepted);
            if (rc != GEOMLIB_MESH_SUCCESS) {
                for (int k = 0; k < 3; ++k) {
                    mesh->indices[3 * f0 + (size_t)k] = old[k];
                    mesh->indices[3 * f1 + (size_t)k] = old[3 + k];
                }
                failed = true;
                break;
            }
            if (accepted) { improved = true; break; }
            for (int k = 0; k < 3; ++k) {
                mesh->indices[3 * f0 + (size_t)k] = old[k];
                mesh->indices[3 * f1 + (size_t)k] = old[3 + k];
            }
        }
        free(edges);
        if (failed || !improved) break;
    }
    /* Pass B: nudge generated crossing points by one or two float ULPs. */
    while (*pairs > 0 && budget > 0) {
        geomlib_self_intersection x;
        if (geomlib_detect_self_intersections_checked(mesh, &x) != GEOMLIB_MESH_SUCCESS) break;
        uint32_t *verts = NULL;
        size_t nverts = 0, verts_room = 0;
        bool oom = false;
        for (size_t pi = 0; pi < x.pair_count && !oom; ++pi) {
            uint32_t pair_faces[2] = {x.pairs[pi].face0, x.pairs[pi].face1};
            for (int k = 0; k < 2 && !oom; ++k)
                for (int j = 0; j < 3; ++j) {
                    uint32_t v = mesh->indices[3 * pair_faces[k] + (size_t)j];
                    if (vertex_point[v] < input_vertices) continue;
                    if (!grow((void **)&verts, &verts_room, nverts + 1, sizeof(*verts))) { oom = true; break; }
                    verts[nverts++] = v;
                }
        }
        geomlib_self_intersection_free(&x);
        if (oom) { free(verts); break; }
        if (nverts > 1) qsort(verts, nverts, sizeof(*verts), cmp_repair_u32);
        size_t unique = 0;
        for (size_t i = 0; i < nverts; ++i)
            if (!unique || verts[i] != verts[unique - 1]) verts[unique++] = verts[i];
        nverts = unique;

        bool improved = false, failed = false;
        for (int mag = 1; mag <= 8 && !improved && !failed && budget > 0; ++mag) {
            for (size_t vi = 0; vi < nverts && !improved && !failed && budget > 0; ++vi) {
                uint32_t v = verts[vi];
                for (int axis = 0; axis < 3 && !improved && !failed && budget > 0; ++axis) {
                    float orig = vertex_coord(mesh, v, axis);
                    for (int dir = 0; dir < 2 && !improved && !failed && budget > 0; ++dir) {
                        float cand = orig;
                        float target = dir == 0 ? INFINITY : -INFINITY;
                        for (int s = 0; s < mag; ++s) cand = nextafterf(cand, target);
                        if (!isfinite(cand)) continue;
                        set_vertex_coord(mesh, v, axis, cand);
                        bool accepted = false;
                        int rc = evaluate_rounded(mesh, base, pairs, &budget, NONE, NONE, &accepted);
                        if (rc != GEOMLIB_MESH_SUCCESS) {
                            set_vertex_coord(mesh, v, axis, orig);
                            failed = true;
                            break;
                        }
                        if (accepted) { improved = true; break; }
                        set_vertex_coord(mesh, v, axis, orig);
                    }
                }
            }
        }
        free(verts);
        if (failed || !improved) break;
    }
}

static int cut(const geomlib_trimesh *const mesh[2], int meshes, int op, geomlib_trimesh *out, geomlib_cut_stats *stats)
{
    scene s;
    geomlib_cut_stats local;
    grid_vertex *g = NULL;
    uint32_t *name = NULL;
    geomlib_vec3 *position = NULL;
    kept_cell *keep = NULL;
    uint32_t *tri_cell = NULL, *vertex_point = NULL;
    size_t vertices = 0, faces = 0, n = 0, kept = 0;
    double lo[3] = {INFINITY, INFINITY, INFINITY}, hi[3] = {-INFINITY, -INFINITY, -INFINITY}, center[3], half = 0;
    int rc = GEOMLIB_MESH_ERROR_INVALID, power;
    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    memset(&s, 0, sizeof(s));
    if (!out) return rc;
    memset(out, 0, sizeof(*out));
    for (int i = 0; i < meshes; ++i) {
        const geomlib_trimesh *m = mesh[i];
        if (!m || (m->triangle_count && (!m->vertices || !m->indices))) return rc;
        for (size_t c = 0; c < 3 * m->triangle_count; ++c) if (m->indices[c] >= m->vertex_count) return rc;
        for (size_t v = 0; v < m->vertex_count; ++v) {
            const float x[3] = {m->vertices[v].x, m->vertices[v].y, m->vertices[v].z};
            for (int k = 0; k < 3; ++k) {
                if (!isfinite(x[k])) return rc;
                lo[k] = fmin(lo[k], x[k]);
                hi[k] = fmax(hi[k], x[k]);
            }
        }
        vertices += m->vertex_count;
        faces += m->triangle_count;
    }
    if (vertices >= NONE / 4 || faces >= NONE / 16) return rc;
    if (!faces) return geomlib_trimesh_init(out, 1, 1);
    for (int k = 0; k < 3; ++k) half = fmax(half, 0.5 * (hi[k] - lo[k]));
    if (!(half > 0)) return rc;
    frexp(half, &power);                      /* half < 2^power */
    stats->step = ldexp(1.0, power + 1 - GRID_BITS);
    /* Room for rounding the center to the grid */
    if (half < ldexp(1.0, power) * 0.49) stats->step *= 0.5;
    else if (half / (stats->step * 0.5) + 2 < ldexp(1.0, GRID_BITS)) stats->step *= 0.5;
    for (int k = 0; k < 3; ++k) center[k] = floor(0.5 * (lo[k] + hi[k]) / stats->step) * stats->step;

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    g = (grid_vertex *)malloc((vertices + 1) * sizeof(*g));
    name = (uint32_t *)malloc((vertices + 1) * sizeof(uint32_t));
    position = (geomlib_vec3 *)malloc((vertices + 1) * sizeof(*position));
    s.vertex = (grid_point *)malloc((vertices + 1) * sizeof(grid_point));
    s.faces = (face *)malloc((faces + 1) * sizeof(face));
    if (!g || !name || !position || !s.vertex || !s.faces) goto done;
    for (int i = 0; i < meshes; ++i)
        for (size_t v = 0; v < mesh[i]->vertex_count; ++v, ++n) {
            const float x[3] = {mesh[i]->vertices[v].x, mesh[i]->vertices[v].y, mesh[i]->vertices[v].z};
            for (int k = 0; k < 3; ++k) g[n].c[k] = (int32_t)floor((x[k] - center[k]) / stats->step + 0.5);
            g[n].v = (uint32_t)n;
            position[n] = mesh[i]->vertices[v];
        }
    /* Vertices in one place become one, with the position of the first. Numbers follow the input. */
    qsort(g, n, sizeof(*g), cmp_grid);
    for (size_t i = 0; i < n; ++i) {
        bool same = i && !memcmp(g[i].c, g[i - 1].c, sizeof(g[i].c));
        name[g[i].v] = same ? name[g[i - 1].v] : g[i].v;
        memcpy(s.vertex[g[i].v].c, g[i].c, sizeof(g[i].c));
    }
    s.vertices = (uint32_t)n;
    s.bucket_count = 2 * n + 1;
    s.bucket = (uint32_t *)malloc(s.bucket_count * sizeof(uint32_t));
    if (!s.bucket || !grow((void **)&s.chain, &s.chain_room, n + 1, sizeof(uint32_t))) goto done;
    memset(s.bucket, 0xff, s.bucket_count * sizeof(uint32_t));
    for (size_t v = 0; v < n; ++v) {
        int64_t c[3] = {s.vertex[v].c[0], s.vertex[v].c[1], s.vertex[v].c[2]};
        size_t b;
        if (name[v] != v) continue;
        b = bucket_of(&s, c);
        s.chain[v] = s.bucket[b];
        s.bucket[b] = (uint32_t)v;
    }
    for (size_t i = 0, offset = 0; i < (size_t)meshes; offset += mesh[i++]->vertex_count)
        for (size_t t = 0; t < mesh[i]->triangle_count; ++t) {
            face *f = &s.faces[s.face_count];
            int64_t a[3], b[3];
            for (int k = 0; k < 3; ++k) f->v[k] = name[offset + mesh[i]->indices[3 * t + k]];
            for (int k = 0; k < 3; ++k) {
                a[k] = (int64_t)s.vertex[f->v[1]].c[k] - s.vertex[f->v[0]].c[k];
                b[k] = (int64_t)s.vertex[f->v[2]].c[k] - s.vertex[f->v[0]].c[k];
            }
            f->axis = 0;
            for (int k = 0; k < 3; ++k) {
                f->pl.n[k] = a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3];
                if (llabs(f->pl.n[k]) > llabs(f->pl.n[f->axis])) f->axis = (uint8_t)k;
            }
            f->pl.p = s.vertex[f->v[0]];
            f->group = (uint8_t)i;
            if (f->pl.n[f->axis]) ++s.face_count;
        }
    if ((rc = find_pairs(&s)) != GEOMLIB_MESH_SUCCESS || (rc = make_cells(&s)) != GEOMLIB_MESH_SUCCESS ||
        (rc = join_same(&s)) != GEOMLIB_MESH_SUCCESS) goto done;
    stats->cut_faces = s.cut_faces;
    stats->new_points = s.extra_count;
    keep = (kept_cell *)malloc((s.cell_count + 1) * sizeof(*keep));
    if (!keep) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    rc = sort_out(&s, op, keep, &kept, &stats->open_edges);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = write_out(&s, keep, kept, position, center, stats->step, 0, 0, out, &tri_cell, &vertex_point);
    if (rc == GEOMLIB_MESH_SUCCESS && out->triangle_count) {
        geomlib_self_intersection x;
        rc = geomlib_detect_self_intersections_checked(out, &x);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            geomlib_trimesh_free(out);
            memset(out, 0, sizeof(*out));
            goto done;
        }
        stats->crossing_pairs = x.pair_count;
        geomlib_self_intersection_free(&x);
        size_t best_pairs = stats->crossing_pairs;
        geomlib_surface_report before;
        if (best_pairs) {
            rc = geomlib_report_surface(out, false, &before);
            if (rc != GEOMLIB_MESH_SUCCESS) {
                geomlib_trimesh_free(out);
                memset(out, 0, sizeof(*out));
                goto done;
            }
            /* Try finer to coarser lattice rounding, then short-edge collapse
             * on the original arrangement. Keep the best guarded result. */
            static const struct { int divisions; double collapse; } retries[] = {
                {4, 0}, {2, 0}, {1, 0}, {0, 1}, {0, 4}, {0, 16}
            };
            for (size_t i = 0; best_pairs && s.extra_count && i < sizeof(retries) / sizeof(retries[0]); ++i) {
                geomlib_trimesh trial;
                uint32_t *trial_cell = NULL, *trial_point = NULL;
                geomlib_surface_report after;
                int status = write_out(&s, keep, kept, position, center, stats->step,
                                       retries[i].divisions, retries[i].collapse, &trial, &trial_cell, &trial_point);
                if (status == GEOMLIB_MESH_ERROR_DEGENERATE) continue;
                if (status != GEOMLIB_MESH_SUCCESS) break;
                if (geomlib_report_surface(&trial, true, &after) != GEOMLIB_MESH_SUCCESS) {
                    geomlib_trimesh_free(&trial);
                    free(trial_cell); free(trial_point);
                    break;
                }
                if (rounded_result_ok(&before, &after) &&
                    (after.crossing_pairs == 0 || after.crossing_pairs < best_pairs)) {
                    geomlib_trimesh_free(out);
                    free(tri_cell); free(vertex_point);
                    *out = trial;
                    tri_cell = trial_cell;
                    vertex_point = trial_point;
                    best_pairs = after.crossing_pairs;
                    if (!best_pairs) break;
                } else {
                    geomlib_trimesh_free(&trial);
                    free(trial_cell); free(trial_point);
                }
            }
            if (best_pairs) repair_rounded_crossings(out, tri_cell, vertex_point, s.vertices, &before, &best_pairs);
        }
        stats->crossing_pairs = best_pairs;
    }
done:
    free(g); free(name); free(position); free(keep); free(tri_cell); free(vertex_point);
    free(s.vertex); free(s.extra); free(s.bucket); free(s.chain);
    free(s.faces); free(s.lines); free(s.tris); free(s.sides); free(s.cells);
    return rc;
}

int geomlib_mesh_cut(const geomlib_trimesh *a, const geomlib_trimesh *b, geomlib_boolean_op op,
                     geomlib_trimesh *out, geomlib_cut_stats *stats)
{
    const geomlib_trimesh *mesh[2] = {a, b};
    if (op != GEOMLIB_BOOLEAN_UNION && op != GEOMLIB_BOOLEAN_INTERSECTION && op != GEOMLIB_BOOLEAN_DIFFERENCE)
        return GEOMLIB_MESH_ERROR_INVALID;
    return cut(mesh, 2, op, out, stats);
}

int geomlib_resolve_crossings(const geomlib_trimesh *mesh, geomlib_trimesh *out, geomlib_cut_stats *stats)
{
    const geomlib_trimesh *list[2] = {mesh, NULL};
    return cut(list, 1, GEOMLIB_BOOLEAN_UNION, out, stats);
}

static int require_clear(int rc, geomlib_trimesh *out, const geomlib_cut_stats *stats)
{
    if (rc != GEOMLIB_MESH_SUCCESS || !stats->crossing_pairs) return rc;
    geomlib_trimesh_free(out);
    memset(out, 0, sizeof(*out));
    return GEOMLIB_MESH_ERROR_DEGENERATE;
}

int geomlib_mesh_cut_checked(const geomlib_trimesh *a, const geomlib_trimesh *b, geomlib_boolean_op op,
                             geomlib_trimesh *out, geomlib_cut_stats *stats)
{
    geomlib_cut_stats local;
    if (!stats) stats = &local;
    if (out) memset(out, 0, sizeof(*out));
    int rc = geomlib_mesh_cut(a, b, op, out, stats);
    return require_clear(rc, out, stats);
}

int geomlib_resolve_crossings_checked(const geomlib_trimesh *mesh, geomlib_trimesh *out, geomlib_cut_stats *stats)
{
    geomlib_cut_stats local;
    if (!stats) stats = &local;
    int rc = geomlib_resolve_crossings(mesh, out, stats);
    return require_clear(rc, out, stats);
}
