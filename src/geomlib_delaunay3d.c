/*
 * geomlib - 3D Delaunay tetrahedralization (Bowyer-Watson, exact predicates)
 *
 * Tetrahedra store vertices v[0..3] with orient3d(v0,v1,v2,v3) > 0 and
 * neighbours n[i] across the face opposite v[i]. Ghost tetrahedra have the
 * vertex at infinity (DT_INF) in slot 3; their real face (v0,v1,v2) is a hull
 * face with orient3d(v0,v1,v2,x) < 0 for interior x, i.e. "infinity" sits on
 * the positive side. Bowyer-Watson replaces the vertex opposite each cavity
 * boundary face by the new point in the same slot, which preserves the
 * orientation of both real and ghost tetrahedra. See the header for the
 * degeneracy rule.
 */
#include "geomlib/geomlib_delaunay3d.h"
#include "geomlib/geomlib_predicates.h"
#include "geomlib/geomlib_random.h"
#include "geomlib/geomlib_spatial_sort.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Exact predicates via the shared module (exact for all finite doubles). */
static int xp_orient3d(const geomlib_vec3 *pa, const geomlib_vec3 *pb, const geomlib_vec3 *pc,
                       const geomlib_vec3 *pd)
{
    return geomlib_pred_orient3d(pa->x, pa->y, pa->z, pb->x, pb->y, pb->z,
                                 pc->x, pc->y, pc->z, pd->x, pd->y, pd->z);
}

/* > 0 iff e is strictly inside the circumsphere of positively oriented p[0..3]. */
static int xp_insphere(const geomlib_vec3 *const p[4], const geomlib_vec3 *pe)
{
    return geomlib_pred_insphere(p[0]->x, p[0]->y, p[0]->z, p[1]->x, p[1]->y, p[1]->z,
                                 p[2]->x, p[2]->y, p[2]->z, p[3]->x, p[3]->y, p[3]->z,
                                 pe->x, pe->y, pe->z);
}

#define DT_INF UINT32_MAX

typedef struct dt_tet {
    uint32_t v[4];
    int32_t n[4];
    int32_t mark;   /* 0 free-untested, 1 cavity, 2 not in conflict, -1 dead */
} dt_tet;

typedef struct dt_bnd {
    int32_t tet;
    int slot;
} dt_bnd;

typedef struct dt_edge {
    uint64_t key;
    int32_t tet;
    int slot;
} dt_edge;

typedef struct dt_ctx {
    const geomlib_vec3 *p;
    dt_tet *t;
    size_t count, cap;
    int32_t *free_list;
    size_t free_count, free_cap;
    geomlib_pcg32 rng;
} dt_ctx;

static int dt_orient(const geomlib_vec3 *P, uint32_t a, uint32_t b, uint32_t c, uint32_t d)
{
    return xp_orient3d(&P[a], &P[b], &P[c], &P[d]);
}

static int dt_insphere(const geomlib_vec3 *P, const uint32_t *v, uint32_t e)
{
    const geomlib_vec3 *q[4] = {&P[v[0]], &P[v[1]], &P[v[2]], &P[v[3]]};
    return xp_insphere(q, &P[e]);
}

static int dt_same(const geomlib_vec3 *a, const geomlib_vec3 *b)
{
    return a->x == b->x && a->y == b->y && a->z == b->z;
}

static int dt_collinear(const geomlib_vec3 *a, const geomlib_vec3 *b, const geomlib_vec3 *c)
{
    return geomlib_pred_orient2d(a->x, a->y, b->x, b->y, c->x, c->y) == 0 &&
           geomlib_pred_orient2d(a->y, a->z, b->y, b->z, c->y, c->z) == 0 &&
           geomlib_pred_orient2d(a->z, a->x, b->z, b->x, c->z, c->x) == 0;
}

static int32_t dt_alloc(dt_ctx *c)
{
    if (c->free_count) return c->free_list[--c->free_count];
    if (c->count == c->cap) {
        size_t cap = c->cap ? c->cap * 2 : 256;
        dt_tet *g = (dt_tet *)realloc(c->t, cap * sizeof(*g));
        if (!g) return -1;
        c->t = g;
        c->cap = cap;
    }
    c->t[c->count].mark = 0;
    return (int32_t)c->count++;
}

static int dt_release(dt_ctx *c, int32_t id)
{
    if (c->free_count == c->free_cap) {
        size_t cap = c->free_cap ? c->free_cap * 2 : 256;
        int32_t *g = (int32_t *)realloc(c->free_list, cap * sizeof(*g));
        if (!g) return 0;
        c->free_list = g;
        c->free_cap = cap;
    }
    c->t[id].mark = -1;
    c->free_list[c->free_count++] = id;
    return 1;
}

/* Strict conflict test of point p with tetrahedron id. */
static int dt_conflict(const dt_ctx *c, int32_t id, uint32_t p)
{
    const dt_tet *T = &c->t[id];
    if (T->v[3] != DT_INF) return dt_insphere(c->p, T->v, p) > 0;
    int o = dt_orient(c->p, T->v[0], T->v[1], T->v[2], p);
    if (o != 0) return o > 0;
    /* coplanar with the hull face: inside its circumcircle iff inside the
     * circumsphere of the real tetrahedron sharing that face */
    return dt_insphere(c->p, c->t[T->n[3]].v, p) > 0;
}

/* Orientation of tet id with slot s replaced by p (real tets only). */
static int dt_face_side(const dt_ctx *c, int32_t id, int s, uint32_t p)
{
    uint32_t v[4];
    memcpy(v, c->t[id].v, sizeof(v));
    v[s] = p;
    return dt_orient(c->p, v[0], v[1], v[2], v[3]);
}

/* Stochastic visibility walk. Returns a tet in conflict with p, or -1 when p
 * duplicates an existing vertex (*dup receives that vertex), or -2 on error. */
static int32_t dt_locate(dt_ctx *c, int32_t start, uint32_t p, uint32_t *dup)
{
    int32_t cur = start;
    size_t limit = 64 + 4 * c->count;
    for (size_t step = 0; step < limit; step++) {
        int k = (int)(geomlib_pcg32_next(&c->rng) & 3u);
        int moved = 0;
        for (int i = 0; i < 4; i++) {
            int s = (k + i) & 3;
            if (dt_face_side(c, cur, s, p) < 0) {
                cur = c->t[cur].n[s];
                moved = 1;
                break;
            }
        }
        if (!moved) break;
        if (c->t[cur].v[3] == DT_INF) return cur; /* strictly beyond a hull face */
        if (step + 1 == limit) cur = -3;
    }
    if (cur >= 0) {
        for (int i = 0; i < 4; i++)
            if (dt_same(&c->p[c->t[cur].v[i]], &c->p[p])) { *dup = c->t[cur].v[i]; return -1; }
        if (dt_conflict(c, cur, p)) return cur;
    }
    /* fallback (never expected): exhaustive search */
    for (size_t i = 0; i < c->count; i++) {
        if (c->t[i].mark < 0) continue;
        for (int j = 0; j < 4; j++)
            if (c->t[i].v[j] != DT_INF && dt_same(&c->p[c->t[i].v[j]], &c->p[p])) {
                *dup = c->t[i].v[j];
                return -1;
            }
    }
    for (size_t i = 0; i < c->count; i++)
        if (c->t[i].mark >= 0 && dt_conflict(c, (int32_t)i, p)) return (int32_t)i;
    return -2;
}

static int dt_cmp_edge(const void *a, const void *b)
{
    uint64_t x = ((const dt_edge *)a)->key, y = ((const dt_edge *)b)->key;
    return x < y ? -1 : x > y;
}

void geomlib_delaunay3d_init(geomlib_delaunay3d *dt)
{
    if (dt) memset(dt, 0, sizeof(*dt));
}

void geomlib_delaunay3d_free(geomlib_delaunay3d *dt)
{
    if (!dt) return;
    free(dt->tets);
    free(dt->neighbors);
    free(dt->vertex_of);
    memset(dt, 0, sizeof(*dt));
}

/* BRIO: random shuffle, rounds of doubling size, each round Morton-sorted. */
static int dt_brio(const geomlib_vec3 *points, size_t n, geomlib_pcg32 *rng, uint32_t *order)
{
    for (size_t i = 0; i < n; i++) order[i] = (uint32_t)i;
    for (size_t i = n; i > 1; i--) {
        size_t j = (size_t)(((uint64_t)geomlib_pcg32_next(rng) * (uint64_t)i) >> 32);
        uint32_t t = order[i - 1]; order[i - 1] = order[j]; order[j] = t;
    }
    geomlib_vec3 *sub = (geomlib_vec3 *)malloc(n * sizeof(*sub));
    uint32_t *perm = (uint32_t *)malloc(n * sizeof(*perm));
    uint32_t *tmp = (uint32_t *)malloc(n * sizeof(*tmp));
    if (!sub || !perm || !tmp) { free(sub); free(perm); free(tmp); return 0; }
    size_t end = n;
    while (end > 0) {
        size_t begin = end > 64 ? end / 2 : 0;
        size_t m = end - begin;
        for (size_t i = 0; i < m; i++) sub[i] = points[order[begin + i]];
        if (geomlib_spatial_sort3(sub, m, perm) == GEOMLIB_MESH_SUCCESS) {
            for (size_t i = 0; i < m; i++) tmp[i] = order[begin + perm[i]];
            memcpy(order + begin, tmp, m * sizeof(*tmp));
        }
        end = begin;
    }
    free(sub); free(perm); free(tmp);
    return 1;
}

int geomlib_delaunay3d_build(const geomlib_vec3 *points, size_t count, uint64_t seed,
                             geomlib_delaunay3d *dt)
{
    if (!dt) return GEOMLIB_DELAUNAY3D_ERROR_INVALID;
    geomlib_delaunay3d_free(dt);
    if (!points || count < 4 || count >= (size_t)INT32_MAX / 8)
        return GEOMLIB_DELAUNAY3D_ERROR_INVALID;
    for (size_t i = 0; i < count; i++)
        if (!isfinite(points[i].x) || !isfinite(points[i].y) || !isfinite(points[i].z))
            return GEOMLIB_DELAUNAY3D_ERROR_INVALID;

    int status = GEOMLIB_DELAUNAY3D_ERROR_MEMORY;
    dt_ctx c;
    memset(&c, 0, sizeof(c));
    c.p = points;
    geomlib_pcg32_init(&c.rng, seed, 0x5eedu);
    uint32_t *order = (uint32_t *)malloc(count * sizeof(*order));
    uint32_t *vertex_of = (uint32_t *)malloc(count * sizeof(*vertex_of));
    int32_t *cavity = NULL, *touched = NULL;
    dt_bnd *bnd = NULL;
    dt_edge *edges = NULL;
    int32_t *remap = NULL;
    size_t cav_cap = 0, touch_cap = 0, bnd_cap = 0, edge_cap = 0;
    if (!order || !vertex_of || !dt_brio(points, count, &c.rng, order)) goto done;
    for (size_t i = 0; i < count; i++) vertex_of[i] = UINT32_MAX;

    /* first four affinely independent points in insertion order */
    size_t k0 = 0, k1 = SIZE_MAX, k2 = SIZE_MAX, k3 = SIZE_MAX;
    for (size_t i = 1; i < count && k1 == SIZE_MAX; i++)
        if (!dt_same(&points[order[i]], &points[order[k0]])) k1 = i;
    for (size_t i = 1; k1 != SIZE_MAX && i < count && k2 == SIZE_MAX; i++)
        if (!dt_collinear(&points[order[k0]], &points[order[k1]], &points[order[i]])) k2 = i;
    for (size_t i = 1; k2 != SIZE_MAX && i < count && k3 == SIZE_MAX; i++)
        if (dt_orient(points, order[k0], order[k1], order[k2], order[i]) != 0) k3 = i;
    if (k3 == SIZE_MAX) { status = GEOMLIB_DELAUNAY3D_ERROR_DEGENERATE; goto done; }

    int32_t last;
    {
        uint32_t a = order[k0], b = order[k1], d = order[k2], e = order[k3];
        if (dt_orient(points, a, b, d, e) < 0) { uint32_t t = a; a = b; b = t; }
        uint32_t v[4] = {a, b, d, e};
        int32_t real = dt_alloc(&c), g[4];
        if (real < 0) goto done;
        memcpy(c.t[real].v, v, sizeof(v));
        for (int i = 0; i < 4; i++) {
            g[i] = dt_alloc(&c);
            if (g[i] < 0) goto done;
        }
        for (int i = 0; i < 4; i++) {
            /* face opposite v[i]: replacing v[i] by an outside point flips the
             * sign, so swap two face vertices; then INF goes to slot 3 */
            uint32_t f[4];
            memcpy(f, v, sizeof(f));
            f[i] = DT_INF;
            int x = (i + 1) & 3, y = (i + 2) & 3;
            uint32_t t = f[x]; f[x] = f[y]; f[y] = t;
            /* move INF (slot i) to slot 3 with an even permutation: cyclic shift
             * of three slots including i and 3 when i != 3 */
            if (i != 3) {
                int o = 0;
                while (o == i || o == 3) o++;
                /* rotate (i -> 3 -> o -> i): f'[3]=f[i], f'[o]=f[3], f'[i]=f[o] */
                uint32_t fi = f[i], f3 = f[3], fo = f[o];
                f[3] = fi; f[o] = f3; f[i] = fo;
            }
            memcpy(c.t[g[i]].v, f, sizeof(f));
            c.t[real].n[i] = g[i];
        }
        /* ghost adjacency: ghost slot 3 faces the real tet; ghost-ghost by
         * matching shared (real vertex pair + INF) faces */
        for (int i = 0; i < 4; i++) {
            dt_tet *G = &c.t[g[i]];
            G->n[3] = real;
            for (int s = 0; s < 3; s++) {
                /* face opposite s has the two other real vertices + INF; the
                 * missing real vertex of the original tet is v[i], so the
                 * neighbour is the ghost of the face opposite G->v[s] */
                for (int j = 0; j < 4; j++)
                    if (v[j] == G->v[s]) G->n[s] = g[j];
            }
        }
        vertex_of[a] = a; vertex_of[b] = b; vertex_of[d] = d; vertex_of[e] = e;
        last = real;
    }

    for (size_t oi = 0; oi < count; oi++) {
        uint32_t p = order[oi];
        if (vertex_of[p] != UINT32_MAX) continue;
        uint32_t dup = 0;
        int32_t start = dt_locate(&c, last, p, &dup);
        if (start == -1) { vertex_of[p] = dup; continue; }
        if (start < 0) { status = GEOMLIB_DELAUNAY3D_ERROR_INTERNAL; goto done; }
        size_t nc = 0, nt = 0, nb = 0;
#define DT_PUSH(arr, n, cap, val, type)                                       \
        do {                                                                  \
            if (n == cap) {                                                   \
                size_t nc2 = cap ? cap * 2 : 64;                              \
                type *gg = (type *)realloc(arr, nc2 * sizeof(type));          \
                if (!gg) goto done;                                           \
                arr = gg; cap = nc2;                                          \
            }                                                                 \
            arr[n++] = val;                                                   \
        } while (0)
        c.t[start].mark = 1;
        DT_PUSH(cavity, nc, cav_cap, start, int32_t);
        DT_PUSH(touched, nt, touch_cap, start, int32_t);
        for (size_t q = 0; q < nc; q++) {
            int32_t id = cavity[q];
            for (int s = 0; s < 4; s++) {
                int32_t u = c.t[id].n[s];
                if (c.t[u].mark == 0) {
                    DT_PUSH(touched, nt, touch_cap, u, int32_t);
                    if (dt_conflict(&c, u, p)) {
                        c.t[u].mark = 1;
                        DT_PUSH(cavity, nc, cav_cap, u, int32_t);
                    } else {
                        c.t[u].mark = 2;
                    }
                }
                if (c.t[u].mark == 2) {
                    dt_bnd bb;
                    bb.tet = id;
                    bb.slot = s;
                    DT_PUSH(bnd, nb, bnd_cap, bb, dt_bnd);
                }
            }
        }
        /* create the new tetrahedra */
        size_t ne = 0;
        for (size_t q = 0; q < nb; q++) {
            int32_t nid = dt_alloc(&c);
            if (nid < 0) goto done;
            dt_tet *O = &c.t[bnd[q].tet];
            dt_tet *N = &c.t[nid];
            int s = bnd[q].slot;
            memcpy(N->v, O->v, sizeof(N->v));
            N->v[s] = p;
            N->mark = 3;
            N->n[0] = N->n[1] = N->n[2] = N->n[3] = -1;
            int32_t out = O->n[s];
            N->n[s] = out;
            for (int j = 0; j < 4; j++)
                if (c.t[out].n[j] == bnd[q].tet) c.t[out].n[j] = nid;
            if (N->v[3] != DT_INF) last = nid;
            for (int j = 0; j < 4; j++) {
                if (j == s) continue;
                uint32_t e[2];
                int m = 0;
                for (int r = 0; r < 4; r++)
                    if (r != j && r != s) e[m++] = N->v[r];
                uint32_t lo = e[0] < e[1] ? e[0] : e[1], hi = e[0] < e[1] ? e[1] : e[0];
                dt_edge ed;
                ed.key = ((uint64_t)lo << 32) | hi;
                ed.tet = nid;
                ed.slot = j;
                DT_PUSH(edges, ne, edge_cap, ed, dt_edge);
            }
        }
        qsort(edges, ne, sizeof(*edges), dt_cmp_edge);
        if (ne % 2) { status = GEOMLIB_DELAUNAY3D_ERROR_INTERNAL; goto done; }
        for (size_t q = 0; q < ne; q += 2) {
            if (edges[q].key != edges[q + 1].key) { status = GEOMLIB_DELAUNAY3D_ERROR_INTERNAL; goto done; }
            c.t[edges[q].tet].n[edges[q].slot] = edges[q + 1].tet;
            c.t[edges[q + 1].tet].n[edges[q + 1].slot] = edges[q].tet;
        }
        for (size_t q = 0; q < nt; q++)
            if (c.t[touched[q]].mark == 2) c.t[touched[q]].mark = 0;
        for (size_t q = 0; q < nc; q++)
            if (!dt_release(&c, cavity[q])) goto done;
        for (size_t q = 0; q < ne; q++) c.t[edges[q].tet].mark = 0;
        vertex_of[p] = p;
#undef DT_PUSH
    }

    /* compact real tetrahedra */
    remap = (int32_t *)malloc((c.count ? c.count : 1) * sizeof(*remap));
    if (!remap) goto done;
    size_t nreal = 0;
    for (size_t i = 0; i < c.count; i++)
        remap[i] = (c.t[i].mark >= 0 && c.t[i].v[3] != DT_INF) ? (int32_t)nreal++ : -1;
    dt->tets = (uint32_t *)malloc(4 * nreal * sizeof(uint32_t));
    dt->neighbors = (int32_t *)malloc(4 * nreal * sizeof(int32_t));
    if (!dt->tets || !dt->neighbors) goto done;
    for (size_t i = 0; i < c.count; i++) {
        if (remap[i] < 0) continue;
        for (int j = 0; j < 4; j++) {
            dt->tets[4 * (size_t)remap[i] + j] = c.t[i].v[j];
            dt->neighbors[4 * (size_t)remap[i] + j] = remap[c.t[i].n[j]];
        }
    }
    dt->tet_count = nreal;
    dt->vertex_of = vertex_of;
    vertex_of = NULL;
    dt->point_count = count;
    status = GEOMLIB_DELAUNAY3D_SUCCESS;

done:
    if (status != GEOMLIB_DELAUNAY3D_SUCCESS) geomlib_delaunay3d_free(dt);
    free(order); free(vertex_of); free(cavity); free(touched); free(bnd); free(edges);
    free(remap); free(c.t); free(c.free_list);
    return status;
}
