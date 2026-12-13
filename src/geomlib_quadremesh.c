/*
 * geomlib - Quad remeshing by triangle pairing (see geomlib_quadremesh.h)
 *
 * Clean-room implementation of the indirect triangle-to-quad conversion
 * described in Botsch et al., "Polygon Mesh Processing" (2010), combined with
 * a maximum-cardinality matching on the triangle dual graph in the spirit of
 * Remacle et al., "Blossom-Quad" (2012). No code from CGAL, libigl, Geogram or
 * QuadriFlow is used; those projects appear only as black-box baselines in
 * tools/quad_compare.
 *
 * Pipeline:
 *   1. optional isotropic pre-remesh (edge split + collapse + quality flips),
 *   2. consistent orientation and topology cleanup,
 *   3. triangle dual graph with a geometric merge cost,
 *   4. greedy matching, augmenting-path refinement and a bounded 2-opt pass,
 *   5. quad emission plus tangential/planarity relaxation projected onto the
 *      input surface,
 *   6. optional conforming linear Catmull-Clark split for all-quad output.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_quadremesh.h"

#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_cross_field.h"
#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_quality.h"
#include "geomlib/geomlib_quality_flip.h"
#include "geomlib/geomlib_remesh_collapse.h"
#include "geomlib/geomlib_remesh_split.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_topology.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define QM_INVALID UINT32_MAX

/* ============================================================================
 * Small utilities
 * ============================================================================ */

static float qm_clampf(float x, float lo, float hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

static int qm_copy_trimesh(const geomlib_trimesh *in, geomlib_trimesh *out)
{
    memset(out, 0, sizeof(*out));
    if (in->vertex_count > 0) {
        out->vertices = (geomlib_vec3 *)malloc(in->vertex_count * sizeof(geomlib_vec3));
        if (!out->vertices) return GEOMLIB_MESH_ERROR_MEMORY;
        memcpy(out->vertices, in->vertices, in->vertex_count * sizeof(geomlib_vec3));
        out->vertex_count = in->vertex_count;
        out->vertex_capacity = in->vertex_count;
    }
    if (in->triangle_count > 0) {
        out->indices = (uint32_t *)malloc(in->triangle_count * 3 * sizeof(uint32_t));
        if (!out->indices) {
            free(out->vertices);
            memset(out, 0, sizeof(*out));
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        memcpy(out->indices, in->indices,
               in->triangle_count * 3 * sizeof(uint32_t));
        out->triangle_count = in->triangle_count;
        out->triangle_capacity = in->triangle_count;
    }
    return GEOMLIB_MESH_SUCCESS;
}

static float qm_angle_deg(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    geomlib_vec3 v1 = geomlib_vec3_sub(a, b);
    geomlib_vec3 v2 = geomlib_vec3_sub(c, b);
    float l1 = geomlib_vec3_length(v1);
    float l2 = geomlib_vec3_length(v2);
    float d;
    if (!(l1 > 1e-12f) || !(l2 > 1e-12f)) return 0.0f;
    d = geomlib_vec3_dot(v1, v2) / (l1 * l2);
    d = qm_clampf(d, -1.0f, 1.0f);
    return acosf(d) * (float)(180.0 / M_PI);
}

static float qm_sin_angle(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    geomlib_vec3 v1 = geomlib_vec3_sub(a, b);
    geomlib_vec3 v2 = geomlib_vec3_sub(c, b);
    float l1 = geomlib_vec3_length(v1);
    float l2 = geomlib_vec3_length(v2);
    geomlib_vec3 cr;
    if (!(l1 > 1e-12f) || !(l2 > 1e-12f)) return 0.0f;
    cr = geomlib_vec3_cross(v1, v2);
    return qm_clampf(geomlib_vec3_length(cr) / (l1 * l2), 0.0f, 1.0f);
}

static bool qm_finite_vec(geomlib_vec3 v)
{
    return isfinite(v.x) && isfinite(v.y) && isfinite(v.z);
}

/* ============================================================================
 * Edge adjacency of a triangle mesh
 * ============================================================================ */

typedef struct qm_corner {
    uint32_t a, b;    /* undirected endpoints, a <= b */
    uint32_t face;
} qm_corner;

static int qm_cmp_corner(const void *pa, const void *pb)
{
    const qm_corner *x = (const qm_corner *)pa;
    const qm_corner *y = (const qm_corner *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    if (x->face != y->face) return x->face < y->face ? -1 : 1;
    return 0;
}

/* In-place introsort (median-of-3 quicksort, heapsort past the depth limit,
 * insertion sort for small runs): glibc qsort allocates a full-size temporary
 * array for large inputs, which is significant against the memory budget.
 * Both comparators are total orders, so stability is not needed. */
#define QM_SORT(name, type, cmp)                                                      \
    static void name##_sift(type *a, size_t n, size_t i)                              \
    {                                                                                \
        for (;;) {                                                                   \
            size_t l = 2 * i + 1, r = l + 1, m = i;                                   \
            type t;                                                                  \
            if (l < n && cmp(&a[l], &a[m]) > 0) m = l;                                \
            if (r < n && cmp(&a[r], &a[m]) > 0) m = r;                                \
            if (m == i) return;                                                      \
            t = a[i]; a[i] = a[m]; a[m] = t;                                          \
            i = m;                                                                   \
        }                                                                            \
    }                                                                                \
    static void name##_heap(type *a, size_t n)                                        \
    {                                                                                \
        size_t i;                                                                    \
        if (n < 2) return;                                                           \
        for (i = n / 2; i-- > 0;) name##_sift(a, n, i);                               \
        for (i = n; i-- > 1;) {                                                       \
            type t = a[0]; a[0] = a[i]; a[i] = t;                                     \
            name##_sift(a, i, 0);                                                     \
        }                                                                            \
    }                                                                                \
    static void name##_ins(type *a, size_t n)                                         \
    {                                                                                \
        size_t i, j;                                                                 \
        for (i = 1; i < n; ++i) {                                                     \
            type t = a[i];                                                           \
            for (j = i; j > 0 && cmp(&a[j - 1], &t) > 0; --j) a[j] = a[j - 1];        \
            a[j] = t;                                                                \
        }                                                                            \
    }                                                                                \
    static void name##_intro(type *a, size_t n, int depth)                            \
    {                                                                                \
        while (n > 16) {                                                             \
            size_t i, j, mid = n / 2;                                                 \
            type pivot;                                                              \
            if (depth-- == 0) { name##_heap(a, n); return; }                          \
            if (cmp(&a[mid], &a[0]) < 0) { type t = a[mid]; a[mid] = a[0]; a[0] = t; }\
            if (cmp(&a[n - 1], &a[0]) < 0) { type t = a[n - 1]; a[n - 1] = a[0]; a[0] = t; }\
            if (cmp(&a[n - 1], &a[mid]) < 0) { type t = a[n - 1]; a[n - 1] = a[mid]; a[mid] = t; }\
            /* Median to n-2; a[0] and a[n-1] are sentinels. */                       \
            { type t = a[mid]; a[mid] = a[n - 2]; a[n - 2] = t; }                      \
            pivot = a[n - 2];                                                        \
            i = 0;                                                                   \
            j = n - 2;                                                               \
            for (;;) {                                                               \
                while (cmp(&a[++i], &pivot) < 0) {}                                   \
                while (cmp(&pivot, &a[--j]) < 0) {}                                   \
                if (i >= j) break;                                                    \
                { type t = a[i]; a[i] = a[j]; a[j] = t; }                             \
            }                                                                        \
            { type t = a[i]; a[i] = a[n - 2]; a[n - 2] = t; }                          \
            name##_intro(a, i, depth);                                                \
            a += i + 1;                                                              \
            n -= i + 1;                                                              \
        }                                                                            \
        name##_ins(a, n);                                                            \
    }                                                                                \
    static void name(type *a, size_t n)                                               \
    {                                                                                \
        size_t m = n;                                                                \
        int depth = 0;                                                               \
        while (m > 1) { m >>= 1; ++depth; }                                           \
        name##_intro(a, n, 2 * depth);                                                \
    }

QM_SORT(qm_sort_corners, qm_corner, qm_cmp_corner)

typedef struct qm_edge {
    uint32_t v0, v1;
    uint32_t f0, f1;  /* adjacent faces; f1 == QM_INVALID at the boundary,
                        f0 == QM_INVALID for non-manifold edges */
} qm_edge;

typedef struct qm_edgeset {
    qm_edge *edges;
    size_t count;
    size_t boundary_edges;
    size_t nonmanifold_edges;
} qm_edgeset;

static void qm_edgeset_free(qm_edgeset *set)
{
    if (!set) return;
    free(set->edges);
    memset(set, 0, sizeof(*set));
}

/* Build unique undirected edges with their incident faces. Edges with more
 * than two incident faces keep f0/f1 invalid and are excluded from pairing. */
static int qm_build_edges(const geomlib_trimesh *m, qm_edgeset *out)
{
    size_t T = m->triangle_count;
    size_t nc = T * 3;
    qm_corner *corners;
    qm_edge *edges;
    size_t i, n = 0;

    memset(out, 0, sizeof(*out));
    if (nc == 0) return GEOMLIB_MESH_SUCCESS;

    corners = (qm_corner *)malloc(nc * sizeof(qm_corner));
    if (!corners) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < T; ++i) {
        size_t k;
        for (k = 0; k < 3; ++k) {
            uint32_t a = m->indices[i * 3 + k];
            uint32_t b = m->indices[i * 3 + (k + 1) % 3];
            qm_corner *c = &corners[i * 3 + k];
            c->a = a < b ? a : b;
            c->b = a < b ? b : a;
            c->face = (uint32_t)i;
        }
    }
    qm_sort_corners(corners, nc);

    /* Count unique edges first so the edge array is allocated exactly. */
    for (i = 0; i < nc; ) {
        size_t j = i + 1;
        while (j < nc && corners[j].a == corners[i].a && corners[j].b == corners[i].b) ++j;
        ++n;
        i = j;
    }
    edges = (qm_edge *)malloc((n ? n : 1) * sizeof(qm_edge));
    if (!edges) {
        free(corners);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    n = 0;
    i = 0;
    while (i < nc) {
        size_t j = i + 1;
        qm_edge *e = &edges[n];
        while (j < nc && corners[j].a == corners[i].a &&
               corners[j].b == corners[i].b)
            ++j;
        e->v0 = corners[i].a;
        e->v1 = corners[i].b;
        e->f0 = QM_INVALID;
        e->f1 = QM_INVALID;
        if (j - i == 1) {
            e->f0 = corners[i].face;
            out->boundary_edges++;
        } else if (j - i == 2 && corners[i].face != corners[i + 1].face) {
            e->f0 = corners[i].face;
            e->f1 = corners[i + 1].face;
        } else {
            out->nonmanifold_edges++;
        }
        ++n;
        i = j;
    }

    free(corners);
    out->edges = edges;
    out->count = n;
    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Quad evaluation
 * ============================================================================ */

typedef struct qm_quad_eval {
    uint32_t q[4];
    float dihedral;
    float min_angle;
    float max_angle;
    float mean_angle_dev;
    float min_jacobian;
    float planarity;
    float planarity_ratio;
    float aspect;
    float mean_edge;
} qm_quad_eval;

static bool qm_has_directed_edge(const geomlib_trimesh *m, uint32_t t,
                                 uint32_t a, uint32_t b)
{
    size_t k;
    for (k = 0; k < 3; ++k) {
        uint32_t x = m->indices[t * 3 + k];
        uint32_t y = m->indices[t * 3 + (k + 1) % 3];
        if (x == a && y == b) return true;
    }
    return false;
}

static bool qm_opposite_vertex(const geomlib_trimesh *m, uint32_t t,
                               uint32_t a, uint32_t b, uint32_t *out)
{
    size_t k;
    for (k = 0; k < 3; ++k) {
        uint32_t v = m->indices[t * 3 + k];
        if (v != a && v != b) {
            *out = v;
            return true;
        }
    }
    return false;
}

/* Evaluate the candidate quad formed by the two triangles sharing {a,b}.
 * Returns false when the geometry is degenerate or the pair is unacceptable. */
static bool qm_eval_pair(const geomlib_trimesh *m,
                         uint32_t t0, uint32_t t1, uint32_t a, uint32_t b,
                         const geomlib_quadremesh_params *p,
                         qm_quad_eval *ev, float *cost)
{
    uint32_t o0, o1;
    geomlib_vec3 n0, n1, pts[4];
    float dot, dihedral;
    float minang = 180.0f, maxang = 0.0f, devsum = 0.0f, minjac = 1.0f;
    float lengths[4];
    float maxlen = 0.0f, minlen = FLT_MAX, sumlen = 0.0f;
    geomlib_vec3 centroid = {0.0f, 0.0f, 0.0f};
    geomlib_vec3 normal = {0.0f, 0.0f, 0.0f};
    float planarity = 0.0f;
    size_t k;

    if (t0 == t1) return false;
    if (!qm_opposite_vertex(m, t0, a, b, &o0)) return false;
    if (!qm_opposite_vertex(m, t1, a, b, &o1)) return false;
    if (o0 == o1) return false;

    /* Order the quad so that its boundary follows the orientation of t0. */
    if (qm_has_directed_edge(m, t0, a, b)) {
        ev->q[0] = o0; ev->q[1] = a; ev->q[2] = o1; ev->q[3] = b;
    } else {
        ev->q[0] = o0; ev->q[1] = b; ev->q[2] = o1; ev->q[3] = a;
    }

    n0 = geomlib_trimesh_triangle_normal(m, t0);
    n1 = geomlib_trimesh_triangle_normal(m, t1);
    if (!qm_finite_vec(n0) || !qm_finite_vec(n1)) return false;
    dot = qm_clampf(geomlib_vec3_dot(n0, n1), -1.0f, 1.0f);
    dihedral = acosf(dot) * (float)(180.0 / M_PI);
    if (dihedral > p->max_dihedral) return false;
    if (p->preserve_features && dihedral > p->feature_angle) return false;

    for (k = 0; k < 4; ++k) pts[k] = m->vertices[ev->q[k]];
    if (!qm_finite_vec(pts[0]) || !qm_finite_vec(pts[1]) ||
        !qm_finite_vec(pts[2]) || !qm_finite_vec(pts[3]))
        return false;

    for (k = 0; k < 4; ++k) {
        float ang = qm_angle_deg(pts[(k + 3) % 4], pts[k], pts[(k + 1) % 4]);
        if (ang < minang) minang = ang;
        if (ang > maxang) maxang = ang;
        devsum += fabsf(ang - 90.0f);
        minjac = fminf(minjac, qm_sin_angle(pts[(k + 3) % 4], pts[k],
                                            pts[(k + 1) % 4]));
    }
    if (minang < p->min_quad_angle || maxang > p->max_quad_angle) return false;
    if (!(minjac > 1e-4f)) return false;

    for (k = 0; k < 4; ++k) {
        uint32_t i0 = ev->q[k], i1 = ev->q[(k + 1) % 4];
        lengths[k] = geomlib_vec3_length(
            geomlib_vec3_sub(m->vertices[i1], m->vertices[i0]));
        if (lengths[k] > maxlen) maxlen = lengths[k];
        if (lengths[k] < minlen) minlen = lengths[k];
        sumlen += lengths[k];
    }
    if (!(minlen > 1e-12f)) return false;

    /* Newell best-fit plane. */
    for (k = 0; k < 4; ++k) {
        geomlib_vec3 u = pts[k];
        geomlib_vec3 v = pts[(k + 1) % 4];
        normal.x += (u.y - v.y) * (u.z + v.z);
        normal.y += (u.z - v.z) * (u.x + v.x);
        normal.z += (u.x - v.x) * (u.y + v.y);
        centroid = geomlib_vec3_add(centroid, pts[k]);
    }
    centroid = geomlib_vec3_mul(centroid, 0.25f);
    if (geomlib_vec3_length(normal) > 1e-12f) {
        normal = geomlib_vec3_normalize(normal);
        for (k = 0; k < 4; ++k) {
            float d = fabsf(geomlib_vec3_dot(
                geomlib_vec3_sub(pts[k], centroid), normal));
            if (d > planarity) planarity = d;
        }
    }

    ev->dihedral = dihedral;
    ev->min_angle = minang;
    ev->max_angle = maxang;
    ev->mean_angle_dev = devsum * 0.25f;
    ev->min_jacobian = minjac;
    ev->planarity = planarity;
    ev->planarity_ratio = planarity / sumlen * 4.0f;
    ev->aspect = maxlen / minlen;
    ev->mean_edge = sumlen * 0.25f;

    if (cost) {
        float dih_norm = (p->max_dihedral > 1e-6f)
                             ? dihedral / p->max_dihedral : 0.0f;
        *cost = 1.0f * dih_norm +
                2.0f * (1.0f - minjac) +
                4.0f * ev->planarity_ratio +
                0.5f * (ev->mean_angle_dev / 90.0f) +
                0.25f * (ev->aspect > 1.0f ? logf(ev->aspect) : 0.0f);
        if (!isfinite(*cost)) return false;
    }
    return true;
}

/* ============================================================================
 * Triangle matching
 * ============================================================================ */

typedef struct qm_cand {
    uint32_t f0, f1;
    float cost;
} qm_cand;

/* Shared edge of two adjacent triangles, in the original candidate order
 * (a < b). */
static void qm_pair_edge(const geomlib_trimesh *m, uint32_t f0, uint32_t f1,
                         uint32_t *a, uint32_t *b)
{
    uint32_t lo = UINT32_MAX, hi = UINT32_MAX;
    size_t i, j;
    for (i = 0; i < 3; ++i) {
        uint32_t v = m->indices[3 * f0 + i];
        for (j = 0; j < 3; ++j)
            if (m->indices[3 * f1 + j] == v) {
                if (lo == UINT32_MAX) lo = v;
                else hi = v;
            }
    }
    *a = lo < hi ? lo : hi;
    *b = lo < hi ? hi : lo;
}

static int qm_cmp_cand(const void *pa, const void *pb)
{
    const qm_cand *x = (const qm_cand *)pa;
    const qm_cand *y = (const qm_cand *)pb;
    if (x->cost < y->cost) return -1;
    if (x->cost > y->cost) return 1;
    if (x->f0 != y->f0) return x->f0 < y->f0 ? -1 : 1;
    if (x->f1 != y->f1) return x->f1 < y->f1 ? -1 : 1;
    return 0;
}

QM_SORT(qm_sort_cands, qm_cand, qm_cmp_cand)

typedef struct qm_graph {
    uint32_t *adj_cand;  /* candidate index for each adjacency slot */
    size_t *off;         /* T + 1 offsets into adj_cand */
} qm_graph;

static void qm_graph_free(qm_graph *g)
{
    if (!g) return;
    free(g->adj_cand);
    free(g->off);
    memset(g, 0, sizeof(*g));
}

static int qm_graph_build(qm_graph *g, size_t T, const qm_cand *cands, size_t M)
{
    size_t i;
    memset(g, 0, sizeof(*g));
    g->off = (size_t *)calloc(T + 1, sizeof(size_t));
    g->adj_cand = (uint32_t *)malloc((M ? 2 * M : 1) * sizeof(uint32_t));
    if (!g->off || !g->adj_cand) {
        qm_graph_free(g);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < M; ++i) {
        g->off[cands[i].f0 + 1]++;
        g->off[cands[i].f1 + 1]++;
    }
    for (i = 1; i <= T; ++i) g->off[i] += g->off[i - 1];
    {
        size_t *fill = (size_t *)calloc(T, sizeof(size_t));
        if (!fill) {
            qm_graph_free(g);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0; i < M; ++i) {
            size_t p = g->off[cands[i].f0] + fill[cands[i].f0]++;
            g->adj_cand[p] = (uint32_t)i;
            p = g->off[cands[i].f1] + fill[cands[i].f1]++;
            g->adj_cand[p] = (uint32_t)i;
        }
        free(fill);
    }
    return GEOMLIB_MESH_SUCCESS;
}

typedef struct qm_match {
    uint32_t *match;       /* partner face, or QM_INVALID */
    uint32_t *match_cand;  /* candidate index for a matched pair */
    size_t pairs;
} qm_match;

static void qm_match_edge(qm_match *mt, uint32_t a, uint32_t b, uint32_t cand)
{
    mt->match[a] = b;
    mt->match[b] = a;
    mt->match_cand[a] = cand;
    mt->match_cand[b] = cand;
    mt->pairs++;
}

/* Greedy pass over candidates sorted by ascending cost. */
static void qm_match_greedy(qm_match *mt, const qm_cand *cands, size_t M)
{
    size_t i;
    for (i = 0; i < M; ++i) {
        uint32_t a = cands[i].f0, b = cands[i].f1;
        if (mt->match[a] != QM_INVALID || mt->match[b] != QM_INVALID) continue;
        qm_match_edge(mt, a, b, (uint32_t)i);
    }
}

/* BFS augmenting path on the dual graph. Without blossom contraction this is
 * not guaranteed to find every augmenting path, but it never reduces the
 * matching size and is exact on bipartite dual graphs (regular quad meshes). */
static uint32_t qm_cand_other(const qm_cand *c, uint32_t f)
{
    return c->f0 == f ? c->f1 : c->f0;
}

static bool qm_try_augment(qm_match *mt, const qm_graph *g, const qm_cand *cands, uint32_t root,
                           uint32_t *parent, uint32_t *parent_cand,
                           uint32_t *queue, uint8_t *seen)
{
    size_t head = 0, tail = 0;
    uint32_t w;
    seen[root] = 1;
    parent[root] = QM_INVALID;
    queue[tail++] = root;

    while (head < tail) {
        uint32_t u = queue[head++];
        size_t j;
        for (j = g->off[u]; j < g->off[u + 1]; ++j) {
            {
                uint32_t ci = g->adj_cand[j];
                w = qm_cand_other(&cands[ci], u);
                if (seen[w]) continue;
                seen[w] = 1;
                parent[w] = u;
                parent_cand[w] = ci;
            }
            if (mt->match[w] == QM_INVALID) {
                /* Augment along the alternating path. */
                while (w != QM_INVALID) {
                    uint32_t u2 = parent[w];
                    uint32_t next;
                    if (u2 == QM_INVALID) break;
                    next = mt->match[u2];
                    qm_match_edge(mt, u2, w, parent_cand[w]);
                    w = next;
                }
                return true;
            }
            {
                uint32_t mw = mt->match[w];
                if (!seen[mw]) {
                    seen[mw] = 1;
                    parent[mw] = w;
                    queue[tail++] = mw;
                    /* parent_cand[mw] is unused: the matched edge keeps its
                     * original candidate index. */
                }
            }
        }
    }
    return false;
}

static int qm_refine_matching(qm_match *mt, const qm_graph *g, const qm_cand *cands, size_t T,
                              size_t rounds)
{
    uint32_t *parent = (uint32_t *)malloc(T * sizeof(uint32_t));
    uint32_t *parent_cand = (uint32_t *)malloc(T * sizeof(uint32_t));
    uint32_t *queue = (uint32_t *)malloc(T * sizeof(uint32_t));
    uint8_t *seen = (uint8_t *)malloc(T);
    size_t round;
    if (!parent || !parent_cand || !queue || !seen) {
        free(parent); free(parent_cand); free(queue); free(seen);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (round = 0; round < rounds; ++round) {
        size_t i;
        bool changed = false;
        for (i = 0; i < T; ++i) {
            if (mt->match[i] != QM_INVALID) continue;
            memset(seen, 0, T);
            if (qm_try_augment(mt, g, cands, (uint32_t)i, parent, parent_cand,
                               queue, seen)) {
                changed = true;
            }
        }
        if (!changed) break;
    }
    free(parent); free(parent_cand); free(queue); free(seen);
    return GEOMLIB_MESH_SUCCESS;
}

/* Bounded 2-opt: swap two matched pairs when both cross pairs are candidates
 * and the total cost decreases. Preserves cardinality. */
/* Cost of the candidate joining faces a and b, found through the matching
 * graph (the graph is undirected, so one adjacency list is enough). */
static bool qm_pair_cost(const qm_graph *g, const qm_cand *cands, uint32_t a, uint32_t b,
                         float *cost)
{
    size_t j;
    if (a > b) { uint32_t t = a; a = b; b = t; }
    for (j = g->off[a]; j < g->off[a + 1]; ++j) {
        const qm_cand *ci = &cands[g->adj_cand[j]];
        if (qm_cand_other(ci, a) == b) {
            if (cost) *cost = ci->cost;
            return true;
        }
    }
    return false;
}

static void qm_match_two_opt(qm_match *mt, const qm_cand *cands, size_t M,
                             const qm_graph *g, size_t T, int passes)
{
    int pass;
    (void)M;
    for (pass = 0; pass < passes; ++pass) {
        bool improved = false;
        uint32_t a;
        for (a = 0; a < T; ++a) {
            uint32_t b, j;
            float cab;
            if (mt->match[a] == QM_INVALID || mt->match[a] < a) continue;
            b = mt->match[a];
            if (!qm_pair_cost(g, cands, a, b, &cab)) continue;
            for (j = g->off[a]; j < g->off[a + 1]; ++j) {
                uint32_t c = qm_cand_other(&cands[g->adj_cand[j]], a);
                uint32_t d;
                float cac, cbd, cad, cbc;
                if (c == b) continue;
                d = mt->match[c];
                if (d == QM_INVALID || d == a || d == b) continue;
                if (!qm_pair_cost(g, cands, a, c, &cac)) continue;
                {
                    float ccd;
                    if (!qm_pair_cost(g, cands, c, d, &ccd)) continue;
                    /* Option 1: (a,c) + (b,d). */
                    if (qm_pair_cost(g, cands, b, d, &cbd) &&
                        cac + cbd + 1e-6f < cab + ccd) {
                        mt->match[a] = c; mt->match[c] = a;
                        mt->match[b] = d; mt->match[d] = b;
                        improved = true;
                        goto next_pair;
                    }
                    /* Option 2: (a,d) + (b,c). */
                    if (qm_pair_cost(g, cands, a, d, &cad) &&
                        qm_pair_cost(g, cands, b, c, &cbc) &&
                        cad + cbc + 1e-6f < cab + ccd) {
                        mt->match[a] = d; mt->match[d] = a;
                        mt->match[b] = c; mt->match[c] = b;
                        improved = true;
                        goto next_pair;
                    }
                }
            }
next_pair:
            ;
        }
        if (!improved) break;
    }
}

/* ============================================================================
 * Relaxation
 * ============================================================================ */

static void qm_project_vertex(geomlib_vec3 *v, const geomlib_accel *acc)
{
    geomlib_vec3 closest;
    float dist;
    if (!acc) return;
    if (geomlib_accel_closest_point(acc, *v, &closest, &dist, NULL) &&
        qm_finite_vec(closest)) {
        *v = closest;
    }
}

/* Laplacian relaxation followed by best-fit-plane projection of quads. */
static void qm_relax(geomlib_quadmesh *qm, const uint8_t *locked,
                     int laplacian_iters, int planarize_iters,
                     const geomlib_accel *acc)
{
    size_t V = qm->vertex_count;
    size_t F = qm->quad_count + qm->triangle_count;
    size_t edges = 0, i, f;
    uint32_t *ring = NULL;
    size_t *off = NULL;
    geomlib_vec3 *tmp = NULL;
    size_t *fill = NULL;

    if (V == 0 || F == 0) return;
    if (laplacian_iters <= 0 && planarize_iters <= 0) return;
    if (laplacian_iters > 50) laplacian_iters = 50;
    if (planarize_iters > 50) planarize_iters = 50;

    /* Collect unique edges (max 4 per quad, 3 per triangle). */
    {
        size_t maxe = qm->quad_count * 4 + qm->triangle_count * 3;
        size_t *degree = (size_t *)calloc(V ? V : 1, sizeof(size_t));
        qm_corner *cs = (qm_corner *)malloc((maxe ? maxe : 1) * sizeof(qm_corner));
        if (!degree || !cs) {
            free(degree); free(cs);
            return;
        }
        {
            size_t n = 0;
            for (f = 0; f < qm->quad_count; ++f) {
                for (i = 0; i < 4; ++i) {
                    uint32_t a = qm->quads[f * 4 + i];
                    uint32_t b = qm->quads[f * 4 + (i + 1) % 4];
                    cs[n].a = a < b ? a : b;
                    cs[n].b = a < b ? b : a;
                    cs[n].face = 0;
                    ++n;
                }
            }
            for (f = 0; f < qm->triangle_count; ++f) {
                for (i = 0; i < 3; ++i) {
                    uint32_t a = qm->triangles[f * 3 + i];
                    uint32_t b = qm->triangles[f * 3 + (i + 1) % 3];
                    cs[n].a = a < b ? a : b;
                    cs[n].b = a < b ? b : a;
                    cs[n].face = 1;
                    ++n;
                }
            }
            qm_sort_corners(cs, n);
            {
                size_t k = 0;
                while (k < n) {
                    size_t j = k + 1;
                    while (j < n && cs[j].a == cs[k].a && cs[j].b == cs[k].b)
                        ++j;
                    degree[cs[k].a]++;
                    degree[cs[k].b]++;
                    ++edges;
                    k = j;
                }
            }
            off = (size_t *)calloc(V + 1, sizeof(size_t));
            ring = (uint32_t *)malloc((edges ? 2 * edges : 1) * sizeof(uint32_t));
            fill = (size_t *)calloc(V ? V : 1, sizeof(size_t));
            if (!off || !ring || !fill) {
                free(degree); free(cs);
                free(off); free(ring); free(fill);
                return;
            }
            for (i = 0; i < V; ++i) off[i + 1] = off[i] + degree[i];
            /* Re-walk the sorted edges to fill the ring. */
            {
                size_t k = 0;
                while (k < n) {
                    size_t j = k + 1;
                    while (j < n && cs[j].a == cs[k].a && cs[j].b == cs[k].b)
                        ++j;
                    {
                        size_t pa = off[cs[k].a] + fill[cs[k].a]++;
                        size_t pb = off[cs[k].b] + fill[cs[k].b]++;
                        ring[pa] = cs[k].b;
                        ring[pb] = cs[k].a;
                    }
                    k = j;
                }
            }
        }
        free(degree); free(cs);
    }

    tmp = (geomlib_vec3 *)malloc((V ? V : 1) * sizeof(geomlib_vec3));
    if (!tmp) {
        free(off); free(ring); free(fill);
        return;
    }

    /* Tangential Laplacian smoothing. */
    {
        int it;
        for (it = 0; it < laplacian_iters; ++it) {
            memcpy(tmp, qm->vertices, V * sizeof(geomlib_vec3));
            for (i = 0; i < V; ++i) {
                size_t j;
                size_t n = off[i + 1] - off[i];
                geomlib_vec3 avg = {0, 0, 0};
                if (locked && locked[i]) continue;
                if (n == 0) continue;
                for (j = off[i]; j < off[i + 1]; ++j)
                    avg = geomlib_vec3_add(avg, qm->vertices[ring[j]]);
                avg = geomlib_vec3_mul(avg, 1.0f / (float)n);
                tmp[i] = geomlib_vec3_lerp(qm->vertices[i], avg, 0.5f);
            }
            memcpy(qm->vertices, tmp, V * sizeof(geomlib_vec3));
            if (acc) {
                for (i = 0; i < V; ++i) {
                    if (locked && locked[i]) continue;
                    qm_project_vertex(&qm->vertices[i], acc);
                }
            }
        }
    }

    /* Planarity: pull corners toward their incident quad's best-fit plane. */
    {
        int it;
        for (it = 0; it < planarize_iters; ++it) {
            bool any = false;
            memcpy(tmp, qm->vertices, V * sizeof(geomlib_vec3));
            for (f = 0; f < qm->quad_count; ++f) {
                geomlib_vec3 p[4], n = {0, 0, 0}, c = {0, 0, 0};
                uint32_t k;
                for (k = 0; k < 4; ++k) {
                    p[k] = qm->vertices[qm->quads[f * 4 + k]];
                    c = geomlib_vec3_add(c, p[k]);
                }
                c = geomlib_vec3_mul(c, 0.25f);
                for (k = 0; k < 4; ++k) {
                    geomlib_vec3 u = p[k], v = p[(k + 1) % 4];
                    n.x += (u.y - v.y) * (u.z + v.z);
                    n.y += (u.z - v.z) * (u.x + v.x);
                    n.z += (u.x - v.x) * (u.y + v.y);
                }
                if (!(geomlib_vec3_length(n) > 1e-12f)) continue;
                n = geomlib_vec3_normalize(n);
                for (k = 0; k < 4; ++k) {
                    uint32_t idx = qm->quads[f * 4 + k];
                    float d;
                    geomlib_vec3 target;
                    if (locked && locked[idx]) continue;
                    d = geomlib_vec3_dot(geomlib_vec3_sub(tmp[idx], c), n);
                    target = geomlib_vec3_sub(tmp[idx], geomlib_vec3_mul(n, d));
                    tmp[idx] = geomlib_vec3_lerp(tmp[idx], target, 0.5f);
                    any = true;
                }
            }
            memcpy(qm->vertices, tmp, V * sizeof(geomlib_vec3));
            if (!any) break;
            if (acc) {
                for (i = 0; i < V; ++i) {
                    if (locked && locked[i]) continue;
                    qm_project_vertex(&qm->vertices[i], acc);
                }
            }
        }
    }

    free(tmp);
    free(off); free(ring); free(fill);
}

/* ============================================================================
 * Public API: quadmesh helpers
 * ============================================================================ */

void geomlib_quadmesh_free(geomlib_quadmesh *m)
{
    if (!m) return;
    free(m->vertices);
    free(m->quads);
    free(m->triangles);
    memset(m, 0, sizeof(*m));
}

static bool qm_valid_face(const uint32_t *idx, size_t n, size_t vertex_count)
{
    size_t i, j;
    for (i = 0; i < n; ++i) {
        if (idx[i] >= vertex_count) return false;
        for (j = i + 1; j < n; ++j)
            if (idx[i] == idx[j]) return false;
    }
    return true;
}

static float qm_tri_shape(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    geomlib_quality_thresholds th = geomlib_quality_thresholds_default();
    geomlib_triangle_quality q;
    th.min_area_threshold = 1e-14f;
    q = geomlib_compute_triangle_quality(a, b, c, &th);
    return q.shape_measure;
}

static float qm_tri_min_angle(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    float a0 = qm_angle_deg(b, a, c);
    float a1 = qm_angle_deg(a, b, c);
    float a2 = qm_angle_deg(a, c, b);
    return fminf(a0, fminf(a1, a2));
}

static float qm_tri_max_angle(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    float a0 = qm_angle_deg(b, a, c);
    float a1 = qm_angle_deg(a, b, c);
    float a2 = qm_angle_deg(a, c, b);
    return fmaxf(a0, fmaxf(a1, a2));
}

static float qm_tri_aspect(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    float l0 = geomlib_vec3_length(geomlib_vec3_sub(a, b));
    float l1 = geomlib_vec3_length(geomlib_vec3_sub(b, c));
    float l2 = geomlib_vec3_length(geomlib_vec3_sub(c, a));
    float lo = fminf(l0, fminf(l1, l2));
    float hi = fmaxf(l0, fmaxf(l1, l2));
    return (lo > 1e-12f) ? hi / lo : FLT_MAX;
}

static float qm_quad_planarity(const geomlib_vec3 *p, geomlib_vec3 *normal_out)
{
    geomlib_vec3 n = {0, 0, 0}, c = {0, 0, 0};
    float err = 0.0f;
    size_t k;
    for (k = 0; k < 4; ++k) {
        geomlib_vec3 u = p[k], v = p[(k + 1) % 4];
        n.x += (u.y - v.y) * (u.z + v.z);
        n.y += (u.z - v.z) * (u.x + v.x);
        n.z += (u.x - v.x) * (u.y + v.y);
        c = geomlib_vec3_add(c, p[k]);
    }
    c = geomlib_vec3_mul(c, 0.25f);
    if (!(geomlib_vec3_length(n) > 1e-12f)) {
        if (normal_out) *normal_out = geomlib_vec3_create(0, 0, 0);
        return 0.0f;
    }
    n = geomlib_vec3_normalize(n);
    for (k = 0; k < 4; ++k) {
        float d = fabsf(geomlib_vec3_dot(geomlib_vec3_sub(p[k], c), n));
        if (d > err) err = d;
    }
    if (normal_out) *normal_out = n;
    return err;
}

int geomlib_quadmesh_compute_stats(const geomlib_quadmesh *m,
                                   geomlib_quadmesh_stats *stats)
{
    size_t F, maxe = 0, i, f;
    uint32_t *dedge = NULL; /* 2 per directed edge: a,b interleaved */
    size_t *valence = NULL;
    uint8_t *boundary = NULL;
    size_t edge_count = 0;
    size_t nonmanifold = 0, boundary_edges = 0;
    bool oriented = true;
    float min_jac = FLT_MAX, sum_jac = 0.0f;
    size_t jac_n = 0;
    float min_ang = FLT_MAX, max_ang = -FLT_MAX, angle_dev_sum = 0.0f;
    size_t angle_n = 0;
    float max_plan = 0.0f, sum_plan = 0.0f;
    size_t plan_n = 0;
    float min_aspect = FLT_MAX, max_aspect = -FLT_MAX;

    if (!m || !stats) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->vertex_count > 0 && !m->vertices) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->quad_count > 0 && !m->quads) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->triangle_count > 0 && !m->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    memset(stats, 0, sizeof(*stats));
    stats->vertex_count = m->vertex_count;
    stats->quad_count = m->quad_count;
    stats->triangle_count = m->triangle_count;
    F = m->quad_count + m->triangle_count;

    for (f = 0; f < m->quad_count; ++f)
        if (!qm_valid_face(&m->quads[f * 4], 4, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < m->triangle_count; ++f)
        if (!qm_valid_face(&m->triangles[f * 3], 3, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;

    maxe = m->quad_count * 4 + m->triangle_count * 3;
    if (maxe > 0) {
        dedge = (uint32_t *)malloc(maxe * 2 * sizeof(uint32_t));
        valence = (size_t *)calloc(m->vertex_count ? m->vertex_count : 1,
                                   sizeof(size_t));
        boundary = (uint8_t *)calloc(m->vertex_count ? m->vertex_count : 1, 1);
        if (!dedge || !valence || !boundary) {
            free(dedge); free(valence); free(boundary);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        {
            size_t n = 0;
            for (f = 0; f < m->quad_count; ++f)
                for (i = 0; i < 4; ++i) {
                    dedge[n * 2 + 0] = m->quads[f * 4 + i];
                    dedge[n * 2 + 1] = m->quads[f * 4 + (i + 1) % 4];
                    ++n;
                }
            for (f = 0; f < m->triangle_count; ++f)
                for (i = 0; i < 3; ++i) {
                    dedge[n * 2 + 0] = m->triangles[f * 3 + i];
                    dedge[n * 2 + 1] = m->triangles[f * 3 + (i + 1) % 3];
                    ++n;
                }
            /* Sort directed edges by undirected key, then direction. */
            {
                qm_corner *cs = (qm_corner *)malloc(n * sizeof(qm_corner));
                if (!cs) {
                    free(dedge); free(valence); free(boundary);
                    return GEOMLIB_MESH_ERROR_MEMORY;
                }
                for (i = 0; i < n; ++i) {
                    uint32_t a = dedge[i * 2 + 0], b = dedge[i * 2 + 1];
                    cs[i].a = a < b ? a : b;
                    cs[i].b = a < b ? b : a;
                    cs[i].face = (a < b) ? 1u : 2u; /* 1 = forward, 2 = back */
                }
                qm_sort_corners(cs, n);
                i = 0;
                while (i < n) {
                    size_t j = i + 1;
                    size_t fwd = (cs[i].face == 1) ? 1 : 0;
                    size_t bwd = (cs[i].face == 2) ? 1 : 0;
                    while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
                        if (cs[j].face == 1) fwd++;
                        else bwd++;
                        ++j;
                    }
                    edge_count++;
                    valence[cs[i].a]++;
                    valence[cs[i].b]++;
                    if (j - i == 1) {
                        boundary_edges++;
                        boundary[cs[i].a] = 1;
                        boundary[cs[i].b] = 1;
                    } else if (j - i > 2) {
                        nonmanifold++;
                    }
                    if (!(fwd == 1 && bwd == 1) && j - i != 1)
                        oriented = false;
                    i = j;
                }
                free(cs);
            }
        }
        free(dedge);
    }

    stats->edge_count = edge_count;
    stats->boundary_edges = boundary_edges;
    stats->nonmanifold_edges = nonmanifold;
    stats->is_manifold = (nonmanifold == 0) ? 1 : 0;
    stats->is_oriented = (oriented && m->quad_count + m->triangle_count > 0) ? 1 : 0;
    stats->euler_characteristic =
        (int)m->vertex_count - (int)edge_count + (int)F;
    stats->all_quad_ratio = F ? (float)m->quad_count / (float)F : 0.0f;

    /* Quality. */
    for (f = 0; f < m->quad_count; ++f) {
        geomlib_vec3 p[4], n;
        float plan;
        for (i = 0; i < 4; ++i) p[i] = m->vertices[m->quads[f * 4 + i]];
        plan = qm_quad_planarity(p, &n);
        max_plan = fmaxf(max_plan, plan);
        sum_plan += plan;
        plan_n++;
        {
            float q0 = qm_tri_shape(p[0], p[1], p[2]);
            float q1 = qm_tri_shape(p[0], p[2], p[3]);
            float jac = fminf(q0, q1);
            min_jac = fminf(min_jac, jac);
            sum_jac += jac;
            jac_n++;
            min_aspect = fminf(min_aspect,
                               fminf(qm_tri_aspect(p[0], p[1], p[2]),
                                     qm_tri_aspect(p[0], p[2], p[3])));
            max_aspect = fmaxf(max_aspect,
                               fmaxf(qm_tri_aspect(p[0], p[1], p[2]),
                                     qm_tri_aspect(p[0], p[2], p[3])));
        }
        for (i = 0; i < 4; ++i) {
            float ang = qm_angle_deg(p[(i + 3) % 4], p[i], p[(i + 1) % 4]);
            min_ang = fminf(min_ang, ang);
            max_ang = fmaxf(max_ang, ang);
            angle_dev_sum += fabsf(ang - 90.0f);
            angle_n++;
        }
    }
    for (f = 0; f < m->triangle_count; ++f) {
        geomlib_vec3 p[3];
        for (i = 0; i < 3; ++i) p[i] = m->vertices[m->triangles[f * 3 + i]];
        {
            float jac = qm_tri_shape(p[0], p[1], p[2]);
            min_jac = fminf(min_jac, jac);
            sum_jac += jac;
            jac_n++;
        }
        min_ang = fminf(min_ang, qm_tri_min_angle(p[0], p[1], p[2]));
        max_ang = fmaxf(max_ang, qm_tri_max_angle(p[0], p[1], p[2]));
        min_aspect = fminf(min_aspect, qm_tri_aspect(p[0], p[1], p[2]));
        max_aspect = fmaxf(max_aspect, qm_tri_aspect(p[0], p[1], p[2]));
    }
    stats->min_scaled_jacobian = (jac_n ? min_jac : 0.0f);
    stats->mean_scaled_jacobian = (jac_n ? sum_jac / (float)jac_n : 0.0f);
    stats->min_angle = (angle_n ? min_ang : 0.0f);
    stats->max_angle = (angle_n ? max_ang : 0.0f);
    stats->mean_angle_deviation = (angle_n ? angle_dev_sum / (float)angle_n : 0.0f);
    stats->max_planarity_error = (plan_n ? max_plan : 0.0f);
    stats->mean_planarity_error = (plan_n ? sum_plan / (float)plan_n : 0.0f);
    stats->min_aspect_ratio = (F ? min_aspect : 0.0f);
    stats->max_aspect_ratio = (F ? max_aspect : 0.0f);

    /* Valence histogram and irregular interior vertices. */
    if (valence) {
        stats->irregular_vertices = 0;
        for (i = 0; i < m->vertex_count; ++i) {
            size_t v = valence[i];
            stats->valence_histogram[v < 15 ? v : 15]++;
            if (!boundary[i] && v != 4) stats->irregular_vertices++;
        }
    }
    free(valence);
    free(boundary);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_quadmesh_validate(const geomlib_quadmesh *m,
                              geomlib_quadmesh_stats *stats)
{
    geomlib_quadmesh_stats local;
    int rc = geomlib_quadmesh_compute_stats(m, &local);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (stats) *stats = local;
    if (local.quad_count + local.triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (!local.is_manifold) return GEOMLIB_MESH_ERROR_INVALID;
    if (!local.is_oriented) return GEOMLIB_MESH_ERROR_INVALID;
    if (!(local.min_scaled_jacobian > 1e-6f))
        return GEOMLIB_MESH_ERROR_DEGENERATE;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_quadmesh_to_trimesh(const geomlib_quadmesh *m,
                                geomlib_trimesh *out)
{
    size_t tri_total;
    size_t q, i;
    int rc;
    if (!m || !out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (m->vertex_count > 0 && !m->vertices) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->quad_count > 0 && !m->quads) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->triangle_count > 0 && !m->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (q = 0; q < m->quad_count; ++q)
        if (!qm_valid_face(&m->quads[q * 4], 4, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (q = 0; q < m->triangle_count; ++q)
        if (!qm_valid_face(&m->triangles[q * 3], 3, m->vertex_count))
            return GEOMLIB_MESH_ERROR_INVALID;
    tri_total = m->quad_count * 2 + m->triangle_count;
    rc = geomlib_trimesh_init(out, m->vertex_count ? m->vertex_count : 1,
                              tri_total ? tri_total : 1);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < m->vertex_count; ++i)
        geomlib_trimesh_add_vertex(out, m->vertices[i], NULL, NULL);
    for (q = 0; q < m->quad_count; ++q) {
        uint32_t a = m->quads[q * 4 + 0];
        uint32_t b = m->quads[q * 4 + 1];
        uint32_t c = m->quads[q * 4 + 2];
        uint32_t d = m->quads[q * 4 + 3];
        geomlib_trimesh_add_triangle(out, a, b, c);
        geomlib_trimesh_add_triangle(out, a, c, d);
    }
    for (q = 0; q < m->triangle_count; ++q)
        geomlib_trimesh_add_triangle(out, m->triangles[q * 3 + 0],
                                     m->triangles[q * 3 + 1],
                                     m->triangles[q * 3 + 2]);
    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Conforming linear Catmull-Clark split
 * ============================================================================ */

int geomlib_quadmesh_linear_subdivide(const geomlib_quadmesh *in,
                                      geomlib_quadmesh *out)
{
    size_t V, Q, T, F, i, f, edge_count = 0;
    size_t maxe;
    qm_corner *cs = NULL;
    qm_corner *uedge = NULL;
    uint32_t *face_edge = NULL;
    geomlib_vec3 *verts = NULL;
    uint32_t *quads = NULL;
    size_t nq = 0;

    if (!in || !out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (in->vertex_count > 0 && !in->vertices)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->quad_count > 0 && !in->quads)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->triangle_count > 0 && !in->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = in->vertex_count;
    Q = in->quad_count;
    T = in->triangle_count;
    F = Q + T;
    if (F == 0) return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < Q; ++f)
        if (!qm_valid_face(&in->quads[f * 4], 4, V))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < T; ++f)
        if (!qm_valid_face(&in->triangles[f * 3], 3, V))
            return GEOMLIB_MESH_ERROR_INVALID;
    maxe = Q * 4 + T * 3;

    cs = (qm_corner *)malloc(maxe * sizeof(qm_corner));
    face_edge = (uint32_t *)malloc(maxe * sizeof(uint32_t));
    if (!cs || !face_edge) {
        free(cs); free(face_edge);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    {
        size_t n = 0;
        for (f = 0; f < Q; ++f)
            for (i = 0; i < 4; ++i) {
                uint32_t a = in->quads[f * 4 + i];
                uint32_t b = in->quads[f * 4 + (i + 1) % 4];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        for (f = 0; f < T; ++f)
            for (i = 0; i < 3; ++i) {
                uint32_t a = in->triangles[f * 3 + i];
                uint32_t b = in->triangles[f * 3 + (i + 1) % 3];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        qm_sort_corners(cs, n);
        uedge = (qm_corner *)malloc(n * sizeof(qm_corner));
        if (!uedge) {
            free(cs); free(face_edge);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        i = 0;
        while (i < n) {
            size_t j = i + 1;
            uint32_t eid = (uint32_t)edge_count;
            while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
                face_edge[cs[j].face] = eid;
                ++j;
            }
            face_edge[cs[i].face] = eid;
            uedge[edge_count] = cs[i];
            edge_count++;
            i = j;
        }
    }

    verts = (geomlib_vec3 *)malloc((V + edge_count + F) * sizeof(geomlib_vec3));
    quads = (uint32_t *)malloc((Q * 4 + T * 3) * 4 * sizeof(uint32_t));
    if (!verts || !quads) {
        free(cs); free(face_edge); free(uedge); free(verts); free(quads);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) verts[i] = in->vertices[i];
    for (i = 0; i < edge_count; ++i) {
        geomlib_vec3 a = in->vertices[uedge[i].a];
        geomlib_vec3 b = in->vertices[uedge[i].b];
        verts[V + i] = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f);
    }
    for (f = 0; f < Q; ++f) {
        geomlib_vec3 c = {0, 0, 0};
        for (i = 0; i < 4; ++i) c = geomlib_vec3_add(c, in->vertices[in->quads[f * 4 + i]]);
        verts[V + edge_count + f] = geomlib_vec3_mul(c, 0.25f);
    }
    for (f = 0; f < T; ++f) {
        geomlib_vec3 c = {0, 0, 0};
        for (i = 0; i < 3; ++i) c = geomlib_vec3_add(c, in->vertices[in->triangles[f * 3 + i]]);
        verts[V + edge_count + Q + f] = geomlib_vec3_mul(c, 1.0f / 3.0f);
    }

    for (f = 0; f < F; ++f) {
        size_t deg = (f < Q) ? 4 : 3;
        const uint32_t *fv = (f < Q) ? &in->quads[f * 4] : &in->triangles[(f - Q) * 3];
        size_t base = (f < Q) ? f * 4 : Q * 4 + (f - Q) * 3;
        size_t cent = V + edge_count + f;
        for (i = 0; i < deg; ++i) {
            uint32_t v = fv[i];
            uint32_t e_next = V + face_edge[base + i];
            uint32_t e_prev = V + face_edge[base + (i + deg - 1) % deg];
            quads[nq * 4 + 0] = v;
            quads[nq * 4 + 1] = e_next;
            quads[nq * 4 + 2] = (uint32_t)cent;
            quads[nq * 4 + 3] = e_prev;
            ++nq;
        }
    }

    out->vertices = verts;
    out->vertex_count = V + edge_count + F;
    out->quads = quads;
    out->quad_count = nq;
    out->triangle_count = 0;
    free(cs); free(face_edge); free(uedge);
    return GEOMLIB_MESH_SUCCESS;
}

/* ============================================================================
 * Local residual-triangle split
 *
 * Splits only triangles into quads (3 per triangle), propagating T-junctions
 * to adjacent quads. Quads not adjacent to triangles pass through unchanged.
 * Produces fewer faces than linear_subdivide when the input has many quads.
 * ============================================================================ */

int geomlib_quadmesh_local_subdivide(const geomlib_quadmesh *in,
                                     geomlib_quadmesh *out)
{
    size_t V, Q, T, F, i, f;
    size_t maxe, edge_count = 0, mid_count = 0;
    qm_corner *cs = NULL;
    qm_corner *uedge = NULL;
    uint32_t *face_edge = NULL;
    uint8_t *edge_tri = NULL;  /* 1 if edge belongs to a triangle */
    uint32_t *edge_mid_idx = NULL;  /* vertex index of midpoint, or UINT32_MAX */
    uint32_t *quad_centre_idx = NULL;  /* vertex index of quad centre, or UINT32_MAX */
    geomlib_vec3 *verts = NULL;
    uint32_t *quads = NULL;
    uint8_t *kq = NULL;  /* Number of midpoint-bearing edges per quad */
    uint32_t *tri_out = NULL;
    size_t nq = 0, nt = 0, nv = 0;
    size_t quad_centre_count = 0;

    if (!in || !out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (in->vertex_count > 0 && !in->vertices)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->quad_count > 0 && !in->quads)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (in->triangle_count > 0 && !in->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = in->vertex_count;
    Q = in->quad_count;
    T = in->triangle_count;
    F = Q + T;
    if (F == 0) return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < Q; ++f)
        if (!qm_valid_face(&in->quads[f * 4], 4, V))
            return GEOMLIB_MESH_ERROR_INVALID;
    for (f = 0; f < T; ++f)
        if (!qm_valid_face(&in->triangles[f * 3], 3, V))
            return GEOMLIB_MESH_ERROR_INVALID;

    /* Special case: no triangles, just copy the mesh. */
    if (T == 0) {
        out->vertices = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
        out->quads = (uint32_t *)malloc(Q * 4 * sizeof(uint32_t));
        if (!out->vertices || !out->quads) {
            free(out->vertices); free(out->quads);
            memset(out, 0, sizeof(*out));
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        memcpy(out->vertices, in->vertices, V * sizeof(geomlib_vec3));
        memcpy(out->quads, in->quads, Q * 4 * sizeof(uint32_t));
        out->vertex_count = V;
        out->quad_count = Q;
        out->triangle_count = 0;
        return GEOMLIB_MESH_SUCCESS;
    }

    maxe = Q * 4 + T * 3;
    cs = (qm_corner *)malloc(maxe * sizeof(qm_corner));
    face_edge = (uint32_t *)malloc(maxe * sizeof(uint32_t));
    if (!cs || !face_edge) {
        free(cs); free(face_edge);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    /* Build corner list for all edges. */
    {
        size_t n = 0;
        for (f = 0; f < Q; ++f)
            for (i = 0; i < 4; ++i) {
                uint32_t a = in->quads[f * 4 + i];
                uint32_t b = in->quads[f * 4 + (i + 1) % 4];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        for (f = 0; f < T; ++f)
            for (i = 0; i < 3; ++i) {
                uint32_t a = in->triangles[f * 3 + i];
                uint32_t b = in->triangles[f * 3 + (i + 1) % 3];
                cs[n].a = a < b ? a : b;
                cs[n].b = a < b ? b : a;
                cs[n].face = (uint32_t)n;
                ++n;
            }
        qm_sort_corners(cs, n);

        /* Deduplicate edges and mark which belong to triangles. */
        uedge = (qm_corner *)malloc(n * sizeof(qm_corner));
        edge_tri = (uint8_t *)calloc(n, 1);
        edge_mid_idx = (uint32_t *)malloc(n * sizeof(uint32_t));
        quad_centre_idx = (uint32_t *)malloc(Q * sizeof(uint32_t));
        if (!uedge || !edge_tri || !edge_mid_idx || !quad_centre_idx) {
            free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx); free(quad_centre_idx);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0; i < n; ++i) edge_mid_idx[i] = UINT32_MAX;
        for (i = 0; i < Q; ++i) quad_centre_idx[i] = UINT32_MAX;

        i = 0;
        while (i < n) {
            size_t j = i + 1;
            uint32_t eid = (uint32_t)edge_count;
            /* Check if any corner of this edge belongs to a triangle. */
            int is_tri = (cs[i].face >= Q * 4) ? 1 : 0;
            while (j < n && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
                face_edge[cs[j].face] = eid;
                if (cs[j].face >= Q * 4) is_tri = 1;
                ++j;
            }
            face_edge[cs[i].face] = eid;
            uedge[edge_count] = cs[i];
            edge_tri[edge_count] = (uint8_t)is_tri;
            /* Don't allocate midpoint indices yet; we'll do that after counting quad splits. */
            edge_count++;
            i = j;
        }
    }

    /* Allocate midpoint indices for edges shared with a triangle. */
    mid_count = 0;
    for (i = 0; i < edge_count; ++i)
        if (edge_tri[i]) edge_mid_idx[i] = (uint32_t)(V + mid_count++);

    /* Red-green classification. k is the number of midpoint-bearing edges of
     * a quad: k = 0 keeps it, k = 1 and 3 leave one transition triangle,
     * k = 2 splits into two quads, k = 4 uses a centre vertex. No midpoint is
     * introduced on an edge that does not already have one, so the output is
     * conforming (no T-junctions) and the refinement stays local. */
    kq = (uint8_t *)calloc(Q, 1);
    if (!kq && Q > 0) {
        free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx); free(quad_centre_idx);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    nq = 3 * T;
    for (f = 0; f < Q; ++f) {
        size_t base = f * 4;
        uint8_t k = 0;
        for (i = 0; i < 4; ++i)
            if (edge_mid_idx[face_edge[base + i]] != UINT32_MAX) ++k;
        kq[f] = k;
        switch (k) {
        case 0: ++nq; break;
        case 1: nq += 2; ++nt; break;
        case 2: nq += 2; break;
        case 3: nq += 2; ++nt; break;
        default:
            nq += 4;
            quad_centre_idx[f] = (uint32_t)(V + mid_count + T + quad_centre_count++);
            break;
        }
    }

    /* Allocate output: original vertices + edge midpoints + triangle centres
     * + quad centres (k = 4 quads only). */
    verts = (geomlib_vec3 *)malloc((V + mid_count + T + quad_centre_count) * sizeof(geomlib_vec3));
    quads = (uint32_t *)malloc(nq * 4 * sizeof(uint32_t));
    tri_out = (uint32_t *)malloc((nt > 0 ? nt : 1) * 3 * sizeof(uint32_t));
    if (!verts || !quads || !tri_out) {
        free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx);
        free(verts); free(quads); free(tri_out); free(kq);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    /* Fill original vertices. */
    nv = 0;
    for (i = 0; i < V; ++i) verts[nv++] = in->vertices[i];

    /* Fill edge midpoints. */
    for (i = 0; i < edge_count; ++i) {
        if (edge_mid_idx[i] != UINT32_MAX) {
            geomlib_vec3 a = in->vertices[uedge[i].a];
            geomlib_vec3 b = in->vertices[uedge[i].b];
            verts[edge_mid_idx[i]] = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f);
        }
    }

    /* Fill quad centres for k = 4 quads. */
    for (f = 0; f < Q; ++f) {
        if (quad_centre_idx[f] != UINT32_MAX) {
            const uint32_t *qv = &in->quads[f * 4];
            geomlib_vec3 c = {0, 0, 0};
            for (i = 0; i < 4; ++i)
                c = geomlib_vec3_add(c, in->vertices[qv[i]]);
            verts[quad_centre_idx[f]] = geomlib_vec3_mul(c, 0.25f);
        }
    }

    /* Fill triangle centres. */
    for (f = 0; f < T; ++f) {
        geomlib_vec3 c = {0, 0, 0};
        for (i = 0; i < 3; ++i)
            c = geomlib_vec3_add(c, in->vertices[in->triangles[f * 3 + i]]);
        verts[V + mid_count + f] = geomlib_vec3_mul(c, 1.0f / 3.0f);
    }
    nv = V + mid_count + T + quad_centre_count;

    /* Emission cursors (the counting pass above left totals in nq/nt). */
    nq = 0;
    nt = 0;

    /* Emit triangle sub-quads (3 per triangle). */
    for (f = 0; f < T; ++f) {
        const uint32_t *tv = &in->triangles[f * 3];
        size_t base = Q * 4 + f * 3;
        /* Triangle centre is at V + mid_count + f. */
        uint32_t cent = (uint32_t)(V + mid_count + f);
        for (i = 0; i < 3; ++i) {
            uint32_t v = tv[i];
            uint32_t e_next = edge_mid_idx[face_edge[base + i]];
            uint32_t e_prev = edge_mid_idx[face_edge[base + (i + 2) % 3]];
            quads[nq * 4 + 0] = v;
            quads[nq * 4 + 1] = e_next;
            quads[nq * 4 + 2] = cent;
            quads[nq * 4 + 3] = e_prev;
            ++nq;
        }
    }

    /* Emit quad refinements (red-green, conforming). */
    for (f = 0; f < Q; ++f) {
        const uint32_t *qv = &in->quads[f * 4];
        size_t base = f * 4;
        uint32_t m[4];
        uint8_t k = kq[f];
        int i0 = 0;
        if (k == 0) {
            quads[nq * 4 + 0] = qv[0];
            quads[nq * 4 + 1] = qv[1];
            quads[nq * 4 + 2] = qv[2];
            quads[nq * 4 + 3] = qv[3];
            ++nq;
            continue;
        }
        for (i = 0; i < 4; ++i) m[i] = edge_mid_idx[face_edge[base + i]];
        if (k == 4) {
            uint32_t cent = quad_centre_idx[f];
            quads[nq * 4 + 0] = qv[0]; quads[nq * 4 + 1] = m[0]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[3]; ++nq;
            quads[nq * 4 + 0] = qv[1]; quads[nq * 4 + 1] = m[1]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[0]; ++nq;
            quads[nq * 4 + 0] = qv[2]; quads[nq * 4 + 1] = m[2]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[1]; ++nq;
            quads[nq * 4 + 0] = qv[3]; quads[nq * 4 + 1] = m[3]; quads[nq * 4 + 2] = cent; quads[nq * 4 + 3] = m[2]; ++nq;
            continue;
        }
        /* Rotate so the pattern is in canonical position. */
        if (k == 3) {
            for (i = 0; i < 4; ++i)
                if (m[i] == UINT32_MAX) i0 = (int)((i + 1) & 3);
        } else if (k == 2) {
            int s0 = -1, s1 = -1;
            for (i = 0; i < 4; ++i)
                if (m[i] != UINT32_MAX) { if (s0 < 0) s0 = (int)i; else s1 = (int)i; }
            i0 = (s0 == 0 && s1 == 3) ? 3 : s0;
        } else {
            for (i = 0; i < 4; ++i)
                if (m[i] != UINT32_MAX) { i0 = (int)i; break; }
        }
        {
            uint32_t a0 = qv[i0], a1 = qv[(i0 + 1) & 3], a2 = qv[(i0 + 2) & 3], a3 = qv[(i0 + 3) & 3];
            uint32_t mm0 = m[i0], mm1 = m[(i0 + 1) & 3], mm2 = m[(i0 + 2) & 3];
            if (k == 1) {
                tri_out[nt * 3 + 0] = a0; tri_out[nt * 3 + 1] = mm0; tri_out[nt * 3 + 2] = a3; ++nt;
                quads[nq * 4 + 0] = mm0; quads[nq * 4 + 1] = a1; quads[nq * 4 + 2] = a2; quads[nq * 4 + 3] = a3; ++nq;
            } else if (k == 2 && mm2 != UINT32_MAX) {
                quads[nq * 4 + 0] = mm0; quads[nq * 4 + 1] = a1; quads[nq * 4 + 2] = a2; quads[nq * 4 + 3] = mm2; ++nq;
                quads[nq * 4 + 0] = mm0; quads[nq * 4 + 1] = mm2; quads[nq * 4 + 2] = a3; quads[nq * 4 + 3] = a0; ++nq;
            } else if (k == 2) {
                quads[nq * 4 + 0] = a0; quads[nq * 4 + 1] = mm0; quads[nq * 4 + 2] = a1; quads[nq * 4 + 3] = mm1; ++nq;
                quads[nq * 4 + 0] = a0; quads[nq * 4 + 1] = mm1; quads[nq * 4 + 2] = a2; quads[nq * 4 + 3] = a3; ++nq;
            } else { /* k == 3: edges 0..2 split, edge 3 not */
                quads[nq * 4 + 0] = a0; quads[nq * 4 + 1] = mm0; quads[nq * 4 + 2] = a1; quads[nq * 4 + 3] = mm1; ++nq;
                quads[nq * 4 + 0] = mm1; quads[nq * 4 + 1] = a2; quads[nq * 4 + 2] = mm2; quads[nq * 4 + 3] = a3; ++nq;
                tri_out[nt * 3 + 0] = a0; tri_out[nt * 3 + 1] = mm1; tri_out[nt * 3 + 2] = a3; ++nt;
            }
        }
    }

    out->vertices = verts;
    out->vertex_count = nv;
    out->quads = quads;
    out->quad_count = nq;
    out->triangles = tri_out;
    out->triangle_count = nt;

    free(cs); free(face_edge); free(uedge); free(edge_tri); free(edge_mid_idx); free(quad_centre_idx);
    free(kq);
    return GEOMLIB_MESH_SUCCESS;
}


/* ============================================================================
 * Remeshing entry point
 * ============================================================================ */

/* Conservative upper bound on the peak working set per input triangle,
 * measured with massif on the sphere fixtures (input copy + edge set +
 * candidates + cost map + matching graph + BVH + output). */
#define QM_BYTES_PER_TRIANGLE 512

geomlib_quadremesh_params geomlib_quadremesh_params_default(void)
{
    geomlib_quadremesh_params p;
    p.max_dihedral = 30.0f;
    p.min_quad_angle = 30.0f;
    p.max_quad_angle = 150.0f;
    p.smoothing_iterations = 3;
    p.match_mode = GEOMLIB_QUAD_MATCH_MAX_CARDINALITY;
    p.output_mode = GEOMLIB_QUAD_OUTPUT_MIXED;
    p.preserve_features = 1;
    p.preserve_boundaries = 1;
    p.feature_angle = 45.0f;
    p.project_to_surface = 1;
    p.planarize_iterations = 2;
    p.target_edge_length = 0.0f;
    p.pre_remesh_passes = 4;
    p.max_matching_triangles = 20000;
    p.max_memory_bytes = 0;
    return p;
}

static int qm_remesh_internal(const geomlib_trimesh *input,
                              const geomlib_quadremesh_params *params,
                              geomlib_quadmesh *output)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work;
    qm_edgeset es;
    qm_cand *cands = NULL;
    size_t cand_count = 0;
    qm_match mt;
    qm_graph graph;
    uint8_t *locked = NULL;
    geomlib_quadmesh mixed;
    geomlib_accel *acc = NULL;
    size_t i, k;
    size_t T;
    size_t nquads, ntris;
    uint32_t *quads = NULL, *tris = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    memset(&work, 0, sizeof(work));
    memset(&es, 0, sizeof(es));
    memset(&mt, 0, sizeof(mt));
    memset(&graph, 0, sizeof(graph));
    memset(&mixed, 0, sizeof(mixed));

    if (!input || !output || !input->vertices || !input->indices ||
        input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    memset(output, 0, sizeof(*output));

    /* Hard memory cap. The peak working set is dominated by T-proportional
     * arrays (edge set, candidates, cost map, matching graph, BVH), so a
     * conservative per-triangle bound is enough to reject oversized inputs
     * before anything is allocated. 0 selects the 10 GiB default. */
    {
        size_t cap = p->max_memory_bytes;
        if (!cap) cap = sizeof(size_t) >= 8 ? ((size_t)10 << 30) : (size_t)-1;
        if (input->triangle_count > cap / QM_BYTES_PER_TRIANGLE) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto cleanup;
        }
    }

    rc = qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
    if (work.triangle_count == 0) {
        rc = GEOMLIB_MESH_ERROR_INVALID;
        goto cleanup;
    }

    /* Optional isotropic pre-remesh. */
    if (p->target_edge_length > 0.0f) {
        int passes = p->pre_remesh_passes > 0 ? p->pre_remesh_passes : 4;
        float target = p->target_edge_length;
        geomlib_refine_edges(&work, target * (4.0f / 3.0f), passes);
        geomlib_coarsen_edges(&work, target * (4.0f / 5.0f), passes,
                              p->preserve_boundaries);
        geomlib_improve_mesh_quality(&work, passes);
        if (work.triangle_count == 0) {
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto cleanup;
        }
    }

    geomlib_remove_duplicate_faces(&work);
    geomlib_orient_consistently(&work);
    geomlib_remove_isolated_vertices(&work);
    T = work.triangle_count;
    if (T == 0) {
        rc = GEOMLIB_MESH_ERROR_INVALID;
        goto cleanup;
    }

    rc = qm_build_edges(&work, &es);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;

    /* Geometry locks: boundary and sharp-feature vertices. */
    locked = (uint8_t *)calloc(work.vertex_count ? work.vertex_count : 1, 1);
    if (!locked) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }
    for (i = 0; i < es.count; ++i) {
        qm_edge *e = &es.edges[i];
        if (e->f0 == QM_INVALID) {
            /* Non-manifold edge. */
            locked[e->v0] = 1;
            locked[e->v1] = 1;
        } else if (e->f1 == QM_INVALID) {
            if (p->preserve_boundaries) {
                locked[e->v0] = 1;
                locked[e->v1] = 1;
            }
        } else {
            geomlib_vec3 n0 = geomlib_trimesh_triangle_normal(&work, e->f0);
            geomlib_vec3 n1 = geomlib_trimesh_triangle_normal(&work, e->f1);
            float dot = qm_clampf(geomlib_vec3_dot(n0, n1), -1.0f, 1.0f);
            float dihedral = acosf(dot) * (float)(180.0 / M_PI);
            if (p->preserve_features && dihedral > p->feature_angle) {
                locked[e->v0] = 1;
                locked[e->v1] = 1;
            }
        }
    }

    /* Build candidate pairs. */
    {
        size_t cap = es.count;
        cands = (qm_cand *)malloc((cap ? cap : 1) * sizeof(qm_cand));
        if (!cands) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto cleanup;
        }
        for (i = 0; i < es.count; ++i) {
            qm_edge *e = &es.edges[i];
            qm_quad_eval ev;
            float cost;
            if (e->f0 == QM_INVALID || e->f1 == QM_INVALID)
                continue;
            if (e->v0 == e->v1) continue;
            if (!qm_eval_pair(&work, e->f0, e->f1, e->v0, e->v1, p, &ev, &cost))
                continue;
            cands[cand_count].f0 = e->f0;
            cands[cand_count].f1 = e->f1;
            cands[cand_count].cost = cost;
            cand_count++;
        }
        qm_sort_cands(cands, cand_count);
    }

    /* The edge set is no longer needed: candidates carry their endpoints and
     * faces. Releasing it before the matching keeps the peak down. */
    qm_edgeset_free(&es);
#if defined(__GLIBC__)
    malloc_trim(0);
#endif

    rc = qm_graph_build(&graph, T, cands, cand_count);
    if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;

    mt.match = (uint32_t *)malloc(T * sizeof(uint32_t));
    mt.match_cand = (uint32_t *)malloc(T * sizeof(uint32_t));
    if (!mt.match || !mt.match_cand) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }
    for (i = 0; i < T; ++i) {
        mt.match[i] = QM_INVALID;
        mt.match_cand[i] = QM_INVALID;
    }
    mt.pairs = 0;

    qm_match_greedy(&mt, cands, cand_count);
    if (p->match_mode == GEOMLIB_QUAD_MATCH_MAX_CARDINALITY &&
        T <= (p->max_matching_triangles ? p->max_matching_triangles : 20000)) {
        /* Alternate augmentation and 2-opt: a 2-opt swap can expose an
         * augmenting path that the previous BFS did not see, so repeat a
         * bounded number of rounds. */
        int outer;
        for (outer = 0; outer < 2; ++outer) {
            rc = qm_refine_matching(&mt, &graph, cands, T, 3);
            if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
            qm_match_two_opt(&mt, cands, cand_count, &graph, T, 4);
        }
    } else {
        qm_match_two_opt(&mt, cands, cand_count, &graph, T, 4);
    }

    /* Rebuild candidate indices (2-opt may have changed pairings) and demote
     * any pair that no longer passes the geometric checks, so every triangle
     * is emitted exactly once. */
    for (i = 0; i < T; ++i) mt.match_cand[i] = QM_INVALID;
    for (i = 0; i < cand_count; ++i) {
        uint32_t a = cands[i].f0, b = cands[i].f1;
        if (mt.match[a] == b && mt.match[b] == a) {
            qm_quad_eval ev;
            uint32_t ea, eb;
            qm_pair_edge(&work, a, b, &ea, &eb);
            if (qm_eval_pair(&work, a, b, ea, eb, p, &ev, NULL)) {
                mt.match_cand[a] = (uint32_t)i;
                mt.match_cand[b] = (uint32_t)i;
            } else {
                mt.match[a] = QM_INVALID;
                mt.match[b] = QM_INVALID;
            }
        }
    }

    /* Emit quads and unpaired triangles. */
    nquads = 0;
    ntris = 0;
    for (i = 0; i < T; ++i) {
        if (mt.match[i] != QM_INVALID && i < mt.match[i]) nquads++;
        else if (mt.match[i] == QM_INVALID) ntris++;
    }
    quads = (uint32_t *)malloc((nquads ? nquads : 1) * 4 * sizeof(uint32_t));
    /* The defensive fallback can demote a counted pair to a triangle, so
     * allow one spare triangle per emitted quad. */
    tris = (uint32_t *)malloc((ntris + nquads ? ntris + nquads : 1) * 3 * sizeof(uint32_t));
    if (!quads || !tris) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }
    nquads = 0;
    ntris = 0;
    for (i = 0; i < T; ++i) {
        if (mt.match[i] != QM_INVALID && i < mt.match[i]) {
            uint32_t ci = mt.match_cand[i];
            const qm_cand *c;
            qm_quad_eval ev;
            if (ci == QM_INVALID || ci >= cand_count) {
                rc = GEOMLIB_MESH_ERROR_INVALID;
                goto cleanup;
            }
            c = &cands[ci];
            {
                uint32_t ea, eb;
                qm_pair_edge(&work, c->f0, c->f1, &ea, &eb);
                if (!qm_eval_pair(&work, c->f0, c->f1, ea, eb, p, &ev, NULL)) {
                /* Defensive fallback: emit both triangles unpaired. The
                 * partner index is greater than i, so it is handled below. */
                mt.match[c->f1] = QM_INVALID;
                for (k = 0; k < 3; ++k)
                    tris[ntris * 3 + k] = work.indices[i * 3 + k];
                ntris++;
                continue;
            }
            }
            for (k = 0; k < 4; ++k) quads[nquads * 4 + k] = ev.q[k];
            nquads++;
        } else if (mt.match[i] == QM_INVALID) {
            for (k = 0; k < 3; ++k)
                tris[ntris * 3 + k] = work.indices[i * 3 + k];
            ntris++;
        }
    }

    mixed.vertices = work.vertices;
    mixed.vertex_count = work.vertex_count;
    work.vertices = NULL;
    work.vertex_count = 0;
    mixed.quads = quads;
    mixed.quad_count = nquads;
    mixed.triangles = tris;
    mixed.triangle_count = ntris;
    quads = NULL;
    tris = NULL;

    /* Matching structures are dead once the mixed mesh is emitted; release
     * them before the relaxation phase so the two peaks do not add up. */
    free(mt.match);
    mt.match = NULL;
    free(mt.match_cand);
    mt.match_cand = NULL;
    qm_graph_free(&graph);
    free(cands);
    cands = NULL;
#if defined(__GLIBC__)
    /* Return the matching phase's arena to the OS before the next phase. */
    malloc_trim(0);
#endif

    /* The projection structure is only needed from here on (relaxation and
     * all-quad projection), so build it after the matching peak. */
    if (p->project_to_surface || p->smoothing_iterations > 0 ||
        p->planarize_iterations > 0) {
        acc = geomlib_accel_create(input, GEOMLIB_ACCEL_BUILTIN);
    }

    qm_relax(&mixed, locked, p->smoothing_iterations,
             p->planarize_iterations,
             (p->project_to_surface) ? acc : NULL);

    if (p->output_mode == GEOMLIB_QUAD_OUTPUT_ALL_QUAD) {
        geomlib_quadmesh sub;
        memset(&sub, 0, sizeof(sub));
        rc = geomlib_quadmesh_linear_subdivide(&mixed, &sub);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            geomlib_quadmesh_free(&mixed);
            goto cleanup;
        }
        if (acc) {
            for (i = 0; i < sub.vertex_count; ++i)
                qm_project_vertex(&sub.vertices[i], acc);
        }
        geomlib_quadmesh_free(&mixed);
        *output = sub;
    } else {
        *output = mixed;
        memset(&mixed, 0, sizeof(mixed));
    }

cleanup:
    if (rc != GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_free(&mixed);
        free(quads);
        free(tris);
        memset(output, 0, sizeof(*output));
    }
    if (acc) geomlib_accel_free(acc);
    free(locked);
    free(mt.match);
    free(mt.match_cand);
    qm_graph_free(&graph);
    free(cands);
    qm_edgeset_free(&es);
    geomlib_trimesh_free(&work);
    return rc;
}

int geomlib_remesh_to_quads(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output)
{
    return qm_remesh_internal(input, params, output);
}
