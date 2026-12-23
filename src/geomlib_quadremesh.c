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

#include "geomlib_parameterization_internal.h"
#include "geomlib/geomlib_quadremesh.h"

#include "geomlib/geomlib_accel.h"
#include "geomlib_cross_field_internal.h"
#include "geomlib_premesh.h"
#include "geomlib_sparse_chol.h"
#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_quality.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_smoothing.h"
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
                           uint32_t *queue, uint32_t *seen, uint32_t stamp)
{
    size_t head = 0, tail = 0;
    uint32_t w;
    seen[root] = stamp;
    parent[root] = QM_INVALID;
    queue[tail++] = root;

    while (head < tail) {
        uint32_t u = queue[head++];
        size_t j;
        for (j = g->off[u]; j < g->off[u + 1]; ++j) {
            {
                uint32_t ci = g->adj_cand[j];
                w = qm_cand_other(&cands[ci], u);
                if (seen[w] == stamp) continue;
                seen[w] = stamp;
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
                if (seen[mw] != stamp) {
                    seen[mw] = stamp;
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
    /* A triangle is visited when it holds the current search's stamp, so
     * starting a search does not clear the whole array. */
    uint32_t *seen = (uint32_t *)calloc(T, sizeof(uint32_t));
    uint32_t stamp = 0;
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
            if (++stamp == 0) {
                memset(seen, 0, T * sizeof(uint32_t));
                stamp = 1;
            }
            if (qm_try_augment(mt, g, cands, (uint32_t)i, parent, parent_cand,
                               queue, seen, stamp)) {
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

/* Scaled-Jacobian shape measure of the two triangles of a quad:
 * shape = 16 A^2 / (perimeter * a * b * c) = 2 * inradius / circumradius
 * (equilateral = 1, planar square half = 2/(1+sqrt(2)) ~ 0.8284). */
static double fq_shape_grad_tri(const double *pa, const double *pb,
                                const double *pc, double g[3][3], int want_g)
{
    double e0[3], e1[3], cr[3], nrm[3], crn;
    double la, lb, lc, p, area, S;
    double A2, invA, invp, invla2, invlb2, invlc2;
    int j;
    for (j = 0; j < 3; ++j) { e0[j] = pb[j] - pa[j]; e1[j] = pc[j] - pa[j]; }
    cr[0] = e0[1] * e1[2] - e0[2] * e1[1];
    cr[1] = e0[2] * e1[0] - e0[0] * e1[2];
    cr[2] = e0[0] * e1[1] - e0[1] * e1[0];
    crn = sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
    area = 0.5 * crn;
    if (want_g) for (j = 0; j < 3; ++j) g[0][j] = g[1][j] = g[2][j] = 0.0;
    if (!(area > 1e-14)) return 0.0;
    la = sqrt((pb[0] - pc[0]) * (pb[0] - pc[0]) + (pb[1] - pc[1]) * (pb[1] - pc[1]) + (pb[2] - pc[2]) * (pb[2] - pc[2]));
    lb = sqrt((pc[0] - pa[0]) * (pc[0] - pa[0]) + (pc[1] - pa[1]) * (pc[1] - pa[1]) + (pc[2] - pa[2]) * (pc[2] - pa[2]));
    lc = sqrt((pa[0] - pb[0]) * (pa[0] - pb[0]) + (pa[1] - pb[1]) * (pa[1] - pb[1]) + (pa[2] - pb[2]) * (pa[2] - pb[2]));
    if (!(la > 1e-12) || !(lb > 1e-12) || !(lc > 1e-12)) return 0.0;
    p = la + lb + lc;
    S = 16.0 * area * area / (p * la * lb * lc);
    if (!want_g) return S;
    for (j = 0; j < 3; ++j) nrm[j] = cr[j] / crn;
    invA = 1.0 / area;
    invp = 1.0 / p;
    invla2 = 1.0 / (la * la); invlb2 = 1.0 / (lb * lb); invlc2 = 1.0 / (lc * lc);
    A2 = 0.5; /* 0.5 * n x (...) below */
    {
        double dAa[3], dAb[3], dAc[3];
        double cb[3], ac[3], ba[3];
        for (j = 0; j < 3; ++j) {
            cb[j] = pc[j] - pb[j]; ac[j] = pa[j] - pc[j]; ba[j] = pb[j] - pa[j];
        }
        /* dA/da = 0.5 * n x (c-b), etc. (cross(n, v)) */
        dAa[0] = A2 * (nrm[1] * cb[2] - nrm[2] * cb[1]);
        dAa[1] = A2 * (nrm[2] * cb[0] - nrm[0] * cb[2]);
        dAa[2] = A2 * (nrm[0] * cb[1] - nrm[1] * cb[0]);
        dAb[0] = A2 * (nrm[1] * ac[2] - nrm[2] * ac[1]);
        dAb[1] = A2 * (nrm[2] * ac[0] - nrm[0] * ac[2]);
        dAb[2] = A2 * (nrm[0] * ac[1] - nrm[1] * ac[0]);
        dAc[0] = A2 * (nrm[1] * ba[2] - nrm[2] * ba[1]);
        dAc[1] = A2 * (nrm[2] * ba[0] - nrm[0] * ba[2]);
        dAc[2] = A2 * (nrm[0] * ba[1] - nrm[1] * ba[0]);
        for (j = 0; j < 3; ++j) {
            double ga = 2.0 * dAa[j] * invA
                      - invp * ((pa[j] - pb[j]) / lc + (pa[j] - pc[j]) / lb)
                      - (pa[j] - pc[j]) * invlb2 - (pa[j] - pb[j]) * invlc2;
            double gb = 2.0 * dAb[j] * invA
                      - invp * ((pb[j] - pa[j]) / lc + (pb[j] - pc[j]) / la)
                      - (pb[j] - pc[j]) * invla2 - (pb[j] - pa[j]) * invlc2;
            double gc = 2.0 * dAc[j] * invA
                      - invp * ((pc[j] - pa[j]) / lb + (pc[j] - pb[j]) / la)
                      - (pc[j] - pb[j]) * invla2 - (pc[j] - pa[j]) * invlb2;
            g[0][j] = S * ga; g[1][j] = S * gb; g[2][j] = S * gc;
        }
    }
    return S;
}

static void fq_p5_shape_stats(const geomlib_quadmesh *qm, const double *vx,
                              const double *vy, const double *vz,
                              double *mean_out, double *min_out)
{
    double sum = 0.0, mn = 1e300;
    size_t q, Q = qm->quad_count;
    for (q = 0; q < Q; ++q) {
        uint32_t a = qm->quads[4 * q], b = qm->quads[4 * q + 1],
                 c = qm->quads[4 * q + 2], d = qm->quads[4 * q + 3];
        double pa[3], pb[3], pc[3], pd[3];
        double s1, s2, s;
        pa[0] = vx[a]; pa[1] = vy[a]; pa[2] = vz[a];
        pb[0] = vx[b]; pb[1] = vy[b]; pb[2] = vz[b];
        pc[0] = vx[c]; pc[1] = vy[c]; pc[2] = vz[c];
        pd[0] = vx[d]; pd[1] = vy[d]; pd[2] = vz[d];
        s1 = fq_shape_grad_tri(pa, pb, pc, NULL, 0);
        s2 = fq_shape_grad_tri(pa, pc, pd, NULL, 0);
        s = s1 < s2 ? s1 : s2;
        sum += s;
        if (s < mn) mn = s;
    }
    if (mean_out) *mean_out = Q ? sum / (double)Q : 0.0;
    if (min_out) *min_out = Q ? mn : 0.0;
}

static void fq_p5_shape_gradient(const geomlib_quadmesh *qm,
                                 const double *vx, const double *vy, const double *vz,
                                 double *gx, double *gy, double *gz,
                                 double *mean_out, int min_focus)
{
    size_t q, Q = qm->quad_count, v;
    double sum = 0.0, wsum = 0.0;
    for (v = 0; v < qm->vertex_count; ++v) { gx[v] = gy[v] = gz[v] = 0.0; }
    for (q = 0; q < Q; ++q) {
        uint32_t ia[4];
        double p[4][3], g1[3][3], g2[3][3];
        double s1, s2, smin, w = 1.0;
        int m;
        for (m = 0; m < 4; ++m) ia[m] = qm->quads[4 * q + (size_t)m];
        for (m = 0; m < 4; ++m) {
            p[m][0] = vx[ia[m]]; p[m][1] = vy[ia[m]]; p[m][2] = vz[ia[m]];
        }
        s1 = fq_shape_grad_tri(p[0], p[1], p[2], g1, 1);
        s2 = fq_shape_grad_tri(p[0], p[2], p[3], g2, 1);
        smin = s1 <= s2 ? s1 : s2;
        sum += smin;
        if (min_focus) {
            double denom = smin + 0.05;
            w = 1.0 / (denom * denom);
        }
        wsum += w;
        if (s1 <= s2) {
            for (m = 0; m < 3; ++m) {
                uint32_t idx = ia[m];
                gx[idx] += w * g1[m][0]; gy[idx] += w * g1[m][1]; gz[idx] += w * g1[m][2];
            }
        } else {
            uint32_t ids2[3] = { ia[0], ia[2], ia[3] };
            for (m = 0; m < 3; ++m) {
                uint32_t idx = ids2[m];
                gx[idx] += w * g2[m][0]; gy[idx] += w * g2[m][1]; gz[idx] += w * g2[m][2];
            }
        }
    }
    if (Q) {
        double scale = min_focus ? (wsum > 0.0 ? 1.0 / wsum : 0.0) : 1.0 / (double)Q;
        for (v = 0; v < qm->vertex_count; ++v) { gx[v] *= scale; gy[v] *= scale; gz[v] *= scale; }
        if (mean_out) *mean_out = sum / (double)Q;
    } else if (mean_out) *mean_out = 0.0;
}

/* Optimize P5 output quad shape (mean of the two triangle scaled Jacobians,
 * or an inverse-shape-weighted min-focused objective) while projecting each
 * vertex back to the input surface. Uses Adam on the analytic shape-measure
 * gradient with a fold/shape guard and backtracking. */
static int fq_p5_shape_optimize(geomlib_quadmesh *qm, const geomlib_accel *acc,
                                int iters, int min_focus)
{
    size_t V = qm->vertex_count, Q = qm->quad_count, i;
    double *vx = NULL, *vy = NULL, *vz = NULL;
    double *nx = NULL, *ny = NULL, *nz = NULL;
    double *bufx = NULL, *bufy = NULL, *bufz = NULL;
    double *mx = NULL, *my = NULL, *mz = NULL;
    double *vx2 = NULL, *vy2 = NULL, *vz2 = NULL;
    double *gx = NULL, *gy = NULL, *gz = NULL;
    double lr = 0.0015;
    int it, ok = 0;
    if (!qm || !acc || V == 0 || Q == 0 || iters <= 0) return 0;
    vx = (double *)malloc(V * sizeof(double));
    vy = (double *)malloc(V * sizeof(double));
    vz = (double *)malloc(V * sizeof(double));
    nx = (double *)malloc(V * sizeof(double));
    ny = (double *)malloc(V * sizeof(double));
    nz = (double *)malloc(V * sizeof(double));
    bufx = (double *)malloc(V * sizeof(double));
    bufy = (double *)malloc(V * sizeof(double));
    bufz = (double *)malloc(V * sizeof(double));
    mx = (double *)calloc(V, sizeof(double));
    my = (double *)calloc(V, sizeof(double));
    mz = (double *)calloc(V, sizeof(double));
    vx2 = (double *)calloc(V, sizeof(double));
    vy2 = (double *)calloc(V, sizeof(double));
    vz2 = (double *)calloc(V, sizeof(double));
    gx = (double *)malloc(V * sizeof(double));
    gy = (double *)malloc(V * sizeof(double));
    gz = (double *)malloc(V * sizeof(double));
    if (!vx || !vy || !vz || !nx || !ny || !nz || !bufx || !bufy || !bufz ||
        !mx || !my || !mz || !vx2 || !vy2 || !vz2 || !gx || !gy || !gz)
        goto done;
    for (i = 0; i < V; ++i) {
        vx[i] = (double)qm->vertices[i].x;
        vy[i] = (double)qm->vertices[i].y;
        vz[i] = (double)qm->vertices[i].z;
    }
    {
        double mean, mn;
        fq_p5_shape_stats(qm, vx, vy, vz, &mean, &mn);
        for (it = 0; it < iters; ++it) {
            double gmean = 0.0, nmean = 0.0, nmn = 0.0;
            double oldmean = mean, oldmn = mn;
            int ls, accepted = 0;
            fq_p5_shape_gradient(qm, vx, vy, vz, gx, gy, gz, &gmean, min_focus);
            for (i = 0; i < V; ++i) {
                double b1 = 0.9, b2 = 0.999, eps = 1e-8;
                mx[i] = b1 * mx[i] + (1.0 - b1) * gx[i];
                my[i] = b1 * my[i] + (1.0 - b1) * gy[i];
                mz[i] = b1 * mz[i] + (1.0 - b1) * gz[i];
                vx2[i] = b2 * vx2[i] + (1.0 - b2) * gx[i] * gx[i];
                vy2[i] = b2 * vy2[i] + (1.0 - b2) * gy[i] * gy[i];
                vz2[i] = b2 * vz2[i] + (1.0 - b2) * gz[i] * gz[i];
                bufx[i] = vx[i] + lr * mx[i] / (sqrt(vx2[i]) + eps);
                bufy[i] = vy[i] + lr * my[i] / (sqrt(vy2[i]) + eps);
                bufz[i] = vz[i] + lr * mz[i] / (sqrt(vz2[i]) + eps);
            }
            for (ls = 0; ls < 12; ++ls) {
                for (i = 0; i < V; ++i) {
                    geomlib_vec3 tv = geomlib_vec3_create((float)bufx[i], (float)bufy[i], (float)bufz[i]);
                    qm_project_vertex(&tv, acc);
                    nx[i] = (double)tv.x; ny[i] = (double)tv.y; nz[i] = (double)tv.z;
                }
                fq_p5_shape_stats(qm, nx, ny, nz, &nmean, &nmn);
                if (min_focus) {
                    if (isfinite(nmean) && isfinite(nmn) &&
                        nmn > oldmn + 1e-7 && nmean + 1e-9 >= oldmean) {
                        accepted = 1; break;
                    }
                } else if (isfinite(nmean) && nmean > gmean + 1e-9 && nmn > 1e-5) {
                    accepted = 1; break;
                }
                /* shrink the innovation toward the current state */
                for (i = 0; i < V; ++i) {
                    bufx[i] = 0.5 * (vx[i] + bufx[i]);
                    bufy[i] = 0.5 * (vy[i] + bufy[i]);
                    bufz[i] = 0.5 * (vz[i] + bufz[i]);
                }
            }
            if (!accepted) { lr *= 0.5; if (lr < 1e-7) break; continue; }
            for (i = 0; i < V; ++i) { vx[i] = nx[i]; vy[i] = ny[i]; vz[i] = nz[i]; }
            mean = nmean;
            mn = nmn;
            if (min_focus) {
                if (nmn - oldmn < 1e-7) break;
            } else if (nmean - gmean < 1e-7) break;
        }
        (void)mean; (void)mn;
    }
    for (i = 0; i < V; ++i) {
        qm->vertices[i].x = (float)vx[i];
        qm->vertices[i].y = (float)vy[i];
        qm->vertices[i].z = (float)vz[i];
    }
    ok = 1;
done:
    free(vx); free(vy); free(vz);
    free(nx); free(ny); free(nz);
    free(bufx); free(bufy); free(bufz);
    free(mx); free(my); free(mz);
    free(vx2); free(vy2); free(vz2);
    free(gx); free(gy); free(gz);
    return ok;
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

/* Default for max_matching_triangles. */
#define QM_DEFAULT_MATCHING_TRIANGLES 200000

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
    p.max_matching_triangles = QM_DEFAULT_MATCHING_TRIANGLES;
    p.max_memory_bytes = 0;
    p.use_miq = 0;
    p.field_p5 = 0;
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
        size_t cap = p->max_memory_bytes;
        geomlib_premesh_params pm;
        if (!cap) cap = sizeof(size_t) >= 8 ? ((size_t)10 << 30) : (size_t)-1;
        pm.target_edge_length = p->target_edge_length;
        pm.iterations = p->pre_remesh_passes > 0 ? p->pre_remesh_passes : 4;
        pm.preserve_boundary = p->preserve_boundaries;
        pm.feature_angle = p->preserve_features ? p->feature_angle : 0.0f;
        pm.max_triangles = cap / QM_BYTES_PER_TRIANGLE;
        geomlib_remove_duplicate_faces(&work);
        geomlib_orient_consistently(&work);
        rc = geomlib_premesh_isotropic(&work, &pm);
        if (rc != GEOMLIB_MESH_SUCCESS) goto cleanup;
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
        T <= (p->max_matching_triangles ? p->max_matching_triangles
                                        : QM_DEFAULT_MATCHING_TRIANGLES)) {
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

/* ============================================================================
 * Field-aligned quadrangulation
 *
 * Cut to a disk, build a 4-RoSy orientation field, solve a Poisson system for
 * UV coordinates whose gradient follows the field (per triangle, so the
 * target field is integrable in the least-squares sense), then extract the
 * integer grid: a quad per unit UV cell covered by the surface, corners
 * lifted to 3D by barycentric interpolation.
 * ============================================================================ */

typedef struct fq_map {
    uint64_t *keys;
    uint8_t *used;
    uint32_t *val;  /* optional payloads (wide maps only) */
    uint32_t *tri;
    float *score;
    uint8_t *fold; /* wide maps: corner created by a folded (canonical-plane) pass */
    size_t cap, count;
} fq_map;

static void fq_map_free(fq_map *m)
{
    if (!m) return;
    free(m->keys);
    free(m->used);
    free(m->val);
    free(m->tri);
    free(m->score);
    free(m->fold);
    memset(m, 0, sizeof(*m));
}

static size_t fq_hash(uint64_t k, size_t mask)
{
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    return (size_t)k & mask;
}

static uint64_t fq_key(int32_t i, int32_t j)
{
    return ((uint64_t)(uint32_t)i << 32) | (uint32_t)j;
}

static int32_t fq_key_i(uint64_t k) { return (int32_t)(uint32_t)(k >> 32); }
static int32_t fq_key_j(uint64_t k) { return (int32_t)(uint32_t)k; }

static int fq_map_init(fq_map *m, size_t want, int wide)
{
    size_t cap = 16;
    memset(m, 0, sizeof(*m));
    while (cap < want * 2 + 16) cap <<= 1;
    m->keys = (uint64_t *)malloc(cap * sizeof(uint64_t));
    m->used = (uint8_t *)calloc(cap, 1);
    if (wide) {
        m->val = (uint32_t *)malloc(cap * sizeof(uint32_t));
        m->tri = (uint32_t *)malloc(cap * sizeof(uint32_t));
        m->score = (float *)malloc(cap * sizeof(float));
        m->fold = (uint8_t *)calloc(cap, 1);
    }
    if (!m->keys || !m->used || (wide && (!m->val || !m->tri || !m->score || !m->fold))) {
        fq_map_free(m);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    m->cap = cap;
    return GEOMLIB_MESH_SUCCESS;
}

static int fq_map_grow(fq_map *m)
{
    size_t old_cap = m->cap, i, new_cap = old_cap * 2, mask = new_cap - 1;
    uint64_t *keys = (uint64_t *)malloc(new_cap * sizeof(uint64_t));
    uint8_t *used = (uint8_t *)calloc(new_cap, 1);
    uint32_t *val = m->val ? (uint32_t *)malloc(new_cap * sizeof(uint32_t)) : NULL;
    uint32_t *tri = m->tri ? (uint32_t *)malloc(new_cap * sizeof(uint32_t)) : NULL;
    float *score = m->score ? (float *)malloc(new_cap * sizeof(float)) : NULL;
    uint8_t *fold = m->fold ? (uint8_t *)calloc(new_cap, 1) : NULL;
    if (!keys || !used || (m->val && !val) || (m->tri && !tri) || (m->score && !score) || (m->fold && !fold)) {
        free(keys); free(used); free(val); free(tri); free(score); free(fold);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < old_cap; ++i) {
        size_t s;
        if (!m->used[i]) continue;
        s = fq_hash(m->keys[i], mask);
        while (used[s]) s = (s + 1) & mask;
        used[s] = 1;
        keys[s] = m->keys[i];
        if (val) val[s] = m->val[i];
        if (tri) tri[s] = m->tri[i];
        if (score) score[s] = m->score[i];
        if (fold) fold[s] = m->fold[i];
    }
    free(m->keys); free(m->used); free(m->val); free(m->tri); free(m->score); free(m->fold);
    m->keys = keys; m->used = used; m->val = val; m->tri = tri; m->score = score; m->fold = fold;
    m->cap = new_cap;
    return GEOMLIB_MESH_SUCCESS;
}

/* Slot holding key, inserting it if absent; *created reports an insert.
 * Returns SIZE_MAX on allocation failure. */
static size_t fq_map_slot(fq_map *m, uint64_t key, int *created)
{
    size_t mask, s;
    if ((m->count + 1) * 2 > m->cap && fq_map_grow(m) != GEOMLIB_MESH_SUCCESS) return SIZE_MAX;
    mask = m->cap - 1;
    s = fq_hash(key, mask);
    while (m->used[s]) {
        if (m->keys[s] == key) {
            if (created) *created = 0;
            return s;
        }
        s = (s + 1) & mask;
    }
    m->used[s] = 1;
    m->keys[s] = key;
    ++m->count;
    if (created) *created = 1;
    return s;
}

static size_t fq_map_find(const fq_map *m, uint64_t key)
{
    size_t mask = m->cap - 1, s = fq_hash(key, mask);
    if (!m->cap) return SIZE_MAX;
    while (m->used[s]) {
        if (m->keys[s] == key) return s;
        s = (s + 1) & mask;
    }
    return SIZE_MAX;
}

/* 2D helpers in a triangle's local frame. */
static float fq_cross2(float ax, float ay, float bx, float by) { return ax * by - ay * bx; }

/* Barycentric coordinates of (x, y) with respect to a 2D triangle; returns
 * the minimum weight (negative = outside). */
static float fq_bary(float px, float py, float ax, float ay, float bx, float by,
                     float cx, float cy, float *w)
{
    float d = fq_cross2(bx - ax, by - ay, cx - ax, cy - ay);
    if (fabsf(d) < 1e-20f) {
        w[0] = w[1] = w[2] = 0.0f;
        return -1.0f;
    }
    w[0] = fq_cross2(bx - px, by - py, cx - px, cy - py) / d;
    w[1] = fq_cross2(cx - px, cy - py, ax - px, ay - py) / d;
    w[2] = 1.0f - w[0] - w[1];
    return fminf(w[0], fminf(w[1], w[2]));
}

/* Combed absolute field angle per triangle: propagate a consistent 90-degree
 * rotation across the mesh by breadth-first search, transporting the field
 * direction across each shared edge. beta[f] is the field angle in face f's
 * frame plus the chosen multiple of 90 degrees. */
static int fq_comb_field(const geomlib_trimesh *m, const qm_edgeset *es,
                         const float *alpha, float *beta)
{
    size_t T = m->triangle_count, i, nn = 0;
    size_t *off = NULL, *fill = NULL;
    uint32_t *adj = NULL, *adje = NULL, *queue = NULL;
    uint8_t *seen = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    off = (size_t *)calloc(T + 1, sizeof(size_t));
    fill = (size_t *)calloc(T ? T : 1, sizeof(size_t));
    adj = (uint32_t *)malloc((2 * es->count + 1) * sizeof(uint32_t));
    adje = (uint32_t *)malloc((2 * es->count + 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((T ? T : 1) * sizeof(uint32_t));
    seen = (uint8_t *)calloc(T ? T : 1, 1);
    if (!off || !fill || !adj || !adje || !queue || !seen) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < es->count; ++i) {
        if (es->edges[i].f0 == QM_INVALID || es->edges[i].f1 == QM_INVALID) continue;
        ++off[es->edges[i].f0 + 1];
        ++off[es->edges[i].f1 + 1];
    }
    for (i = 1; i <= T; ++i) off[i] += off[i - 1];
    for (i = 0; i < es->count; ++i) {
        uint32_t a, b;
        if (es->edges[i].f0 == QM_INVALID || es->edges[i].f1 == QM_INVALID) continue;
        a = es->edges[i].f0; b = es->edges[i].f1;
        adj[off[a] + fill[a]] = b; adje[off[a] + fill[a]] = (uint32_t)i; ++fill[a];
        adj[off[b] + fill[b]] = a; adje[off[b] + fill[b]] = (uint32_t)i; ++fill[b];
    }
    for (nn = 0; nn < T; ++nn) {
        size_t head = 0, tail = 0;
        if (seen[nn]) continue;
        seen[nn] = 1;
        beta[nn] = alpha[nn];
        queue[tail++] = (uint32_t)nn;
        while (head < tail) {
            uint32_t t = queue[head++], k2;
            for (k2 = (uint32_t)off[t]; k2 < off[t + 1]; ++k2) {
                uint32_t nb = adj[k2];
                const qm_edge *e = &es->edges[adje[k2]];
                geomlib_vec3 p0 = m->vertices[e->v0], p1 = m->vertices[e->v1];
                geomlib_vec3 axis = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
                geomlib_vec3 nt, nnb, e1t, e2t, e1n, e2n, d, dt;
                float phi, ca, sa, kf, q;
                if (seen[nb]) continue;
                nt = geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[m->indices[3 * t + 1]], m->vertices[m->indices[3 * t]]),
                                                               geomlib_vec3_sub(m->vertices[m->indices[3 * t + 2]], m->vertices[m->indices[3 * t]])));
                nnb = geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[m->indices[3 * nb + 1]], m->vertices[m->indices[3 * nb]]),
                                                                geomlib_vec3_sub(m->vertices[m->indices[3 * nb + 2]], m->vertices[m->indices[3 * nb]])));
                {
                    geomlib_vec3 t0 = geomlib_vec3_normalize(geomlib_vec3_sub(m->vertices[m->indices[3 * t + 1]], m->vertices[m->indices[3 * t]]));
                    e1t = t0; e2t = geomlib_vec3_cross(nt, t0);
                    t0 = geomlib_vec3_normalize(geomlib_vec3_sub(m->vertices[m->indices[3 * nb + 1]], m->vertices[m->indices[3 * nb]]));
                    e1n = t0; e2n = geomlib_vec3_cross(nnb, t0);
                }
                phi = atan2f(geomlib_vec3_dot(geomlib_vec3_cross(nt, nnb), axis),
                             geomlib_vec3_dot(nt, nnb));
                ca = cosf(phi); sa = sinf(phi);
                d = geomlib_vec3_add(geomlib_vec3_mul(e1t, cosf(beta[t])),
                                     geomlib_vec3_mul(e2t, sinf(beta[t])));
                {
                    geomlib_vec3 kxv = geomlib_vec3_cross(axis, d);
                    float kdv = geomlib_vec3_dot(axis, d);
                    dt = geomlib_vec3_add(geomlib_vec3_add(geomlib_vec3_mul(d, ca), geomlib_vec3_mul(kxv, sa)),
                                          geomlib_vec3_mul(axis, kdv * (1.0f - ca)));
                }
                dt = geomlib_vec3_sub(dt, geomlib_vec3_mul(nnb, geomlib_vec3_dot(dt, nnb)));
                {
                    float at = atan2f(geomlib_vec3_dot(dt, e2n), geomlib_vec3_dot(dt, e1n));
                    q = 0.5f * (float)M_PI;
                    kf = floorf((at - alpha[nb]) / q + 0.5f);
                    beta[nb] = alpha[nb] + kf * q;
                }
                seen[nb] = 1;
                queue[tail++] = nb;
            }
        }
    }
done:
    free(off); free(fill); free(adj); free(adje); free(queue); free(seen);
    return rc;
}

/* Directed corner map (a -> b) for fan/ring traversal. */
typedef struct fq_diredge {
    uint32_t a, b, corner;
} fq_diredge;

/* Ordered one-ring of v (neighbour vertices, cyclic if the fan is closed).
 * Returns the count written, or 0 if the vertex has no corners. */
/* Quarter index of the 4-RoSy field at every vertex (0 = regular). The
 * winding of the field around the ordered ring, measured after transporting
 * each neighbour's direction into v's frame, is 4 * index. */
/* Extend the seam set with branch cuts from singular vertices to the existing
 * seam, so the field is trivialized on the cut mesh. The quarter index sums to
 * 4 * chi over the mesh (Poincare-Hopf). */
static int fq_branch_cuts(const geomlib_trimesh *m,
                          const geomlib_orientation_field *field,
                          uint32_t **seams_io, size_t *ns_io)
{
    int32_t *quart = NULL;
    geomlib_vertex_adjacency adj = {0};
    uint32_t *parent = NULL, *queue = NULL, *out = NULL;
    uint8_t *is_seam_v = NULL, *seen = NULL;
    size_t nv = m->vertex_count, i, ns = *ns_io, nextra = 0, cap = 0;
    int rc, sum_q = 0, nsing = 0;

    /* Exact singularity index (integer matching + transport holonomy, with an
     * index-consistent rounding so the sum is 4*chi). The old raw ring-angle
     * detector sums to -24 on the sphere, so cuts built from it do not
     * trivialize the field and the combed UV folds. FQ_RAWINDEX restores the
     * old detector for comparison. */
    rc = geomlib_orientation_field_index(m, field, &quart);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: singularity index failed rc=%d\n", rc);
        return rc;
    }
    for (i = 0; i < nv; ++i) { sum_q += quart[i]; nsing += quart[i] != 0; }
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: singular vertices=%d quarter index sum=%d (4*chi), seam edges=%zu\n",
                nsing, sum_q, ns);
    if (!nsing) { free(quart); return GEOMLIB_MESH_SUCCESS; }

    adj = geomlib_build_vertex_adjacency(m);
    is_seam_v = (uint8_t *)calloc(nv ? nv : 1, 1);
    seen = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!adj.neighbor_counts || !is_seam_v || !seen || !parent || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < ns; ++i) { is_seam_v[(*seams_io)[2 * i]] = 1; is_seam_v[(*seams_io)[2 * i + 1]] = 1; }
    /* Open meshes: seed the cut paths from the input boundary as well, so the
     * cut tree attaches to it. An interior cut tree alone opens a second
     * boundary loop (the cut mesh is then an annulus, not a disk). */
    {
        qm_edgeset bset;
        if (qm_build_edges(m, &bset) == GEOMLIB_MESH_SUCCESS) {
            size_t e;
            for (e = 0; e < bset.count; ++e) {
                const qm_edge *ed = &bset.edges[e];
                if (ed->f0 != QM_INVALID && ed->f1 == QM_INVALID) {
                    is_seam_v[ed->v0] = 1;
                    is_seam_v[ed->v1] = 1;
                }
            }
            qm_edgeset_free(&bset);
        }
    }
    {
        size_t head = 0, tail = 0;
        for (i = 0; i < nv; ++i)
            if (is_seam_v[i]) { seen[i] = 1; parent[i] = (uint32_t)i; queue[tail++] = (uint32_t)i; }
        while (head < tail) {
            uint32_t x = queue[head++];
            for (i = 0; i < adj.neighbor_counts[x]; ++i) {
                uint32_t y = adj.neighbors[x][i];
                if (seen[y]) continue;
                seen[y] = 1;
                parent[y] = x;
                queue[tail++] = y;
            }
        }
    }
    for (i = 0; i < nv; ++i) {
        uint32_t x;
        if (!quart[i] || is_seam_v[i] || !seen[i]) continue;
        x = (uint32_t)i;
        while (!is_seam_v[x]) {
            if (nextra + 2 > cap) {
                cap = cap ? 2 * cap : 64;
                out = (uint32_t *)realloc(out, 2 * cap * sizeof(uint32_t));
                if (!out) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            }
            out[2 * nextra] = x;
            out[2 * nextra + 1] = parent[x];
            ++nextra;
            x = parent[x];
        }
        is_seam_v[i] = 1;
    }
    if (nextra) {
        uint32_t *grown = (uint32_t *)realloc(*seams_io, 2 * (ns + nextra) * sizeof(uint32_t));
        if (!grown) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        memcpy(grown + 2 * ns, out, 2 * nextra * sizeof(uint32_t));
        *seams_io = grown;
        *ns_io = ns + nextra;
    }
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: branch cuts added=%zu total seam edges=%zu\n", nextra, *ns_io);
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(out);
    free(quart);
    free(is_seam_v);
    free(seen);
    free(parent);
    free(queue);
    if (adj.neighbor_counts) geomlib_vertex_adjacency_free(&adj);
    return rc;
}

/* Extend the cut graph so every picked field-cone vertex lies on a seam
 * with seam degree >= 2.  A negative cone (valence > 4, total UV angle
 * > 360 degrees) needs at least two cut copies; attaching the cone through a
 * shortest path to the current seam graph and adding one dangling slit to a
 * fresh neighbour gives two boundary copies while keeping the cut graph a
 * tree extension (still a disk). */
static int fq_connect_cones_to_seams(const geomlib_trimesh *m,
                                     const int32_t *cones,
                                     uint32_t **seams_io, size_t *ns_io)
{
    geomlib_vertex_adjacency adj = {0};
    uint32_t *parent = NULL, *queue = NULL;
    uint8_t *is_seam_v = NULL, *seen = NULL;
    size_t nv = m->vertex_count, i, ns = *ns_io, nextra = 0, cap = ns;
    uint32_t *seams = *seams_io;
    int need = 0;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!cones || ns == 0) return GEOMLIB_MESH_SUCCESS;
    is_seam_v = (uint8_t *)calloc(nv ? nv : 1, 1);
    seen = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!is_seam_v || !seen || !parent || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < ns; ++i) {
        is_seam_v[seams[2 * i]] = 1;
        is_seam_v[seams[2 * i + 1]] = 1;
    }
    for (i = 0; i < nv; ++i)
        if (cones[i] != 0 && !is_seam_v[i]) need = 1;
    if (!need) goto done;
    adj = geomlib_build_vertex_adjacency(m);
    if (!adj.neighbor_counts) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t head = 0, tail = 0;
        for (i = 0; i < nv; ++i)
            if (is_seam_v[i]) { seen[i] = 1; parent[i] = (uint32_t)i; queue[tail++] = (uint32_t)i; }
        while (head < tail) {
            uint32_t x = queue[head++];
            for (i = 0; i < adj.neighbor_counts[x]; ++i) {
                uint32_t y = adj.neighbors[x][i];
                if (seen[y]) continue;
                seen[y] = 1;
                parent[y] = x;
                queue[tail++] = (uint32_t)y;
            }
        }
    }
    for (i = 0; i < nv; ++i) {
        uint32_t x;
        if (cones[i] == 0 || is_seam_v[i]) continue;
        x = (uint32_t)i;
        if (!seen[x]) continue;
        while (!is_seam_v[x]) {
            if (ns + nextra + 1 > cap) {
                uint32_t *grown;
                size_t ncap = cap ? 2 * cap : 64;
                if (ncap < ns + nextra + 1) ncap = ns + nextra + 1;
                grown = (uint32_t *)realloc(seams, 2 * ncap * sizeof(uint32_t));
                if (!grown) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                seams = grown;
                cap = ncap;
            }
            seams[2 * (ns + nextra)] = x;
            seams[2 * (ns + nextra) + 1] = parent[x];
            ++nextra;
            is_seam_v[x] = 1;
            x = parent[x];
        }
    }
    /* Give every negative cone a dangling slit to a fresh neighbour until it
     * has at least seam degree 2. */
    {
        uint32_t *seamdeg = (uint32_t *)calloc(nv ? nv : 1, sizeof(uint32_t));
        if (!seamdeg) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (i = 0; i < ns + nextra; ++i) {
            seamdeg[seams[2 * i]]++;
            seamdeg[seams[2 * i + 1]]++;
        }
        for (i = 0; i < nv; ++i) {
            uint32_t y;
            if (cones[i] >= 0 || seamdeg[i] >= 2) continue;
            for (y = 0; y < adj.neighbor_counts[i]; ++y) {
                uint32_t nb = adj.neighbors[i][y];
                size_t e;
                int present = 0;
                if (seamdeg[nb] != 0) continue;
                for (e = 0; e < ns + nextra; ++e) {
                    uint32_t ea = seams[2 * e], eb = seams[2 * e + 1];
                    if ((ea == (uint32_t)i && eb == nb) || (ea == nb && eb == (uint32_t)i)) {
                        present = 1;
                        break;
                    }
                }
                if (present) continue;
                if (ns + nextra + 1 > cap) {
                    uint32_t *grown;
                    size_t ncap = cap ? 2 * cap : 64;
                    if (ncap < ns + nextra + 1) ncap = ns + nextra + 1;
                    grown = (uint32_t *)realloc(seams, 2 * ncap * sizeof(uint32_t));
                    if (!grown) { free(seamdeg); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                    seams = grown;
                    cap = ncap;
                }
                seams[2 * (ns + nextra)] = (uint32_t)i;
                seams[2 * (ns + nextra) + 1] = nb;
                ++nextra;
                seamdeg[i]++;
                seamdeg[nb]++;
                break;
            }
        }
        free(seamdeg);
    }
    if (nextra) *ns_io = ns + nextra;
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: cone seam paths added=%zu total seam edges=%zu\n",
                nextra, *ns_io);
done:
    *seams_io = seams;
    free(is_seam_v); free(seen); free(parent); free(queue);
    if (adj.neighbor_counts) geomlib_vertex_adjacency_free(&adj);
    return rc;
}

/* Discrete conformal vertex scaling for prescribed cone angles.
 * Edge lengths scale as l_ij = l0_ij * exp((u_i+u_j)/2).  The curvature
 * K_i = 2*pi - sum(angles at i) is driven to target K_i = cones[i]*pi/2
 * (regular vertices 0) by Newton with a cotangent-Laplacian CG solve.  The
 * target sum matches 2*pi*chi by construction of the cone set. */
static double fq_vs_angle(double a, double b, double c)
{
    double v = (b * b + c * c - a * a) / (2.0 * b * c);
    if (v < -1.0 + 1e-14) v = -1.0 + 1e-14;
    if (v > 1.0 - 1e-14) v = 1.0 - 1e-14;
    return acos(v);
}

static void fq_vs_curvature(const geomlib_trimesh *m, const double *l0a,
                            const double *l0b, const double *l0c, const double *u,
                            double *Ai, double *Aj, double *Ak, double *K)
{
    size_t T = m->triangle_count;
    for (size_t t = 0; t < T; ++t) {
        uint32_t i = m->indices[3 * t], j = m->indices[3 * t + 1], k = m->indices[3 * t + 2];
        double a = l0a[t] * exp(0.5 * (u[j] + u[k]));
        double b = l0b[t] * exp(0.5 * (u[i] + u[k]));
        double c = l0c[t] * exp(0.5 * (u[i] + u[j]));
        double ai = fq_vs_angle(a, b, c);
        double aj = fq_vs_angle(b, c, a);
        double ak = fq_vs_angle(c, a, b);
        if (Ai) Ai[t] = ai;
        if (Aj) Aj[t] = aj;
        if (Ak) Ak[t] = ak;
        K[i] -= ai;
        K[j] -= aj;
        K[k] -= ak;
    }
}

static void fq_vs_laplacian_mv(const geomlib_trimesh *m, const double *wi,
                               const double *wj, const double *wk,
                               const double *x, double *y)
{
    size_t T = m->triangle_count;
    memset(y, 0, m->vertex_count * sizeof(double));
    for (size_t t = 0; t < T; ++t) {
        uint32_t i = m->indices[3 * t], j = m->indices[3 * t + 1], k = m->indices[3 * t + 2];
        double d;
        d = wi[t] * (x[j] - x[k]);
        y[j] += d; y[k] -= d;
        d = wj[t] * (x[i] - x[k]);
        y[i] += d; y[k] -= d;
        d = wk[t] * (x[i] - x[j]);
        y[i] += d; y[j] -= d;
    }
}

/* P5 factors its field and metric systems instead of running CG. The
 * FQ_CONT_PEN experiment keeps CG: its recoveries were measured on those
 * iterates and flip under rounding-level input changes. */
static int fq_use_direct(const geomlib_quadremesh_params *p)
{
    return p->field_p5 && !getenv("FQ_CONT_PEN");
}

/* Solve the mean-zero cotangent system L x = b directly by pinning the last
 * vertex. Fails when L is not positive definite on the reduced space. */
static int fq_vs_solve_direct(const geomlib_trimesh *m, const double *wi,
                              const double *wj, const double *wk,
                              const double *b, double *x)
{
    size_t T = m->triangle_count, n = m->vertex_count - 1, nnz = 0, t, v;
    uint32_t *rows, *cols;
    double *vals, mean = 0.0;
    geomlib_spmat A;
    geomlib_chol chol;
    int e, rc = GEOMLIB_SPARSE_ERROR_MEMORY;
    if (n == 0) return GEOMLIB_SPARSE_ERROR_INVALID;
    rows = (uint32_t *)malloc(12 * T * sizeof(uint32_t));
    cols = (uint32_t *)malloc(12 * T * sizeof(uint32_t));
    vals = (double *)malloc(12 * T * sizeof(double));
    if (!rows || !cols || !vals) goto done;
    for (t = 0; t < T; ++t) {
        const uint32_t *f = &m->indices[3 * t];
        double w[3];
        w[0] = wi[t]; w[1] = wj[t]; w[2] = wk[t];
        for (e = 0; e < 3; ++e) {
            uint32_t p = f[(e + 1) % 3], q = f[(e + 2) % 3];
            if (p < n) { rows[nnz] = p; cols[nnz] = p; vals[nnz++] = w[e]; }
            if (q < n) { rows[nnz] = q; cols[nnz] = q; vals[nnz++] = w[e]; }
            if (p < n && q < n) {
                rows[nnz] = p; cols[nnz] = q; vals[nnz++] = -w[e];
                rows[nnz] = q; cols[nnz] = p; vals[nnz++] = -w[e];
            }
        }
    }
    rc = geomlib_spmat_from_triplets(rows, cols, vals, nnz, n, n, &A);
    if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
    rc = geomlib_chol_factor(&A, &chol);
    geomlib_spmat_free(&A);
    if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
    geomlib_chol_solve(&chol, b, x);
    geomlib_chol_free(&chol);
    x[n] = 0.0;
    for (v = 0; v <= n; ++v) mean += x[v];
    mean /= (double)(n + 1);
    for (v = 0; v <= n; ++v) x[v] -= mean;
    if (!isfinite(mean)) rc = GEOMLIB_SPARSE_ERROR_INVALID;
done:
    free(rows); free(cols); free(vals);
    return rc;
}

static int fq_discrete_conformal_metric(const geomlib_trimesh *work,
                                        const int32_t *cones, int direct,
                                        double **u_out)
{
    size_t V = work->vertex_count, T = work->triangle_count, v, t;
    double *l0a = NULL, *l0b = NULL, *l0c = NULL, *u = NULL;
    double *K = NULL, *Kt = NULL;
    double *wi = NULL, *wj = NULL, *wk = NULL, *x = NULL;
    double *r = NULL, *p = NULL, *Ap = NULL, *delta = NULL;
    int ok = 0, nit;
    if (!work || !cones || !u_out || V == 0 || T == 0) return GEOMLIB_MESH_ERROR_INVALID;
    *u_out = NULL;
    l0a = (double *)malloc(T * sizeof(double));
    l0b = (double *)malloc(T * sizeof(double));
    l0c = (double *)malloc(T * sizeof(double));
    u = (double *)calloc(V, sizeof(double));
    K = (double *)malloc(V * sizeof(double));
    Kt = (double *)calloc(V, sizeof(double));
    wi = (double *)malloc(T * sizeof(double));
    wj = (double *)malloc(T * sizeof(double));
    wk = (double *)malloc(T * sizeof(double));
    x = (double *)malloc(V * sizeof(double));
    r = (double *)malloc(V * sizeof(double));
    p = (double *)malloc(V * sizeof(double));
    Ap = (double *)malloc(V * sizeof(double));
    delta = (double *)malloc(V * sizeof(double));
    if (!l0a || !l0b || !l0c || !u || !K || !Kt || !wi || !wj || !wk ||
        !x || !r || !p || !Ap || !delta) goto done;
    for (t = 0; t < T; ++t) {
        uint32_t i = work->indices[3 * t], j = work->indices[3 * t + 1], k = work->indices[3 * t + 2];
        geomlib_vec3 e;
        e = geomlib_vec3_sub(work->vertices[j], work->vertices[k]);
        l0a[t] = (double)geomlib_vec3_length(e);
        e = geomlib_vec3_sub(work->vertices[i], work->vertices[k]);
        l0b[t] = (double)geomlib_vec3_length(e);
        e = geomlib_vec3_sub(work->vertices[i], work->vertices[j]);
        l0c[t] = (double)geomlib_vec3_length(e);
        if (!(l0a[t] > 1e-20) || !(l0b[t] > 1e-20) || !(l0c[t] > 1e-20)) goto done;
    }
    for (v = 0; v < V; ++v) Kt[v] = (double)cones[v] * (0.5 * 3.14159265358979323846);
    for (nit = 0; nit < 20; ++nit) {
        double maxerr = 0.0, l2 = 0.0;
        for (v = 0; v < V; ++v) K[v] = 2.0 * 3.14159265358979323846;
        fq_vs_curvature(work, l0a, l0b, l0c, u, wi, wj, wk, K);
        for (v = 0; v < V; ++v) {
            double e = K[v] - Kt[v];
            if (fabs(e) > maxerr) maxerr = fabs(e);
            l2 += e * e;
        }
        l2 = sqrt(l2 / (double)V);
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: metric newton %d maxerr=%.3g l2=%.3g\n", nit, maxerr, l2);
        if (maxerr < 1e-8) { ok = 1; break; }
        /* Recompute weights from angles; fq_vs_curvature stored angles in wi/wj/wk. */
        for (t = 0; t < T; ++t) {
            double si = sin(wi[t]), sj = sin(wj[t]), sk = sin(wk[t]);
            wi[t] = (si > 1e-14) ? 0.5 * cos(wi[t]) / si : 0.0;
            wj[t] = (sj > 1e-14) ? 0.5 * cos(wj[t]) / sj : 0.0;
            wk[t] = (sk > 1e-14) ? 0.5 * cos(wk[t]) / sk : 0.0;
        }
        /* CG solve L delta = Kt - K, with mean-zero projection (L has
         * constant nullspace). */
        {
            double rhs_mean = 0.0, r2 = 0.0, b2 = 0.0;
            size_t it;
            int cg_broken = 0, solved;
            for (v = 0; v < V; ++v) {
                r[v] = Kt[v] - K[v];
                rhs_mean += r[v];
            }
            rhs_mean /= (double)V;
            for (v = 0; v < V; ++v) {
                r[v] -= rhs_mean;
                b2 += r[v] * r[v];
            }
            /* CG handles the indefinite case the factorization rejects. */
            solved = direct && fq_vs_solve_direct(work, wi, wj, wk, r, x) == GEOMLIB_SPARSE_SUCCESS;
            if (!solved)
                for (v = 0; v < V; ++v) { x[v] = 0.0; p[v] = r[v]; }
            r2 = b2;
            for (it = 0; it < 3000 && !solved; ++it) {
                double pAp = 0.0, alpha, r2new = 0.0, mean;
                if (sqrt(r2) <= 1e-12 * fmax(1.0, sqrt(b2))) break;
                fq_vs_laplacian_mv(work, wi, wj, wk, p, Ap);
                mean = 0.0;
                for (v = 0; v < V; ++v) mean += Ap[v];
                mean /= (double)V;
                for (v = 0; v < V; ++v) { Ap[v] -= mean; pAp += p[v] * Ap[v]; }
                if (pAp <= 1e-30) { cg_broken = 1; break; }
                alpha = r2 / pAp;
                for (v = 0; v < V; ++v) {
                    x[v] += alpha * p[v];
                    r[v] -= alpha * Ap[v];
                    r2new += r[v] * r[v];
                }
                for (v = 0; v < V; ++v) p[v] = r[v] + (r2new / r2) * p[v];
                r2 = r2new;
            }
            if (cg_broken) {
                /* Cotangent weights are not guaranteed positive for a
                 * non-Delaunay cut mesh; fall back to a mean-zero gradient
                 * step so line search can still reduce the curvature error. */
                double dm = 0.0;
                for (v = 0; v < V; ++v) { delta[v] = Kt[v] - K[v]; dm += delta[v]; }
                dm /= (double)V;
                for (v = 0; v < V; ++v) delta[v] -= dm;
            } else {
                for (v = 0; v < V; ++v) delta[v] = x[v];
            }
        }
        /* Backtracking line search on the curvature residual. */
        {
            double step = 1.0, l2n = 0.0;
            int li;
            for (li = 0; li < 24; ++li) {
                for (v = 0; v < V; ++v) u[v] += step * delta[v];
                memset(K, 0, V * sizeof(double));
                for (v = 0; v < V; ++v) K[v] = 2.0 * 3.14159265358979323846;
                fq_vs_curvature(work, l0a, l0b, l0c, u, NULL, NULL, NULL, K);
                l2n = 0.0;
                for (v = 0; v < V; ++v) {
                    double e = K[v] - Kt[v];
                    l2n += e * e;
                }
                l2n = sqrt(l2n / (double)V);
                if (isfinite(l2n) && l2n < l2 * (1.0 - 1e-4)) break;
                for (v = 0; v < V; ++v) u[v] -= step * delta[v];
                step *= 0.5;
            }
            (void)l2n;
        }
    }
    if (ok) {
        *u_out = u;
        u = NULL;
    }
done:
    free(l0a); free(l0b); free(l0c); free(u);
    free(K); free(Kt); free(wi); free(wj); free(wk);
    free(x); free(r); free(p); free(Ap); free(delta);
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

static double fq_metric_edge_len(const geomlib_trimesh *cut, const uint32_t *orig,
                                 const double *u, uint32_t a, uint32_t b)
{
    geomlib_vec3 e = geomlib_vec3_sub(cut->vertices[b], cut->vertices[a]);
    double l = (double)geomlib_vec3_length(e);
    uint32_t oa = orig ? orig[a] : a, ob = orig ? orig[b] : b;
    return l * exp(0.5 * (u[oa] + u[ob]));
}

/* Develop the scaled flat metric on the cut disk by triangle placement along
 * the dual spanning tree.  Returns UV positions per cut vertex. */
static int fq_develop_metric_uv(const geomlib_trimesh *work,
                                const geomlib_trimesh *cut,
                                const uint32_t *orig,
                                const double *u,
                                double **uvx_out, double **uvy_out)
{
    size_t T = cut->triangle_count, V = cut->vertex_count, t, i;
    qm_edgeset es;
    int *head = NULL, *to = NULL, *next = NULL;
    uint32_t *ea = NULL, *eb = NULL;
    double *ux = NULL, *uy = NULL;
    uint8_t *pt = NULL, *pv = NULL;
    uint32_t *queue = NULL;
    size_t nhe = 0, qh = 0, qt = 0;
    int ok = 0;
    (void)work;
    memset(&es, 0, sizeof(es));
    if (!cut || !orig || !u || !uvx_out || !uvy_out || T == 0 || V == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (qm_build_edges(cut, &es) != GEOMLIB_MESH_SUCCESS) return GEOMLIB_MESH_ERROR_MEMORY;
    head = (int *)malloc(T * sizeof(int));
    to = (int *)malloc((es.count ? es.count : 1) * 4 * sizeof(int));
    next = (int *)malloc((es.count ? es.count : 1) * 4 * sizeof(int));
    ea = (uint32_t *)malloc((es.count ? es.count : 1) * 4 * sizeof(uint32_t));
    eb = (uint32_t *)malloc((es.count ? es.count : 1) * 4 * sizeof(uint32_t));
    if (!head || !to || !next || !ea || !eb) goto done;
    for (t = 0; t < T; ++t) head[t] = -1;
    for (i = 0; i < es.count; ++i) {
        const qm_edge *ed = &es.edges[i];
        if (ed->f0 == QM_INVALID || ed->f1 == QM_INVALID) continue;
        {
            size_t a = (size_t)ed->f0, b = (size_t)ed->f1;
            to[nhe] = (int)b; ea[nhe] = ed->v0; eb[nhe] = ed->v1;
            next[nhe] = head[a]; head[a] = (int)nhe; ++nhe;
            to[nhe] = (int)a; ea[nhe] = ed->v0; eb[nhe] = ed->v1;
            next[nhe] = head[b]; head[b] = (int)nhe; ++nhe;
        }
    }
    ux = (double *)calloc(V, sizeof(double));
    uy = (double *)calloc(V, sizeof(double));
    pt = (uint8_t *)calloc(T, 1);
    pv = (uint8_t *)calloc(V, 1);
    queue = (uint32_t *)malloc(T * sizeof(uint32_t));
    if (!ux || !uy || !pt || !pv || !queue) goto done;
    {
        uint32_t a = cut->indices[0], b = cut->indices[1], c = cut->indices[2];
        double lab = fq_metric_edge_len(cut, orig, u, a, b);
        double lac = fq_metric_edge_len(cut, orig, u, a, c);
        double lbc = fq_metric_edge_len(cut, orig, u, b, c);
        double x, y2, y;
        if (!(lab > 1e-20)) goto done;
        x = (lac * lac + lab * lab - lbc * lbc) / (2.0 * lab);
        y2 = lac * lac - x * x;
        if (y2 < 0.0) y2 = 0.0;
        y = sqrt(y2);
        ux[a] = 0.0; uy[a] = 0.0;
        ux[b] = lab; uy[b] = 0.0;
        ux[c] = x; uy[c] = y;
        pv[a] = pv[b] = pv[c] = 1;
        pt[0] = 1;
        queue[qt++] = 0;
    }
    while (qh < qt) {
        uint32_t tt = queue[qh++];
        int e;
        for (e = head[tt]; e >= 0; e = next[e]) {
            uint32_t t2 = (uint32_t)to[e];
            uint32_t a = ea[e], b = eb[e], c = 0;
            int m;
            double dx, dy, L, lac, lbc, proj, h2, h, bx, by, px, py, x1, y1, x2, y2;
            double bestx, besty;
            if (pt[t2]) continue;
            for (m = 0; m < 3; ++m) if (cut->indices[3 * t2 + m] != a && cut->indices[3 * t2 + m] != b) c = cut->indices[3 * t2 + m];
            if (pv[c]) {
                pt[t2] = 1; queue[qt++] = t2; continue;
            }
            dx = ux[b] - ux[a]; dy = uy[b] - uy[a];
            L = hypot(dx, dy);
            if (!(L > 1e-20)) goto done;
            lac = fq_metric_edge_len(cut, orig, u, a, c);
            lbc = fq_metric_edge_len(cut, orig, u, b, c);
            proj = (lac * lac + L * L - lbc * lbc) / (2.0 * L);
            h2 = lac * lac - proj * proj;
            if (h2 < 0.0) h2 = 0.0;
            h = sqrt(h2);
            bx = ux[a] + proj * dx / L;
            by = uy[a] + proj * dy / L;
            px = -dy / L * h; py = dx / L * h;
            x1 = bx + px; y1 = by + py;
            x2 = bx - px; y2 = by - py;
            {
                double px[3], py[3], px2[3], py2[3];
                int m3;
                for (m3 = 0; m3 < 3; ++m3) {
                    uint32_t vv = cut->indices[3 * t2 + (size_t)m3];
                    if (vv == c) { px[m3] = x1; py[m3] = y1; px2[m3] = x2; py2[m3] = y2; }
                    else { px[m3] = ux[vv]; py[m3] = uy[vv]; px2[m3] = ux[vv]; py2[m3] = uy[vv]; }
                }
                {
                    double det1 = (px[1] - px[0]) * (py[2] - py[0]) - (py[1] - py[0]) * (px[2] - px[0]);
                    double det2 = (px2[1] - px2[0]) * (py2[2] - py2[0]) - (py2[1] - py2[0]) * (px2[2] - px2[0]);
                    if (det1 >= det2) { bestx = x1; besty = y1; }
                    else { bestx = x2; besty = y2; }
                }
            }
            ux[c] = bestx; uy[c] = besty; pv[c] = 1;
            pt[t2] = 1; queue[qt++] = t2;
        }
    }
    if (qt != T) goto done;
    *uvx_out = ux; *uvy_out = uy;
    ux = uy = NULL;
    ok = 1;
done:
    free(head); free(to); free(next); free(ea); free(eb);
    free(ux); free(uy); free(pt); free(pv); free(queue);
    qm_edgeset_free(&es);
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

/* Split seam-tip vertices so the cut boundary is a simple walk. A tip (seam
 * degree 1) pinches the disk: its corner fan is one sector but the boundary
 * visits it twice. Each tip fan is cut in half, assigning the second half to a
 * duplicate vertex at the same position; the seam edge then has distinct
 * endpoints on its two sides. orig (cut vertex -> input vertex) is extended
 * accordingly. */
static int fq_unpinch(geomlib_trimesh *m, const uint32_t *seams, size_t ns,
                      uint32_t **orig_io)
{
    size_t V = m->vertex_count, T = m->triangle_count, nc = 3 * T, i;
    uint32_t *seamdeg = NULL, *voff = NULL, *vcorners = NULL, *vfill = NULL;
    uint32_t *orig = orig_io ? *orig_io : NULL;
    uint32_t *neworig = NULL;
    size_t nsplit = 0, split_done = 0;
    int rc = GEOMLIB_MESH_SUCCESS;

    seamdeg = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    voff = (uint32_t *)calloc(V + 1, sizeof(uint32_t));
    vcorners = (uint32_t *)malloc((nc ? nc : 1) * sizeof(uint32_t));
    vfill = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    if (!seamdeg || !voff || !vcorners || !vfill) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < ns; ++i) { ++seamdeg[seams[2 * i]]; ++seamdeg[seams[2 * i + 1]]; }
    for (i = 0; i < V; ++i) if (seamdeg[i] == 1) ++nsplit;
    for (i = 0; i < nc; ++i) ++voff[m->indices[i] + 1];
    for (i = 0; i < V; ++i) voff[i + 1] += voff[i];
    memcpy(vfill, voff, (V + 1) * sizeof(uint32_t));
    for (i = 0; i < nc; ++i) vcorners[vfill[m->indices[i]]++] = (uint32_t)i;
    if (orig && nsplit) {
        neworig = (uint32_t *)malloc((V + nsplit) * sizeof(uint32_t));
        if (!neworig) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        memcpy(neworig, orig, V * sizeof(uint32_t));
    }

    for (i = 0; i < V && split_done < nsplit; ++i) {
        uint32_t fan[64], order[64];
        size_t valence = voff[i + 1] - voff[i], n = 0, k;
        uint32_t start = UINT32_MAX, v2;
        if (seamdeg[i] != 1) continue;
        if (valence > 64) continue;
        for (k = 0; k < valence; ++k) fan[k] = vcorners[voff[i] + k];
        /* Start at a corner whose *incoming* edge is the seam half-edge, so
         * the outgoing edge starts the walk along the fan. */
        for (k = 0; k < valence && start == UINT32_MAX; ++k) {
            uint32_t c = fan[k], f = c / 3, j = c % 3;
            uint32_t prv = m->indices[3 * f + (j + 2) % 3];
            size_t t;
            for (t = 0; t < ns; ++t)
                if ((seams[2 * t] == i && seams[2 * t + 1] == prv) ||
                    (seams[2 * t] == prv && seams[2 * t + 1] == i)) { start = c; break; }
        }
        if (start == UINT32_MAX) continue;
        /* Walk the fan across non-seam edges. */
        {
            uint32_t cur = start;
            while (n < valence) {
                uint32_t f = cur / 3, j = cur % 3;
                uint32_t nxt = m->indices[3 * f + (j + 1) % 3];
                uint32_t prv = m->indices[3 * f + (j + 2) % 3];
                size_t t;
                int is_seam = 0;
                order[n++] = cur;
                for (t = 0; t < ns; ++t)
                    if ((seams[2 * t] == i && seams[2 * t + 1] == nxt) ||
                        (seams[2 * t] == nxt && seams[2 * t + 1] == i)) { is_seam = 1; break; }
                if (is_seam) break;
                /* Corner across edge (i, nxt): find directed edge (nxt, i). */
                {
                    uint32_t next = UINT32_MAX;
                    size_t f2;
                    for (f2 = 0; f2 < m->triangle_count; ++f2) {
                        int q;
                        int hit = 0;
                        for (q = 0; q < 3; ++q)
                            if (m->indices[3 * f2 + q] == nxt &&
                                m->indices[3 * f2 + (q + 1) % 3] == i) { hit = 1; break; }
                        if (hit) { next = (uint32_t)(3 * f2 + (q + 1) % 3); break; }
                    }
                    if (next == UINT32_MAX || next == cur) break;
                    cur = next;
                }
                (void)prv;
            }
        }
        if (n < 2) continue;
        v2 = (uint32_t)m->vertex_count;
        if (geomlib_trimesh_add_vertex(m, m->vertices[i], NULL, NULL) != 0) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        if (neworig) neworig[v2] = orig[i];
        for (k = n / 2; k < n; ++k) m->indices[order[k]] = v2;
        ++split_done;
    }
    if (orig_io) {
        free(*orig_io);
        *orig_io = neworig;
        neworig = NULL;
    }
done:
    free(neworig);
    free(seamdeg);
    free(voff);
    free(vcorners);
    free(vfill);
    return rc;
}

/* Foldover-free local optimization of the UV map.
 *
 * Interior vertices move toward the average of their neighbours, but the step
 * is shortened to the largest fraction that keeps every incident triangle
 * positively oriented (the signed area is linear in the moved vertex, so the
 * limit is exact). The boundary is fixed. Each pass can only remove or keep
 * flips, never create one, and the Laplacian direction reduces distortion, so
 * this is a monotone local-global step with a hard injectivity guard. */
static void fq_untangle(const geomlib_trimesh *m, const uint8_t *isb,
                        double *u, double *v, int passes)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    uint32_t *toff = NULL, *tf = NULL;
    uint32_t *cnt = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    if (!cnt) return;
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) cnt[m->indices[3 * f + k]]++;
    toff = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    tf = (uint32_t *)malloc((F ? 3 * F : 1) * sizeof(uint32_t));
    if (!toff || !tf) { free(cnt); free(toff); free(tf); return; }
    toff[0] = 0;
    for (i = 0; i < V; ++i) toff[i + 1] = toff[i] + cnt[i];
    memset(cnt, 0, V * sizeof(uint32_t));
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) {
            uint32_t v = m->indices[3 * f + k];
            tf[toff[v] + cnt[v]++] = (uint32_t)f;
        }
    for (int pass = 0; pass < passes; ++pass) {
        int moved = 0;
        size_t flipped = 0;
        for (f = 0; f < F; ++f) {
            uint32_t a = m->indices[3 * f], b = m->indices[3 * f + 1], c = m->indices[3 * f + 2];
            if ((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]) < 0.0) ++flipped;
        }
        if (flipped == 0 && pass > 0) break;
        for (i = 0; i < V; ++i) {
            double du = 0.0, dv = 0.0, tmax = 1.0;
            size_t j;
            if (isb[i] || cnt[i] == 0) continue;
            for (j = 0; j < cnt[i]; ++j) {
                uint32_t t = tf[toff[i] + j];
                uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                         c = m->indices[3 * t + 2];
                du += (u[a] + u[b] + u[c]) / 3.0 - u[i];
                dv += (v[a] + v[b] + v[c]) / 3.0 - v[i];
            }
            du /= (double)cnt[i];
            dv /= (double)cnt[i];
            if (fabs(du) + fabs(dv) < 1e-12) continue;
            for (j = 0; j < cnt[i]; ++j) {
                uint32_t t = tf[toff[i] + j];
                uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                         c = m->indices[3 * t + 2];
                double ux[3] = {u[a], u[b], u[c]}, vx[3] = {v[a], v[b], v[c]};
                uint32_t vv[3] = {a, b, c};
                int kk;
                for (kk = 0; kk < 3; ++kk) if (vv[kk] == i) break;
                if (kk == 3) continue;
                double a0 = (ux[1] - ux[0]) * (vx[2] - vx[0]) - (ux[2] - ux[0]) * (vx[1] - vx[0]);
                /* Derivative of the signed area when vertex kk moves by (du,dv). */
                double a1;
                if (kk == 0) a1 = (vx[1] - vx[2]) * du + (ux[2] - ux[1]) * dv;
                else if (kk == 1) a1 = (vx[2] - vx[0]) * du + (ux[0] - ux[2]) * dv;
                else a1 = (vx[0] - vx[1]) * du + (ux[1] - ux[0]) * dv;
                if (a0 > 0.0 && a1 < 0.0) {
                    double lim = 0.9 * a0 / (-a1);
                    if (lim < tmax) tmax = lim;
                }
            }
            if (tmax > 1e-9) {
                u[i] += tmax * du;
                v[i] += tmax * dv;
                moved = 1;
            }
        }
        if (!moved) break;
    }
    free(cnt);
    free(toff);
    free(tf);
}

/* (edge key, quad) pair for the extraction cleanup. */
typedef struct fq_qkey {
    uint64_t key;
    uint32_t quad;
} fq_qkey;

static int fq_qkey_cmp(const void *pa, const void *pb)
{
    const fq_qkey *x = (const fq_qkey *)pa;
    const fq_qkey *y = (const fq_qkey *)pb;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    if (x->quad != y->quad) return x->quad < y->quad ? -1 : 1;
    return 0;
}

/* Debug-only: boundary loop count of a quad set. */
static size_t fq_debug_loops(const uint32_t *quads, size_t nq, size_t nv)
{
    fq_qkey *e = (fq_qkey *)malloc((nq ? 4 * nq : 1) * sizeof(fq_qkey));
    uint32_t *par = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    uint8_t *isb = (uint8_t *)calloc(nv ? nv : 1, 1);
    size_t i, loops = 0;
    if (!e || !par || !isb) { free(e); free(par); free(isb); return 0; }
    for (i = 0; i < nv; ++i) par[i] = (uint32_t)i;
    for (i = 0; i < nq; ++i)
        for (size_t k = 0; k < 4; ++k) {
            uint32_t a = quads[4 * i + k], b = quads[4 * i + (k + 1) % 4];
            e[4 * i + k].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
            e[4 * i + k].quad = (uint32_t)i;
        }
    qsort(e, 4 * nq, sizeof(fq_qkey), fq_qkey_cmp);
    for (i = 0; i < 4 * nq;) {
        size_t j = i + 1;
        while (j < 4 * nq && e[j].key == e[i].key) ++j;
        if (j - i == 1) {
            uint32_t a = (uint32_t)(e[i].key >> 32), b = (uint32_t)e[i].key;
            isb[a] = isb[b] = 1;
            while (par[a] != a) a = par[a];
            while (par[b] != b) b = par[b];
            if (a != b) par[a] = b;
        }
        i = j;
    }
    {
        uint8_t *seen = (uint8_t *)calloc(nv ? nv : 1, 1);
        if (seen) {
            for (i = 0; i < nv; ++i)
                if (isb[i]) {
                    uint32_t r = (uint32_t)i;
                    while (par[r] != r) r = par[r];
                    if (!seen[r]) { seen[r] = 1; ++loops; }
                }
            free(seen);
        }
    }
    free(e);
    free(par);
    free(isb);
    return loops;
}

/* Seam correspondence for P3: for each original seam edge find the two
 * boundary half-edges in the cut mesh (left/right side). */
typedef struct fq_seam_pair {
    uint32_t a0, b0; /* cut-mesh vertices on side 0 (directed as orig a->b) */
    uint32_t a1, b1; /* cut-mesh vertices on side 1 */
    uint32_t orig_a, orig_b;
    int32_t k;       /* period jump: side1 frame = R90^k * transported side0 */
} fq_seam_pair;

typedef struct fq_he_key {
    uint32_t a, b;
    uint32_t idx;
} fq_he_key;

typedef struct fq_bhe_key {
    uint32_t u, v;
    uint32_t a, b;
    uint32_t idx;
} fq_bhe_key;

static int fq_he_key_cmp(const void *pa, const void *pb)
{
    const fq_he_key *x = (const fq_he_key *)pa, *y = (const fq_he_key *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx ? 1 : 0);
}

static int fq_bhe_key_cmp(const void *pa, const void *pb)
{
    const fq_bhe_key *x = (const fq_bhe_key *)pa, *y = (const fq_bhe_key *)pb;
    if (x->u != y->u) return x->u < y->u ? -1 : 1;
    if (x->v != y->v) return x->v < y->v ? -1 : 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx ? 1 : 0);
}

static int fq_build_seam_pairs(const geomlib_trimesh *cut,
                               const uint32_t *orig_v,
                               const uint32_t *seam_edges,
                               size_t seam_count,
                               fq_seam_pair **out_pairs,
                               size_t *out_n)
{
    size_t F = cut->triangle_count, maxhe = 3 * F, i, m, np = 0;
    fq_he_key *all = NULL, *sorted = NULL;
    fq_bhe_key *bhe = NULL;
    uint8_t *used = NULL;
    size_t nhe = 0;
    fq_seam_pair *pairs = NULL;
    if (!cut || !orig_v || !seam_edges || !out_pairs || !out_n)
        return GEOMLIB_MESH_ERROR_INVALID;
    *out_pairs = NULL;
    *out_n = 0;
    all = (fq_he_key *)malloc((maxhe ? maxhe : 1) * sizeof(fq_he_key));
    sorted = (fq_he_key *)malloc((maxhe ? maxhe : 1) * sizeof(fq_he_key));
    bhe = (fq_bhe_key *)malloc((maxhe ? maxhe : 1) * sizeof(fq_bhe_key));
    used = (uint8_t *)calloc((maxhe ? maxhe : 1), 1);
    pairs = (fq_seam_pair *)malloc((seam_count ? seam_count : 1) * sizeof(fq_seam_pair));
    if (!all || !sorted || !bhe || !used || !pairs) {
        free(all); free(sorted); free(bhe); free(used); free(pairs);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < F; ++i) {
        uint32_t v0 = cut->indices[3 * i], v1 = cut->indices[3 * i + 1],
                 v2 = cut->indices[3 * i + 2];
        all[3 * i + 0].a = v0; all[3 * i + 0].b = v1; all[3 * i + 0].idx = (uint32_t)(3 * i + 0);
        all[3 * i + 1].a = v1; all[3 * i + 1].b = v2; all[3 * i + 1].idx = (uint32_t)(3 * i + 1);
        all[3 * i + 2].a = v2; all[3 * i + 2].b = v0; all[3 * i + 2].idx = (uint32_t)(3 * i + 2);
    }
    memcpy(sorted, all, maxhe * sizeof(fq_he_key));
    qsort(sorted, maxhe, sizeof(fq_he_key), fq_he_key_cmp);
    /* Boundary half-edges are those with no opposite directed half-edge. */
    for (i = 0; i < maxhe; ++i) {
        size_t lo = 0, hi = maxhe;
        int found = 0;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            uint32_t qa = all[i].b, qb = all[i].a;
            if (qa < sorted[mid].a || (qa == sorted[mid].a && qb < sorted[mid].b)) hi = mid;
            else if (qa > sorted[mid].a || (qa == sorted[mid].a && qb > sorted[mid].b)) lo = mid + 1;
            else { found = 1; break; }
        }
        if (!found) {
            uint32_t oa = orig_v[all[i].a], ob = orig_v[all[i].b];
            bhe[nhe].a = all[i].a;
            bhe[nhe].b = all[i].b;
            bhe[nhe].idx = all[i].idx;
            if (oa < ob) { bhe[nhe].u = oa; bhe[nhe].v = ob; }
            else { bhe[nhe].u = ob; bhe[nhe].v = oa; }
            ++nhe;
        }
    }
    qsort(bhe, nhe, sizeof(fq_bhe_key), fq_bhe_key_cmp);
    for (m = 0; m < seam_count; ++m) {
        uint32_t oa = seam_edges[2 * m], ob = seam_edges[2 * m + 1];
        uint32_t u = oa < ob ? oa : ob, v = oa < ob ? ob : oa;
        size_t lo = 0, hi = nhe, first, last, j, p1 = (size_t)-1, p2 = (size_t)-1;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (bhe[mid].u < u || (bhe[mid].u == u && bhe[mid].v < v)) lo = mid + 1;
            else hi = mid;
        }
        first = lo;
        for (j = first; j < nhe && bhe[j].u == u && bhe[j].v == v; ++j) {}
        last = j;
        if (last - first < 2) continue;
        /* Pick the boundary copy directed oa->ob as side 0, the other as side 1. */
        for (j = first; j < last; ++j) {
            uint32_t ha = bhe[j].a, hb = bhe[j].b;
            if (used[bhe[j].idx]) continue;
            if (orig_v[ha] == oa && orig_v[hb] == ob) p1 = j;
            else if (orig_v[ha] == ob && orig_v[hb] == oa) p2 = j;
        }
        if (p1 == (size_t)-1 || p2 == (size_t)-1) continue;
        if (bhe[p1].a == bhe[p2].a || bhe[p1].b == bhe[p2].b) continue;
        {
            uint32_t s0a = bhe[p1].a, s0b = bhe[p1].b;
            uint32_t s1a = bhe[p2].a, s1b = bhe[p2].b;
            uint32_t a1 = orig_v[s1a] == orig_v[s0a] ? s1a : s1b;
            uint32_t b1 = orig_v[s1a] == orig_v[s0a] ? s1b : s1a;
            pairs[np].a0 = s0a; pairs[np].b0 = s0b;
            pairs[np].a1 = a1; pairs[np].b1 = b1;
            pairs[np].orig_a = orig_v[s0a]; pairs[np].orig_b = orig_v[s0b];
            pairs[np].k = 0;
            used[bhe[p1].idx] = used[bhe[p2].idx] = 1;
            ++np;
        }
    }
    free(all); free(sorted); free(bhe); free(used);
    *out_pairs = pairs;
    *out_n = np;
    return GEOMLIB_MESH_SUCCESS;
}

/* Number of negatively oriented (folded) UV triangles. */
static size_t fq_count_flips(const geomlib_trimesh *m, const double *u, const double *v)
{
    size_t f, n = 0;
    for (f = 0; f < m->triangle_count; ++f) {
        uint32_t a = m->indices[3 * f], b = m->indices[3 * f + 1], c = m->indices[3 * f + 2];
        if ((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]) < 0.0) ++n;
    }
    return n;
}

/* Repair remaining folded triangles: for a flipped triangle, move one of its
 * interior corners along the gradient of its signed area just past the fold
 * line, guarded so no other incident triangle flips. Keeps the LSCM shape
 * (unlike the Tutte fallback) and can only reduce the local fold count. */
/* Weighted union-find over cut vertices with quarter-turn relations
 * x_v = R^rel[v] x_parent[v] + t. Iterative find with path compression. */
static int32_t fq_suf_find(int32_t *par, int8_t *rel, int32_t x, int *rot_out)
{
    int32_t root = x;
    int acc = 0;
    while (par[root] != root) {
        acc = (acc + rel[root]) & 3;
        root = par[root];
    }
    {
        int32_t cur = x;
        int cur_acc = 0;
        while (par[cur] != cur) {
            int32_t nx = par[cur];
            int8_t nr = rel[cur];
            par[cur] = root;
            rel[cur] = (int8_t)((acc - cur_acc) & 3);
            cur_acc = (cur_acc + nr) & 3;
            cur = nx;
        }
    }
    *rot_out = acc;
    return root;
}

/* Seam-coordinated untangle: moves each seam equivalence class rigidly by
 * x_v += R^{m_v} D (x_v = R^{m_v} x_root + T_v), which preserves every seam
 * relation x_side1 = R^k x_side0 + t. A class that carries a rotational
 * holonomy (some pair has m_side1 != k + m_side0) admits no nonzero move
 * invariant under it, so it is pinned instead. A line search keeps incident
 * triangles positively oriented. Returns the number of vertices moved. */
static size_t fq_untangle_seam(const geomlib_trimesh *m,
                               double *u, double *v, const fq_seam_pair *pairs,
                               size_t np, int passes)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    int32_t *par = NULL;
    int8_t *rel = NULL;
    uint8_t *inseam = NULL, *pinned = NULL;
    uint32_t *cnt = NULL, *off = NULL, *nbr = NULL;
    size_t moved_total = 0;
    int pass;

    if (!m || !u || !v || !pairs || np == 0 || V == 0) return 0;
    par = (int32_t *)malloc(V * sizeof(int32_t));
    rel = (int8_t *)calloc(V, 1);
    inseam = (uint8_t *)calloc(V, 1);
    pinned = (uint8_t *)calloc(V, 1);
    cnt = (uint32_t *)calloc(V, sizeof(uint32_t));
    if (!par || !rel || !inseam || !pinned || !cnt) goto done;
    for (i = 0; i < V; ++i) par[i] = (int32_t)i;
    for (i = 0; i < np; ++i) {
        inseam[pairs[i].a0] = inseam[pairs[i].b0] = 1;
        inseam[pairs[i].a1] = inseam[pairs[i].b1] = 1;
    }
    for (i = 0; i < np; ++i) {
        uint32_t va[2], vb[2];
        int side;
        va[0] = pairs[i].a0; va[1] = pairs[i].b0;
        vb[0] = pairs[i].a1; vb[1] = pairs[i].b1;
        for (side = 0; side < 2; ++side) {
            int32_t r0, r1;
            int rot0, rot1;
            r0 = fq_suf_find(par, rel, (int32_t)va[side], &rot0);
            r1 = fq_suf_find(par, rel, (int32_t)vb[side], &rot1);
            if (r0 == r1) {
                /* The class closes with a rotation: if it is not the seam's
                 * own k, no nonzero rigid move can preserve the pair. */
                if (((rot1 - rot0 - (int)pairs[i].k) & 3) != 0)
                    pinned[r0] = 1;
                continue;
            }
            par[r1] = r0;
            rel[r1] = (int8_t)(((int)pairs[i].k + rot0 - rot1) & 3);
        }
    }
    {
        uint32_t *fill;
        memset(cnt, 0, V * sizeof(uint32_t));
        for (f = 0; f < F; ++f)
            for (k = 0; k < 3; ++k) {
                cnt[m->indices[3 * f + k]]++;
                cnt[m->indices[3 * f + (k + 1) % 3]]++;
            }
        off = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
        if (!off) goto done;
        off[0] = 0;
        for (i = 0; i < V; ++i) off[i + 1] = off[i] + cnt[i];
        nbr = (uint32_t *)malloc((off[V] ? off[V] : 1) * sizeof(uint32_t));
        fill = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
        if (!nbr || !fill) { free(fill); goto done; }
        for (f = 0; f < F; ++f)
            for (k = 0; k < 3; ++k) {
                uint32_t a = m->indices[3 * f + k], b = m->indices[3 * f + (k + 1) % 3];
                nbr[off[a] + fill[a]++] = b;
                nbr[off[b] + fill[b]++] = a;
            }
        free(fill);
        for (i = 0; i < V; ++i) cnt[i] = off[i + 1] - off[i];
    }
    for (pass = 0; pass < passes; ++pass) {
        uint32_t *mem_off = (uint32_t *)calloc(V + 1, sizeof(uint32_t));
        uint32_t *mem_fill = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
        uint32_t *mem = NULL;
        size_t moved = 0;
        if (!mem_off || !mem_fill) { free(mem_off); free(mem_fill); break; }
        for (i = 0; i < V; ++i)
            if (inseam[i]) mem_off[(size_t)fq_suf_find(par, rel, (int32_t)i, &(int){0}) + 1]++;
        for (i = 0; i < V; ++i) mem_off[i + 1] += mem_off[i];
        mem = (uint32_t *)malloc((mem_off[V] ? mem_off[V] : 1) * sizeof(uint32_t));
        if (!mem) { free(mem_off); free(mem_fill); break; }
        for (i = 0; i < V; ++i) {
            int32_t r;
            int ro;
            if (!inseam[i]) continue;
            r = fq_suf_find(par, rel, (int32_t)i, &ro);
            mem[mem_off[r] + mem_fill[r]++] = (uint32_t)i;
        }
        for (i = 0; i < V; ++i) {
            size_t p, cntm = 0;
            double Dx = 0.0, Dy = 0.0;
            if (mem_off[i + 1] - mem_off[i] < 2) continue;
            if (fq_suf_find(par, rel, (int32_t)i, &(int){0}) != (int32_t)i) continue;
            if (pinned[i]) continue;
            for (p = mem_off[i]; p < mem_off[i + 1]; ++p) {
                uint32_t vv = mem[p];
                size_t j;
                int ro;
                double cx = 0.0, cy = 0.0, dxv, dyv;
                int q;
                fq_suf_find(par, rel, (int32_t)vv, &ro);
                if (cnt[vv] == 0) continue;
                for (j = off[vv]; j < off[vv] + cnt[vv]; ++j) {
                    cx += u[nbr[j]];
                    cy += v[nbr[j]];
                }
                cx /= (double)cnt[vv];
                cy /= (double)cnt[vv];
                dxv = cx - u[vv];
                dyv = cy - v[vv];
                for (q = 0; q < ((4 - ro) & 3); ++q) { double tx = dxv; dxv = -dyv; dyv = tx; }
                Dx += dxv;
                Dy += dyv;
                ++cntm;
            }
            if (cntm == 0) continue;
            Dx /= (double)cntm;
            Dy /= (double)cntm;
            if (fabs(Dx) + fabs(Dy) < 1e-12) continue;
            {
                /* Backtracking line search on the real post-move areas: the
                 * whole class moves together, so a per-vertex analytic bound
                 * is not enough. */
                double alpha = 1.0;
                int accepted = 0;
                while (alpha > 1e-6 && !accepted) {
                    int bad = 0;
                    for (p = mem_off[i]; p < mem_off[i + 1]; ++p) {
                        uint32_t vv = mem[p];
                        int ro, q2;
                        double mx = Dx * alpha, my = Dy * alpha;
                        fq_suf_find(par, rel, (int32_t)vv, &ro);
                        for (q2 = 0; q2 < ro; ++q2) { double tx = mx; mx = -my; my = tx; }
                        u[vv] += mx;
                        v[vv] += my;
                    }
                    for (p = mem_off[i]; p < mem_off[i + 1] && !bad; ++p) {
                        uint32_t vv = mem[p];
                        for (f = 0; f < F; ++f) {
                            int kk2, has = 0;
                            for (kk2 = 0; kk2 < 3; ++kk2) if (m->indices[3 * f + kk2] == vv) has = 1;
                            if (!has) continue;
                            {
                                uint32_t a = m->indices[3 * f], b = m->indices[3 * f + 1], c = m->indices[3 * f + 2];
                                double ar = (u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]);
                                if (ar < -1e-12) bad = 1;
                            }
                        }
                    }
                    if (bad) {
                        for (p = mem_off[i]; p < mem_off[i + 1]; ++p) {
                            uint32_t vv = mem[p];
                            int ro, q2;
                            double mx = Dx * alpha, my = Dy * alpha;
                            fq_suf_find(par, rel, (int32_t)vv, &ro);
                            for (q2 = 0; q2 < ro; ++q2) { double tx = mx; mx = -my; my = tx; }
                            u[vv] -= mx;
                            v[vv] -= my;
                        }
                        alpha *= 0.5;
                    } else {
                        accepted = 1;
                    }
                }
                if (!accepted) continue;
            }
            moved += (size_t)(mem_off[i + 1] - mem_off[i]);
        }
        moved_total += moved;
        free(mem_off);
        free(mem_fill);
        free(mem);
        if (moved == 0) break;
    }
done:
    free(par); free(rel); free(inseam); free(pinned); free(cnt); free(off); free(nbr);
    return moved_total;
}

static size_t fq_repair_flips(const geomlib_trimesh *m, const uint8_t *isb,
                              double *u, double *v, int passes)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    uint32_t *cnt = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    uint32_t *off = NULL, *tf = NULL;
    size_t remaining = fq_count_flips(m, u, v);
    int pass;
    if (!cnt) return remaining;
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) ++cnt[m->indices[3 * f + k]];
    off = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    tf = (uint32_t *)malloc((F ? 3 * F : 1) * sizeof(uint32_t));
    if (!off || !tf) { free(cnt); free(off); free(tf); return remaining; }
    off[0] = 0;
    for (i = 0; i < V; ++i) off[i + 1] = off[i] + cnt[i];
    memset(cnt, 0, V * sizeof(uint32_t));
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) {
            uint32_t vtx = m->indices[3 * f + k];
            tf[off[vtx] + cnt[vtx]++] = (uint32_t)f;
        }
    for (pass = 0; pass < passes && remaining > 0; ++pass) {
        size_t before_pass = remaining;
        for (f = 0; f < F; ++f) {
            uint32_t idx[3] = {m->indices[3 * f], m->indices[3 * f + 1], m->indices[3 * f + 2]};
            double a0 = (u[idx[1]] - u[idx[0]]) * (v[idx[2]] - v[idx[0]]) -
                        (u[idx[2]] - u[idx[0]]) * (v[idx[1]] - v[idx[0]]);
            if (a0 >= 0.0) continue;
            for (k = 0; k < 3; ++k) {
                uint32_t vi = idx[k], va = idx[(k + 1) % 3], vb = idx[(k + 2) % 3];
                double gu, gv, tstar, tmax = 1.0, ou, ov;
                size_t j, star_before = 0, star_after = 0;
                if (isb[vi] || cnt[vi] == 0) continue;
                gu = v[va] - v[vb];
                gv = u[vb] - u[va];
                if (gu * gu + gv * gv < 1e-30) continue;
                tstar = -a0 / (gu * gu + gv * gv);
                if (!(tstar > 0.0)) continue;
                for (j = 0; j < cnt[vi]; ++j) {
                    uint32_t t = tf[off[vi] + j];
                    uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                             c = m->indices[3 * t + 2];
                    double ax[3] = {u[a], u[b], u[c]}, ay[3] = {v[a], v[b], v[c]};
                    uint32_t vv[3] = {a, b, c};
                    double at, a1;
                    int kk;
                    for (kk = 0; kk < 3; ++kk) if (vv[kk] == vi) break;
                    if (kk == 3) continue;
                    at = (ax[1] - ax[0]) * (ay[2] - ay[0]) - (ax[2] - ax[0]) * (ay[1] - ay[0]);
                    if (at < 0.0) ++star_before;
                    if (kk == 0) a1 = (ay[1] - ay[2]) * gu + (ax[2] - ax[1]) * gv;
                    else if (kk == 1) a1 = (ay[2] - ay[0]) * gu + (ax[0] - ax[2]) * gv;
                    else a1 = (ay[0] - ay[1]) * gu + (ax[1] - ax[0]) * gv;
                    if (at > 0.0 && a1 < 0.0) {
                        double lim = 0.9 * at / (-a1);
                        if (lim < tmax) tmax = lim;
                    }
                }
                if (tmax <= 1e-12) continue;
                if (tmax > 1.2 * tstar) tmax = 1.2 * tstar;
                ou = u[vi];
                ov = v[vi];
                u[vi] += tmax * gu;
                v[vi] += tmax * gv;
                for (j = 0; j < cnt[vi]; ++j) {
                    uint32_t t = tf[off[vi] + j];
                    uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                             c = m->indices[3 * t + 2];
                    if ((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]) < 0.0)
                        ++star_after;
                }
                if (star_after < star_before) break; /* keep the improvement */
                u[vi] = ou;
                v[vi] = ov;
            }
        }
        remaining = fq_count_flips(m, u, v);
        if (remaining >= before_pass) break; /* no progress */
    }
    free(cnt);
    free(off);
    free(tf);
    return remaining;
}

/* Tutte fallback for a degenerate or folded LSCM: map the boundary loop to a
 * circle by arc length and relax the interior to the average of its
 * neighbours (Gauss-Seidel). With a convex (circular) boundary and positive
 * weights this is injective for a disk. */
static int fq_tutte(const geomlib_trimesh *m, const uint8_t *isb,
                    double *u, double *v)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    uint32_t *cnt = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    uint32_t *off = NULL, *nbr = NULL;
    size_t iter;
    if (!cnt) return GEOMLIB_MESH_ERROR_MEMORY;
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) cnt[m->indices[3 * f + k]] += 2;
    off = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    if (!off) { free(cnt); return GEOMLIB_MESH_ERROR_MEMORY; }
    off[0] = 0;
    for (i = 0; i < V; ++i) off[i + 1] = off[i] + cnt[i];
    nbr = (uint32_t *)malloc((off[V] ? off[V] : 1) * sizeof(uint32_t));
    if (!nbr) { free(cnt); free(off); return GEOMLIB_MESH_ERROR_MEMORY; }
    memset(cnt, 0, V * sizeof(uint32_t));
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) {
            uint32_t a = m->indices[3 * f + k], b = m->indices[3 * f + (k + 1) % 3];
            nbr[off[a] + cnt[a]++] = b;
            nbr[off[b] + cnt[b]++] = a;
        }
    {
        qm_edgeset es;
        fq_map dface, bdir;
        uint32_t *bt = NULL, *bh = NULL, *bf = NULL, *succ = NULL, *seq = NULL;
        uint8_t *bseen = NULL, *vseen = NULL, *placed = NULL;
        double *bwl = NULL;
        size_t nb = 0, e, nloops = 0, max_loop = 0;
        memset(&dface, 0, sizeof(dface));
        memset(&bdir, 0, sizeof(bdir));
        if (qm_build_edges(m, &es) != GEOMLIB_MESH_SUCCESS) {
            free(cnt); free(off); free(nbr);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (e = 0; e < es.count; ++e)
            if (es.edges[e].f0 != QM_INVALID && es.edges[e].f1 == QM_INVALID) ++nb;
        bt = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        bh = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        bf = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        succ = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        seq = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        bwl = (double *)malloc((nb ? nb : 1) * sizeof(double));
        bseen = (uint8_t *)calloc(nb ? nb : 1, 1);
        vseen = (uint8_t *)calloc(V ? V : 1, 1);
        placed = (uint8_t *)calloc(V ? V : 1, 1);
        if (!bt || !bh || !bf || !succ || !seq || !bwl || !bseen || !vseen || !placed ||
            fq_map_init(&dface, 3 * F + 1, 1) != GEOMLIB_MESH_SUCCESS ||
            fq_map_init(&bdir, (nb ? nb : 1) + 1, 1) != GEOMLIB_MESH_SUCCESS) {
            free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen);
            fq_map_free(&dface);
            fq_map_free(&bdir);
            qm_edgeset_free(&es);
            free(cnt); free(off); free(nbr);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        /* Directed half-edge -> face, and the boundary half-edges (directed as
         * their face winds them). */
        for (f = 0; f < F; ++f)
            for (k = 0; k < 3; ++k) {
                uint64_t key = ((uint64_t)m->indices[3 * f + k] << 32) |
                               m->indices[3 * f + (k + 1) % 3];
                int created = 0;
                size_t sl = fq_map_slot(&dface, key, &created);
                if (sl == SIZE_MAX) { free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen); fq_map_free(&dface); fq_map_free(&bdir); qm_edgeset_free(&es); free(cnt); free(off); free(nbr); return GEOMLIB_MESH_ERROR_MEMORY; }
                dface.val[sl] = (uint32_t)f;
            }
        nb = 0;
        for (e = 0; e < es.count; ++e) {
            const qm_edge *ed = &es.edges[e];
            uint32_t x, y, a = UINT32_MAX, b = UINT32_MAX;
            int k2;
            if (ed->f0 == QM_INVALID || ed->f1 != QM_INVALID) continue;
            for (k2 = 0; k2 < 3; ++k2) {
                x = m->indices[3 * ed->f0 + k2];
                y = m->indices[3 * ed->f0 + (k2 + 1) % 3];
                if ((x == ed->v0 && y == ed->v1) || (x == ed->v1 && y == ed->v0)) { a = x; b = y; break; }
            }
            if (a == UINT32_MAX) continue;
            bt[nb] = a;
            bh[nb] = b;
            bf[nb] = ed->f0;
            bwl[nb] = (double)geomlib_vec3_length(geomlib_vec3_sub(m->vertices[a], m->vertices[b]));
            {
                int created = 0;
                size_t sl = fq_map_slot(&bdir, ((uint64_t)a << 32) | b, &created);
                if (sl == SIZE_MAX) { free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen); fq_map_free(&dface); fq_map_free(&bdir); qm_edgeset_free(&es); free(cnt); free(off); free(nbr); return GEOMLIB_MESH_ERROR_MEMORY; }
                bdir.val[sl] = (uint32_t)nb;
            }
            ++nb;
        }
        /* Successor of a boundary half-edge: walk the fan at its head until
         * the boundary is met again. This is a per-half-edge walk, so a pinch
         * vertex (occurring twice on the boundary) is handled correctly. */
        for (e = 0; e < nb; ++e) {
            uint32_t a = bt[e], b = bh[e], f2 = bf[e], c;
            succ[e] = UINT32_MAX;
            for (;;) {
                int k2, found = 0;
                size_t sl, sl2;
                for (k2 = 0; k2 < 3; ++k2) {
                    uint32_t x = m->indices[3 * f2 + k2], y = m->indices[3 * f2 + (k2 + 1) % 3], z = m->indices[3 * f2 + (k2 + 2) % 3];
                    if ((x == a && y == b) || (x == b && y == a)) { c = z; found = 1; break; }
                }
                if (!found) break;
                sl = fq_map_find(&dface, ((uint64_t)b << 32) | c);
                if (sl == SIZE_MAX) break;
                {
                    int k3, is_bnd = 0;
                    for (k3 = 0; k3 < 3 && !is_bnd; ++k3) {
                        uint32_t x = m->indices[3 * f2 + k3], y = m->indices[3 * f2 + (k3 + 1) % 3];
                        if ((x == b && y == c) || (x == c && y == b)) {
                            size_t ee;
                            for (ee = 0; ee < es.count; ++ee) {
                                const qm_edge *ed2 = &es.edges[ee];
                                if (ed2->f1 != QM_INVALID) continue;
                                if ((ed2->v0 == b && ed2->v1 == c) || (ed2->v0 == c && ed2->v1 == b)) { is_bnd = 1; break; }
                            }
                        }
                    }
                    if (is_bnd) {
                        size_t slb = fq_map_find(&bdir, ((uint64_t)b << 32) | c);
                        if (slb != SIZE_MAX) succ[e] = bdir.val[slb];
                        break;
                    }
                }
                sl2 = fq_map_find(&dface, ((uint64_t)c << 32) | b);
                if (sl2 == SIZE_MAX) break;
                f2 = dface.val[sl2];
                a = c;
            }
        }
        /* Place each closing boundary loop on a circle by arc length. A
         * loop that repeats a vertex (a pinch, e.g. beside a slit) is split
         * there into two loops on concentric circles; a vertex already placed
         * keeps its outer position. */
        for (e = 0; e < nb; ++e) {
            size_t cur = e, nloop = 0, t;
            int closed = 0;
            int32_t *first = NULL;
            size_t split_i = 0, split_j = 0;
            if (bseen[e] || succ[e] == UINT32_MAX) continue;
            memset(vseen, 0, V ? V : 1);
            first = (int32_t *)malloc((V ? V : 1) * sizeof(int32_t));
            if (!first) continue;
            for (t = 0; t < V; ++t) first[t] = -1;
            for (;;) {
                bseen[cur] = 1;
                if (first[bt[cur]] >= 0) { split_i = (size_t)first[bt[cur]]; split_j = nloop; }
                else first[bt[cur]] = (int32_t)nloop;
                seq[nloop++] = (uint32_t)cur;
                if (succ[cur] == e) { closed = 1; break; }
                if (succ[cur] == UINT32_MAX || bseen[succ[cur]] || nloop > nb) break;
                cur = succ[cur];
            }
            free(first);
            if (!closed) continue;
            {
                size_t starts[2], lens[2], nparts = 1, pi;
                starts[0] = 0;
                lens[0] = nloop;
                if (split_j > split_i) {
                    starts[0] = split_i;
                    lens[0] = split_j - split_i;
                    starts[1] = split_j;
                    lens[1] = nloop - (split_j - split_i);
                    nparts = 2;
                    if (lens[1] > lens[0]) {
                        size_t ts = starts[0], tl = lens[0];
                        starts[0] = starts[1]; lens[0] = lens[1];
                        starts[1] = ts; lens[1] = tl;
                    }
                }
                for (pi = 0; pi < nparts; ++pi) {
                    size_t n2 = lens[pi];
                    double total = 0.0, cum = 0.0;
                    double radius;
                    if (n2 < 3) continue;
                    if (n2 > max_loop) max_loop = n2;
                    radius = 1.0 / (double)(1 + nloops);
                    for (t = 0; t < n2; ++t) total += bwl[seq[(starts[pi] + t) % nloop]];
                    for (t = 0; t < n2; ++t) {
                        size_t h2 = seq[(starts[pi] + t) % nloop];
                        double ang = 2.0 * M_PI * (total > 1e-20 ? cum / total : (double)t / (double)n2);
                        if (!placed[bt[h2]]) {
                            u[bt[h2]] = radius * cos(ang);
                            v[bt[h2]] = radius * sin(ang);
                            placed[bt[h2]] = 1;
                        }
                        cum += bwl[h2];
                    }
                    ++nloops;
                }
            }
        }
        if (getenv("FQ_DEBUG")) {
            size_t isbn = 0;
            for (i = 0; i < V; ++i) isbn += isb[i] ? 1 : 0;
            fprintf(stderr, "fq: tutte V=%zu isb=%zu bedges=%zu loops=%zu maxloop=%zu\n",
                    V, isbn, nb, nloops, max_loop);
        }
        free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen); free(placed);
        fq_map_free(&dface);
        fq_map_free(&bdir);
        qm_edgeset_free(&es);
    }
    for (iter = 0; iter < 20000; ++iter) {
        double maxd = 0.0;
        for (i = 0; i < V; ++i) {
            size_t j;
            double su = 0.0, sv = 0.0;
            if (isb[i] || cnt[i] == 0) continue;
            for (j = 0; j < cnt[i]; ++j) { su += u[nbr[off[i] + j]]; sv += v[nbr[off[i] + j]]; }
            su /= (double)cnt[i];
            sv /= (double)cnt[i];
            if (fabs(su - u[i]) + fabs(sv - v[i]) > maxd) maxd = fabs(su - u[i]) + fabs(sv - v[i]);
            u[i] = su;
            v[i] = sv;
        }
        if (maxd < 1e-10) break;
    }
    free(cnt);
    free(off);
    free(nbr);
    return GEOMLIB_MESH_SUCCESS;
}





typedef struct { int m; double x, y; } fq_xform;

static void fq_xf_apply(fq_xform f, double px, double py, double *ox, double *oy) {
    double rx, ry;
    switch (f.m & 3) {
        case 0: rx = px; ry = py; break;
        case 1: rx = -py; ry = px; break;
        case 2: rx = -px; ry = -py; break;
        default: rx = py; ry = -px; break;
    }
    *ox = rx + f.x; *oy = ry + f.y;
}

static fq_xform fq_xf_compose(fq_xform outer, fq_xform inner) {
    fq_xform r;
    double tx, ty;
    r.m = (outer.m + inner.m) & 3;
    switch (outer.m & 3) {
        case 0: tx = inner.x; ty = inner.y; break;
        case 1: tx = -inner.y; ty = inner.x; break;
        case 2: tx = -inner.x; ty = -inner.y; break;
        default: tx = inner.y; ty = -inner.x; break;
    }
    r.x = tx + outer.x; r.y = ty + outer.y;
    return r;
}

static fq_xform fq_xf_inv(fq_xform f) {
    fq_xform r;
    double tx, ty;
    r.m = (4 - (f.m & 3)) & 3;
    switch (r.m) {
        case 0: tx = f.x; ty = f.y; break;
        case 1: tx = -f.y; ty = f.x; break;
        case 2: tx = -f.x; ty = -f.y; break;
        default: tx = f.y; ty = -f.x; break;
    }
    r.x = -tx; r.y = -ty;
    return r;
}

static void fq_rot_matrix(int m, double *a, double *b, double *c, double *d) {
    switch (m & 3) {
        case 0: *a = 1; *b = 0; *c = 0; *d = 1; break;
        case 1: *a = 0; *b = -1; *c = 1; *d = 0; break;
        case 2: *a = -1; *b = 0; *c = 0; *d = -1; break;
        default: *a = 0; *b = 1; *c = -1; *d = 0; break;
    }
}

static int fq_dsu_find(int *parent, fq_xform *topar, int x, fq_xform *out) {
    if (parent[x] == x) { out->m = 0; out->x = 0.0; out->y = 0.0; return x; }
    {
        fq_xform fp;
        int r = fq_dsu_find(parent, topar, parent[x], &fp);
        /* fp maps root -> parent[x]; topar[x] maps parent[x] -> x.
         * Compose in that order: x = topar[x](fp(root)). */
        *out = fq_xf_compose(topar[x], fp);
        parent[x] = r; topar[x] = *out;
        return r;
    }
}


static void fq_dsu_build(const fq_seam_pair *pairs, size_t np, const int *sidx,
                         const double *ptx, const double *pty,
                         int *parent, fq_xform *topar, size_t nsvert,
                         uint8_t *is_tree) {
    size_t s0, ii;
    int e;
    for (s0 = 0; s0 < nsvert; ++s0) {
        parent[s0] = (int)s0;
        topar[s0].m = 0; topar[s0].x = 0.0; topar[s0].y = 0.0;
    }
    for (ii = 0; ii < np; ++ii) {
        const fq_seam_pair *p = &pairs[ii];
        int k = ((p->k % 4) + 4) % 4;
        for (e = 0; e < 2; ++e) {
            uint32_t yv = e == 0 ? p->a0 : p->b0;
            uint32_t xv = e == 0 ? p->a1 : p->b1;
            int xi = sidx[xv], yi = sidx[yv];
            fq_xform F, fx, fy;
            int rx, ry;
            F.m = k; F.x = ptx[ii]; F.y = pty[ii];
            rx = fq_dsu_find(parent, topar, xi, &fx);
            ry = fq_dsu_find(parent, topar, yi, &fy);
            if (rx != ry) {
                fq_xform H = fq_xf_compose(fq_xf_inv(fx), fq_xf_compose(F, fy));
                parent[rx] = ry; topar[rx] = H;
                if (is_tree) is_tree[2 * ii + (size_t)e] = 1;
            }
        }
    }
}

static void fq_dsu_constraint_xforms(const fq_seam_pair *pairs, const int *sidx, size_t ii, int e,
                                     const double *ptx, const double *pty,
                                     int *parent, fq_xform *topar,
                                     fq_xform *fxo, fq_xform *fyo, fq_xform *reqo,
                                     int *rxo, int *ryo) {
    const fq_seam_pair *p = &pairs[ii];
    int k = ((p->k % 4) + 4) % 4;
    uint32_t yv = e == 0 ? p->a0 : p->b0;
    uint32_t xv = e == 0 ? p->a1 : p->b1;
    fq_xform F;
    F.m = k; F.x = ptx[ii]; F.y = pty[ii];
    *rxo = fq_dsu_find(parent, topar, sidx[xv], fxo);
    *ryo = fq_dsu_find(parent, topar, sidx[yv], fyo);
    *reqo = fq_xf_compose(F, *fyo);
}

/* Pair odd boundary loops of a quad set and remove a quad corridor between
 * them, so the two odd holes merge into one even hole that the quad filler can
 * close (an odd hole has no quad-only conforming cap). Full bookkeeping:
 * edge use counts, boundary loops as vertex components, quad adjacency, BFS
 * corridor, corridor removal and compaction. Returns the number of corridors
 * removed; *quads_p may be reallocated and *nquads_p reduced. */
static double fq_seam_residual(const geomlib_uv_coords *uv, const fq_seam_pair *pairs, size_t np) {
    double maxr = 0.0; size_t i;
    for (i=0;i<np;++i) {
        const fq_seam_pair *p=&pairs[i]; int k=((p->k%4)+4)%4;
        double ax=uv->uvs[p->a0].x,ay=uv->uvs[p->a0].y,bx=uv->uvs[p->b0].x,by=uv->uvs[p->b0].y;
        double a1x=uv->uvs[p->a1].x,a1y=uv->uvs[p->a1].y,b1x=uv->uvs[p->b1].x,b1y=uv->uvs[p->b1].y,rax,ray,rbx,rby,tx,ty;
        switch(k){case 0:rax=ax;ray=ay;rbx=bx;rby=by;break;case 1:rax=-ay;ray=ax;rbx=-by;rby=bx;break;case 2:rax=-ax;ray=-ay;rbx=-bx;rby=-by;break;default:rax=ay;ray=-ax;rbx=by;rby=-bx;break;}
        tx=floor((a1x-rax)+0.5); ty=floor((a1y-ray)+0.5);
        { double r = hypot(a1x-(rax+tx), a1y-(ray+ty)) + hypot(b1x-(rbx+tx), b1y-(rby+ty)); if (r>maxr) maxr=r; }
    }
    return maxr;
}

static size_t fq_uv_flip_count(const geomlib_uv_coords *uv, const geomlib_trimesh *cut) {
    size_t f, flips=0;
    for (f=0; f<cut->triangle_count; ++f) {
        uint32_t i0=cut->indices[3*f+0], i1=cut->indices[3*f+1], i2=cut->indices[3*f+2];
        double x0=uv->uvs[i0].x, y0=uv->uvs[i0].y;
        double x1=uv->uvs[i1].x, y1=uv->uvs[i1].y;
        double x2=uv->uvs[i2].x, y2=uv->uvs[i2].y;
        double a=(x1-x0)*(y2-y0)-(x2-x0)*(y1-y0);
        if (a < 0.0) flips++;
    }
    return flips;
}



/* --- FQ_RING: ring (closed dual cycle) discovery and transverse period
 * measurement on the final cut-mesh UV (stage 0: measure only, no solve
 * change). A ring is a closed field line: walking face to face along a cross
 * field axis until the (face, axis) state repeats. The ring row of
 * LCQRemesh's parameterizer is the transverse translational period of the
 * map round the ring, P = sum_i e_i . (uv(exit_i) - uv(entry_i)), with e
 * carried by R^(quarter turns) across each seam; the circumferential period
 * uses the perpendicular axis and stays free by construction. --- */

typedef struct fq_ring_step {
    uint32_t from_a, from_b;  /* directed exit half-edge in the current face */
    uint32_t to_a, to_b;      /* directed half-edge on the far side */
    int turn;                /* quarter turns carrying the UV axis across */
    double dx, dy;           /* UV midpoint jump (far - near) */
} fq_ring_step;

/* Successor state of (face, axis): returns 1 and fills next face/axis, the
 * exit half-edge and (for boundary exits) the paired half-edge. */
/* Discover rings and measure transverse/circumferential periods.
 * Returns via counts; prints details under FQ_DEBUG. */
static double fq_dsu_score(const fq_seam_pair *pairs, size_t np, const int *sidx,
                           const uint32_t *sverts, size_t nsvert,
                           const double *ptx, const double *pty,
                           int *parent, fq_xform *topar,
                           fq_xform *storoot, int *sroot, int *rcnt,
                           double *repx, double *repy,
                           double *pinvx, double *pinvy, uint8_t *pinfl,
                           geomlib_uv_coords *uv, const geomlib_trimesh *cut,
                           double *ovx, double *ovy) {
    size_t s0, ii;
    int e;
    double maxdef = 0.0, disp = 0.0;
    size_t flips;
    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
    for (ii = 0; ii < np; ++ii) {
        for (e = 0; e < 2; ++e) {
            fq_xform fx, fy, req;
            int rx, ry;
            fq_dsu_constraint_xforms(pairs, sidx, ii, e, ptx, pty, parent, topar, &fx, &fy, &req, &rx, &ry);
            if (fx.m == req.m) {
                double d = fabs(fx.x - req.x);
                double d2 = fabs(fx.y - req.y);
                if (d > maxdef) maxdef = d;
                if (d2 > maxdef) maxdef = d2;
            }
        }
    }
    if (maxdef > 1e-9) return -1.0;
    for (s0 = 0; s0 < nsvert; ++s0) pinfl[s0] = 0;
    for (ii = 0; ii < np; ++ii) {
        for (e = 0; e < 2; ++e) {
            fq_xform fx, fy, req;
            int rx, ry;
            fq_dsu_constraint_xforms(pairs, sidx, ii, e, ptx, pty, parent, topar, &fx, &fy, &req, &rx, &ry);
            if (fx.m != req.m) {
                double a1, b1, c1, d1, a2, b2, c2, d2, det, rhsx, rhsy;
                fq_rot_matrix(fx.m, &a1, &b1, &c1, &d1);
                fq_rot_matrix(req.m, &a2, &b2, &c2, &d2);
                a1 -= a2; b1 -= b2; c1 -= c2; d1 -= d2;
                rhsx = req.x - fx.x; rhsy = req.y - fx.y;
                det = a1 * d1 - b1 * c1;
                if (fabs(det) > 1e-12) {
                    pinvx[rx] = (rhsx * d1 - rhsy * b1) / det;
                    pinvy[rx] = (a1 * rhsy - c1 * rhsx) / det;
                    pinfl[rx] = 1;
                }
            }
        }
    }
    for (s0 = 0; s0 < nsvert; ++s0) { rcnt[s0] = 0; repx[s0] = 0.0; repy[s0] = 0.0; }
    for (s0 = 0; s0 < nsvert; ++s0) {
        double vx, vy;
        int r = fq_dsu_find(parent, topar, (int)s0, &storoot[s0]);
        sroot[s0] = r;
        ovx[s0] = uv->uvs[sverts[s0]].x;
        ovy[s0] = uv->uvs[sverts[s0]].y;
        fq_xf_apply(fq_xf_inv(storoot[s0]), ovx[s0], ovy[s0], &vx, &vy);
        repx[r] += vx; repy[r] += vy; rcnt[r]++;
    }
    for (s0 = 0; s0 < nsvert; ++s0) {
        if (rcnt[s0] == 0) continue;
        if (pinfl[s0]) { repx[s0] = pinvx[s0]; repy[s0] = pinvy[s0]; }
        else { repx[s0] = floor(repx[s0] / (double)rcnt[s0] + 0.5); repy[s0] = floor(repy[s0] / (double)rcnt[s0] + 0.5); }
    }
    for (s0 = 0; s0 < nsvert; ++s0) {
        double ox, oy;
        fq_xf_apply(storoot[s0], repx[sroot[s0]], repy[sroot[s0]], &ox, &oy);
        uv->uvs[sverts[s0]].x = (float)ox;
        uv->uvs[sverts[s0]].y = (float)oy;
        disp += hypot(ox - ovx[s0], oy - ovy[s0]);
    }
    flips = fq_uv_flip_count(uv, cut);
    for (s0 = 0; s0 < nsvert; ++s0) {
        uv->uvs[sverts[s0]].x = (float)ovx[s0];
        uv->uvs[sverts[s0]].y = (float)ovy[s0];
    }
    return disp + 20.0 * (double)flips;
}


typedef struct { uint32_t v[4]; uint32_t q; } fq_quadent;

static int fq_quadent_cmp(const void *pa, const void *pb) {
    const fq_quadent *a = (const fq_quadent *)pa;
    const fq_quadent *b = (const fq_quadent *)pb;
    int i;
    for (i = 0; i < 4; ++i) {
        if (a->v[i] != b->v[i]) return a->v[i] < b->v[i] ? -1 : 1;
    }
    return 0;
}


static void fq_rot_vec(int k, double *dx, double *dy) {
    double tx, ty;
    switch (k & 3) {
        case 0: break;
        case 1: tx = -*dy; ty = *dx; *dx = tx; *dy = ty; break;
        case 2: *dx = -*dx; *dy = -*dy; break;
        default: tx = *dy; ty = -*dx; *dx = tx; *dy = ty; break;
    }
}

/* 0 if tri f touches side0 of pair e, 1 if side1, -1 if neither. */
/* Corner flags for a traced face cycle (verts/steps are walk arrays). */
/* P4: fold-free optimization on the DSU-reduced seam variables.
 *
 * Every seam copy is an affine image (quarter-turn rotation + integer
 * translation) of its equivalence-class representative, so any update of the
 * reduced variables preserves the hard transitions exactly (residual stays at
 * float precision).  Free representatives (including cone reps, which only
 * start on the integer lattice) and interior vertices are optimized with
 * symmetric Dirichlet plus a quadratic hinge below a positive target
 * determinant; L-BFGS with Armijo backtracking unfolds starting states that
 * already contain flipped triangles.  Rotation-holonomy classes stay pinned
 * because their representative is fixed by the cycle equation. */
typedef struct {
    const geomlib_trimesh *cut;
    size_t V, T, nvar;
    int *vvar;
    int8_t *vm;
    double *vox, *voy;
    double *fx, *fy;
    double *uvx, *uvy;
    double *t00, *t01, *t10, *t11;
    double *tarea;
    const uint8_t *pin_mask;
    const double *pin_tx, *pin_ty;
    double pinw;
    const fq_seam_pair *pen_pairs;
    size_t pen_np;
    const double *pen_tx, *pen_ty;
    double penw;
    const uint32_t *orig;
    size_t norig;
    const int32_t *metric_cones;
    double angw;
    double *oang;
    double cone_w;
    const double *ctar_x, *ctar_y;
} fq_p4_ctx;

static void fq_p4_uv(const fq_p4_ctx *c, const double *z)
{
    size_t v;
    for (v = 0; v < c->V; ++v) {
        int vi = c->vvar[v];
        if (vi >= 0) {
            double x = z[2 * (size_t)vi];
            double y = z[2 * (size_t)vi + 1];
            fq_rot_vec((int)c->vm[v], &x, &y);
            c->uvx[v] = x + c->vox[v];
            c->uvy[v] = y + c->voy[v];
        } else {
            c->uvx[v] = c->fx[v];
            c->uvy[v] = c->fy[v];
        }
    }
}

static double fq_p4_eval(const fq_p4_ctx *c, const double *z, double *g,
                         double mu, double C, double scale, double wdir,
                         double *mindet_out, size_t *flips_out)
{
    const geomlib_trimesh *m = c->cut;
    size_t t;
    double E = 0.0, mind = 1e300;
    size_t flips = 0;
    fq_p4_uv(c, z);
    if (g) memset(g, 0, 2 * c->nvar * sizeof(double));
    if (c->angw > 0.0 && c->oang && c->orig && c->norig > 0)
        memset(c->oang, 0, c->norig * sizeof(double));
    for (t = 0; t < c->T; ++t) {
        uint32_t i0, i1, i2;
        double ar, d00, d01, d10, d11, rdet;
        double j00, j01, j10, j11, jf2;
        double g00, g01, g10, g11, gd00, gd01, gd10, gd11;
        double t00, t01, t10, t11;
        double gv[3][2];
        if (c->tarea[t] <= 0.0) continue;
        ar = c->tarea[t];
        i0 = m->indices[3 * t];
        i1 = m->indices[3 * t + 1];
        i2 = m->indices[3 * t + 2];
        d00 = c->uvx[i1] - c->uvx[i0];
        d01 = c->uvx[i2] - c->uvx[i0];
        d10 = c->uvy[i1] - c->uvy[i0];
        d11 = c->uvy[i2] - c->uvy[i0];
        rdet = d00 * d11 - d10 * d01;
        if (rdet < mind) mind = rdet;
        if (rdet <= 0.0) ++flips;
        if (c->angw > 0.0 && c->oang && c->orig && c->norig > 0) {
            uint32_t vv[3];
            int kk;
            vv[0] = i0; vv[1] = i1; vv[2] = i2;
            for (kk = 0; kk < 3; ++kk) {
                uint32_t va = vv[(kk + 1) % 3], vb = vv[(kk + 2) % 3];
                double ax = c->uvx[va] - c->uvx[vv[kk]];
                double ay = c->uvy[va] - c->uvy[vv[kk]];
                double bx = c->uvx[vb] - c->uvx[vv[kk]];
                double by = c->uvy[vb] - c->uvy[vv[kk]];
                double ss = ax * by - ay * bx;
                double cc = ax * bx + ay * by;
                uint32_t oo = c->orig[vv[kk]];
                if ((size_t)oo < c->norig)
                    c->oang[oo] += atan2(ss, cc);
            }
        }
        t00 = c->t00[t]; t01 = c->t01[t];
        t10 = c->t10[t]; t11 = c->t11[t];
        j00 = d00 * t00 + d01 * t10;
        j01 = d00 * t01 + d01 * t11;
        j10 = d10 * t00 + d11 * t10;
        j11 = d10 * t01 + d11 * t11;
        jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
        E += wdir * ar * jf2;
        gv[0][0] = gv[0][1] = gv[1][0] = gv[1][1] = gv[2][0] = gv[2][1] = 0.0;
        if (g) {
            g00 = 2.0 * wdir * ar * j00;
            g01 = 2.0 * wdir * ar * j01;
            g10 = 2.0 * wdir * ar * j10;
            g11 = 2.0 * wdir * ar * j11;
            gd00 = g00 * t00 + g01 * t01;
            gd01 = g00 * t10 + g01 * t11;
            gd10 = g10 * t00 + g11 * t01;
            gd11 = g10 * t10 + g11 * t11;
            gv[0][0] = -(gd00 + gd01);
            gv[0][1] = -(gd10 + gd11);
            gv[1][0] = gd00;
            gv[1][1] = gd10;
            gv[2][0] = gd01;
            gv[2][1] = gd11;
        }
        if (mu > 0.0) {
            double dd = rdet / scale + C;
            double w;
            if (!(dd > 1e-14) || !isfinite(dd)) {
                if (mindet_out) *mindet_out = mind;
                if (flips_out) *flips_out = flips;
                if (g) memset(g, 0, 2 * c->nvar * sizeof(double));
                return 1e100;
            }
            E -= mu * log(dd);
            if (g) {
                w = -mu / (dd * scale);
                gv[0][0] += w * (-d11 + d10);
                gv[0][1] += w * (d01 - d00);
                gv[1][0] += w * d11;
                gv[1][1] += -w * d01;
                gv[2][0] += w * (-d10);
                gv[2][1] += w * d00;
            }
        }
        if (g) {
            uint32_t vs[3];
            int k;
            vs[0] = i0; vs[1] = i1; vs[2] = i2;
            for (k = 0; k < 3; ++k) {
                uint32_t v = vs[k];
                int vi = c->vvar[v];
                double gx, gy;
                if (vi < 0) continue;
                gx = gv[k][0]; gy = gv[k][1];
                fq_rot_vec((4 - (int)c->vm[v]) & 3, &gx, &gy);
                g[2 * (size_t)vi] += gx;
                g[2 * (size_t)vi + 1] += gy;
            }
        }
    }
    if (c->angw > 0.0 && c->oang && c->orig && c->norig > 0) {
        size_t ov;
        const double halfpi = 0.5 * 3.14159265358979323846;
        for (ov = 0; ov < c->norig; ++ov) {
            double units = c->oang[ov] / halfpi;
            double target = 4.0 - (c->metric_cones ? (double)c->metric_cones[ov] : 0.0);
            double du = units - target;
            E += 0.5 * c->angw * du * du;
        }
        if (g) {
            for (t = 0; t < c->T; ++t) {
                uint32_t vv[3];
                double px[3], py[3];
                int kk;
                if (c->tarea[t] <= 0.0) continue;
                vv[0] = c->cut->indices[3 * t];
                vv[1] = c->cut->indices[3 * t + 1];
                vv[2] = c->cut->indices[3 * t + 2];
                for (kk = 0; kk < 3; ++kk) {
                    px[kk] = c->uvx[vv[kk]];
                    py[kk] = c->uvy[vv[kk]];
                }
                for (kk = 0; kk < 3; ++kk) {
                    int ka = (kk + 1) % 3, kb = (kk + 2) % 3;
                    double ax = px[ka] - px[kk], ay = py[ka] - py[kk];
                    double bx = px[kb] - px[kk], by = py[kb] - py[kk];
                    double ss = ax * by - ay * bx;
                    double cc = ax * bx + ay * by;
                    double r2 = ss * ss + cc * cc;
                    double dax, day, dbx, dby, coef;
                    uint32_t oo;
                    if (r2 < 1e-30) continue;
                    oo = c->orig[vv[kk]];
                    if ((size_t)oo >= c->norig) continue;
                    {
                        double units = c->oang[oo] / halfpi;
                        double target = 4.0 - (c->metric_cones ? (double)c->metric_cones[oo] : 0.0);
                        coef = c->angw * (units - target) / halfpi;
                    }
                    dax = (cc * by - ss * bx) / r2;
                    day = (-cc * bx - ss * by) / r2;
                    dbx = (-cc * ay - ss * ax) / r2;
                    dby = (cc * ax - ss * ay) / r2;
                    {
                        const int vidx[3] = {kk, ka, kb};
                        double gx[3], gy[3];
                        int q;
                        gx[0] = -(dax + dbx); gy[0] = -(day + dby);
                        gx[1] = dax; gy[1] = day;
                        gx[2] = dbx; gy[2] = dby;
                        for (q = 0; q < 3; ++q) {
                            uint32_t v = vv[vidx[q]];
                            int vi = c->vvar[v];
                            double tx = coef * gx[q], ty = coef * gy[q];
                            if (vi < 0) continue;
                            fq_rot_vec((4 - (int)c->vm[v]) & 3, &tx, &ty);
                            g[2 * (size_t)vi] += tx;
                            g[2 * (size_t)vi + 1] += ty;
                        }
                    }
                }
            }
        }
    }
    if (c->cone_w > 0.0 && c->ctar_x && c->ctar_y && c->orig &&
        c->metric_cones && c->norig > 0) {
        size_t cv;
        for (cv = 0; cv < c->V; ++cv) {
            uint32_t ov = c->orig[cv];
            double dx, dy;
            int vi;
            if ((size_t)ov >= c->norig || c->metric_cones[ov] == 0) continue;
            dx = c->uvx[cv] - c->ctar_x[cv];
            dy = c->uvy[cv] - c->ctar_y[cv];
            E += 0.5 * c->cone_w * (dx * dx + dy * dy);
            if (g) {
                double gx = c->cone_w * dx;
                double gy = c->cone_w * dy;
                vi = c->vvar[cv];
                if (vi < 0) continue;
                fq_rot_vec((4 - (int)c->vm[cv]) & 3, &gx, &gy);
                g[2 * (size_t)vi] += gx;
                g[2 * (size_t)vi + 1] += gy;
            }
        }
    }
    if (c->pinw > 0.0 && c->pin_mask) {
        size_t pv;
        for (pv = 0; pv < c->V; ++pv) {
            double dx, dy;
            int vi;
            if (!c->pin_mask[pv]) continue;
            dx = c->uvx[pv] - c->pin_tx[pv];
            dy = c->uvy[pv] - c->pin_ty[pv];
            E += c->pinw * (dx * dx + dy * dy);
            if (g) {
                vi = c->vvar[pv];
                if (vi >= 0) {
                    double gx = 2.0 * c->pinw * dx;
                    double gy = 2.0 * c->pinw * dy;
                    fq_rot_vec((4 - (int)c->vm[pv]) & 3, &gx, &gy);
                    g[2 * (size_t)vi] += gx;
                    g[2 * (size_t)vi + 1] += gy;
                }
            }
        }
    }
    if (c->penw > 0.0 && c->pen_pairs) {
        size_t pi;
        double w = 2.0 * c->penw;
        for (pi = 0; pi < c->pen_np; ++pi) {
            const fq_seam_pair *pp = &c->pen_pairs[pi];
            int k = ((pp->k % 4) + 4) % 4;
            double a0x = c->uvx[pp->a0], a0y = c->uvy[pp->a0];
            double b0x = c->uvx[pp->b0], b0y = c->uvy[pp->b0];
            double rax = c->uvx[pp->a1], ray = c->uvy[pp->a1];
            double rbx = c->uvx[pp->b1], rby = c->uvy[pp->b1];
            double dx, dy;
            fq_rot_vec(k, &a0x, &a0y);
            fq_rot_vec(k, &b0x, &b0y);
            dx = rax - (a0x + c->pen_tx[pi]);
            dy = ray - (a0y + c->pen_ty[pi]);
            E += c->penw * (dx * dx + dy * dy);
            if (g) {
                int v1 = c->vvar[pp->a1], v0 = c->vvar[pp->a0];
                if (v1 >= 0) {
                    double gx = w * dx, gy = w * dy;
                    fq_rot_vec((4 - (int)c->vm[pp->a1]) & 3, &gx, &gy);
                    g[2 * (size_t)v1] += gx;
                    g[2 * (size_t)v1 + 1] += gy;
                }
                if (v0 >= 0) {
                    double gx = dx, gy = dy;
                    fq_rot_vec((4 - k) & 3, &gx, &gy);
                    gx *= -w; gy *= -w;
                    fq_rot_vec((4 - (int)c->vm[pp->a0]) & 3, &gx, &gy);
                    g[2 * (size_t)v0] += gx;
                    g[2 * (size_t)v0 + 1] += gy;
                }
            }
            dx = rbx - (b0x + c->pen_tx[pi]);
            dy = rby - (b0y + c->pen_ty[pi]);
            E += c->penw * (dx * dx + dy * dy);
            if (g) {
                int v1 = c->vvar[pp->b1], v0 = c->vvar[pp->b0];
                if (v1 >= 0) {
                    double gx = w * dx, gy = w * dy;
                    fq_rot_vec((4 - (int)c->vm[pp->b1]) & 3, &gx, &gy);
                    g[2 * (size_t)v1] += gx;
                    g[2 * (size_t)v1 + 1] += gy;
                }
                if (v0 >= 0) {
                    double gx = dx, gy = dy;
                    fq_rot_vec((4 - k) & 3, &gx, &gy);
                    gx *= -w; gy *= -w;
                    fq_rot_vec((4 - (int)c->vm[pp->b0]) & 3, &gx, &gy);
                    g[2 * (size_t)v0] += gx;
                    g[2 * (size_t)v0 + 1] += gy;
                }
            }
        }
    }
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    return E;
}

static void fq_p4_lbfgs(const fq_p4_ctx *c, double *z,
                        double mu, double C, double scale, double wdir,
                        int maxit, double tol, int verbose,
                        double *E_out, double *mindet_out, size_t *flips_out)
{
    size_t N = 2 * c->nvar, i;
    int hist_m = 15, head = 0, hist = 0, it = 0;
    double *g, *gn, *zn, *qv, *S, *Y, *rho, *al;
    double E, mind = 1e300;
    size_t flips = 0;
    E = fq_p4_eval(c, z, NULL, mu, C, scale, wdir, &mind, &flips);
    if (E_out) *E_out = E;
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    if (c->nvar == 0 || maxit <= 0) return;
    g = (double *)malloc(N * sizeof(double));
    gn = (double *)malloc(N * sizeof(double));
    zn = (double *)malloc(N * sizeof(double));
    qv = (double *)malloc(N * sizeof(double));
    S = (double *)calloc((size_t)hist_m * N, sizeof(double));
    Y = (double *)calloc((size_t)hist_m * N, sizeof(double));
    rho = (double *)calloc((size_t)hist_m, sizeof(double));
    al = (double *)malloc((size_t)hist_m * sizeof(double));
    if (!g || !gn || !zn || !qv || !S || !Y || !rho || !al) {
        free(g); free(gn); free(zn); free(qv);
        free(S); free(Y); free(rho); free(al);
        return;
    }
    E = fq_p4_eval(c, z, g, mu, C, scale, wdir, &mind, &flips);
    for (it = 0; it < maxit; ++it) {
        double gnorm = 0.0, gd = 0.0, maxp = 0.0, step = 1.0;
        int j, ls, accepted = 0;
        for (i = 0; i < N; ++i) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (verbose && (it % 500 == 0 || it == maxit - 1))
            fprintf(stderr, "fq: P4 it=%d E=%.6g flips=%zu mindet=%.5g gn=%.3g\n",
                    it, E, flips, mind, gnorm);
        if (gnorm < tol) break;
        if (c->T > 512 && flips == 0 && gnorm < 0.1 && !(c->penw > 0.0)) break;
        memcpy(qv, g, N * sizeof(double));
        for (j = hist - 1; j >= 0; --j) {
            int idx = (head - hist + j + hist_m) % hist_m;
            double dot = 0.0;
            for (i = 0; i < N; ++i) dot += S[(size_t)idx * N + i] * qv[i];
            al[j] = rho[idx] * dot;
            for (i = 0; i < N; ++i) qv[i] -= al[j] * Y[(size_t)idx * N + i];
        }
        {
            double gamma = 1.0;
            if (hist > 0) {
                int last = (head - 1 + hist_m) % hist_m;
                double sy = 0.0, yy = 0.0;
                for (i = 0; i < N; ++i) {
                    sy += S[(size_t)last * N + i] * Y[(size_t)last * N + i];
                    yy += Y[(size_t)last * N + i] * Y[(size_t)last * N + i];
                }
                if (sy > 0.0 && yy > 1e-30) gamma = sy / yy;
            }
            for (i = 0; i < N; ++i) gn[i] = gamma * qv[i];
        }
        for (j = 0; j < hist; ++j) {
            int idx = (head - hist + j + hist_m) % hist_m;
            double dot = 0.0, bcoef;
            for (i = 0; i < N; ++i) dot += Y[(size_t)idx * N + i] * gn[i];
            bcoef = rho[idx] * dot;
            for (i = 0; i < N; ++i)
                gn[i] += S[(size_t)idx * N + i] * (al[j] - bcoef);
        }
        for (i = 0; i < N; ++i) gn[i] = -gn[i];
        for (i = 0; i < N; ++i) gd += g[i] * gn[i];
        if (!(gd < 0.0)) {
            double g2 = 0.0;
            for (i = 0; i < N; ++i) { gn[i] = -g[i]; g2 += g[i] * g[i]; }
            gd = -g2;
            head = 0; hist = 0;
        }
        for (i = 0; i < N; ++i) {
            double ax = fabs(gn[i]);
            if (ax > maxp) maxp = ax;
        }
        if (maxp > 1.0) step = 1.0 / maxp;
        {
            double En = 0.0, mn = 0.0;
            size_t fn = 0;
            int have_grad = 0;
            for (ls = 0; ls < 60; ++ls) {
                double Et, mt;
                size_t ft;
                for (i = 0; i < N; ++i) zn[i] = z[i] + step * gn[i];
                if (ls == 0) {
                    /* Most steps accept at ls=0; evaluate the gradient into qv
                     * (not gn, which is the search direction) so the accepted
                     * step does not repeat the full energy pass. */
                    Et = fq_p4_eval(c, zn, qv, mu, C, scale, wdir, &mt, &ft);
                    have_grad = isfinite(Et);
                } else {
                    Et = fq_p4_eval(c, zn, NULL, mu, C, scale, wdir, &mt, &ft);
                    have_grad = 0;
                }
                if (isfinite(Et) && Et <= E + 1e-4 * step * gd) {
                    accepted = 1;
                    En = Et; mn = mt; fn = ft;
                    break;
                }
                step *= 0.5;
            }
            if (!accepted) {
                if (verbose) fprintf(stderr, "fq: P4 line search failed it=%d E=%.6g gn=%.3g\n", it, E, gnorm);
                break;
            }
            /* A step rounded back to the same coordinates leaves the
             * gradient and L-BFGS history unchanged on every repeat. */
            if (memcmp(z, zn, N * sizeof(double)) == 0) break;
            if (have_grad) {
                memcpy(gn, qv, N * sizeof(double));
                mind = mn;
                flips = fn;
            } else {
                En = fq_p4_eval(c, zn, gn, mu, C, scale, wdir, &mind, &flips);
            }
            {
                double sy = 0.0;
                for (i = 0; i < N; ++i) {
                    double ds = zn[i] - z[i];
                    double dy = gn[i] - g[i];
                    sy += ds * dy;
                    qv[i] = dy;
                }
                if (sy > 1e-16 * (1.0 + fabs(sy))) {
                    int idx = head;
                    for (i = 0; i < N; ++i) {
                        S[(size_t)idx * N + i] = zn[i] - z[i];
                        Y[(size_t)idx * N + i] = qv[i];
                    }
                    rho[idx] = 1.0 / sy;
                    head = (head + 1) % hist_m;
                    if (hist < hist_m) ++hist;
                }
                memcpy(z, zn, N * sizeof(double));
                memcpy(g, gn, N * sizeof(double));
                E = En;
            }
        }
    }
    if (verbose) fprintf(stderr, "fq: P4 done it=%d E=%.6g flips=%zu mindet=%.5g\n", it, E, flips, mind);
    if (E_out) *E_out = E;
    if (mindet_out) *mindet_out = mind;
    if (flips_out) *flips_out = flips;
    free(g); free(gn); free(zn); free(qv);
    free(S); free(Y); free(rho); free(al);
}

typedef struct {
    int valid;
    int forced;
    int nflips;
    double sumdet;
    double rawmin;
} fq_p4_cand_stats;

static int fq_p4_ns_find(int *par, int8_t *sgn, int x, int *sout)
{
    int r = x, s = 1;
    while (par[r] != r) {
        s *= (int)sgn[r];
        r = par[r];
    }
    {
        int cur = x;
        int cur_to_root = s;
        while (par[cur] != cur) {
            int nxt = par[cur];
            int sg = (int)sgn[cur];
            par[cur] = r;
            sgn[cur] = (int8_t)cur_to_root;
            cur_to_root /= sg;
            cur = nxt;
        }
    }
    *sout = s;
    return r;
}

/* Integer nullspace basis of a sparse row matrix A (nrow x nvar). Rows with
 * one or two +-1 entries are eliminated with a signed union-find; the small
 * remaining dense system is reduced by Gauss-Jordan. The constraint matrices
 * here are network-like, so the reduced nullspace basis is integral with
 * entries in {-1,0,1}. */
static int fq_p4_nullspace(const double *A, size_t nrow, size_t nvar,
                           int **B_out, int *dim_out)
{
    int *par = NULL, *sz = NULL, *root_of = NULL, *vsign = NULL;
    int *free_idx = NULL, *freecols = NULL, *pivrow = NULL;
    int8_t *sgn = NULL;
    uint8_t *fixed = NULL, *handled = NULL, *ispiv = NULL;
    double *M = NULL, *y = NULL;
    int *yint = NULL, *B = NULL;
    size_t r, c, j, m = 0, effr = 0, rank = 0;
    int dim = 0;

    *B_out = NULL;
    *dim_out = 0;
    if (nvar == 0) return GEOMLIB_MESH_SUCCESS;
    par = (int *)malloc(nvar * sizeof(int));
    sz = (int *)malloc(nvar * sizeof(int));
    root_of = (int *)malloc(nvar * sizeof(int));
    vsign = (int *)malloc(nvar * sizeof(int));
    free_idx = (int *)malloc(nvar * sizeof(int));
    freecols = (int *)malloc(nvar * sizeof(int));
    pivrow = (int *)malloc(nvar * sizeof(int));
    sgn = (int8_t *)malloc(nvar * sizeof(int8_t));
    fixed = (uint8_t *)calloc(nvar, 1);
    handled = (uint8_t *)calloc(nrow ? nrow : 1, 1);
    if (!par || !sz || !root_of || !vsign || !free_idx || !freecols ||
        !pivrow || !sgn || !fixed || !handled) {
        free(par); free(sz); free(root_of); free(vsign); free(free_idx);
        free(freecols); free(pivrow); free(sgn); free(fixed); free(handled);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (j = 0; j < nvar; ++j) {
        par[j] = (int)j; sz[j] = 1; sgn[j] = 1; free_idx[j] = -1; pivrow[j] = -1;
    }
    /* First pass: rows with <= 2 nonzero entries. */
    for (r = 0; r < nrow; ++r) {
        int cols[2], vals[2], nz = 0, ok = 1;
        for (c = 0; c < nvar; ++c) {
            double v = A[r * nvar + c];
            if (fabs(v) < 1e-7) continue;
            if (nz >= 2) { ok = 0; break; }
            {
                long av = lround(v);
                if (fabs(v - (double)av) > 1e-6 || av == 0 || av < -1 || av > 1) { ok = 0; break; }
                cols[nz] = (int)c;
                vals[nz] = (int)av;
                ++nz;
            }
        }
        if (!ok) continue;
        handled[r] = 1;
        if (nz == 0) continue;
        if (nz == 1) {
            int s1, r1 = fq_p4_ns_find(par, sgn, cols[0], &s1);
            fixed[r1] = 1;
        } else {
            int s1, s2, r1 = fq_p4_ns_find(par, sgn, cols[0], &s1);
            int r2 = fq_p4_ns_find(par, sgn, cols[1], &s2);
            if (r1 == r2) {
                if (vals[0] * s1 + vals[1] * s2 != 0) fixed[r1] = 1;
            } else {
                int ratio = -(vals[1] * s2) / (vals[0] * s1);
                if (sz[r1] <= sz[r2]) {
                    par[r1] = r2; sgn[r1] = (int8_t)ratio;
                    sz[r2] += sz[r1];
                    if (fixed[r1]) fixed[r2] = 1;
                } else {
                    par[r2] = r1; sgn[r2] = (int8_t)ratio;
                    sz[r1] += sz[r2];
                    if (fixed[r2]) fixed[r1] = 1;
                }
            }
        }
    }
    for (j = 0; j < nvar; ++j) {
        int rs;
        int rr = fq_p4_ns_find(par, sgn, (int)j, &rs);
        root_of[j] = rr;
        vsign[j] = rs;
    }
    for (j = 0; j < nvar; ++j) {
        if (root_of[j] == (int)j && !fixed[j]) {
            free_idx[j] = (int)m;
            ++m;
        }
    }
    if (m == 0) {
        free(par); free(sz); free(root_of); free(vsign); free(free_idx);
        free(freecols); free(pivrow); free(sgn); free(fixed); free(handled);
        return GEOMLIB_MESH_SUCCESS;
    }
    M = (double *)calloc((nrow ? nrow : 1) * m, sizeof(double));
    if (!M) {
        free(par); free(sz); free(root_of); free(vsign); free(free_idx);
        free(freecols); free(pivrow); free(sgn); free(fixed); free(handled);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    /* Second pass: substitute the remaining rows into dense reduced matrix. */
    for (r = 0; r < nrow; ++r) {
        int any = 0;
        if (handled[r]) continue;
        for (c = 0; c < nvar; ++c) {
            double v = A[r * nvar + c];
            int av, rs, rr, fi;
            if (fabs(v) < 1e-7) continue;
            av = (int)lround(v);
            if (fabs(v - (double)av) > 1e-5 || av == 0) continue;
            rr = fq_p4_ns_find(par, sgn, (int)c, &rs);
            if (fixed[rr]) continue;
            fi = free_idx[rr];
            if (fi < 0) continue;
            M[effr * m + (size_t)fi] += (double)(av * rs);
            any = 1;
        }
        if (any) ++effr;
    }
    /* Gauss-Jordan RREF of the reduced rows. */
    for (c = 0; c < m && rank < effr; ++c) {
        size_t piv = rank, rr2, cc2;
        double bestv = fabs(M[rank * m + c]);
        for (rr2 = rank + 1; rr2 < effr; ++rr2) {
            double v = fabs(M[rr2 * m + c]);
            if (v > bestv) { bestv = v; piv = rr2; }
        }
        if (bestv < 1e-8) continue;
        if (piv != rank) {
            for (cc2 = 0; cc2 < m; ++cc2) {
                double tmp = M[rank * m + cc2];
                M[rank * m + cc2] = M[piv * m + cc2];
                M[piv * m + cc2] = tmp;
            }
        }
        {
            double pv = M[rank * m + c];
            for (cc2 = 0; cc2 < m; ++cc2) M[rank * m + cc2] /= pv;
        }
        for (rr2 = 0; rr2 < effr; ++rr2) {
            double f;
            if (rr2 == rank) continue;
            f = M[rr2 * m + c];
            if (f == 0.0) continue;
            for (cc2 = 0; cc2 < m; ++cc2)
                M[rr2 * m + cc2] -= f * M[rank * m + cc2];
        }
        pivrow[c] = (int)rank;
        ++rank;
    }
    {
        size_t nfree = 0;
        ispiv = (uint8_t *)calloc(m, 1);
        y = (double *)malloc(m * sizeof(double));
        yint = (int *)malloc(m * sizeof(int));
        if (!ispiv || !y || !yint) {
            free(ispiv); free(y); free(yint);
            free(M); free(par); free(sz); free(root_of); free(vsign);
            free(free_idx); free(freecols); free(pivrow); free(sgn);
            free(fixed); free(handled);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (c = 0; c < m; ++c) if (pivrow[c] >= 0) ispiv[c] = 1;
        for (c = 0; c < m; ++c) if (!ispiv[c]) freecols[nfree++] = (int)c;
        dim = (int)nfree;
        B = (int *)calloc((nfree ? nfree : 1) * nvar, sizeof(int));
        if (!B) {
            free(ispiv); free(y); free(yint);
            free(M); free(par); free(sz); free(root_of); free(vsign);
            free(free_idx); free(freecols); free(pivrow); free(sgn);
            free(fixed); free(handled);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (j = 0; j < nfree; ++j) {
            int fcol = freecols[j], den = 1, k2;
            for (c = 0; c < m; ++c) {
                if ((int)c == fcol) y[c] = 1.0;
                else if (pivrow[c] >= 0) y[c] = -M[(size_t)pivrow[c] * m + (size_t)fcol];
                else y[c] = 0.0;
            }
            for (den = 1; den <= 24; ++den) {
                int ok = 1;
                for (c = 0; c < m; ++c) {
                    double z = y[c] * (double)den;
                    if (fabs(z - (double)lround(z)) > 1e-5) { ok = 0; break; }
                }
                if (ok) break;
            }
            if (den > 24) den = 1;
            for (c = 0; c < m; ++c) yint[c] = (int)lround(y[c] * (double)den);
            for (k2 = 0; k2 < (int)nvar; ++k2) {
                int fi = free_idx[root_of[k2]];
                int val = (fi >= 0) ? yint[fi] : 0;
                B[j * nvar + (size_t)k2] = vsign[k2] * val;
            }
        }
        free(ispiv); free(y); free(yint);
    }
    free(M); free(par); free(sz); free(root_of); free(vsign);
    free(free_idx); free(freecols); free(pivrow); free(sgn);
    free(fixed); free(handled);
    *B_out = B;
    *dim_out = dim;
    return GEOMLIB_MESH_SUCCESS;
}

static void fq_p4_cand_eval(const geomlib_trimesh *cut,
                            const geomlib_uv_coords *lscm,
                            const fq_seam_pair *pairs, size_t np,
                            const int *sidx, const uint32_t *sverts,
                            size_t nsvert,
                            const double *tx, const double *ty,
                            int *parent, fq_xform *topar,
                            fq_xform *storoot, int *sroot,
                            uint8_t *pin_seen, double *pinx, double *piny,
                            double *xv, double *yv, uint8_t *ispin,
                            fq_p4_cand_stats *st)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    size_t s, ii, v, tt;
    int e;

    memset(st, 0, sizeof(*st));
    st->valid = 1;
    memset(pin_seen, 0, nsvert ? nsvert : 1);
    fq_dsu_build(pairs, np, sidx, tx, ty, parent, topar, nsvert, NULL);
    for (s = 0; s < nsvert; ++s)
        sroot[s] = fq_dsu_find(parent, topar, (int)s, &storoot[s]);
    for (ii = 0; ii < np; ++ii) {
        for (e = 0; e < 2; ++e) {
            fq_xform fx, fy, req;
            int rx, ry;
            fq_dsu_constraint_xforms(pairs, sidx, ii, e, tx, ty,
                                     parent, topar, &fx, &fy, &req, &rx, &ry);
            if (fx.m != req.m) {
                double a1, b1, c1, d1, a2, b2, c2, d2, det, rhsx, rhsy, ux, uy;
                fq_rot_matrix(fx.m, &a1, &b1, &c1, &d1);
                fq_rot_matrix(req.m, &a2, &b2, &c2, &d2);
                a1 -= a2; b1 -= b2; c1 -= c2; d1 -= d2;
                rhsx = req.x - fx.x; rhsy = req.y - fx.y;
                det = a1 * d1 - b1 * c1;
                if (fabs(det) < 1e-12) { st->valid = 0; return; }
                ux = (rhsx * d1 - rhsy * b1) / det;
                uy = (a1 * rhsy - c1 * rhsx) / det;
                if (pin_seen[rx]) {
                    if (fabs(pinx[rx] - ux) > 1e-6 || fabs(piny[rx] - uy) > 1e-6) {
                        st->valid = 0;
                        return;
                    }
                } else {
                    pin_seen[rx] = 1;
                    pinx[rx] = ux; piny[rx] = uy;
                }
            } else {
                if (fabs(fx.x - req.x) > 1e-5 || fabs(fx.y - req.y) > 1e-5) {
                    st->valid = 0;
                    return;
                }
            }
        }
    }
    for (v = 0; v < V; ++v) {
        int si = sidx[v];
        if (si >= 0) {
            int r = sroot[si];
            if (pin_seen[r]) {
                ispin[v] = 1;
                fq_xf_apply(storoot[si], pinx[r], piny[r], &xv[v], &yv[v]);
            } else {
                ispin[v] = 0;
                fq_xf_apply(storoot[si],
                            (double)lscm->uvs[sverts[r]].x,
                            (double)lscm->uvs[sverts[r]].y,
                            &xv[v], &yv[v]);
            }
        } else {
            ispin[v] = 0;
            xv[v] = (double)lscm->uvs[v].x;
            yv[v] = (double)lscm->uvs[v].y;
        }
    }
    st->rawmin = 1e300;
    for (tt = 0; tt < T; ++tt) {
        uint32_t a = cut->indices[3 * tt], b = cut->indices[3 * tt + 1], cv = cut->indices[3 * tt + 2];
        double det = (xv[b] - xv[a]) * (yv[cv] - yv[a]) -
                     (xv[cv] - xv[a]) * (yv[b] - yv[a]);
        int forced = 0;
        if (det <= 0.0) ++st->nflips;
        if (det < st->rawmin) st->rawmin = det;
        st->sumdet += det;
        if (ispin[a] && ispin[b] &&
            fabs(xv[a] - xv[b]) < 1e-6 && fabs(yv[a] - yv[b]) < 1e-6) forced = 1;
        if (ispin[a] && ispin[cv] &&
            fabs(xv[a] - xv[cv]) < 1e-6 && fabs(yv[a] - yv[cv]) < 1e-6) forced = 1;
        if (ispin[b] && ispin[cv] &&
            fabs(xv[b] - xv[cv]) < 1e-6 && fabs(yv[b] - yv[cv]) < 1e-6) forced = 1;
        if (ispin[a] && ispin[b] && ispin[cv] && det <= 1e-12) forced = 1;
        if (forced) ++st->forced;
    }
}

static int fq_p4_cand_better(const fq_p4_cand_stats *a, const fq_p4_cand_stats *b)
{
    int az, bz;
    if (!a->valid) return 0;
    if (!b->valid) return 1;
    if (a->forced != b->forced) return a->forced < b->forced;
    az = (a->nflips == 0);
    bz = (b->nflips == 0);
    if (az != bz) return az > bz;
    if (fabs(a->sumdet - b->sumdet) > 1e-9) return a->sumdet > b->sumdet;
    if (a->nflips != b->nflips) return a->nflips < b->nflips;
    return 0;
}

/* Choose integer seam translations t in the cycle-constraint nullspace. A
 * candidate is ranked by forced triangles first (all-pinned folds or
 * coincident pins), then direct injectivity, then total signed area: for a
 * fixed transition the summed signed area is invariant under the continuous
 * Phase-4 variables, so a positive large sumdet is a necessary area budget
 * for an injective map. */
#define FQ_P4_MAX_CAND 64

static int fq_p4_choose_transitions(const geomlib_trimesh *cut,
                                    const geomlib_uv_coords *lscm,
                                    const fq_seam_pair *pairs, size_t np,
                                    const int *sidx, const uint32_t *sverts,
                                    size_t nsvert,
                                    double *ptx, double *pty,
                                    double **alt_tx_out, double **alt_ty_out,
                                    int *n_alt_out)
{
    size_t V = cut->vertex_count;
    int *parent = NULL, *sroot = NULL;
    fq_xform *topar = NULL, *storoot = NULL;
    uint8_t *pin_seen = NULL, *ispin = NULL;
    double *pinx = NULL, *piny = NULL, *xv = NULL, *yv = NULL;
    fq_p4_cand_stats base_st, best_st;
    int verbose = getenv("FQ_DEBUG") != NULL;
    int do_search;

    if (alt_tx_out) *alt_tx_out = NULL;
    if (alt_ty_out) *alt_ty_out = NULL;
    if (n_alt_out) *n_alt_out = 0;
    if (nsvert == 0 || np == 0) return GEOMLIB_MESH_SUCCESS;
    parent = (int *)malloc(nsvert * sizeof(int));
    sroot = (int *)malloc(nsvert * sizeof(int));
    topar = (fq_xform *)malloc(nsvert * sizeof(fq_xform));
    storoot = (fq_xform *)malloc(nsvert * sizeof(fq_xform));
    pin_seen = (uint8_t *)calloc(nsvert, 1);
    pinx = (double *)calloc(nsvert, sizeof(double));
    piny = (double *)calloc(nsvert, sizeof(double));
    xv = (double *)malloc((V ? V : 1) * sizeof(double));
    yv = (double *)malloc((V ? V : 1) * sizeof(double));
    ispin = (uint8_t *)calloc(V ? V : 1, 1);
    if (!parent || !sroot || !topar || !storoot || !pin_seen || !pinx ||
        !piny || !xv || !yv || !ispin) {
        free(parent); free(sroot); free(topar); free(storoot); free(pin_seen);
        free(pinx); free(piny); free(xv); free(yv); free(ispin);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    fq_p4_cand_eval(cut, lscm, pairs, np, sidx, sverts, nsvert, ptx, pty,
                    parent, topar, storoot, sroot, pin_seen, pinx, piny,
                    xv, yv, ispin, &base_st);
    if (verbose)
        fprintf(stderr, "fq: P4 trans base valid=%d forced=%d flips=%d sumdet=%.4g min=%.4g\n",
                base_st.valid, base_st.forced, base_st.nflips, base_st.sumdet, base_st.rawmin);
    do_search = !base_st.valid || base_st.forced > 0 ||
                base_st.sumdet <= 1e-9 ||
                (base_st.nflips > 0 && cut->triangle_count <= 512) ||
                getenv("FQ_CONT_TRY") != NULL;
    if (do_search) {
        size_t nvar = 2 * np;
        uint8_t *is_tree = NULL;
        int *row_pair = NULL, *row_end = NULL;
        double *Dbase = NULL, *A = NULL;
        int *B = NULL, *cvec = NULL;
        fq_p4_cand_stats *top_st = NULL;
        int *top_c = NULL;
        int ntop = 0;
        double *alt_tx = NULL, *alt_ty = NULL;
        double *base_tx = NULL, *base_ty = NULL, *trial_tx = NULL, *trial_ty = NULL;
        int dim = 0, ncon = 0, rc;
        size_t ii, vv, r0;
        int e;
        base_tx = (double *)malloc(np * sizeof(double));
        base_ty = (double *)malloc(np * sizeof(double));
        trial_tx = (double *)malloc(np * sizeof(double));
        trial_ty = (double *)malloc(np * sizeof(double));
        is_tree = (uint8_t *)calloc(2 * np, 1);
        row_pair = (int *)malloc(2 * np * sizeof(int));
        row_end = (int *)malloc(2 * np * sizeof(int));
        if (!base_tx || !base_ty || !trial_tx || !trial_ty || !is_tree || !row_pair || !row_end) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto search_cleanup;
        }
        memcpy(base_tx, ptx, np * sizeof(double));
        memcpy(base_ty, pty, np * sizeof(double));
        fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree);
        for (ii = 0; ii < np; ++ii) {
            for (e = 0; e < 2; ++e) {
                fq_xform fx, fy, req;
                int rx, ry;
                if (is_tree[2 * ii + (size_t)e]) continue;
                fq_dsu_constraint_xforms(pairs, sidx, ii, e, ptx, pty,
                                         parent, topar, &fx, &fy, &req, &rx, &ry);
                if (fx.m == req.m) {
                    row_pair[ncon] = (int)ii;
                    row_end[ncon] = e;
                    ++ncon;
                }
            }
        }
        Dbase = (double *)calloc(2 * (ncon ? (size_t)ncon : 1), sizeof(double));
        if (!Dbase) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto search_cleanup;
        }
        for (r0 = 0; r0 < (size_t)ncon; ++r0) {
            fq_xform fx, fy, req;
            int rx, ry;
            fq_dsu_constraint_xforms(pairs, sidx, (size_t)row_pair[r0], row_end[r0],
                                     ptx, pty, parent, topar, &fx, &fy, &req, &rx, &ry);
            Dbase[2 * r0] = fx.x - req.x;
            Dbase[2 * r0 + 1] = fx.y - req.y;
        }
        if (ncon > 0) {
            A = (double *)calloc((size_t)(2 * ncon) * nvar, sizeof(double));
            if (!A) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto search_cleanup;
            }
            for (vv = 0; vv < nvar; ++vv) {
                size_t jj = vv / 2;
                int cc = (int)(vv % 2);
                double bx = ptx[jj], by = pty[jj];
                if (cc == 0) ptx[jj] = bx + 1.0; else pty[jj] = by + 1.0;
                fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                for (r0 = 0; r0 < (size_t)ncon; ++r0) {
                    fq_xform fx, fy, req;
                    int rx, ry;
                    fq_dsu_constraint_xforms(pairs, sidx, (size_t)row_pair[r0], row_end[r0],
                                             ptx, pty, parent, topar, &fx, &fy, &req, &rx, &ry);
                    A[(2 * r0) * nvar + vv] = (fx.x - req.x) - Dbase[2 * r0];
                    A[(2 * r0 + 1) * nvar + vv] = (fx.y - req.y) - Dbase[2 * r0 + 1];
                }
                ptx[jj] = bx; pty[jj] = by;
            }
        }
        rc = fq_p4_nullspace(A, 2 * (size_t)ncon, nvar, &B, &dim);
        if (rc != GEOMLIB_MESH_SUCCESS) goto search_cleanup;
        if (verbose)
            fprintf(stderr, "fq: P4 nullspace nvar=%zu ncon=%d dim=%d\n",
                    nvar, ncon, dim);
        if (dim > 0) {
            /* Project the metric-UV initial translations onto the integer
             * translation-cycle nullspace. Rounding each pair independently can
             * put base_tx/base_ty off the cycle lattice (odd parity defects);
             * then every sampled offset stays infeasible and no candidate is
             * accepted. Solve the dim x dim normal equations for the nullspace
             * coordinates, round once to integers, and evaluate from the
             * resulting feasible frame. */
            {
                size_t j, q, k;
                double *gram = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
                double *rhs = (double *)calloc((size_t)dim, sizeof(double));
                double *coef = (double *)calloc((size_t)dim, sizeof(double));
                double *tf = (double *)calloc(nvar, sizeof(double));
                int proj_ok = gram && rhs && coef && tf;
                if (proj_ok) {
                    for (k = 0; k < nvar; ++k)
                        tf[k] = (k & 1) == 0 ? ptx[k / 2] : pty[k / 2];
                    for (j = 0; j < (size_t)dim; ++j) {
                        const int *bj = B + j * nvar;
                        for (k = 0; k < nvar; ++k)
                            if (bj[k]) rhs[j] += (double)bj[k] * tf[k];
                        for (q = 0; q < (size_t)dim; ++q) {
                            const int *bq = B + q * nvar;
                            double h = 0.0;
                            for (k = 0; k < nvar; ++k)
                                if (bj[k] && bq[k]) h += (double)bj[k] * (double)bq[k];
                            gram[j * (size_t)dim + q] = h;
                        }
                    }
                    for (j = 0; j < (size_t)dim; ++j) {
                        size_t piv = j, r;
                        double best = fabs(gram[j * (size_t)dim + j]);
                        for (r = j + 1; r < (size_t)dim; ++r) {
                            double v = fabs(gram[r * (size_t)dim + j]);
                            if (v > best) { best = v; piv = r; }
                        }
                        if (best < 1e-12) { proj_ok = 0; break; }
                        if (piv != j) {
                            double tmp;
                            for (q = 0; q < (size_t)dim; ++q) {
                                tmp = gram[j * (size_t)dim + q];
                                gram[j * (size_t)dim + q] = gram[piv * (size_t)dim + q];
                                gram[piv * (size_t)dim + q] = tmp;
                            }
                            tmp = rhs[j]; rhs[j] = rhs[piv]; rhs[piv] = tmp;
                        }
                        {
                            double diag = gram[j * (size_t)dim + j];
                            for (q = j; q < (size_t)dim; ++q) gram[j * (size_t)dim + q] /= diag;
                            rhs[j] /= diag;
                        }
                        for (r = 0; r < (size_t)dim; ++r) {
                            double f;
                            if (r == j) continue;
                            f = gram[r * (size_t)dim + j];
                            if (f == 0.0) continue;
                            for (q = j; q < (size_t)dim; ++q)
                                gram[r * (size_t)dim + q] -= f * gram[j * (size_t)dim + q];
                            rhs[r] -= f * rhs[j];
                        }
                    }
                }
                if (proj_ok) {
                    for (j = 0; j < (size_t)dim; ++j)
                        coef[j] = floor(rhs[j] + 0.5);
                    memset(tf, 0, nvar * sizeof(double));
                    for (j = 0; j < (size_t)dim; ++j) {
                        const int *bj = B + j * nvar;
                        double cj = coef[j];
                        if (cj == 0.0) continue;
                        for (k = 0; k < nvar; ++k)
                            if (bj[k]) tf[k] += cj * (double)bj[k];
                    }
                    for (k = 0; k < nvar; ++k) {
                        if ((k & 1) == 0) ptx[k / 2] = tf[k];
                        else pty[k / 2] = tf[k];
                    }
                    memcpy(base_tx, ptx, np * sizeof(double));
                    memcpy(base_ty, pty, np * sizeof(double));
                    fq_p4_cand_eval(cut, lscm, pairs, np, sidx, sverts, nsvert,
                                    ptx, pty, parent, topar, storoot, sroot,
                                    pin_seen, pinx, piny, xv, yv, ispin, &base_st);
                    if (verbose)
                        fprintf(stderr, "fq: P4 projected base valid=%d forced=%d flips=%d sumdet=%.4g min=%.4g\n",
                                base_st.valid, base_st.forced, base_st.nflips,
                                base_st.sumdet, base_st.rawmin);
                }
                free(gram); free(rhs); free(coef); free(tf);
            }
            /* Deterministic transition sampling budget. The small cube cases
             * are cheap; 16x8-torus-sized meshes get enough samples to find a
             * feasible candidate in the first few slots, while large meshes
             * use a smaller budget to bound the search cost. */
            size_t N = (cut->triangle_count <= 32) ? 20000
                     : (cut->triangle_count <= 512 ? 4000 : 1000);
            size_t it, j;
            uint64_t rng_state = 0x9e3779b97f4a7c15ULL;
            cvec = (int *)malloc((size_t)dim * sizeof(int));
            top_c = (int *)calloc((size_t)FQ_P4_MAX_CAND * (size_t)dim, sizeof(int));
            top_st = (fq_p4_cand_stats *)calloc((size_t)FQ_P4_MAX_CAND, sizeof(fq_p4_cand_stats));
            if (!cvec || !top_c || !top_st) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto search_cleanup;
            }
            best_st = base_st;
            for (it = 0; it < N; ++it) {
                fq_p4_cand_stats cs;
                int changed = 0, ins = -1;
                for (j = 0; j < (size_t)dim; ++j) {
                    uint64_t x = rng_state;
                    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
                    rng_state = x;
                    cvec[j] = (int)((x * 2685821657736338717ULL) % 5ULL) - 2;
                }
                memcpy(trial_tx, base_tx, np * sizeof(double));
                memcpy(trial_ty, base_ty, np * sizeof(double));
                for (j = 0; j < (size_t)dim; ++j) {
                    int ck = cvec[j];
                    size_t k2;
                    if (ck == 0) continue;
                    changed = 1;
                    for (k2 = 0; k2 < nvar; ++k2) {
                        int bv = B[j * nvar + k2];
                        if (bv == 0) continue;
                        if ((k2 & 1) == 0) trial_tx[k2 / 2] += (double)(ck * bv);
                        else trial_ty[k2 / 2] += (double)(ck * bv);
                    }
                }
                if (!changed) continue;
                fq_p4_cand_eval(cut, lscm, pairs, np, sidx, sverts, nsvert,
                                trial_tx, trial_ty, parent, topar, storoot, sroot,
                                pin_seen, pinx, piny, xv, yv, ispin, &cs);
                if (fq_p4_cand_better(&cs, &best_st)) best_st = cs;
                if (!cs.valid) continue;
                if (ntop < FQ_P4_MAX_CAND) ins = ntop++;
                else if (fq_p4_cand_better(&cs, &top_st[FQ_P4_MAX_CAND - 1]))
                    ins = FQ_P4_MAX_CAND - 1;
                if (ins >= 0) {
                    while (ins > 0 && fq_p4_cand_better(&cs, &top_st[ins - 1])) {
                        top_st[ins] = top_st[ins - 1];
                        memcpy(top_c + (size_t)ins * (size_t)dim,
                               top_c + (size_t)(ins - 1) * (size_t)dim,
                               (size_t)dim * sizeof(int));
                        --ins;
                    }
                    top_st[ins] = cs;
                    memcpy(top_c + (size_t)ins * (size_t)dim, cvec,
                           (size_t)dim * sizeof(int));
                }
            }
            if (ntop > 0) {
                int ci;
                alt_tx = (double *)malloc((size_t)ntop * np * sizeof(double));
                alt_ty = (double *)malloc((size_t)ntop * np * sizeof(double));
                if (!alt_tx || !alt_ty) {
                    free(alt_tx); free(alt_ty);
                    rc = GEOMLIB_MESH_ERROR_MEMORY;
                    goto search_cleanup;
                }
                for (ci = 0; ci < ntop; ++ci) {
                    double *ctx = alt_tx + (size_t)ci * np;
                    double *cty = alt_ty + (size_t)ci * np;
                    memcpy(ctx, base_tx, np * sizeof(double));
                    memcpy(cty, base_ty, np * sizeof(double));
                    for (j = 0; j < (size_t)dim; ++j) {
                        int ck = top_c[(size_t)ci * (size_t)dim + j];
                        size_t k2;
                        if (ck == 0) continue;
                        for (k2 = 0; k2 < nvar; ++k2) {
                            int bv = B[j * nvar + k2];
                            if (bv == 0) continue;
                            if ((k2 & 1) == 0) ctx[k2 / 2] += (double)(ck * bv);
                            else cty[k2 / 2] += (double)(ck * bv);
                        }
                    }
                }
                memcpy(ptx, alt_tx, np * sizeof(double));
                memcpy(pty, alt_ty, np * sizeof(double));
                if (verbose)
                    fprintf(stderr, "fq: P4 trans search N=%zu ntop=%d best valid=%d forced=%d flips=%d sumdet=%.4g min=%.4g\n",
                            N, ntop, top_st[0].valid, top_st[0].forced, top_st[0].nflips,
                            top_st[0].sumdet, top_st[0].rawmin);
                if (alt_tx_out) *alt_tx_out = alt_tx; else free(alt_tx);
                if (alt_ty_out) *alt_ty_out = alt_ty; else free(alt_ty);
                if (n_alt_out) *n_alt_out = ntop;
                alt_tx = NULL; alt_ty = NULL;
            }
        }
        rc = GEOMLIB_MESH_SUCCESS;
search_cleanup:
        free(base_tx); free(base_ty); free(trial_tx); free(trial_ty);
        free(is_tree); free(row_pair); free(row_end); free(Dbase); free(A);
        free(B); free(cvec); free(top_c); free(top_st);
        if (rc != GEOMLIB_MESH_SUCCESS) {
            free(parent); free(sroot); free(topar); free(storoot); free(pin_seen);
            free(pinx); free(piny); free(xv); free(yv); free(ispin);
            return rc;
        }
    }
    free(parent); free(sroot); free(topar); free(storoot); free(pin_seen);
    free(pinx); free(piny); free(xv); free(yv); free(ispin);
    return GEOMLIB_MESH_SUCCESS;
}

/* Seam translations of a closed torus.
 *
 * With all seam rotations zero, u and v are functions with two integer periods
 * each, and these four numbers alone fix the number and the shape of the grid
 * cells. Rounding them from a map that ignores the seams can shrink the grid to a
 * few cells. Fitting them to the field does not work either: the MIQ field turns
 * once around the hole, in opposite directions on the two halves of the torus, so
 * its best fit has almost no periods.
 *
 * The surface itself fixes them up to a rotation. With harmonic 1-forms h_j of
 * integer periods and M_ij = <h_i, h_j>, u and v with periods n_u and n_v have the
 * Dirichlet energy n_u^T M n_u + n_v^T M n_v, which is at least twice the area of
 * the grid, with equality for a conformal map. The candidates are ranked by this
 * excess, by the deviation from the area that the quad size asks for, and by the
 * angle to the field, averaged with its 90 degree symmetry so it needs no periods.
 *
 * On success the best translations are in ptx and pty, all candidates, best first,
 * in alt_tx and alt_ty, and `lscm` becomes the harmonic map with the best periods.
 * n_alt stays 0 when this does not apply; the caller then uses the general search. */
#define FQ_TORUS_MAX_CAND 16

typedef struct {
    double cost;
    int n[4]; /* periods of u, then of v */
} fq_torus_cand;

static int fq_torus_cand_cmp(const void *pa, const void *pb)
{
    const fq_torus_cand *a = (const fq_torus_cand *)pa, *b = (const fq_torus_cand *)pb;
    int i;
    if (a->cost != b->cost) return a->cost < b->cost ? -1 : 1;
    for (i = 0; i < 4; ++i)
        if (a->n[i] != b->n[i]) return a->n[i] < b->n[i] ? -1 : 1;
    return 0;
}

static int fq_p4_torus_translations(const geomlib_trimesh *cut, const geomlib_trimesh *work,
                                    const uint32_t *orig, const float *beta, double quad,
                                    geomlib_uv_coords *lscm,
                                    const fq_seam_pair *pairs, size_t np,
                                    const int *sidx, size_t nsvert,
                                    double *ptx, double *pty,
                                    double **alt_tx, double **alt_ty, int *n_alt)
{
    const size_t V = cut->vertex_count, T = cut->triangle_count, W = work->vertex_count;
    double *A = NULL, *w = NULL, *b = NULL, *shift = NULL, *form = NULL, *tx = NULL, *zero = NULL;
    int *B = NULL, *parent = NULL;
    fq_xform *topar = NULL, fx, fy, req;
    uint8_t *is_tree = NULL;
    fq_torus_cand best[FQ_TORUS_MAX_CAND + 1];
    double M[2][2] = {{0, 0}, {0, 0}}, det, root, want = 0.0, wedge = 0.0, area = 0.0;
    double align_re = 0.0, align_im = 0.0, align, side, len2;
    int dim = 0, ncand = 0, a, a2, e, rx, ry, x, y, xmax, ymax, finer, rc;
    size_t i, j, t, row = 0;

    *n_alt = 0;
    for (i = 0; i < np; ++i)
        if (pairs[i].k & 3) return GEOMLIB_MESH_SUCCESS;
    if (np == 0 || W < 2 || work->triangle_count != T || np > SIZE_MAX / (16 * np))
        return GEOMLIB_MESH_SUCCESS;
    for (i = 0; i < 3 * T; ++i)
        if (orig[cut->indices[i]] != work->indices[i]) return GEOMLIB_MESH_SUCCESS;

    A = (double *)calloc(2 * np * np, sizeof(double));
    tx = (double *)calloc(np, sizeof(double));
    zero = (double *)calloc(np, sizeof(double));
    parent = (int *)malloc((nsvert + 1) * sizeof(int));
    topar = (fq_xform *)malloc((nsvert + 1) * sizeof(fq_xform));
    is_tree = (uint8_t *)calloc(2 * np, 1);
    w = (double *)malloc(3 * T * sizeof(double));
    b = (double *)malloc(W * sizeof(double));
    shift = (double *)calloc(2 * V, sizeof(double));
    form = (double *)malloc(2 * W * sizeof(double));
    if (!A || !tx || !zero || !parent || !topar || !is_tree || !w || !b || !shift || !form) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }

    /* Integer basis of the translations that close up around every vertex. */
    fq_dsu_build(pairs, np, sidx, zero, zero, parent, topar, nsvert, is_tree);
    for (j = 0; j < np; ++j) {
        tx[j] = 1.0;
        fq_dsu_build(pairs, np, sidx, tx, zero, parent, topar, nsvert, NULL);
        for (i = 0, row = 0; i < np; ++i)
            for (e = 0; e < 2; ++e) {
                if (is_tree[2 * i + (size_t)e]) continue;
                fq_dsu_constraint_xforms(pairs, sidx, i, e, tx, zero, parent, topar,
                                         &fx, &fy, &req, &rx, &ry);
                A[row * np + j] = fx.x - req.x;
                ++row;
            }
        tx[j] = 0.0;
    }
    rc = fq_p4_nullspace(A, row, np, &B, &dim);
    if (rc != GEOMLIB_MESH_SUCCESS || dim != 2) goto done;

    /* shift[a][v]: how far the copies of a vertex lie apart for period a. */
    for (a = 0; a < 2; ++a) {
        for (i = 0; i < np; ++i) tx[i] = (double)B[(size_t)a * np + i];
        fq_dsu_build(pairs, np, sidx, tx, zero, parent, topar, nsvert, NULL);
        for (i = 0; i < V; ++i)
            if (sidx[i] >= 0) {
                fq_dsu_find(parent, topar, sidx[i], &fx);
                shift[(size_t)a * V + i] = fx.x;
            }
    }

    /* Half cotangents of the angles at corners 0, 1 and 2, and the wanted area. */
    for (t = 0; t < T; ++t) {
        const uint32_t *c = &cut->indices[3 * t];
        geomlib_vec3 p0 = cut->vertices[c[0]];
        geomlib_vec3 e1 = geomlib_vec3_sub(cut->vertices[c[1]], p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(cut->vertices[c[2]], p0);
        double d11 = geomlib_vec3_dot(e1, e1), d12 = geomlib_vec3_dot(e1, e2);
        double d22 = geomlib_vec3_dot(e2, e2);
        double twice = geomlib_vec3_length(geomlib_vec3_cross(e1, e2));
        if (!(twice > 1e-20)) goto done;
        w[t] = 0.5 * d12 / twice;
        w[T + t] = 0.5 * (d11 - d12) / twice;
        w[2 * T + t] = 0.5 * (d22 - d12) / twice;
        area += 0.5 * twice;
    }
    /* Every unit cell becomes 2x2 quads. */
    want = 0.25 * area / (quad * quad);
    if (!(want > 0.0) || !(want < 1e6)) goto done;

    /* Harmonic representative of each period. */
    for (a = 0; a < 2; ++a) {
        const double *s = shift + (size_t)a * V;
        memset(b, 0, W * sizeof(double));
        for (t = 0; t < T; ++t)
            for (e = 0; e < 3; ++e) {
                uint32_t p = cut->indices[3 * t + (size_t)(e + 1) % 3];
                uint32_t q = cut->indices[3 * t + (size_t)(e + 2) % 3];
                double flux = w[(size_t)e * T + t] * (s[q] - s[p]);
                b[orig[p]] += flux;
                b[orig[q]] -= flux;
            }
        if (fq_vs_solve_direct(work, w, w + T, w + 2 * T, b, form + (size_t)a * W) !=
            GEOMLIB_SPARSE_SUCCESS) goto done;
    }
#define FQ_TORUS_FORM(a, c) (shift[(size_t)(a) * V + (c)] + form[(size_t)(a) * W + orig[c]])
    for (t = 0; t < T; ++t) {
        const uint32_t *c = &cut->indices[3 * t];
        double h[2][3];
        for (a = 0; a < 2; ++a)
            for (e = 0; e < 3; ++e) h[a][e] = FQ_TORUS_FORM(a, c[e]);
        for (a = 0; a < 2; ++a)
            for (a2 = 0; a2 < 2; ++a2)
                for (e = 0; e < 3; ++e)
                    M[a][a2] += w[(size_t)e * T + t] * (h[a][(e + 2) % 3] - h[a][(e + 1) % 3]) *
                                (h[a2][(e + 2) % 3] - h[a2][(e + 1) % 3]);
        wedge += 0.5 * ((h[0][1] - h[0][0]) * (h[1][2] - h[1][0]) -
                        (h[0][2] - h[0][0]) * (h[1][1] - h[1][0]));
    }
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    if (!(M[0][0] > 0.0) || !(det > 1e-12 * M[0][0] * M[1][1]) || !(fabs(wedge) > 1e-6)) goto done;
    root = sqrt(det);
    side = wedge > 0.0 ? 1.0 : -1.0;

    /* Mean direction of the field against the gradient of the first form. */
    for (t = 0; t < T; ++t) {
        const uint32_t *c = &cut->indices[3 * t];
        geomlib_vec3 p0 = cut->vertices[c[0]];
        geomlib_vec3 e1 = geomlib_vec3_sub(cut->vertices[c[1]], p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(cut->vertices[c[2]], p0);
        double l1 = geomlib_vec3_length(e1), qx, qy, h1, h2, angle, size;
        if (!(l1 > 0.0)) continue;
        qx = geomlib_vec3_dot(e1, e2) / l1;
        qy = geomlib_vec3_length(geomlib_vec3_cross(e1, e2)) / l1;
        h1 = FQ_TORUS_FORM(0, c[1]) - FQ_TORUS_FORM(0, c[0]);
        h2 = FQ_TORUS_FORM(0, c[2]) - FQ_TORUS_FORM(0, c[0]);
        angle = 4.0 * (beta[t] - atan2(h2 * l1 - h1 * qx, h1 * qy));
        size = 0.5 * l1 * qy;
        align_re += size * cos(angle);
        align_im += size * sin(angle);
    }
    align = hypot(align_re, align_im) / area; /* 1: the field has one direction */

    /* n_u of about the right length, and n_v near the vector that completes it to a
     * square. In the coordinates X = (M00 x + M01 y) / sqrt(M00) and
     * Y = det y / sqrt(M00) the energy is the squared length and X points along the
     * gradient of the first form. A torus too thin for quads of the wanted size
     * gets smaller ones. */
    for (finer = 0; finer < 4 && !ncand; ++finer, want *= 2.0) {
        xmax = (int)ceil(1.2 * sqrt(want * M[1][1] / det));
        ymax = (int)ceil(1.2 * sqrt(want * M[0][0] / det));
        for (x = -xmax; x <= xmax; ++x)
            for (y = -ymax; y <= ymax; ++y) {
                double X = (M[0][0] * x + M[0][1] * y) / sqrt(M[0][0]);
                double Y = side * root * y / sqrt(M[0][0]);
                double vx, vy, phi, turn;
                int dx, dy;
                len2 = X * X + Y * Y;
                if (len2 < 0.5 * want - 1.0 || len2 > 1.44 * want + 1.0 || len2 <= 0.0) continue;
                phi = atan2(Y, X);
                turn = align - (align_re * cos(4.0 * phi) + align_im * sin(4.0 * phi)) / area;
                /* (-Y, X) scaled to the wanted area, back in period coordinates. */
                vy = side * (X * want / len2) * sqrt(M[0][0]) / root;
                vx = ((-Y * want / len2) * sqrt(M[0][0]) - M[0][1] * vy) / M[0][0];
                for (dx = 0; dx < 2; ++dx)
                    for (dy = 0; dy < 2; ++dy) {
                        fq_torus_cand c;
                        double got, energy, off;
                        int k;
                        c.n[0] = x; c.n[1] = y;
                        c.n[2] = (int)floor(vx) + dx; c.n[3] = (int)floor(vy) + dy;
                        got = wedge * ((double)x * c.n[3] - (double)y * c.n[2]);
                        if (got < 0.5 * want || got > 2.0 * want) continue;
                        /* A loop of one cell, two quads, would use edges twice. */
                        k = (int)fabs(floor((double)x * c.n[3] - (double)y * c.n[2] + 0.5));
                        if (k < 1 || (x % k == 0 && y % k == 0) || (c.n[2] % k == 0 && c.n[3] % k == 0)) continue;
                        energy = len2 + M[0][0] * c.n[2] * c.n[2] + 2.0 * M[0][1] * c.n[2] * c.n[3] +
                                 M[1][1] * c.n[3] * c.n[3];
                        off = log(got / want);
                        c.cost = (0.5 * energy / got - 1.0) + off * off + 0.25 * turn;
                        for (k = ncand; k > 0 && fq_torus_cand_cmp(&c, &best[k - 1]) < 0; --k)
                            best[k] = best[k - 1];
                        best[k] = c;
                        if (ncand < FQ_TORUS_MAX_CAND) ++ncand;
                    }
            }
    }
    if (!ncand) goto done;

    *alt_tx = (double *)malloc((size_t)ncand * np * sizeof(double));
    *alt_ty = (double *)malloc((size_t)ncand * np * sizeof(double));
    if (!*alt_tx || !*alt_ty) {
        free(*alt_tx); free(*alt_ty);
        *alt_tx = *alt_ty = NULL;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (j = 0; j < (size_t)ncand; ++j)
        for (i = 0; i < np; ++i) {
            (*alt_tx)[j * np + i] = (double)best[j].n[0] * B[i] + (double)best[j].n[1] * B[np + i];
            (*alt_ty)[j * np + i] = (double)best[j].n[2] * B[i] + (double)best[j].n[3] * B[np + i];
        }
    memcpy(ptx, *alt_tx, np * sizeof(double));
    memcpy(pty, *alt_ty, np * sizeof(double));
    /* The offset keeps grid points off the mesh edges of symmetric inputs. */
    for (i = 0; i < V; ++i) {
        double h0 = FQ_TORUS_FORM(0, i), h1 = FQ_TORUS_FORM(1, i);
        lscm->uvs[i].x = (float)(best[0].n[0] * h0 + best[0].n[1] * h1 + 0.1370);
        lscm->uvs[i].y = (float)(best[0].n[2] * h0 + best[0].n[3] * h1 + 0.2110);
    }
#undef FQ_TORUS_FORM
    *n_alt = ncand;
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: torus translations u=(%d,%d) v=(%d,%d) cells=%.0f wanted=%.1f cost=%.4f align=%.2f flips=%zu\n",
                best[0].n[0], best[0].n[1], best[0].n[2], best[0].n[3],
                wedge * ((double)best[0].n[0] * best[0].n[3] - (double)best[0].n[1] * best[0].n[2]),
                want, best[0].cost, align, fq_uv_flip_count(lscm, cut));

done:
    free(A); free(tx); free(zero); free(parent); free(topar); free(is_tree);
    free(w); free(b); free(shift); free(form); free(B);
    return rc;
}

static int fq_p4_init_candidate(const geomlib_trimesh *cut,
                                const geomlib_uv_coords *lscm,
                                const geomlib_trimesh *work,
                                const int32_t *cones,
                                const uint32_t *orig,
                                const fq_seam_pair *pairs, size_t np,
                                const int *sidx, const uint32_t *sverts,
                                size_t nsvert, int pin0, int pin1,
                                const double *ptx, const double *pty,
                                int *parent, fq_xform *topar,
                                fq_xform *storoot, int *sroot,
                                int *rcnt, double *repx, double *repy,
                                uint8_t *rpin, uint8_t *cone_rep,
                                uint8_t *pin_kind,
                                double *wx, double *wy)
{
    size_t V = cut->vertex_count, s, i, ii;
    int e;
    int *pin_node = NULL;
    double *pin_vx = NULL, *pin_vy = NULL;
    size_t npin = 0;

    if (!nsvert) return GEOMLIB_MESH_SUCCESS;
    memset(rcnt, 0, nsvert * sizeof(int));
    memset(repx, 0, nsvert * sizeof(double));
    memset(repy, 0, nsvert * sizeof(double));
    memset(rpin, 0, nsvert);
    memset(cone_rep, 0, nsvert);
    memset(pin_kind, 0, nsvert);
    pin_node = (int *)malloc(nsvert * sizeof(int));
    pin_vx = (double *)malloc(nsvert * sizeof(double));
    pin_vy = (double *)malloc(nsvert * sizeof(double));
    if (!pin_node || !pin_vx || !pin_vy) {
        free(pin_node); free(pin_vx); free(pin_vy);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
    for (ii = 0; ii < np; ++ii) {
        for (e = 0; e < 2; ++e) {
            fq_xform fx, fy, req;
            int rx, ry;
            fq_dsu_constraint_xforms(pairs, sidx, ii, e, ptx, pty,
                                     parent, topar, &fx, &fy, &req, &rx, &ry);
            if (fx.m != req.m && npin < nsvert) {
                double a1, b1, c1, d1, a2, b2, c2, d2, det, rhsx, rhsy, ux, uy;
                fq_rot_matrix(fx.m, &a1, &b1, &c1, &d1);
                fq_rot_matrix(req.m, &a2, &b2, &c2, &d2);
                a1 -= a2; b1 -= b2; c1 -= c2; d1 -= d2;
                rhsx = req.x - fx.x; rhsy = req.y - fx.y;
                det = a1 * d1 - b1 * c1;
                if (fabs(det) > 1e-12) {
                    ux = (rhsx * d1 - rhsy * b1) / det;
                    uy = (a1 * rhsy - c1 * rhsx) / det;
                    pin_node[npin] = rx;
                    pin_vx[npin] = ux; pin_vy[npin] = uy;
                    ++npin;
                }
            }
        }
    }
    for (s = 0; s < nsvert; ++s) {
        double vx, vy;
        sroot[s] = fq_dsu_find(parent, topar, (int)s, &storoot[s]);
        fq_xf_apply(fq_xf_inv(storoot[s]),
                    (double)lscm->uvs[sverts[s]].x,
                    (double)lscm->uvs[sverts[s]].y, &vx, &vy);
        rcnt[sroot[s]]++;
    }
    for (s = 0; s < nsvert; ++s)
        if (rcnt[s] > 0) {
            repx[s] = (double)lscm->uvs[sverts[s]].x;
            repy[s] = (double)lscm->uvs[sverts[s]].y;
        }
    for (s = 0; s < npin; ++s) {
        int nd = pin_node[s];
        int r = sroot[nd];
        double vx, vy;
        fq_xf_apply(fq_xf_inv(storoot[nd]), pin_vx[s], pin_vy[s], &vx, &vy);
        repx[r] = vx; repy[r] = vy; rpin[r] = 1;
        pin_kind[r] = 1;
    }
    if (cones) {
        for (s = 0; s < nsvert; ++s) {
            uint32_t ov = orig[sverts[s]];
            if (ov < work->vertex_count && cones[ov] != 0) {
                int r = sroot[s];
                if (!rpin[r]) {
                    repx[r] = floor(repx[r] + 0.5);
                    repy[r] = floor(repy[r] + 0.5);
                    rpin[r] = 1;
                    cone_rep[r] = 1;
                }
            }
        }
    }
    {
        uint32_t anchors[2];
        int ai;
        anchors[0] = (uint32_t)pin0;
        anchors[1] = (uint32_t)pin1;
        for (ai = 0; ai < 2; ++ai) {
            uint32_t av = anchors[ai];
            if ((size_t)av < V && sidx[av] >= 0) {
                int sidxa = sidx[av];
                int r = sroot[sidxa];
                if (!rpin[r]) {
                    double vx, vy;
                    fq_xf_apply(fq_xf_inv(storoot[sidxa]),
                                (double)lscm->uvs[av].x,
                                (double)lscm->uvs[av].y, &vx, &vy);
                    repx[r] = vx; repy[r] = vy; rpin[r] = 1;
                }
            }
        }
    }
    for (i = 0; i < V; ++i) {
        wx[i] = (double)lscm->uvs[i].x;
        wy[i] = (double)lscm->uvs[i].y;
    }
    for (s = 0; s < nsvert; ++s) {
        double ox, oy;
        fq_xf_apply(storoot[s], repx[sroot[s]], repy[sroot[s]], &ox, &oy);
        wx[sverts[s]] = ox; wy[sverts[s]] = oy;
    }
    free(pin_node); free(pin_vx); free(pin_vy);
    return GEOMLIB_MESH_SUCCESS;
}

static int fq_p4_reduced_solve(const geomlib_trimesh *cut, size_t nsvert,
                               const int *sidx, const uint32_t *sverts,
                               const int *sroot, const fq_xform *storoot,
                               const uint8_t *rpin, const uint8_t *pin_kind,
                               const uint32_t *orig, size_t norig,
                               double *repx, double *repy,
                               double *wx, double *wy,
                               const int32_t *metric_cones, int *winding_mismatch)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    size_t v, t, s;
    int *root_var = NULL, *vvar = NULL;
    int8_t *vm = NULL;
    double *vox = NULL, *voy = NULL, *fx = NULL, *fy = NULL;
    double *z = NULL, *uvx = NULL, *uvy = NULL;
    double *t00 = NULL, *t01 = NULL, *t10 = NULL, *t11 = NULL, *tarea = NULL;
    uint8_t *pin_mask = NULL;
    double *pin_tx = NULL, *pin_ty = NULL;
    fq_p4_ctx ctx;
    size_t nvar = 0;
    int verbose = getenv("FQ_DEBUG") != NULL;
    double E = 1e300, mind = 0.0;
    size_t flips = 0;
    int ok = 0;

    memset(&ctx, 0, sizeof(ctx));
    root_var = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
    vvar = (int *)malloc((V ? V : 1) * sizeof(int));
    vm = (int8_t *)calloc(V ? V : 1, 1);
    vox = (double *)calloc(V ? V : 1, sizeof(double));
    voy = (double *)calloc(V ? V : 1, sizeof(double));
    fx = (double *)calloc(V ? V : 1, sizeof(double));
    fy = (double *)calloc(V ? V : 1, sizeof(double));
    uvx = (double *)malloc((V ? V : 1) * sizeof(double));
    uvy = (double *)malloc((V ? V : 1) * sizeof(double));
    t00 = (double *)calloc(T ? T : 1, sizeof(double));
    t01 = (double *)calloc(T ? T : 1, sizeof(double));
    t10 = (double *)calloc(T ? T : 1, sizeof(double));
    t11 = (double *)calloc(T ? T : 1, sizeof(double));
    tarea = (double *)calloc(T ? T : 1, sizeof(double));
    if (!root_var || !vvar || !vm || !vox || !voy || !fx || !fy ||
        !uvx || !uvy || !t00 || !t01 || !t10 || !t11 || !tarea)
        goto cleanup;

    size_t npin = 0;
    if (winding_mismatch) *winding_mismatch = 0;
    for (s = 0; s < nsvert; ++s) root_var[s] = -1;
    for (s = 0; s < nsvert; ++s) {
        int r = sroot[s];
        int fixed = rpin[r] != 0 && (!pin_kind || pin_kind[r] == 1);
        if (!fixed && root_var[r] < 0) root_var[r] = (int)nvar++;
        if (verbose && fixed && (size_t)r == s)
            fprintf(stderr, "fq: P4 fixed root=%d kind=%d pin=%d\n", r, (int)(pin_kind ? pin_kind[r] : 0), (int)rpin[r]);
    }
    for (v = 0; v < V; ++v) {
        if (sidx[v] >= 0) {
            int sl = sidx[v];
            int r = sroot[sl];
            if (root_var[r] >= 0) {
                vvar[v] = root_var[r];
                vm[v] = (int8_t)(storoot[sl].m & 3);
                vox[v] = storoot[sl].x;
                voy[v] = storoot[sl].y;
            } else {
                vvar[v] = -1;
                fq_xf_apply(storoot[sl], repx[r], repy[r], &fx[v], &fy[v]);
            }
        } else {
            vvar[v] = (int)nvar++;
            vm[v] = 0;
            vox[v] = 0.0;
            voy[v] = 0.0;
        }
    }
    z = (double *)calloc((nvar ? 2 * nvar : 1), sizeof(double));
    if (!z) goto cleanup;
    for (s = 0; s < nsvert; ++s) {
        if (root_var[s] >= 0) {
            size_t rv = (size_t)root_var[s];
            z[2 * rv] = repx[s];
            z[2 * rv + 1] = repy[s];
        }
    }
    for (v = 0; v < V; ++v) {
        if (sidx[v] < 0 && vvar[v] >= 0) {
            size_t vi = (size_t)vvar[v];
            z[2 * vi] = wx[v];
            z[2 * vi + 1] = wy[v];
        }
    }
    for (t = 0; t < T; ++t) {
        uint32_t i0 = cut->indices[3 * t];
        uint32_t i1 = cut->indices[3 * t + 1];
        uint32_t i2 = cut->indices[3 * t + 2];
        geomlib_vec3 p0 = cut->vertices[i0];
        geomlib_vec3 p1 = cut->vertices[i1];
        geomlib_vec3 p2 = cut->vertices[i2];
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 nn = geomlib_vec3_cross(e1, e2);
        double nl = geomlib_vec3_length(nn);
        double l1 = geomlib_vec3_length(e1);
        double q2x, q2y, detp;
        if (nl < 1e-20 || l1 < 1e-20) continue;
        nn = geomlib_vec3_mul(nn, 1.0 / nl);
        e1 = geomlib_vec3_mul(e1, 1.0 / l1);
        {
            geomlib_vec3 e2n = geomlib_vec3_cross(nn, e1);
            q2x = geomlib_vec3_dot(e2, e1);
            q2y = geomlib_vec3_dot(e2, e2n);
        }
        detp = l1 * q2y;
        if (fabs(detp) < 1e-20) continue;
        t00[t] = q2y / detp;
        t01[t] = -q2x / detp;
        t10[t] = 0.0;
        t11[t] = l1 / detp;
        tarea[t] = 0.5 * fabs(detp);
    }
    ctx.cut = cut; ctx.V = V; ctx.T = T; ctx.nvar = nvar;
    ctx.vvar = vvar; ctx.vm = vm;
    ctx.vox = vox; ctx.voy = voy;
    ctx.fx = fx; ctx.fy = fy;
    ctx.uvx = uvx; ctx.uvy = uvy;
    ctx.t00 = t00; ctx.t01 = t01; ctx.t10 = t10; ctx.t11 = t11;
    ctx.tarea = tarea;
    ctx.pin_mask = pin_mask; ctx.pin_tx = pin_tx; ctx.pin_ty = pin_ty;
    ctx.pinw = 0.0;

    E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, 1.0, 1.0, &mind, &flips);
    {
        size_t flips_start = flips;
        if (verbose) {
            double md = 0.0;
            size_t nfree_r = 0, nfix_r = 0, nseam = 0, nint = 0;
            for (s = 0; s < nsvert; ++s) {
                if (sroot[s] == (int)s) {
                    if (root_var[s] >= 0) ++nfree_r; else ++nfix_r;
                }
                if (sidx[sverts[s]] >= 0) ++nseam;
            }
            for (v = 0; v < V; ++v) if (sidx[v] < 0) ++nint;
            fq_p4_uv(&ctx, z);
            for (v = 0; v < V; ++v) {
                double dd = fabs(uvx[v] - wx[v]) + fabs(uvy[v] - wy[v]);
                if (dd > md) md = dd;
            }
            fprintf(stderr, "fq: P4 map nvar=%zu free_r=%zu fix_r=%zu nseam=%zu nint=%zu uvdx=%.3g\n",
                    nvar, nfree_r, nfix_r, nseam, nint, md);
            for (s = 0; s < nsvert; ++s) {
                int r;
                if (sroot[s] != (int)s) continue;
                r = (int)s;
                fprintf(stderr, "fq: P4 root=%d %s%d:", r, root_var[r] >= 0 ? "free" : "fixed", (int)(pin_kind ? pin_kind[r] : 0));
                {
                    size_t s9;
                    for (s9 = 0; s9 < nsvert; ++s9)
                        if (sroot[s9] == r) fprintf(stderr, " %u", sverts[s9]);
                }
                fprintf(stderr, "\n");
            }
        }
        if (verbose)
            fprintf(stderr, "fq: P4 reduced nvar=%zu flips_start=%zu mindet=%.5g\n",
                    nvar, flips, mind);
        double wdir = 1.0, scale = 1.0;
        if (nvar > 0) {
            double mu = 1.0, margin = 0.05, previous_C = -1.0;
            int st, maxst = 40;
            if (flips > 0)
                fq_p4_lbfgs(&ctx, z, 0.0, 0.0, 1.0, wdir, 2000, 1e-3, verbose,
                            &E, &mind, &flips);
            {
                size_t t9, nc = 0;
                double *pos = (double *)malloc((T ? T : 1) * sizeof(double));
                if (pos) {
                    fq_p4_uv(&ctx, z);
                    for (t9 = 0; t9 < T; ++t9) {
                        uint32_t a9, b9, c9;
                        double dd;
                        if (tarea[t9] <= 0.0) continue;
                        a9 = cut->indices[3 * t9];
                        b9 = cut->indices[3 * t9 + 1];
                        c9 = cut->indices[3 * t9 + 2];
                        dd = (uvx[b9] - uvx[a9]) * (uvy[c9] - uvy[a9]) -
                             (uvx[c9] - uvx[a9]) * (uvy[b9] - uvy[a9]);
                        if (dd > 0.0) pos[nc++] = dd;
                    }
                    if (nc > 0) {
                        size_t mid = nc / 2, ii, jj;
                        /* quickselect-free insertion sort is fine for <= ~4000 */
                        for (ii = 1; ii < nc; ++ii) {
                            double key = pos[ii];
                            jj = ii;
                            while (jj > 0 && pos[jj - 1] > key) {
                                pos[jj] = pos[jj - 1];
                                --jj;
                            }
                            pos[jj] = key;
                        }
                        scale = (nc & 1) ? pos[mid] : 0.5 * (pos[mid - 1] + pos[mid]);
                        if (!(scale > 1e-12)) scale = 1.0;
                    }
                    free(pos);
                }
            }
            for (st = 0; st < maxst && flips > 0; ++st) {
                double dn = mind / scale;
                double C = -dn + margin * fmax(0.01, fabs(dn));
                double previous_E = E, previous_min = mind;
                if (C <= 0.0) C = fmax(C, 1e-4);
                fq_p4_lbfgs(&ctx, z, mu, C, scale, wdir, 600, 1e-9, verbose,
                            &E, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 bar%d C=%.4g mu=%.3g flips=%zu mindet=%.4g E=%.6g\n",
                            st, C, mu, flips, mind, E);
                /* Once the margin reaches its floor, an unchanged solve
                 * would repeat the same barrier problem. */
                if (margin == 1e-4 && C == previous_C &&
                    E == previous_E && mind == previous_min) break;
                previous_C = C;
                margin *= 0.5;
                if (margin < 1e-4) margin = 1e-4;
            }
        }
        if (flips == 0 && orig && norig > 0) {
            double *ang = (double *)calloc(V ? V : 1, sizeof(double));
            double *oang = (double *)calloc(norig, sizeof(double));
            uint8_t *odone = (uint8_t *)calloc(norig, 1);
            int *root_done = NULL;
            /* A retry must pass the angle check even under memory pressure. */
            if (winding_mismatch) *winding_mismatch = 1;
            if (ang && oang && odone) {
                uint32_t *olist = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
                root_done = (int *)calloc(nsvert ? nsvert : 1, sizeof(int));
                if (olist && root_done) {
                    size_t t9, v9;
                    if (winding_mismatch) *winding_mismatch = 0;
                    fq_p4_uv(&ctx, z);
                    for (t9 = 0; t9 < T; ++t9) {
                        uint32_t iv[3];
                        double p[3][2];
                        int m;
                        for (m = 0; m < 3; ++m) {
                            iv[m] = cut->indices[3 * t9 + (size_t)m];
                            p[m][0] = uvx[iv[m]];
                            p[m][1] = uvy[iv[m]];
                        }
                        for (m = 0; m < 3; ++m) {
                            double ax = p[(m + 1) % 3][0] - p[m][0];
                            double ay = p[(m + 1) % 3][1] - p[m][1];
                            double bx = p[(m + 2) % 3][0] - p[m][0];
                            double by = p[(m + 2) % 3][1] - p[m][1];
                            double cr = ax * by - ay * bx;
                            double dt = ax * bx + ay * by;
                            double a = atan2(fabs(cr), dt);
                            if (!isfinite(a)) a = 0.0;
                            ang[iv[m]] += a;
                        }
                    }
                    for (v9 = 0; v9 < V; ++v9) {
                        uint32_t ov = orig[v9];
                        if ((size_t)ov >= norig) continue;
                        oang[ov] += ang[v9];
                        if (sidx[v9] >= 0 && pin_mask && pin_mask[v9]) {
                            int r9 = sroot[sidx[v9]];
                            if (r9 >= 0 && (size_t)r9 < nsvert) root_done[r9] = 1;
                        }
                    }
                    for (v9 = 0; v9 < V; ++v9) {
                        uint32_t ov = orig[v9];
                        double units, defect;
                        if ((size_t)ov >= norig || odone[ov]) continue;
                        odone[ov] = 1;
                        units = oang[ov] / (0.5 * 3.14159265358979323846);
                        defect = 4.0 - units;
                        /* A full turn can move from a cone to a regular
                         * vertex while the total angle stays unchanged. */
                        if (winding_mismatch) {
                            double expected = metric_cones ? 4.0 - metric_cones[ov] : 5.0;
                            if (units > expected + 0.5 ||
                                (metric_cones && units < expected - 0.5)) {
                                *winding_mismatch = 1;
                                if (verbose)
                                    fprintf(stderr, "fq: winding mismatch vertex=%u quarter_turns=%.4g target=%.4g cone=%d\n",
                                            ov, units, expected,
                                            metric_cones ? metric_cones[ov] : 0);
                                break;
                            }
                            continue;
                        }
                        if (!(defect < -1.5)) continue;
                        {
                            size_t nlist = 0, li;
                            for (li = 0; li < V; ++li)
                                if (orig[li] == ov) olist[nlist++] = (uint32_t)li;
                            for (li = 0; li < nlist; ++li) {
                                size_t vv = (size_t)olist[li];
                                if (sidx[vv] >= 0) {
                                    int r9 = sroot[sidx[vv]];
                                    if (r9 >= 0 && (size_t)r9 < nsvert) {
                                        if (root_done[r9]) continue;
                                        root_done[r9] = 1;
                                    } else continue;
                                } else if (pin_mask && pin_mask[vv]) {
                                    continue;
                                }
                                if (!pin_mask) {
                                    pin_mask = (uint8_t *)calloc(V ? V : 1, 1);
                                    pin_tx = (double *)calloc(V ? V : 1, sizeof(double));
                                    pin_ty = (double *)calloc(V ? V : 1, sizeof(double));
                                }
                                if (!pin_mask || !pin_tx || !pin_ty) break;
                                if (pin_mask[vv]) continue;
                                pin_mask[vv] = 1;
                                pin_tx[vv] = floor(uvx[vv] * 2.0 + 0.5) * 0.5;
                                pin_ty[vv] = floor(uvy[vv] * 2.0 + 0.5) * 0.5;
                                ++npin;
                                if (verbose)
                                    fprintf(stderr,
                                            "fq: PB branch-pin v=%zu defect=%.3g uv=(%.4f,%.4f)->(%.3f,%.3f)\n",
                                            vv, defect, uvx[vv], uvy[vv],
                                            pin_tx[vv], pin_ty[vv]);
                            }
                        }
                    }
                }
                free(olist);
            }
            free(ang);
            free(oang);
            free(odone);
            free(root_done);
            ctx.pin_mask = pin_mask;
            ctx.pin_tx = pin_tx;
            ctx.pin_ty = pin_ty;
        }
        if (npin > 0 && flips == 0) {
            int sidx_st;
            double pw = 1e-4;
            double smu = 1e-3;
            for (sidx_st = 0; sidx_st < 14; ++sidx_st) {
                ctx.pinw = pw;
                fq_p4_lbfgs(&ctx, z, smu, 0.0, scale, wdir, 800, 1e-9, verbose,
                            &E, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 snap stage=%d pw=%.3g flips=%zu mindet=%.5g E=%.6g\n",
                            sidx_st, pw, flips, mind, E);
                if (flips > 0) break;
                pw *= 8.0;
            }
            if (flips == 0) {
                size_t pv;
                for (pv = 0; pv < V; ++pv) {
                    if (!pin_mask[pv]) continue;
                    if (vvar[pv] >= 0) {
                        size_t vi = (size_t)vvar[pv];
                        double lx = pin_tx[pv] - vox[pv];
                        double ly = pin_ty[pv] - voy[pv];
                        fq_rot_vec((4 - (int)vm[pv]) & 3, &lx, &ly);
                        z[2 * vi] = lx;
                        z[2 * vi + 1] = ly;
                    }
                }
                fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, 1.0, wdir, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 snap final flips=%zu mindet=%.5g\n", flips, mind);
            }
            ctx.pinw = 0.0;
        }
        if (verbose)
            fprintf(stderr, "fq: P4 reduced flips %zu -> %zu mindet=%.5g E=%.6g\n",
                    flips_start, flips, mind, E);
    }
    for (s = 0; s < nsvert; ++s) {
        if (root_var[s] >= 0) {
            size_t rv = (size_t)root_var[s];
            repx[s] = z[2 * rv];
            repy[s] = z[2 * rv + 1];
        }
    }
    for (v = 0; v < V; ++v) {
        if (sidx[v] < 0 && vvar[v] >= 0) {
            size_t vi = (size_t)vvar[v];
            wx[v] = z[2 * vi];
            wy[v] = z[2 * vi + 1];
        }
    }
    for (s = 0; s < nsvert; ++s) {
        uint32_t sv = sverts[s];
        double ox, oy;
        fq_xf_apply(storoot[s], repx[sroot[s]], repy[sroot[s]], &ox, &oy);
        wx[sv] = ox;
        wy[sv] = oy;
    }
    ok = 1;
cleanup:
    free(root_var); free(vvar); free(vm);
    free(vox); free(voy); free(fx); free(fy);
    free(z); free(uvx); free(uvy);
    free(t00); free(t01); free(t10); free(t11); free(tarea);
    free(pin_mask); free(pin_tx); free(pin_ty);
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;
}

/* ============================================================================
 * P5 deterministic seam holonomy and exact unit-cell pullback extraction
 * ============================================================================ */

typedef struct fq_pb_cell {
    int32_t ix, iy;
    uint32_t tri;
} fq_pb_cell;

typedef struct fq_pb_seg {
    int32_t x0, y0, x1, y1;
    uint32_t tri;
} fq_pb_seg;

typedef struct fq_pb_pt {
    int32_t x, y;
    uint32_t tri;
} fq_pb_pt;

typedef struct fq_pb_xf {
    int32_t k, tx, ty;
} fq_pb_xf;

typedef struct fq_pb_he {
    uint32_t a, b, tri;
} fq_pb_he;

typedef struct fq_pb_seam {
    uint32_t ka, kb;
    uint32_t a2, b2;
    fq_pb_xf g;
} fq_pb_seam;

typedef struct fq_pb_adj {
    uint32_t to;
    int32_t k, tx, ty;
    int32_t next;
} fq_pb_adj;

typedef struct fq_pb_outedge {
    uint32_t lo, hi;
    uint8_t dir;
} fq_pb_outedge;

/* Deterministic seam rotations from the topology.  chi > 0 carries 4*chi
 * quarter-index cones on seam vertices; chi <= 0 uses zero seam holonomy and
 * lets interior branch points carry the negative index. */
static int fq_seam_k_topology(const geomlib_trimesh *work,
                              const int32_t *cones,
                              fq_seam_pair *pairs, size_t np)
{
    qm_edgeset es;
    long long chi;
    size_t need, i, m = 0;
    uint32_t nv = (uint32_t)work->vertex_count;
    int *deg = NULL;
    uint8_t *cand = NULL, *chosen = NULL;
    uint32_t *chosen_list = NULL;
    size_t nchosen = 0;
    int *target = NULL, *acc = NULL;
    size_t *offs = NULL;
    uint32_t *adj_e = NULL, *adj_w = NULL;
    size_t *cursor = NULL;
    uint8_t *vis = NULL;
    int *parent = NULL, *pedge = NULL;
    uint32_t *order = NULL, *queue = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!pairs || np == 0) return GEOMLIB_MESH_SUCCESS;
    memset(&es, 0, sizeof(es));
    if (qm_build_edges(work, &es) != GEOMLIB_MESH_SUCCESS)
        return GEOMLIB_MESH_ERROR_MEMORY;
    chi = (long long)work->vertex_count - (long long)es.count +
          (long long)work->triangle_count;
    {
        size_t bnd = es.boundary_edges;
        qm_edgeset_free(&es);
        if (chi == 0 || bnd != 0 || (chi < 0 && !cones)) {
            for (i = 0; i < np; ++i) pairs[i].k = 0;
            return GEOMLIB_MESH_SUCCESS;
        }
    }
    need = (size_t)(chi > 0 ? 4 * chi : -4 * chi);
    if (need == 0) {
        for (i = 0; i < np; ++i) pairs[i].k = 0;
        return GEOMLIB_MESH_SUCCESS;
    }
    deg = (int *)calloc(nv ? nv : 1, sizeof(int));
    if (!deg) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < np; ++i) {
        uint32_t a = pairs[i].orig_a, b = pairs[i].orig_b;
        if (a >= nv || b >= nv) { rc = GEOMLIB_MESH_ERROR_INVALID; goto cleanup; }
        deg[a]++;
        deg[b]++;
    }
    {
        size_t nall = 0, ninternal = 0;
        for (i = 0; i < nv; ++i) {
            if (deg[i] > 0) ++nall;
            if (deg[i] > 1) ++ninternal;
        }
        cand = (uint8_t *)calloc(nv ? nv : 1, 1);
        if (!cand) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto cleanup; }
        if (chi > 0 && ninternal >= need) {
            for (i = 0; i < nv; ++i) if (deg[i] > 1) { cand[i] = 1; ++m; }
        } else {
            for (i = 0; i < nv; ++i) if (deg[i] > 0) { cand[i] = 1; ++m; }
        }
        if (m < need) {
            for (i = 0; i < np; ++i) pairs[i].k = 0;
            goto cleanup;
        }
    }
    chosen = (uint8_t *)calloc(nv ? nv : 1, 1);
    chosen_list = (uint32_t *)malloc(need * sizeof(uint32_t));
    if (!chosen || !chosen_list) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto cleanup; }
    {
        int used_cones = 0;
        if (chi < 0 && cones) {
            size_t ci;
            for (ci = 0; ci < nv && nchosen < need; ++ci) {
                int units = cones[ci];
                int rep;
                if (!units) continue;
                if (units < 0) units = -units;
                for (rep = 0; rep < units && nchosen < need; ++rep) {
                    int pick = -1;
                    if (cand[ci] && !chosen[ci]) pick = (int)ci;
                    else {
                        double bestd = DBL_MAX;
                        for (i = 0; i < nv; ++i) {
                            double dx, dy, dz, d;
                            if (!cand[i] || chosen[i]) continue;
                            dx = (double)work->vertices[i].x - (double)work->vertices[ci].x;
                            dy = (double)work->vertices[i].y - (double)work->vertices[ci].y;
                            dz = (double)work->vertices[i].z - (double)work->vertices[ci].z;
                            d = dx * dx + dy * dy + dz * dz;
                            if (d < bestd) { bestd = d; pick = (int)i; }
                        }
                    }
                    if (pick >= 0) {
                        chosen[pick] = 1;
                        chosen_list[nchosen++] = (uint32_t)pick;
                    }
                }
            }
            used_cones = (nchosen == need);
        }
        if (!used_cones) {
            int seed = -1;
            double bestx = -DBL_MAX;
            nchosen = 0;
            memset(chosen, 0, nv ? nv : 1);
            for (i = 0; i < nv; ++i) {
                if (!cand[i]) continue;
                if ((double)work->vertices[i].x > bestx) {
                    bestx = (double)work->vertices[i].x;
                    seed = (int)i;
                }
            }
            if (seed < 0) {
                for (i = 0; i < np; ++i) pairs[i].k = 0;
                goto cleanup;
            }
            chosen[seed] = 1;
            chosen_list[nchosen++] = (uint32_t)seed;
        }
    }
    while (nchosen < need) {
        int best = -1;
        double bestd = -1.0;
        for (i = 0; i < nv; ++i) {
            size_t ci;
            double mind = DBL_MAX;
            if (!cand[i] || chosen[i]) continue;
            for (ci = 0; ci < nchosen; ++ci) {
                const geomlib_vec3 *p = &work->vertices[i];
                const geomlib_vec3 *q = &work->vertices[chosen_list[ci]];
                double dx = (double)p->x - (double)q->x;
                double dy = (double)p->y - (double)q->y;
                double dz = (double)p->z - (double)q->z;
                double d = dx * dx + dy * dy + dz * dz;
                if (d < mind) mind = d;
            }
            if (mind > bestd) { bestd = mind; best = (int)i; }
        }
        if (best < 0) {
            for (i = 0; i < np; ++i) pairs[i].k = 0;
            goto cleanup;
        }
        chosen[best] = 1;
        chosen_list[nchosen++] = (uint32_t)best;
    }
    target = (int *)calloc(nv ? nv : 1, sizeof(int));
    acc = (int *)calloc(nv ? nv : 1, sizeof(int));
    offs = (size_t *)malloc((size_t)(nv + 1) * sizeof(size_t));
    adj_e = (uint32_t *)malloc((np ? 2 * np : 1) * sizeof(uint32_t));
    adj_w = (uint32_t *)malloc((np ? 2 * np : 1) * sizeof(uint32_t));
    cursor = (size_t *)malloc((nv ? nv : 1) * sizeof(size_t));
    vis = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent = (int *)malloc((nv ? nv : 1) * sizeof(int));
    pedge = (int *)malloc((nv ? nv : 1) * sizeof(int));
    order = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!target || !acc || !offs || !adj_e || !adj_w || !cursor || !vis ||
        !parent || !pedge || !order || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }
    for (i = 0; i < nchosen; ++i) target[chosen_list[i]] = 1;
    offs[0] = 0;
    for (i = 0; i < nv; ++i) { offs[i + 1] = offs[i] + (size_t)deg[i]; cursor[i] = offs[i]; }
    for (i = 0; i < np; ++i) {
        uint32_t a = pairs[i].orig_a, b = pairs[i].orig_b;
        size_t pa = cursor[a]++;
        size_t pb = cursor[b]++;
        adj_e[pa] = (uint32_t)i; adj_w[pa] = b;
        adj_e[pb] = (uint32_t)i; adj_w[pb] = a;
    }
    {
        size_t norder = 0;
        for (i = 0; i < nv; ++i) {
            size_t qh = 0, qt = 0;
            int sumdelta = 0;
            if (deg[i] == 0 || vis[i]) continue;
            vis[i] = 1; parent[i] = -1; pedge[i] = -1;
            queue[qt++] = (uint32_t)i;
            while (qh < qt) {
                uint32_t u = queue[qh++];
                size_t e;
                order[norder++] = u;
                sumdelta += target[u];
                for (e = offs[u]; e < offs[u + 1]; ++e) {
                    uint32_t w = adj_w[e];
                    if (vis[w]) continue;
                    vis[w] = 1;
                    parent[w] = (int)u;
                    pedge[w] = (int)adj_e[e];
                    queue[qt++] = w;
                }
            }
            if ((sumdelta & 3) != 0) {
                for (m = 0; m < np; ++m) pairs[m].k = 0;
                goto cleanup;
            }
        }
        for (i = 0; i < np; ++i) pairs[i].k = 0;
        for (i = norder; i > 0; --i) {
            uint32_t v = order[i - 1];
            int e = pedge[v];
            int sign_v, rem, kv;
            int p;
            if (e < 0) continue;
            sign_v = ((int)pairs[e].orig_b == (int)v) ? -1 : 1;
            rem = ((target[v] - acc[v]) % 4 + 4) % 4;
            kv = sign_v > 0 ? rem : ((4 - rem) & 3);
            pairs[e].k = (int32_t)kv;
            acc[v] = ((acc[v] + sign_v * kv) % 4 + 4) % 4;
            p = parent[v];
            if (p >= 0) acc[p] = ((acc[p] - sign_v * kv) % 4 + 4) % 4;
        }
    }
    if (getenv("FQ_DEBUG")) {
        size_t nz = 0;
        for (i = 0; i < np; ++i) if ((((pairs[i].k % 4) + 4) % 4) != 0) ++nz;
        fprintf(stderr, "fq: seam topology chi=%lld need=%zu chosen=%zu nonzero_k=%zu\n",
                chi, need, nchosen, nz);
    }
cleanup:
    free(deg); free(cand); free(chosen); free(chosen_list);
    free(target); free(acc); free(offs); free(adj_e); free(adj_w);
    free(cursor); free(vis); free(parent); free(pedge); free(order); free(queue);
    return rc;
}

static double fq_pb_cross(double ax, double ay, double bx, double by)
{
    return ax * by - ay * bx;
}

static int32_t fq_pb_rot_i(int32_t k, int32_t x, int32_t y, int32_t *rx, int32_t *ry)
{
    switch (((k % 4) + 4) % 4) {
        case 0: *rx = x; *ry = y; break;
        case 1: *rx = -y; *ry = x; break;
        case 2: *rx = -x; *ry = -y; break;
        default: *rx = y; *ry = -x; break;
    }
    return 0;
}

static fq_pb_xf fq_pb_compose(fq_pb_xf g2, fq_pb_xf g1)
{
    fq_pb_xf r;
    int32_t rx, ry;
    int32_t k2 = ((g2.k % 4) + 4) % 4;
    fq_pb_rot_i(k2, g1.tx, g1.ty, &rx, &ry);
    r.k = (k2 + ((g1.k % 4) + 4) % 4) & 3;
    r.tx = rx + g2.tx;
    r.ty = ry + g2.ty;
    return r;
}

static fq_pb_xf fq_pb_inv(fq_pb_xf g)
{
    fq_pb_xf r;
    int32_t ik = (4 - (((g.k % 4) + 4) % 4)) & 3;
    int32_t rx, ry;
    fq_pb_rot_i(ik, g.tx, g.ty, &rx, &ry);
    r.k = ik;
    r.tx = -rx;
    r.ty = -ry;
    return r;
}

static void fq_pb_map_pt(fq_pb_xf g, int32_t x, int32_t y, int32_t *ox, int32_t *oy)
{
    int32_t rx, ry;
    fq_pb_rot_i(g.k, x, y, &rx, &ry);
    *ox = rx + g.tx;
    *oy = ry + g.ty;
}

static void fq_pb_tf_cell(fq_pb_xf g, int32_t ix, int32_t iy, int32_t *ox, int32_t *oy)
{
    int32_t cx[4], cy[4];
    int j;
    int32_t minx = INT32_MAX, miny = INT32_MAX;
    fq_pb_map_pt(g, ix, iy, &cx[0], &cy[0]);
    fq_pb_map_pt(g, ix + 1, iy, &cx[1], &cy[1]);
    fq_pb_map_pt(g, ix, iy + 1, &cx[2], &cy[2]);
    fq_pb_map_pt(g, ix + 1, iy + 1, &cx[3], &cy[3]);
    for (j = 0; j < 4; ++j) {
        if (cx[j] < minx) minx = cx[j];
        if (cy[j] < miny) miny = cy[j];
    }
    *ox = minx;
    *oy = miny;
}

static void fq_pb_tf_seg(fq_pb_xf g, const fq_pb_seg *s, int32_t *x0, int32_t *y0,
                         int32_t *x1, int32_t *y1)
{
    int32_t ax, ay, bx, by;
    fq_pb_map_pt(g, s->x0, s->y0, &ax, &ay);
    fq_pb_map_pt(g, s->x1, s->y1, &bx, &by);
    if (bx < ax || (bx == ax && by < ay)) {
        int32_t t;
        t = ax; ax = bx; bx = t;
        t = ay; ay = by; by = t;
    }
    *x0 = ax; *y0 = ay; *x1 = bx; *y1 = by;
}

static double fq_pb_clip_area(int32_t ix, int32_t iy, double p[3][2])
{
    double poly[16][2], out[16][2];
    int n = 4, m, i;
    double det = fq_pb_cross(p[1][0] - p[0][0], p[1][1] - p[0][1],
                             p[2][0] - p[0][0], p[2][1] - p[0][1]);
    double sign = det >= 0.0 ? 1.0 : -1.0;
    double area = 0.0;
    poly[0][0] = (double)ix; poly[0][1] = (double)iy;
    poly[1][0] = (double)(ix + 1); poly[1][1] = (double)iy;
    poly[2][0] = (double)(ix + 1); poly[2][1] = (double)(iy + 1);
    poly[3][0] = (double)ix; poly[3][1] = (double)(iy + 1);
    for (m = 0; m < 3; ++m) {
        int32_t m2 = (int32_t)((m + 1) % 3);
        double ex = p[m2][0] - p[m][0];
        double ey = p[m2][1] - p[m][1];
        int no = 0;
        if (n < 1) return 0.0;
        for (i = 0; i < n; ++i) {
            int i2 = (i + 1) % n;
            double pcx = poly[i][0], pcy = poly[i][1];
            double pnx = poly[i2][0], pny = poly[i2][1];
            double fc = sign * fq_pb_cross(ex, ey, pcx - p[m][0], pcy - p[m][1]);
            double fn = sign * fq_pb_cross(ex, ey, pnx - p[m][0], pny - p[m][1]);
            if (fc >= -1e-12) {
                if (no < 16) { out[no][0] = pcx; out[no][1] = pcy; ++no; }
            }
            if ((fc > 1e-12 && fn < -1e-12) || (fc < -1e-12 && fn > 1e-12)) {
                double t = fc / (fc - fn);
                if (no < 16) {
                    out[no][0] = pcx + t * (pnx - pcx);
                    out[no][1] = pcy + t * (pny - pcy);
                    ++no;
                }
            }
        }
        n = no;
        for (i = 0; i < n; ++i) { poly[i][0] = out[i][0]; poly[i][1] = out[i][1]; }
    }
    if (n < 3) return 0.0;
    for (i = 0; i < n; ++i) {
        int i2 = (i + 1) % n;
        area += poly[i][0] * poly[i2][1] - poly[i2][0] * poly[i][1];
    }
    return 0.5 * fabs(area);
}

static int fq_pb_clip_seg(double px, double py, double qx, double qy,
                          double p[3][2])
{
    double det = fq_pb_cross(p[1][0] - p[0][0], p[1][1] - p[0][1],
                             p[2][0] - p[0][0], p[2][1] - p[0][1]);
    double sign = det >= 0.0 ? 1.0 : -1.0;
    double t0 = 0.0, t1 = 1.0;
    double dx = qx - px, dy = qy - py;
    int m;
    for (m = 0; m < 3; ++m) {
        int m2 = (m + 1) % 3;
        double ex = p[m2][0] - p[m][0];
        double ey = p[m2][1] - p[m][1];
        double a = sign * fq_pb_cross(ex, ey, dx, dy);
        double b = sign * fq_pb_cross(ex, ey, px - p[m][0], py - p[m][1]);
        if (fabs(a) < 1e-15) {
            if (b < -1e-10) return 0;
        } else if (a > 0.0) {
            double t = -b / a;
            if (t > t0) t0 = t;
        } else {
            double t = -b / a;
            if (t < t1) t1 = t;
        }
        if (t0 > t1 + 1e-12) return 0;
    }
    if (t0 < 0.0) t0 = 0.0;
    if (t1 > 1.0) t1 = 1.0;
    return (t1 - t0) >= 1e-12;
}

static int fq_pb_point_in_tri(double x, double y, double p[3][2])
{
    double det = fq_pb_cross(p[1][0] - p[0][0], p[1][1] - p[0][1],
                             p[2][0] - p[0][0], p[2][1] - p[0][1]);
    double sign = det >= 0.0 ? 1.0 : -1.0;
    int m;
    for (m = 0; m < 3; ++m) {
        int m2 = (m + 1) % 3;
        double v = sign * fq_pb_cross(p[m2][0] - p[m][0], p[m2][1] - p[m][1],
                                      x - p[m][0], y - p[m][1]);
        if (v < -1e-7) return 0;
    }
    return 1;
}

static double fq_pb_point_seg_dist(double px, double py, double ax, double ay,
                                   double bx, double by)
{
    double dx = bx - ax, dy = by - ay;
    double l2 = dx * dx + dy * dy;
    double t, qx, qy;
    if (l2 < 1e-30) {
        qx = px - ax; qy = py - ay;
        return sqrt(qx * qx + qy * qy);
    }
    t = ((px - ax) * dx + (py - ay) * dy) / l2;
    if (t < 0.0) t = 0.0;
    if (t > 1.0) t = 1.0;
    qx = px - (ax + t * dx);
    qy = py - (ay + t * dy);
    return sqrt(qx * qx + qy * qy);
}

static double fq_pb_seg_seg_dist(double ax, double ay, double bx, double by,
                                 double cx, double cy, double dx, double dy)
{
    double o1 = fq_pb_cross(bx - ax, by - ay, cx - ax, cy - ay);
    double o2 = fq_pb_cross(bx - ax, by - ay, dx - ax, dy - ay);
    double o3 = fq_pb_cross(dx - cx, dy - cy, ax - cx, ay - cy);
    double o4 = fq_pb_cross(dx - cx, dy - cy, bx - cx, by - cy);
    double d1, d2, d3, d4;
    if (o1 * o2 <= 1e-18 && o3 * o4 <= 1e-18) return 0.0;
    d1 = fq_pb_point_seg_dist(ax, ay, cx, cy, dx, dy);
    d2 = fq_pb_point_seg_dist(bx, by, cx, cy, dx, dy);
    d3 = fq_pb_point_seg_dist(cx, cy, ax, ay, bx, by);
    d4 = fq_pb_point_seg_dist(dx, dy, ax, ay, bx, by);
    {
        double m = d1;
        if (d2 < m) m = d2;
        if (d3 < m) m = d3;
        if (d4 < m) m = d4;
        return m;
    }
}

static int fq_pb_seg_cell_interior(double ax, double ay, double bx, double by,
                                   int32_t ix, int32_t iy)
{
    double xmin = (double)ix, ymin = (double)iy;
    double xmax = (double)(ix + 1), ymax = (double)(iy + 1);
    double dx = bx - ax, dy = by - ay;
    double lo = 0.0, hi = 1.0;
    double t1, t2, mid;
    if (fabs(dx) < 1e-15) {
        if (ax <= xmin + 1e-9 || ax >= xmax - 1e-9) return 0;
    } else {
        t1 = (xmin - ax) / dx; t2 = (xmax - ax) / dx;
        if (t1 > t2) { double t = t1; t1 = t2; t2 = t; }
        if (t1 > lo) lo = t1;
        if (t2 < hi) hi = t2;
        if (lo > hi - 1e-9) return 0;
    }
    if (fabs(dy) < 1e-15) {
        if (ay <= ymin + 1e-9 || ay >= ymax - 1e-9) return 0;
    } else {
        t1 = (ymin - ay) / dy; t2 = (ymax - ay) / dy;
        if (t1 > t2) { double t = t1; t1 = t2; t2 = t; }
        if (t1 > lo) lo = t1;
        if (t2 < hi) hi = t2;
        if (lo > hi - 1e-9) return 0;
    }
    if (lo < 0.0) lo = 0.0;
    if (hi > 1.0) hi = 1.0;
    if (hi - lo <= 1e-9) return 0;
    mid = 0.5 * (lo + hi);
    {
        double mx = ax + mid * dx, my = ay + mid * dy;
        return mx > xmin + 1e-9 && mx < xmax - 1e-9 &&
               my > ymin + 1e-9 && my < ymax - 1e-9;
    }
}

static int fq_pb_he_cmp(const void *pa, const void *pb)
{
    const fq_pb_he *x = (const fq_pb_he *)pa;
    const fq_pb_he *y = (const fq_pb_he *)pb;
    uint32_t xlo = x->a < x->b ? x->a : x->b;
    uint32_t xhi = x->a < x->b ? x->b : x->a;
    uint32_t ylo = y->a < y->b ? y->a : y->b;
    uint32_t yhi = y->a < y->b ? y->b : y->a;
    if (xlo != ylo) return xlo < ylo ? -1 : 1;
    if (xhi != yhi) return xhi < yhi ? -1 : 1;
    if (x->tri != y->tri) return x->tri < y->tri ? -1 : 1;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return 0;
}

static int fq_pb_outedge_cmp(const void *pa, const void *pb)
{
    const fq_pb_outedge *x = (const fq_pb_outedge *)pa;
    const fq_pb_outedge *y = (const fq_pb_outedge *)pb;
    if (x->lo != y->lo) return x->lo < y->lo ? -1 : 1;
    if (x->hi != y->hi) return x->hi < y->hi ? -1 : 1;
    if (x->dir != y->dir) return x->dir < y->dir ? -1 : 1;
    return 0;
}

static size_t fq_pb_dsu_find(size_t *par, size_t x)
{
    size_t r = x;
    while (par[r] != r) r = par[r];
    while (par[x] != r) {
        size_t nx = par[x];
        par[x] = r;
        x = nx;
    }
    return r;
}

static int fq_pb_dsu_union(size_t *par, size_t a, size_t b)
{
    size_t ra = fq_pb_dsu_find(par, a);
    size_t rb = fq_pb_dsu_find(par, b);
    if (ra == rb) return 0;
    par[rb] = ra;
    return 1;
}

static size_t fq_pb_find_cell(const fq_pb_cell *a, const size_t *start,
                              uint32_t tri, int32_t ix, int32_t iy)
{
    size_t i, e = start[tri + 1];
    for (i = start[tri]; i < e; ++i) {
        if (a[i].ix == ix && a[i].iy == iy) return i;
    }
    return SIZE_MAX;
}

static size_t fq_pb_find_seg(const fq_pb_seg *a, const size_t *start,
                             uint32_t tri, int32_t x0, int32_t y0,
                             int32_t x1, int32_t y1)
{
    size_t i, e = start[tri + 1];
    for (i = start[tri]; i < e; ++i) {
        if (a[i].x0 == x0 && a[i].y0 == y0 &&
            a[i].x1 == x1 && a[i].y1 == y1) return i;
    }
    return SIZE_MAX;
}

static size_t fq_pb_find_pt(const fq_pb_pt *a, const size_t *start,
                            uint32_t tri, int32_t x, int32_t y)
{
    size_t i, e = start[tri + 1];
    for (i = start[tri]; i < e; ++i) {
        if (a[i].x == x && a[i].y == y) return i;
    }
    return SIZE_MAX;
}

static int fq_pb_add_adj(fq_pb_adj **arr, size_t *n, size_t *cap,
                         int32_t *head, uint32_t from, uint32_t to, fq_pb_xf g)
{
    if (*n >= *cap) {
        size_t nc = *cap ? *cap * 2 : 1024;
        fq_pb_adj *na = (fq_pb_adj *)realloc(*arr, nc * sizeof(fq_pb_adj));
        if (!na) return 0;
        *arr = na;
        *cap = nc;
    }
    (*arr)[*n].to = to;
    (*arr)[*n].k = g.k;
    (*arr)[*n].tx = g.tx;
    (*arr)[*n].ty = g.ty;
    (*arr)[*n].next = head[from];
    head[from] = (int32_t)(*n);
    ++(*n);
    return 1;
}

static size_t fq_pb_find_seam(const fq_pb_seam *s, size_t ns,
                              uint32_t a, uint32_t b, fq_pb_xf *g,
                              uint32_t *a2, uint32_t *b2)
{
    size_t i;
    for (i = 0; i < ns; ++i) {
        if (s[i].ka == a && s[i].kb == b) {
            *g = s[i].g;
            *a2 = s[i].a2;
            *b2 = s[i].b2;
            return i;
        }
    }
    return SIZE_MAX;
}

static geomlib_vec3 fq_pb_lift(const geomlib_trimesh *cut, const double *U,
                               const fq_pb_pt *pt)
{
    uint32_t t = pt->tri;
    uint32_t v0 = cut->indices[3 * (size_t)t];
    uint32_t v1 = cut->indices[3 * (size_t)t + 1];
    uint32_t v2 = cut->indices[3 * (size_t)t + 2];
    double ax = U[2 * (size_t)v0], ay = U[2 * (size_t)v0 + 1];
    double bx = U[2 * (size_t)v1], by = U[2 * (size_t)v1 + 1];
    double cx = U[2 * (size_t)v2], cy = U[2 * (size_t)v2 + 1];
    double px = (double)pt->x, py = (double)pt->y;
    double d = fq_pb_cross(bx - ax, by - ay, cx - ax, cy - ay);
    double w0, w1, w2, sw;
    geomlib_vec3 r;
    if (fabs(d) < 1e-30) return cut->vertices[v0];
    w0 = fq_pb_cross(bx - px, by - py, cx - px, cy - py) / d;
    w1 = fq_pb_cross(cx - px, cy - py, ax - px, ay - py) / d;
    w2 = 1.0 - w0 - w1;
    if (w0 < 0.0) w0 = 0.0;
    if (w1 < 0.0) w1 = 0.0;
    if (w2 < 0.0) w2 = 0.0;
    sw = w0 + w1 + w2;
    if (sw <= 1e-20) { w0 = 1.0; w1 = w2 = 0.0; sw = 1.0; }
    w0 /= sw; w1 /= sw; w2 /= sw;
    r = geomlib_vec3_add(
        geomlib_vec3_add(geomlib_vec3_mul(cut->vertices[v0], (float)w0),
                         geomlib_vec3_mul(cut->vertices[v1], (float)w1)),
        geomlib_vec3_mul(cut->vertices[v2], (float)w2));
    return r;
}

/* Exact pullback of the doubled integer grid (U = 2*u) onto the cut mesh.
 * Returns GEOMLIB_MESH_SUCCESS and new vertex/quad arrays only when the
 * complex is closed, manifold, consistently oriented and has no bad faces. */
static int fq_pb_extract(const geomlib_trimesh *cut,
                         const double *u, const double *v,
                         const fq_seam_pair *pairs, size_t np,
                         long long expected_chi,
                         geomlib_vec3 **out_verts, size_t *out_nverts,
                         uint32_t **out_quads, size_t *out_nquads)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    double *U = NULL;
    fq_pb_cell *cells = NULL;
    fq_pb_seg *segs = NULL;
    fq_pb_pt *pts = NULL;
    size_t nf = 0, nseg = 0, npt = 0;
    size_t capf = T * 4 + 16, capseg = T * 16 + 16, cappt = T * 8 + 16;
    size_t *fc_start = NULL, *seg_start = NULL, *pt_start = NULL;
    fq_pb_he *hes = NULL;
    fq_pb_seam *seams = NULL;
    size_t ns = 0;
    fq_map dmap = {0};
    size_t *fpar = NULL, *epar = NULL, *vpar = NULL;
    int32_t *fhead = NULL;
    fq_pb_adj *adj = NULL;
    size_t nadj = 0, cadj = 0;
    size_t *froot = NULL, *first = NULL, *tail = NULL, *nextp = NULL;
    int32_t *fk = NULL, *ftx = NULL, *fty = NULL;
    uint8_t *fvis = NULL;
    uint32_t *queue = NULL;
    uint32_t *vmap = NULL;
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
    size_t nverts = 0, nquads = 0;
    size_t badface = 0, bad_dup = 0, incon = 0, seam_miss = 0, missing = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    int accepted = 0;

    (void)V;
    if (!cut || !u || !v || T == 0 || (np > 0 && !pairs))
        return GEOMLIB_MESH_ERROR_INVALID;
    U = (double *)malloc((V ? 2 * V : 1) * sizeof(double));
    cells = (fq_pb_cell *)malloc(capf * sizeof(fq_pb_cell));
    segs = (fq_pb_seg *)malloc(capseg * sizeof(fq_pb_seg));
    pts = (fq_pb_pt *)malloc(cappt * sizeof(fq_pb_pt));
    fc_start = (size_t *)malloc((T + 1) * sizeof(size_t));
    seg_start = (size_t *)malloc((T + 1) * sizeof(size_t));
    pt_start = (size_t *)malloc((T + 1) * sizeof(size_t));
    if (!U || !cells || !segs || !pts || !fc_start || !seg_start || !pt_start)
        goto cleanup;
    for (size_t i = 0; i < V; ++i) {
        U[2 * i] = 2.0 * u[i];
        U[2 * i + 1] = 2.0 * v[i];
    }
    for (size_t t = 0; t < T; ++t) {
        uint32_t iv[3];
        double P[3][2];
        double lo0d, lo1d, hi0d, hi1d;
        int32_t lo0, lo1, hi0, hi1, ix, iy;
        iv[0] = cut->indices[3 * t];
        iv[1] = cut->indices[3 * t + 1];
        iv[2] = cut->indices[3 * t + 2];
        for (int m = 0; m < 3; ++m) {
            P[m][0] = U[2 * (size_t)iv[m]];
            P[m][1] = U[2 * (size_t)iv[m] + 1];
        }
        fc_start[t] = nf;
        seg_start[t] = nseg;
        pt_start[t] = npt;
        lo0d = P[0][0] < P[1][0] ? P[0][0] : P[1][0];
        if (P[2][0] < lo0d) lo0d = P[2][0];
        hi0d = P[0][0] > P[1][0] ? P[0][0] : P[1][0];
        if (P[2][0] > hi0d) hi0d = P[2][0];
        lo1d = P[0][1] < P[1][1] ? P[0][1] : P[1][1];
        if (P[2][1] < lo1d) lo1d = P[2][1];
        hi1d = P[0][1] > P[1][1] ? P[0][1] : P[1][1];
        if (P[2][1] > hi1d) hi1d = P[2][1];
        lo0 = (int32_t)floor(lo0d) - 1;
        lo1 = (int32_t)floor(lo1d) - 1;
        hi0 = (int32_t)ceil(hi0d) + 1;
        hi1 = (int32_t)ceil(hi1d) + 1;
        if ((double)hi0 - (double)lo0 > 10000.0 || (double)hi1 - (double)lo1 > 10000.0)
            continue;
        for (ix = lo0; ix <= hi0; ++ix) {
            for (iy = lo1; iy <= hi1; ++iy) {
                double a = fq_pb_clip_area(ix, iy, P);
                if (a > 1e-14) {
                    if (nf >= capf) {
                        size_t nc = capf * 2;
                        fq_pb_cell *na = (fq_pb_cell *)realloc(cells, nc * sizeof(fq_pb_cell));
                        if (!na) goto cleanup;
                        cells = na; capf = nc;
                    }
                    cells[nf].ix = ix; cells[nf].iy = iy; cells[nf].tri = (uint32_t)t;
                    ++nf;
                }
            }
        }
        for (iy = lo1; iy <= hi1; ++iy) {
            for (ix = lo0; ix <= hi0; ++ix) {
                if (fq_pb_clip_seg((double)ix, (double)iy, (double)ix, (double)(iy + 1), P)) {
                    if (nseg >= capseg) {
                        size_t nc = capseg * 2;
                        fq_pb_seg *na = (fq_pb_seg *)realloc(segs, nc * sizeof(fq_pb_seg));
                        if (!na) goto cleanup;
                        segs = na; capseg = nc;
                    }
                    segs[nseg].x0 = ix; segs[nseg].y0 = iy;
                    segs[nseg].x1 = ix; segs[nseg].y1 = iy + 1;
                    segs[nseg].tri = (uint32_t)t;
                    ++nseg;
                }
            }
        }
        for (iy = lo1; iy <= hi1; ++iy) {
            for (ix = lo0; ix <= hi0; ++ix) {
                if (fq_pb_clip_seg((double)ix, (double)iy, (double)(ix + 1), (double)iy, P)) {
                    if (nseg >= capseg) {
                        size_t nc = capseg * 2;
                        fq_pb_seg *na = (fq_pb_seg *)realloc(segs, nc * sizeof(fq_pb_seg));
                        if (!na) goto cleanup;
                        segs = na; capseg = nc;
                    }
                    segs[nseg].x0 = ix; segs[nseg].y0 = iy;
                    segs[nseg].x1 = ix + 1; segs[nseg].y1 = iy;
                    segs[nseg].tri = (uint32_t)t;
                    ++nseg;
                }
            }
        }
        for (ix = lo0; ix <= hi0; ++ix) {
            for (iy = lo1; iy <= hi1; ++iy) {
                if (fq_pb_point_in_tri((double)ix, (double)iy, P)) {
                    if (npt >= cappt) {
                        size_t nc = cappt * 2;
                        fq_pb_pt *na = (fq_pb_pt *)realloc(pts, nc * sizeof(fq_pb_pt));
                        if (!na) goto cleanup;
                        pts = na; cappt = nc;
                    }
                    pts[npt].x = ix; pts[npt].y = iy; pts[npt].tri = (uint32_t)t;
                    ++npt;
                }
            }
        }
    }
    fc_start[T] = nf;
    seg_start[T] = nseg;
    pt_start[T] = npt;

    fpar = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    epar = (size_t *)malloc((nseg ? nseg : 1) * sizeof(size_t));
    vpar = (size_t *)malloc((npt ? npt : 1) * sizeof(size_t));
    fhead = (int32_t *)malloc((nf ? nf : 1) * sizeof(int32_t));
    if (!fpar || !epar || !vpar || !fhead) goto cleanup;
    for (size_t i = 0; i < nf; ++i) { fpar[i] = i; fhead[i] = -1; }
    for (size_t i = 0; i < nseg; ++i) epar[i] = i;
    for (size_t i = 0; i < npt; ++i) vpar[i] = i;

    hes = (fq_pb_he *)malloc((T ? 3 * T : 1) * sizeof(fq_pb_he));
    seams = (fq_pb_seam *)malloc((np ? 2 * np : 1) * sizeof(fq_pb_seam));
    if (!hes || !seams) goto cleanup;
    for (size_t t = 0; t < T; ++t) {
        for (int m = 0; m < 3; ++m) {
            fq_pb_he *h = &hes[3 * t + (size_t)m];
            h->a = cut->indices[3 * t + (size_t)m];
            h->b = cut->indices[3 * t + (size_t)((m + 1) % 3)];
            h->tri = (uint32_t)t;
        }
    }
    qsort(hes, 3 * T, sizeof(fq_pb_he), fq_pb_he_cmp);
    if (fq_map_init(&dmap, 3 * T * 2 + 16, 1) != GEOMLIB_MESH_SUCCESS) goto cleanup;
    for (size_t h = 0; h < 3 * T; ++h) {
        uint64_t dk = ((uint64_t)hes[h].a << 32) | (uint64_t)hes[h].b;
        int created = 0;
        size_t slot = fq_map_slot(&dmap, dk, &created);
        if (slot == SIZE_MAX) goto cleanup;
        dmap.val[slot] = (uint32_t)h;
    }
    for (size_t pi = 0; pi < np; ++pi) {
        const fq_seam_pair *p = &pairs[pi];
        int k = ((p->k % 4) + 4) % 4;
        double m0x = 0.5 * (U[2 * (size_t)p->a0] + U[2 * (size_t)p->b0]);
        double m0y = 0.5 * (U[2 * (size_t)p->a0 + 1] + U[2 * (size_t)p->b0 + 1]);
        double m1x = 0.5 * (U[2 * (size_t)p->a1] + U[2 * (size_t)p->b1]);
        double m1y = 0.5 * (U[2 * (size_t)p->a1 + 1] + U[2 * (size_t)p->b1 + 1]);
        double r0x, r0y;
        int32_t tx, ty;
        fq_pb_xf g, ig;
        switch (k) {
            case 0: r0x = m0x; r0y = m0y; break;
            case 1: r0x = -m0y; r0y = m0x; break;
            case 2: r0x = -m0x; r0y = -m0y; break;
            default: r0x = m0y; r0y = -m0x; break;
        }
        tx = (int32_t)llround(m1x - r0x);
        ty = (int32_t)llround(m1y - r0y);
        g.k = k; g.tx = tx; g.ty = ty;
        ig = fq_pb_inv(g);
        seams[2 * pi].ka = p->a0; seams[2 * pi].kb = p->b0;
        seams[2 * pi].a2 = p->b1; seams[2 * pi].b2 = p->a1;
        seams[2 * pi].g = g;
        seams[2 * pi + 1].ka = p->b1; seams[2 * pi + 1].kb = p->a1;
        seams[2 * pi + 1].a2 = p->a0; seams[2 * pi + 1].b2 = p->b0;
        seams[2 * pi + 1].g = ig;
    }
    ns = 2 * np;

    for (size_t hi = 0; hi < 3 * T; ) {
        size_t hj = hi + 1;
        uint32_t alo = hes[hi].a < hes[hi].b ? hes[hi].a : hes[hi].b;
        uint32_t ahi = hes[hi].a < hes[hi].b ? hes[hi].b : hes[hi].a;
        uint32_t t1, t2;
        fq_pb_xf g12, g21;
        double eax, eay, ebx, eby;
        while (hj < 3 * T) {
            uint32_t blo = hes[hj].a < hes[hj].b ? hes[hj].a : hes[hj].b;
            uint32_t bhi = hes[hj].a < hes[hj].b ? hes[hj].b : hes[hj].a;
            if (blo != alo || bhi != ahi) break;
            ++hj;
        }
        if (hj - hi == 2) {
            t1 = hes[hi].tri;
            t2 = hes[hi + 1].tri;
            if (t1 == t2) { hi = hj; continue; }
            g12.k = 0; g12.tx = 0; g12.ty = 0;
            g21 = g12;
            eax = U[2 * (size_t)alo]; eay = U[2 * (size_t)alo + 1];
            ebx = U[2 * (size_t)ahi]; eby = U[2 * (size_t)ahi + 1];
        } else if (hj - hi == 1) {
            fq_pb_he *h = &hes[hi];
            fq_pb_xf g;
            uint32_t a2 = 0, b2 = 0;
            uint64_t dk;
            size_t slot, h2;
            if (fq_pb_find_seam(seams, ns, h->a, h->b, &g, &a2, &b2) == SIZE_MAX) {
                hi = hj;
                continue;
            }
            dk = ((uint64_t)a2 << 32) | (uint64_t)b2;
            slot = fq_map_find(&dmap, dk);
            if (slot == SIZE_MAX) { seam_miss++; hi = hj; continue; }
            h2 = (size_t)dmap.val[slot];
            t1 = h->tri;
            t2 = hes[h2].tri;
            if (t1 == t2) { seam_miss++; hi = hj; continue; }
            g12 = g;
            g21 = fq_pb_inv(g);
            eax = U[2 * (size_t)h->a]; eay = U[2 * (size_t)h->a + 1];
            ebx = U[2 * (size_t)h->b]; eby = U[2 * (size_t)h->b + 1];
        } else {
            hi = hj;
            continue;
        }
        /* Face pieces meeting the shared edge. */
        for (size_t p1 = fc_start[t1]; p1 < fc_start[t1 + 1]; ++p1) {
            int32_t cix, ciy;
            size_t p2;
            if (!fq_pb_seg_cell_interior(eax, eay, ebx, eby, cells[p1].ix, cells[p1].iy))
                continue;
            fq_pb_tf_cell(g12, cells[p1].ix, cells[p1].iy, &cix, &ciy);
            p2 = fq_pb_find_cell(cells, fc_start, t2, cix, ciy);
            if (p2 != SIZE_MAX) {
                fq_pb_dsu_union(fpar, p1, p2);
                if (!fq_pb_add_adj(&adj, &nadj, &cadj, fhead, (uint32_t)p1, (uint32_t)p2, g12) ||
                    !fq_pb_add_adj(&adj, &nadj, &cadj, fhead, (uint32_t)p2, (uint32_t)p1, g21))
                    goto cleanup;
            }
        }
        /* Edge pieces on the shared edge. */
        for (size_t s1 = seg_start[t1]; s1 < seg_start[t1 + 1]; ++s1) {
            double ax = (double)segs[s1].x0, ay = (double)segs[s1].y0;
            double bx = (double)segs[s1].x1, by = (double)segs[s1].y1;
            int32_t x0, y0, x1, y1;
            size_t s2;
            if (fq_pb_seg_seg_dist(ax, ay, bx, by, eax, eay, ebx, eby) >= 1e-6) continue;
            fq_pb_tf_seg(g12, &segs[s1], &x0, &y0, &x1, &y1);
            s2 = fq_pb_find_seg(segs, seg_start, t2, x0, y0, x1, y1);
            if (s2 != SIZE_MAX) fq_pb_dsu_union(epar, s1, s2);
        }
        /* Vertex pieces on the shared edge. */
        for (size_t p1 = pt_start[t1]; p1 < pt_start[t1 + 1]; ++p1) {
            double px = (double)pts[p1].x, py = (double)pts[p1].y;
            int32_t qx, qy;
            size_t p2;
            if (fq_pb_point_seg_dist(px, py, eax, eay, ebx, eby) >= 1e-6) continue;
            fq_pb_map_pt(g12, pts[p1].x, pts[p1].y, &qx, &qy);
            p2 = fq_pb_find_pt(pts, pt_start, t2, qx, qy);
            if (p2 != SIZE_MAX) fq_pb_dsu_union(vpar, p1, p2);
        }
        hi = hj;
    }
    free(hes); hes = NULL;
    free(seams); seams = NULL;
    fq_map_free(&dmap);

    froot = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    first = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    tail = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    nextp = (size_t *)malloc((nf ? nf : 1) * sizeof(size_t));
    fk = (int32_t *)calloc(nf ? nf : 1, sizeof(int32_t));
    ftx = (int32_t *)calloc(nf ? nf : 1, sizeof(int32_t));
    fty = (int32_t *)calloc(nf ? nf : 1, sizeof(int32_t));
    fvis = (uint8_t *)calloc(nf ? nf : 1, 1);
    queue = (uint32_t *)malloc((nf ? nf : 1) * sizeof(uint32_t));
    vmap = (uint32_t *)malloc((npt ? npt : 1) * sizeof(uint32_t));
    overts = (geomlib_vec3 *)malloc((npt ? npt : 1) * sizeof(geomlib_vec3));
    oquads = (uint32_t *)malloc((nf ? 4 * nf : 1) * sizeof(uint32_t));
    if (!froot || !first || !tail || !nextp || !fk || !ftx || !fty ||
        !fvis || !queue || !vmap || !overts || !oquads) goto cleanup;
    for (size_t i = 0; i < npt; ++i) vmap[i] = UINT32_MAX;
    for (size_t i = 0; i < nf; ++i) {
        first[i] = SIZE_MAX;
        tail[i] = SIZE_MAX;
        nextp[i] = SIZE_MAX;
    }
    for (size_t i = 0; i < nf; ++i) {
        size_t r = fq_pb_dsu_find(fpar, i);
        froot[i] = r;
        if (first[r] == SIZE_MAX) {
            first[r] = tail[r] = i;
        } else {
            nextp[tail[r]] = i;
            tail[r] = i;
        }
    }
    for (size_t r = 0; r < nf; ++r) {
        size_t rep;
        size_t qh = 0, qt = 0;
        int32_t rcx, rcy;
        if (first[r] == SIZE_MAX) continue;
        rep = first[r];
        fvis[rep] = 1;
        fk[rep] = 0; ftx[rep] = 0; fty[rep] = 0;
        queue[qt++] = (uint32_t)rep;
        while (qh < qt) {
            uint32_t pc = queue[qh++];
            int32_t a;
            for (a = fhead[pc]; a >= 0; a = adj[a].next) {
                uint32_t nb = adj[a].to;
                fq_pb_xf gpc, gab, gnb;
                if (froot[nb] != r) continue;
                gpc.k = fk[pc]; gpc.tx = ftx[pc]; gpc.ty = fty[pc];
                gab.k = adj[a].k; gab.tx = adj[a].tx; gab.ty = adj[a].ty;
                gnb = fq_pb_compose(gab, gpc);
                if (!fvis[nb]) {
                    fvis[nb] = 1;
                    fk[nb] = gnb.k; ftx[nb] = gnb.tx; fty[nb] = gnb.ty;
                    queue[qt++] = nb;
                } else if (fk[nb] != gnb.k || ftx[nb] != gnb.tx || fty[nb] != gnb.ty) {
                    ++incon;
                }
            }
        }
        rcx = cells[rep].ix;
        rcy = cells[rep].iy;
        {
            static const int32_t offx[4] = {0, 1, 1, 0};
            static const int32_t offy[4] = {0, 0, 1, 1};
            size_t croot[4] = {0, 0, 0, 0};
            size_t cpid[4] = {SIZE_MAX, SIZE_MAX, SIZE_MAX, SIZE_MAX};
            int bad = 0;
            uint32_t qid[4];
            for (int j = 0; j < 4; ++j) {
                int found = 0;
                size_t pc;
                int32_t apx = rcx + offx[j], apy = rcy + offy[j];
                for (pc = first[r]; pc != SIZE_MAX; pc = nextp[pc]) {
                    fq_pb_xf f;
                    int32_t lx, ly;
                    size_t id, vr;
                    f.k = fk[pc]; f.tx = ftx[pc]; f.ty = fty[pc];
                    fq_pb_map_pt(f, apx, apy, &lx, &ly);
                    id = fq_pb_find_pt(pts, pt_start, cells[pc].tri, lx, ly);
                    if (id == SIZE_MAX) continue;
                    vr = fq_pb_dsu_find(vpar, id);
                    if (!found) {
                        found = 1;
                        croot[j] = vr;
                        cpid[j] = id;
                    } else if (croot[j] != vr) {
                        bad = 1;
                        break;
                    }
                }
                if (!found || bad) {
                    ++missing;
                    bad = 1;
                    break;
                }
            }
            if (bad) { ++badface; continue; }
            if (croot[0] == croot[1] || croot[0] == croot[2] ||
                croot[0] == croot[3] || croot[1] == croot[2] ||
                croot[1] == croot[3] || croot[2] == croot[3]) {
                ++badface;
                ++bad_dup;
                continue;
            }
            for (int j = 0; j < 4; ++j) {
                size_t rv = croot[j];
                if (vmap[rv] == UINT32_MAX) {
                    overts[nverts] = fq_pb_lift(cut, U, &pts[cpid[j]]);
                    vmap[rv] = (uint32_t)nverts;
                    ++nverts;
                }
                qid[j] = vmap[rv];
            }
            for (int j = 0; j < 4; ++j) oquads[4 * nquads + (size_t)j] = qid[j];
            ++nquads;
        }
    }
    {
        fq_pb_outedge *edges;
        size_t bnd = 0, nm = 0, ori_bad = 0, ne = 0;
        long long chi;
        int pass;
        edges = (fq_pb_outedge *)malloc((nquads ? 4 * nquads : 1) * sizeof(fq_pb_outedge));
        if (!edges) goto cleanup;
        for (size_t q = 0; q < nquads; ++q) {
            for (int m = 0; m < 4; ++m) {
                uint32_t va = oquads[4 * q + (size_t)m];
                uint32_t vb = oquads[4 * q + (size_t)((m + 1) % 4)];
                fq_pb_outedge *e = &edges[4 * q + (size_t)m];
                e->lo = va < vb ? va : vb;
                e->hi = va < vb ? vb : va;
                e->dir = (uint8_t)(va == e->lo ? 0 : 1);
            }
        }
        qsort(edges, 4 * nquads, sizeof(fq_pb_outedge), fq_pb_outedge_cmp);
        for (size_t i = 0; i < 4 * nquads; ) {
            size_t j = i + 1;
            while (j < 4 * nquads && edges[j].lo == edges[i].lo && edges[j].hi == edges[i].hi) ++j;
            ++ne;
            if (j - i == 1) ++bnd;
            else if (j - i > 2) ++nm;
            else if (edges[i].dir == edges[i + 1].dir) ++ori_bad;
            i = j;
        }
        chi = (long long)nverts - (long long)ne + (long long)nquads;
        if (getenv("FQ_DEBUG"))
            fprintf(stderr,
                    "fq: PB V=%zu E=%zu F=%zu chi=%lld badface=%zu(dup=%zu miss=%zu) bnd=%zu nm=%zu ori_bad=%zu incon=%zu seam_miss=%zu\n",
                    nverts, ne, nquads, chi, badface, bad_dup, missing, bnd, nm,
                    ori_bad, incon, seam_miss);
        pass = badface == 0 && bnd == 0 && nm == 0 && ori_bad == 0 &&
               nquads > 0 && chi == expected_chi;
        free(edges);
        if (pass) {
            *out_verts = overts; *out_nverts = nverts;
            *out_quads = oquads; *out_nquads = nquads;
            overts = NULL; oquads = NULL;
            accepted = 1;
        }
    }
    rc = accepted ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
cleanup:
    free(U); free(cells); free(segs); free(pts);
    free(fc_start); free(seg_start); free(pt_start);
    free(hes); free(seams); fq_map_free(&dmap);
    free(fpar); free(epar); free(vpar); free(fhead); free(adj);
    free(froot); free(first); free(tail); free(nextp);
    free(fk); free(ftx); free(fty); free(fvis); free(queue); free(vmap);
    free(overts); free(oquads);
    return rc;
}

/* Experimental continuation from the fold-free metric development to a
 * hard-transition map by increasing a quadratic seam penalty while a log
 * barrier keeps every cut-mesh triangle positive. Only called behind
 * FQ_CONT_PEN; prototype for fixed-cone P4 research. */
static int fq_p4_penalty_continue(const geomlib_trimesh *cut,
                                  const geomlib_uv_coords *lscm,
                                  const fq_seam_pair *pairs, size_t np,
                                  const double *ttx, const double *tty,
                                  const int32_t *metric_cones,
                                  const uint32_t *orig, size_t norig,
                                  double **out_wx, double **out_wy)
{
    size_t V = cut->vertex_count, T = cut->triangle_count, v, t, pi;
    int *vvar = NULL;
    int8_t *vm = NULL;
    double *vox = NULL, *voy = NULL, *fx = NULL, *fy = NULL;
    double *uvx = NULL, *uvy = NULL;
    double *t00 = NULL, *t01 = NULL, *t10 = NULL, *t11 = NULL, *tarea = NULL;
    double *z = NULL, *wx = NULL, *wy = NULL, *ang = NULL, *oang = NULL;
    double *oa = NULL, *ctar_x = NULL, *ctar_y = NULL;
    fq_p4_ctx ctx;
    double E = 0.0, mind = 0.0, scale = 1.0, lam = 0.0, maxres = 0.0;
    double angw = getenv("FQ_CONT_ANGW") ? strtod(getenv("FQ_CONT_ANGW"), NULL) : 1000.0;
    double conew = getenv("FQ_CONT_CONEW") ? strtod(getenv("FQ_CONT_CONEW"), NULL) : 1000.0;
    int maxit = getenv("FQ_CONT_MAXIT") ? atoi(getenv("FQ_CONT_MAXIT")) : 450;
    double lamstep = getenv("FQ_CONT_LAMSTEP") ? strtod(getenv("FQ_CONT_LAMSTEP"), NULL) : 10.0;
    size_t flips = 0;
    int stage, verbose = getenv("FQ_DEBUG") != NULL;
    int conv = 0, wmcount = 0;

    memset(&ctx, 0, sizeof(ctx));
    *out_wx = NULL;
    *out_wy = NULL;
    vvar = (int *)malloc((V ? V : 1) * sizeof(int));
    vm = (int8_t *)calloc(V ? V : 1, 1);
    vox = (double *)calloc(V ? V : 1, sizeof(double));
    voy = (double *)calloc(V ? V : 1, sizeof(double));
    fx = (double *)calloc(V ? V : 1, sizeof(double));
    fy = (double *)calloc(V ? V : 1, sizeof(double));
    uvx = (double *)malloc((V ? V : 1) * sizeof(double));
    uvy = (double *)malloc((V ? V : 1) * sizeof(double));
    t00 = (double *)calloc(T ? T : 1, sizeof(double));
    t01 = (double *)calloc(T ? T : 1, sizeof(double));
    t10 = (double *)calloc(T ? T : 1, sizeof(double));
    t11 = (double *)calloc(T ? T : 1, sizeof(double));
    tarea = (double *)calloc(T ? T : 1, sizeof(double));
    z = (double *)calloc(V ? 2 * V : 1, sizeof(double));
    oa = (double *)calloc(norig ? norig : 1, sizeof(double));
    ctar_x = (double *)calloc(V ? V : 1, sizeof(double));
    ctar_y = (double *)calloc(V ? V : 1, sizeof(double));
    if (!vvar || !vm || !vox || !voy || !fx || !fy || !uvx || !uvy ||
        !t00 || !t01 || !t10 || !t11 || !tarea || !z || !oa ||
        !ctar_x || !ctar_y)
        goto cleanup;
    for (v = 0; v < V; ++v) {
        vvar[v] = (int)v;
        z[2 * v] = (double)lscm->uvs[v].x;
        z[2 * v + 1] = (double)lscm->uvs[v].y;
    }
    for (t = 0; t < T; ++t) {
        uint32_t i0 = cut->indices[3 * t];
        uint32_t i1 = cut->indices[3 * t + 1];
        uint32_t i2 = cut->indices[3 * t + 2];
        geomlib_vec3 p0 = cut->vertices[i0];
        geomlib_vec3 p1 = cut->vertices[i1];
        geomlib_vec3 p2 = cut->vertices[i2];
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0);
        geomlib_vec3 e2 = geomlib_vec3_sub(p2, p0);
        geomlib_vec3 nn = geomlib_vec3_cross(e1, e2);
        double nl = geomlib_vec3_length(nn);
        double l1 = geomlib_vec3_length(e1);
        double q2x, q2y, detp;
        if (nl < 1e-20 || l1 < 1e-20) continue;
        nn = geomlib_vec3_mul(nn, 1.0 / nl);
        e1 = geomlib_vec3_mul(e1, 1.0 / l1);
        {
            geomlib_vec3 e2n = geomlib_vec3_cross(nn, e1);
            q2x = geomlib_vec3_dot(e2, e1);
            q2y = geomlib_vec3_dot(e2, e2n);
        }
        detp = l1 * q2y;
        if (fabs(detp) < 1e-20) continue;
        t00[t] = q2y / detp;
        t01[t] = -q2x / detp;
        t10[t] = 0.0;
        t11[t] = l1 / detp;
        tarea[t] = 0.5 * fabs(detp);
    }
    ctx.cut = cut;
    ctx.V = V;
    ctx.T = T;
    ctx.nvar = V;
    ctx.vvar = vvar;
    ctx.vm = vm;
    ctx.vox = vox;
    ctx.voy = voy;
    ctx.fx = fx;
    ctx.fy = fy;
    ctx.uvx = uvx;
    ctx.uvy = uvy;
    ctx.t00 = t00;
    ctx.t01 = t01;
    ctx.t10 = t10;
    ctx.t11 = t11;
    ctx.tarea = tarea;
    ctx.pen_pairs = pairs;
    ctx.pen_np = np;
    ctx.pen_tx = ttx;
    ctx.pen_ty = tty;
    ctx.penw = 0.0;
    ctx.orig = orig;
    ctx.norig = norig;
    ctx.metric_cones = metric_cones;
    ctx.angw = angw;
    ctx.oang = oa;
    ctx.cone_w = 0.0;
    ctx.ctar_x = ctar_x;
    ctx.ctar_y = ctar_y;

    E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, 1.0, 1.0, &mind, &flips);
    {
        double *pos = (double *)malloc((T ? T : 1) * sizeof(double));
        size_t nc = 0;
        if (pos) {
            for (t = 0; t < T; ++t) {
                uint32_t a = cut->indices[3 * t], b = cut->indices[3 * t + 1], c = cut->indices[3 * t + 2];
                double dd;
                if (tarea[t] <= 0.0) continue;
                dd = (uvx[b] - uvx[a]) * (uvy[c] - uvy[a]) -
                     (uvx[c] - uvx[a]) * (uvy[b] - uvy[a]);
                if (dd > 0.0) pos[nc++] = dd;
            }
            if (nc > 0) {
                size_t mid = nc / 2, ii, jj;
                for (ii = 1; ii < nc; ++ii) {
                    double key = pos[ii];
                    jj = ii;
                    while (jj > 0 && pos[jj - 1] > key) {
                        pos[jj] = pos[jj - 1];
                        --jj;
                    }
                    pos[jj] = key;
                }
                scale = (nc & 1) ? pos[mid] : 0.5 * (pos[mid - 1] + pos[mid]);
                if (!(scale > 1e-12)) scale = 1.0;
            }
            free(pos);
        }
    }
    if (verbose)
        fprintf(stderr, "fq: CONT pen init flips=%zu mind=%.4g scale=%.4g\n",
                flips, mind, scale);
    for (stage = 0; stage < 24 && flips == 0; ++stage) {
        lam = stage == 0 ? 0.0 : (stage == 1 ? 1e-3 : lam * lamstep);
        ctx.penw = lam;
        fq_p4_lbfgs(&ctx, z, 1.0, 0.0, scale, 1.0, maxit, 1e-9,
                    getenv("FQ_CONT_VERBOSE") != NULL, &E, &mind, &flips);
        E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, scale, 1.0, &mind, &flips);
        maxres = 0.0;
        for (pi = 0; pi < np; ++pi) {
            const fq_seam_pair *pp = &pairs[pi];
            int k = ((pp->k % 4) + 4) % 4;
            double a0x = uvx[pp->a0], a0y = uvy[pp->a0];
            double b0x = uvx[pp->b0], b0y = uvy[pp->b0];
            double dx, dy, rr;
            fq_rot_vec(k, &a0x, &a0y);
            fq_rot_vec(k, &b0x, &b0y);
            dx = uvx[pp->a1] - (a0x + ttx[pi]);
            dy = uvy[pp->a1] - (a0y + tty[pi]);
            rr = hypot(dx, dy);
            if (rr > maxres) maxres = rr;
            dx = uvx[pp->b1] - (b0x + ttx[pi]);
            dy = uvy[pp->b1] - (b0y + tty[pi]);
            rr = hypot(dx, dy);
            if (rr > maxres) maxres = rr;
        }
        if (verbose)
            fprintf(stderr, "fq: CONT pen stage=%d lam=%.3g flips=%zu mind=%.4g E=%.5g maxres=%.4g\n",
                stage, lam, flips, mind, E, maxres);
        if (maxres < 2e-7) {
            conv = 1;
            break;
        }
        if (!isfinite(E)) break;
    }
    if (conv && conew > 0.0 && orig && metric_cones && flips == 0) {
        double lam2 = 0.0, maxcdev = 0.0;
        int stage2, conv2 = 0;
        for (v = 0; v < V; ++v) {
            uint32_t ov = orig[v];
            if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
            ctar_x[v] = 0.5 * floor(2.0 * uvx[v] + 0.5);
            ctar_y[v] = 0.5 * floor(2.0 * uvy[v] + 0.5);
        }
        for (stage2 = 0; stage2 < 20 && flips == 0; ++stage2) {
            lam2 = stage2 == 0 ? 1.0 : lam2 * lamstep;
            ctx.penw = lam2;
            ctx.cone_w = conew * lam2;
            fq_p4_lbfgs(&ctx, z, 1.0, 0.0, scale, 1.0, maxit, 1e-9,
                        getenv("FQ_CONT_VERBOSE") != NULL, &E, &mind, &flips);
            E = fq_p4_eval(&ctx, z, NULL, 0.0, 0.0, scale, 1.0, &mind, &flips);
            maxres = 0.0;
            for (pi = 0; pi < np; ++pi) {
                const fq_seam_pair *pp = &pairs[pi];
                int k = ((pp->k % 4) + 4) % 4;
                double a0x = uvx[pp->a0], a0y = uvy[pp->a0];
                double b0x = uvx[pp->b0], b0y = uvy[pp->b0];
                double dx, dy, rr;
                fq_rot_vec(k, &a0x, &a0y);
                fq_rot_vec(k, &b0x, &b0y);
                dx = uvx[pp->a1] - (a0x + ttx[pi]);
                dy = uvy[pp->a1] - (a0y + tty[pi]);
                rr = hypot(dx, dy);
                if (rr > maxres) maxres = rr;
                dx = uvx[pp->b1] - (b0x + ttx[pi]);
                dy = uvy[pp->b1] - (b0y + tty[pi]);
                rr = hypot(dx, dy);
                if (rr > maxres) maxres = rr;
            }
            maxcdev = 0.0;
            for (v = 0; v < V; ++v) {
                uint32_t ov = orig[v];
                double dc;
                if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
                dc = hypot(uvx[v] - ctar_x[v], uvy[v] - ctar_y[v]);
                if (dc > maxcdev) maxcdev = dc;
            }
            if (verbose)
            fprintf(stderr, "fq: CONT pen2 stage=%d lam=%.3g flips=%zu mind=%.4g E=%.5g maxres=%.4g maxcdev=%.4g\n",
                    stage2, lam2, flips, mind, E, maxres, maxcdev);
            if (maxres < 2e-7 && maxcdev < 1e-6) {
                conv2 = 1;
                break;
            }
            if (!isfinite(E)) break;
        }
        if (verbose)
            fprintf(stderr, "fq: CONT pen2 converged=%d\n", conv2);
    }
    wx = (double *)malloc((V ? V : 1) * sizeof(double));
    wy = (double *)malloc((V ? V : 1) * sizeof(double));
    ang = (double *)calloc(V ? V : 1, sizeof(double));
    oang = (double *)calloc(norig ? norig : 1, sizeof(double));
    if (wx && wy && ang && oang) {
        for (v = 0; v < V; ++v) {
            wx[v] = uvx[v];
            wy[v] = uvy[v];
        }
        for (t = 0; t < T; ++t) {
            uint32_t iv[3];
            double p[3][2];
            int m;
            for (m = 0; m < 3; ++m) iv[m] = cut->indices[3 * t + (size_t)m];
            for (m = 0; m < 3; ++m) { p[m][0] = wx[iv[m]]; p[m][1] = wy[iv[m]]; }
            for (m = 0; m < 3; ++m) {
                double ax = p[(m + 1) % 3][0] - p[m][0];
                double ay = p[(m + 1) % 3][1] - p[m][1];
                double bx = p[(m + 2) % 3][0] - p[m][0];
                double by = p[(m + 2) % 3][1] - p[m][1];
                double a = atan2(fabs(ax * by - ay * bx), ax * bx + ay * by);
                if (!isfinite(a)) a = 0.0;
                ang[iv[m]] += a;
            }
        }
        for (v = 0; v < V; ++v)
            if (orig && (size_t)orig[v] < norig) oang[orig[v]] += ang[v];
        for (v = 0; v < norig; ++v) {
            double units = oang[v] / (0.5 * 3.14159265358979323846);
            double expected = metric_cones ? 4.0 - metric_cones[v] : 5.0;
            if (units > expected + 0.5 ||
                (metric_cones && units < expected - 0.5)) {
                ++wmcount;
                if (verbose)
                    fprintf(stderr, "fq: CONT pen mismatch vertex=%zu units=%.4g target=%.4g\n",
                            v, units, expected);
            }
        }
        if (verbose) {
            double maxdev = 0.0, sumdev = 0.0;
            size_t ndev = 0, dv;
            for (dv = 0; dv < norig; ++dv) {
                double units = oang[dv] / (0.5 * 3.14159265358979323846);
                double expected = metric_cones ? 4.0 - metric_cones[dv] : 5.0;
                double dd = fabs(units - expected);
                if (dd > maxdev) maxdev = dd;
                sumdev += dd;
                ++ndev;
            }
            if (verbose) {
                fprintf(stderr, "fq: CONT pen angle_dev max=%.4g mean=%.4g\n",
                        maxdev, ndev ? sumdev / (double)ndev : 0.0);
                fprintf(stderr, "fq: CONT pen converged=%d winding_mismatches=%d\n",
                        conv, wmcount);
            }
        }
        if (conv && wmcount == 0 && orig && metric_cones) {
            size_t cv;
            for (cv = 0; cv < V; ++cv) {
                uint32_t ov = orig[cv];
                if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
                wx[cv] = 0.5 * floor(2.0 * wx[cv] + 0.5);
                wy[cv] = 0.5 * floor(2.0 * wy[cv] + 0.5);
            }
        }
        if (verbose && orig && metric_cones) {
            size_t cv;
            double maxcf = 0.0;
            size_t ncv = 0, cbad = 0;
            for (cv = 0; cv < V; ++cv) {
                uint32_t ov = orig[cv];
                double df, dfi;
                if ((size_t)ov >= norig || metric_cones[ov] == 0) continue;
                ++ncv;
                df = fmax(fabs(2.0 * wx[cv] - floor(2.0 * wx[cv] + 0.5)),
                          fabs(2.0 * wy[cv] - floor(2.0 * wy[cv] + 0.5)));
                dfi = fmax(fabs(wx[cv] - floor(wx[cv] + 0.5)),
                           fabs(wy[cv] - floor(wy[cv] + 0.5)));
                if (df > maxcf) maxcf = df;
                if (dfi > 0.05) ++cbad;
            }
            fprintf(stderr, "fq: CONT pen cone_Udev=%.4g cone_copies=%zu off_int=%zu\n",
                    maxcf, ncv, cbad);
        }
        if (verbose && orig && metric_cones) {
            double *cang = (double *)calloc(V ? V : 1, sizeof(double));
            if (cang) {
                size_t t, cv;
                double maxcu = 0.0, maxru = 0.0;
                size_t over4 = 0;
                for (t = 0; t < T; ++t) {
                    uint32_t vv[3];
                    int kk;
                    vv[0] = cut->indices[3 * t];
                    vv[1] = cut->indices[3 * t + 1];
                    vv[2] = cut->indices[3 * t + 2];
                    for (kk = 0; kk < 3; ++kk) {
                        uint32_t va = vv[(kk + 1) % 3], vb = vv[(kk + 2) % 3];
                        double ax = wx[va] - wx[vv[kk]], ay = wy[va] - wy[vv[kk]];
                        double bx = wx[vb] - wx[vv[kk]], by = wy[vb] - wy[vv[kk]];
                        cang[vv[kk]] += atan2(ax * by - ay * bx, ax * bx + ay * by);
                    }
                }
                for (cv = 0; cv < V; ++cv) {
                    uint32_t ov = orig[cv];
                    double units = cang[cv] / (0.5 * 3.14159265358979323846);
                    if ((size_t)ov >= norig) continue;
                    if (metric_cones[ov] != 0) {
                        if (units > maxcu) maxcu = units;
                        if (units > 4.05) ++over4;
                    } else if (units > maxru) maxru = units;
                }
                fprintf(stderr, "fq: CONT pen copy_ang max_cone=%.5g max_reg=%.5g cone_over4=%zu\n",
                        maxcu, maxru, over4);
                free(cang);
            }
        }
        if (conv && wmcount == 0 && orig) {
            geomlib_vec3 *pbv = NULL;
            uint32_t *pbq = NULL;
            size_t pbn = 0, pbqn = 0;
            int prc = fq_pb_extract(cut, wx, wy, pairs, np, -2,
                                    &pbv, &pbn, &pbq, &pbqn);
            if (verbose)
                fprintf(stderr, "fq: CONT pen PB rc=%d V=%zu Q=%zu\n", prc, pbn, pbqn);
            free(pbv);
            free(pbq);
            if (prc == GEOMLIB_MESH_SUCCESS) {
                *out_wx = wx;
                *out_wy = wy;
                wx = wy = NULL;
            }
        }
    }
cleanup:
    free(vvar); free(vm); free(vox); free(voy); free(fx); free(fy);
    free(uvx); free(uvy); free(t00); free(t01); free(t10); free(t11);
    free(tarea); free(z); free(wx); free(wy); free(ang); free(oang); free(oa);
    free(ctar_x); free(ctar_y);
    return (*out_wx && *out_wy) ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

static int fq_field_attempt(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output, int passes, int interior, int *retry)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work = {0}, cut = {0};
    geomlib_orientation_field field = {0}; /* allocated by the field solve */
    geomlib_spmat L = {0}, Lred = {0};
    double *bu = NULL, *bv = NULL, *u = NULL, *v = NULL;
    uint32_t *seams = NULL, *orig = NULL, *rows = NULL, *cols = NULL, *ioff = NULL;
    double *vals = NULL;
    size_t ns = 0, i, f, V, nnz = 0, nnz_red = 0;
    float quad = 0.0f;
    int rc = GEOMLIB_MESH_SUCCESS;
    fq_map cells = {0}, corners = {0}, ccells = {0}, ccon = {0};
    int seam_welded = 0;
    int qex_done = 0;
    int pb_done = 0, winding_mismatch = 0;
    int closed_input = 0;
    int manifold_input = 0;
    long long chi0 = 0;
    int metric_uv_applied = 0;
    /* One field and vertex numbering per attempt, shared by all seam candidates. */
    int32_t *cones = NULL;
    int hard_seam_applied = 0;
    int gate_qex = 0, gate_cone_cut = 0, gate_hard_seam = 0;
    int gate_p4_early = 0, gate_no_unpinch = 0, gate_p5 = 0;
    int gate_flags_all = 0, gate_open_p5 = 0;
    fq_seam_pair *pairs_pb = NULL;
    size_t np_pb = 0;
    uint64_t *ckeys5 = NULL;
    float *triu = NULL, *triv = NULL;
    int *foldpair5 = NULL;
    int32_t *ptx5g = NULL, *pty5g = NULL;
    fq_seam_pair *pairs5g = NULL;
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
    size_t nverts = 0, nquads = 0;
    double *pen_u = NULL, *pen_v = NULL;
    int penalty_used = 0;

    if (!input || !output || !input->vertices || !input->indices || input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    memset(output, 0, sizeof(*output));

    /* Honor the same conservative working-set cap as the pairing path so
     * oversized field-remesh requests fail before allocating large arrays. */
    {
        size_t cap = p->max_memory_bytes;
        if (!cap) cap = sizeof(size_t) >= 8 ? ((size_t)10 << 30) : (size_t)-1;
        if (input->triangle_count > cap / QM_BYTES_PER_TRIANGLE)
            return GEOMLIB_MESH_ERROR_MEMORY;
    }

    rc = qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    geomlib_remove_duplicate_faces(&work);
    geomlib_orient_consistently(&work);
    geomlib_remove_isolated_vertices(&work);
    if (work.triangle_count == 0) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }

    if (passes) {
        rc = geomlib_smooth_laplacian(&work, 0.5f, passes);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }

    /* Target quad size: mean input edge length unless requested. */
    {
        double sum = 0.0;
        size_t n = 0;
        for (f = 0; f < work.triangle_count; ++f)
            for (i = 0; i < 3; ++i) {
                geomlib_vec3 e = geomlib_vec3_sub(work.vertices[work.indices[3 * f + (i + 1) % 3]],
                                                  work.vertices[work.indices[3 * f + i]]);
                sum += geomlib_vec3_length(e);
                ++n;
            }
        quad = p->target_edge_length > 0.0f ? p->target_edge_length
                                            : (float)(sum / (double)(n ? n : 1));
        if (!(quad > 1e-12f)) quad = 1.0f;
    }

    /* Cut graph. A mesh that is already a disk needs no interior seam: the
     * "keep at least one edge" rule of the tree-cotree cut graph opens a slit
     * in a disk and leaves an annulus, so the UV domain is not a disk. Detect
     * chi = 1 with a boundary and skip it; the cone cuts below attach to that
     * boundary instead. */
    /* Field on the original surface: the cut seam is not a real boundary and
     * must not pull the field. Cut copies inherit their source vertex field. */
    if (p->use_miq || interior)
        rc = geomlib_field_miq_internal(&work, &field, interior, fq_use_direct(p));
    else
        rc = geomlib_orientation_field_internal(&work, &field, fq_use_direct(p));
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: field computed rc=%d\n", rc);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        qm_edgeset es0;
        int skip_cut = 0;
        size_t boundary_edges0 = 0;
        if (qm_build_edges(&work, &es0) == GEOMLIB_MESH_SUCCESS) {
            chi0 = (long long)work.vertex_count - (long long)es0.count +
                   (long long)work.triangle_count;
            boundary_edges0 = es0.boundary_edges;
            closed_input = (boundary_edges0 == 0 && es0.nonmanifold_edges == 0);
            manifold_input = (es0.nonmanifold_edges == 0);
            skip_cut = (chi0 == 1 && es0.boundary_edges > 0);
            qm_edgeset_free(&es0);
        }
        /* P5 hard-seam path is opt-in via params->field_p5.  Closed-manifold
         * inputs get the full P5 pipeline; open manifold inputs get the
         * disk-preserving P5/open polish path. */
        {
            int p5 = p->field_p5 ? 1 : 0;
            gate_qex = closed_input && p5;
            gate_cone_cut = closed_input && p5;
            gate_hard_seam = closed_input && p5;
            gate_p4_early = closed_input && p5;
            gate_no_unpinch = closed_input && p5;
            gate_p5 = gate_qex && gate_cone_cut && gate_hard_seam &&
                      gate_p4_early && gate_no_unpinch;
            gate_flags_all = manifold_input && p5;
            gate_open_p5 = gate_flags_all && !closed_input;
        }
        if (!skip_cut) {
            size_t ncone = 0;
            int cone_ok = (geomlib_field_cones_internal(&work, &field, &cones, &ncone, interior) == GEOMLIB_MESH_SUCCESS);
            /* Measured 2026-12-17: the tree-cotree cut (plus singularity
             * branch cuts) now gives better rows than the cone cut on both
             * sphere fixtures, so the cone cut is opt-in (enabled by P5 mode). */
            int use_cone_cut = gate_cone_cut;
            /* Cone cut graph: shortest-path tree connecting the cone set.
             * Much smaller than tree-cotree + branch cuts (sphere-16x8: 11
             * edges vs 65). Proven for closed genus-0 surfaces; open meshes
             * and genus > 0 need composed generators (TODO P2b), so fall back
             * to the legacy path there for now. */
            if (gate_p5 && chi0 < 0 && cone_ok && ncone >= 2 && boundary_edges0 == 0) {
                /* Closed genus>0 P5: cone-spanning cut graph (homology generators
                 * plus protected cone paths) gives a disk cut that covers the
                 * field cones directly. */
                rc = geomlib_cut_graph_through_cones(&work, cones, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: genus>0 cone cut graph cones=%zu seam edges=%zu\n", ncone, ns);
            } else if (cone_ok && ncone >= 2 && use_cone_cut && chi0 == 2 && boundary_edges0 == 0) {
                rc = geomlib_cut_graph_through_cones(&work, cones, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: cone cut graph cones=%zu seam edges=%zu\n", ncone, ns);
            } else {
                /* Fallback / forced legacy path: tree-cotree cut graph plus
                 * singularity branch cuts. */
                rc = geomlib_compute_cut_graph(&work, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                rc = fq_branch_cuts(&work, &field, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                if (gate_p5 && chi0 < 0 && cone_ok) {
                    rc = fq_connect_cones_to_seams(&work, cones, &seams, &ns);
                    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                }
            }
            if (!gate_hard_seam) { free(cones); cones = NULL; }
        } else if (getenv("FQ_DEBUG")) {
            fprintf(stderr, "fq: input is a disk, skipping the interior cut graph\n");
        }
    }
    rc = geomlib_cut_mesh(&work, seams, ns, &cut, &orig);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (getenv("FQ_DEBUG")) {
        qm_edgeset ces0;
        if (qm_build_edges(&cut, &ces0) == GEOMLIB_MESH_SUCCESS) {
            fprintf(stderr, "fq: cut seams=%zu V=%zu T=%zu boundary edges=%zu nonmanifold=%zu\n",
                    ns, cut.vertex_count, cut.triangle_count, ces0.boundary_edges,
                    ces0.nonmanifold_edges);
            qm_edgeset_free(&ces0);
        }
    }
    /* Open seam tips so the UV domain is a genuine disk. */
    if (!gate_no_unpinch) {
        rc = fq_unpinch(&cut, seams, ns, &orig);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    V = cut.vertex_count;
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: unpinch V=%zu\n", cut.vertex_count);

    rc = geomlib_cotmatrix(&cut, &L);
    if (rc != GEOMLIB_SPARSE_SUCCESS) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: cotmatrix ok\n");
    bu = (double *)calloc(V, sizeof(double));
    bv = (double *)calloc(V, sizeof(double));
    u = (double *)calloc(V, sizeof(double));
    v = (double *)calloc(V, sizeof(double));
    if (!bu || !bv || !u || !v) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: buffers ok V=%zu\n", V);

    /* Per-triangle field angle (in the face frame) and a smoothly combed
     * absolute angle: the 4-RoSy field is only integrable up to 90-degree
     * rotations per triangle, and the rotations must be chosen consistently
     * across the mesh or the UV map folds on every edge. */
    {
        float *alpha = (float *)malloc((cut.triangle_count + 1) * sizeof(float));
        float *beta = (float *)malloc((cut.triangle_count + 1) * sizeof(float));
        qm_edgeset ces;
        memset(&ces, 0, sizeof(ces));
        if (!alpha || !beta) { free(alpha); free(beta); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            geomlib_vec3 p0 = cut.vertices[i0], p1 = cut.vertices[i1], p2 = cut.vertices[i2];
            geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0));
            float nl = geomlib_vec3_length(n), e1x, e1y, e2x, e2y, zr = 0.0f, zi = 0.0f;
            int k;
            alpha[f] = 0.0f;
            if (nl < 1e-20f) continue;
            n = geomlib_vec3_mul(n, 1.0f / nl);
            {
                geomlib_vec3 t = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
                geomlib_vec3 bb = geomlib_vec3_cross(n, t);
                e1x = t.x; e1y = t.y; e2x = bb.x; e2y = bb.y;
            }
            for (k = 0; k < 3; ++k) {
                const geomlib_vec3 *d;
                float a;
                if (field.count != work.vertex_count || orig == NULL) a = 0.0f;
                else {
                    d = &field.directions[orig[cut.indices[3 * f + k]]];
                    a = atan2f(d->x * e2x + d->y * e2y, d->x * e1x + d->y * e1y);
                }
                zr += cosf(4.0f * a);
                zi += sinf(4.0f * a);
            }
            alpha[f] = (fabsf(zr) + fabsf(zi) < 1e-12f) ? 0.0f : 0.25f * atan2f(zi, zr);
        }
        if (qm_build_edges(&cut, &ces) == GEOMLIB_MESH_SUCCESS) {
            int ok = fq_comb_field(&cut, &ces, alpha, beta);
            if (ok != GEOMLIB_MESH_SUCCESS) { free(alpha); free(beta); qm_edgeset_free(&ces); rc = ok; goto done; }
        } else {
            memcpy(beta, alpha, cut.triangle_count * sizeof(float));
        }
        qm_edgeset_free(&ces);
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: comb ok\n");

        memset(bu, 0, V * sizeof(double));
        memset(bv, 0, V * sizeof(double));
        /* Right-hand side: b_i = sum_t A_t grad(phi_i) . g_t for the target
         * gradients g_u = d / quad and g_v = d_perp / quad. */
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            geomlib_vec3 p0 = cut.vertices[i0], p1 = cut.vertices[i1], p2 = cut.vertices[i2];
            geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0));
            float nl = geomlib_vec3_length(n);
            float e1x, e1y, e2x, e2y, q0x, q0y, q1x, q1y, q2x, q2y, a2, area, c, sn;
            uint32_t idx[3];
            float gx[3], gy[3];
            int k;
            if (nl < 1e-20f) continue;
            n = geomlib_vec3_mul(n, 1.0f / nl);
            {
                geomlib_vec3 t = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
                geomlib_vec3 bb = geomlib_vec3_cross(n, t);
                e1x = t.x; e1y = t.y; e2x = bb.x; e2y = bb.y;
            }
            idx[0] = i0; idx[1] = i1; idx[2] = i2;
            c = cosf(beta[f]); sn = sinf(beta[f]);
            q0x = 0.0f; q0y = 0.0f;
            q1x = geomlib_vec3_length(geomlib_vec3_sub(p1, p0)); q1y = 0.0f;
            q2x = (p2.x - p0.x) * e1x + (p2.y - p0.y) * e1y;
            q2y = (p2.x - p0.x) * e2x + (p2.y - p0.y) * e2y;
            a2 = fq_cross2(q1x - q0x, q1y - q0y, q2x - q0x, q2y - q0y);
            area = 0.5f * fabsf(a2);
            if (area < 1e-20f) continue;
            /* grad(phi_k) = rot90(p_{k+2} - p_{k+1}) / a2, rot90(x, y) = (-y, x). */
            gx[0] = -(q2y - q1y) / a2; gy[0] = (q2x - q1x) / a2;
            gx[1] = -(q0y - q2y) / a2; gy[1] = (q0x - q2x) / a2;
            gx[2] = -(q1y - q0y) / a2; gy[2] = (q1x - q0x) / a2;
            for (k = 0; k < 3; ++k) {
                bu[idx[k]] += (double)area * (gx[k] * (c * e1x + sn * e2x) + gy[k] * (c * e1y + sn * e2y)) / (double)quad;
                bv[idx[k]] += (double)area * (gx[k] * (-sn * e1x + c * e2x) + gy[k] * (-sn * e1y + c * e2y)) / (double)quad;
            }
        }
    /* Boundary from an injective LSCM map (scaled to the target quad size and
     * rotated to the field), then the field-aligned Poisson solve in the
     * interior. Without boundary data the Poisson solve keeps only the
     * gradient part of the field and the map collapses. */
    {
        geomlib_uv_coords lscm = geomlib_uv_coords_create(V, cut.triangle_count);
        uint8_t *isb = NULL;
        size_t nb = 0, nint = 0, pin0 = 0, pin1 = 0, k;
        double area_uv = 0.0, area_3d = 0.0, cc = 0.0, ss = 0.0;
        float sc = 1.0f, th = 0.0f;
        if (!lscm.uvs) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        isb = (uint8_t *)calloc(V ? V : 1, 1);
        if (!isb) { geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        {
            qm_edgeset bes;
            memset(&bes, 0, sizeof(bes));
            if (qm_build_edges(&cut, &bes) != GEOMLIB_MESH_SUCCESS) {
                free(isb); geomlib_uv_coords_free(&lscm);
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto done;
            }
            for (i = 0; i < bes.count; ++i)
                if (bes.edges[i].f1 == QM_INVALID) {
                    uint32_t va = bes.edges[i].v0, vb = bes.edges[i].v1;
                    if (!isb[va]) { isb[va] = 1; pin1 = va; }
                    isb[vb] = 1;
                }
            qm_edgeset_free(&bes);
        }
        if (pin1 == 0) pin1 = V > 1 ? 1 : 0;
        if (pin1 == pin0) pin1 = (pin0 + 1) % (V ? V : 1);
        /* On the gated P5 closed chi != 0 path, the discrete conformal
         * vertex-scaling metric gives the UV directly; skip the expensive
         * LSCM solve unless metric development fails. */
        if (gate_p5 && closed_input && chi0 != 0 && cones) {
            double *mu = NULL, *dux = NULL, *duy = NULL;
            if (fq_discrete_conformal_metric(&work, cones, fq_use_direct(p), &mu) == GEOMLIB_MESH_SUCCESS &&
                fq_develop_metric_uv(&work, &cut, orig, mu, &dux, &duy) == GEOMLIB_MESH_SUCCESS) {
                for (i = 0; i < V; ++i) {
                    lscm.uvs[i].x = (float)dux[i];
                    lscm.uvs[i].y = (float)duy[i];
                }
                metric_uv_applied = 1;
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: metric UV developed V=%zu\n", V);
            } else if (getenv("FQ_DEBUG")) {
                fprintf(stderr, "fq: metric UV failed; keeping LSCM\n");
            }
            free(mu); free(dux); free(duy);
        }
        if (!metric_uv_applied) {
            int lsrc = geomlib_parameterize_lscm_iterative(&cut, (uint32_t)pin0,
                                                           (uint32_t)pin1, &lscm);
            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: lscm rc=%d\n", lsrc);
            if (lsrc != GEOMLIB_MESH_SUCCESS) {
                /* Tiny or degenerate cut meshes can fail the LSCM solve (e.g. the
                 * cube cut by the MIQ branch paths). Use an injective Tutte
                 * boundary instead of failing the whole pipeline. */
                double *tu = (double *)malloc((V ? V : 1) * sizeof(double));
                double *tv = (double *)malloc((V ? V : 1) * sizeof(double));
                int ok = tu && tv && fq_tutte(&cut, isb, tu, tv) == GEOMLIB_MESH_SUCCESS;
                if (ok) {
                    for (i = 0; i < V; ++i) {
                        lscm.uvs[i].x = (float)tu[i];
                        lscm.uvs[i].y = (float)tv[i];
                    }
                }
                free(tu);
                free(tv);
                if (!ok) {
                    free(isb);
                    geomlib_uv_coords_free(&lscm);
                    rc = GEOMLIB_MESH_ERROR_INVALID;
                    goto done;
                }
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: LSCM failed, using the Tutte boundary\n");
            }
        }
        for (i = 0; i < V; ++i) if (isb[i]) ++nb; else ++nint;

        /* Target area and best rotation against the combed field. */
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            geomlib_vec3 q0 = cut.vertices[i0], q1 = cut.vertices[i1], q2 = cut.vertices[i2];
            geomlib_vec3 qn = geomlib_vec3_cross(geomlib_vec3_sub(q1, q0), geomlib_vec3_sub(q2, q0));
            double ql = geomlib_vec3_length(qn);
            double e1x, e1y, e2x, e2y, q1x, q2x, q2y, a2, area;
            double gx[3], gy[3], gu0 = 0, gu1 = 0, gv0 = 0, gv1 = 0, c, sn, m00, m01, m10, m11;
            int kk;
            if (ql < 1e-20) continue;
            qn = geomlib_vec3_mul(qn, 1.0 / ql);
            {
                geomlib_vec3 t = geomlib_vec3_normalize(geomlib_vec3_sub(q1, q0));
                geomlib_vec3 b = geomlib_vec3_cross(qn, t);
                e1x = t.x; e1y = t.y; e2x = b.x; e2y = b.y;
            }
            q1x = (q1.x - q0.x) * e1x + (q1.y - q0.y) * e1y;
            q2x = (q2.x - q0.x) * e1x + (q2.y - q0.y) * e1y;
            q2y = (q2.x - q0.x) * e2x + (q2.y - q0.y) * e2y;
            a2 = fq_cross2((float)q1x, 0.0f, (float)q2x, (float)q2y);
            area = 0.5 * fabs(a2);
            if (area < 1e-20) continue;
            gx[0] = -q2y / a2; gy[0] = q2x / a2;
            gx[1] = q2y / a2; gy[1] = -q2x / a2;
            gx[2] = 0.0; gy[2] = q1x / a2;
            for (kk = 0; kk < 3; ++kk) {
                uint32_t vi = cut.indices[3 * f + kk];
                gu0 += (double)lscm.uvs[vi].x * gx[kk];
                gu1 += (double)lscm.uvs[vi].x * gy[kk];
                gv0 += (double)lscm.uvs[vi].y * gx[kk];
                gv1 += (double)lscm.uvs[vi].y * gy[kk];
            }
            {
                double du1 = lscm.uvs[i1].x - lscm.uvs[i0].x, dv1 = lscm.uvs[i1].y - lscm.uvs[i0].y;
                double du2 = lscm.uvs[i2].x - lscm.uvs[i0].x, dv2 = lscm.uvs[i2].y - lscm.uvs[i0].y;
                area_uv += fabs(0.5 * (du1 * dv2 - du2 * dv1));
                area_3d += area;
            }
            c = cos(beta[f]); sn = sin(beta[f]);
            m00 = c * gu0 - sn * gu1;
            m01 = c * gv0 - sn * gv1;
            m10 = sn * gu0 + c * gu1;
            m11 = sn * gv0 + c * gv1;
            cc += area * (m00 + m11);
            ss += area * (m10 - m01);
        }
        {
            /* Leave a small sampling margin on coarse genus-zero grids.
             * Preserve explicit spacing and minimal polyhedron grids. */
            if (gate_p5 && chi0 == 2 && work.triangle_count > 32 &&
                work.triangle_count <= 512 && p->target_edge_length <= 0.0f)
                quad = (float)(0.98 * quad);
            sc = (float)sqrt((area_3d / ((double)quad * quad)) / (area_uv > 1e-30 ? area_uv : 1.0));
            th = atan2f((float)ss, (float)cc);
            {
                float ct = cosf(th), st = sinf(th);
                for (k = 0; k < V; ++k) {
                    float x = lscm.uvs[k].x * sc, y = lscm.uvs[k].y * sc;
                    lscm.uvs[k].x = ct * x - st * y;
                    lscm.uvs[k].y = st * x + ct * y;
                }
            }
        }
        /* P3 hard-seam enforcement runs here, after scale/rotate, so integer
         * t is in quad units and boundary values match the Poisson RHS scale. */
        /* P3: hard seam transitions. Compute integer t per seam pair from the
         * initial UV, then enforce u(side1)=R90^k*u(side0)+t on seam boundary
         * vertices so seam residual is 0 by construction. */
        if (gate_hard_seam && seams && ns > 0 && orig) {
            /* Each pair receives its rotation from the developed metric
             * or the topology solve before any translations are computed. */
            {
                fq_seam_pair *pairs = NULL;
                size_t np = 0;
                if (fq_build_seam_pairs(&cut, orig, seams, ns, &pairs, &np) == GEOMLIB_MESH_SUCCESS && pairs) {
                    size_t pi;
                    if (!metric_uv_applied) {
                        if (fq_seam_k_topology(&work, cones, pairs, np) != GEOMLIB_MESH_SUCCESS) {
                            size_t zi;
                            for (zi = 0; zi < np; ++zi) pairs[zi].k = 0;
                        }
                    }
                    if (metric_uv_applied) {
                        size_t pi2;
                        for (pi2 = 0; pi2 < np; ++pi2) {
                            fq_seam_pair *pp = &pairs[pi2];
                            double e0x = lscm.uvs[pp->b0].x - lscm.uvs[pp->a0].x;
                            double e0y = lscm.uvs[pp->b0].y - lscm.uvs[pp->a0].y;
                            double e1x = lscm.uvs[pp->b1].x - lscm.uvs[pp->a1].x;
                            double e1y = lscm.uvs[pp->b1].y - lscm.uvs[pp->a1].y;
                            double ang = atan2(e0x * e1y - e0y * e1x, e0x * e1x + e0y * e1y);
                            int kk = (int)llround(ang / (0.5 * 3.14159265358979323846));
                            kk = ((kk % 4) + 4) % 4;
                            pp->k = (int32_t)kk;
                        }
                    }
                    if (getenv("FQ_DEBUG")) {
                        size_t kz = 0, kd = 0;
                        for (pi = 0; pi < np; ++pi) {
                            if (pairs[pi].k == 0) ++kz; else ++kd;
                        }
                        fprintf(stderr, "fq: kbeta k0=%zu knonzero=%zu np=%zu\n", kz, kd, np);
                    }
                    double max_res = 0.0;
                    /* P3: DSU substitution constrained solve.
                     * Seam copies are expressed through reps: u_copy = R*u_rep + T
                     * with T built from integer t. Cycle mismatches adjust integer t
                     * (rebuild) or pin the rep (rotation holonomy). Reps + interior
                     * are then Laplacian-smoothed (cone reps snapped to integer lattice
                     * and pinned), so congruence holds by construction. */
                    {
                        double *ptx = (double *)calloc(np ? np : 1, sizeof(double));
                        double *pty = (double *)calloc(np ? np : 1, sizeof(double));
                        double *cand_tx = NULL, *cand_ty = NULL;
                        int ncand = 0;
                        int *sidx = (int *)malloc((V ? V : 1) * sizeof(int));
                        uint32_t *sverts = (uint32_t *)malloc((np ? 4 * np : 1) * sizeof(uint32_t));
                        int *parent = NULL;
                        fq_xform *topar = NULL, *storoot = NULL;
                        int *sroot = NULL, *rcnt = NULL;
                        double *repx = NULL, *repy = NULL;
                        double *tgt_repx = NULL, *tgt_repy = NULL;
                        uint8_t *rpin = NULL;
                        uint8_t *cone_rep = NULL;
                        uint8_t *pin_kind = NULL;
                        double *wx = NULL, *wy = NULL, *origx = NULL, *origy = NULL;
                        float *snapx = NULL, *snapy = NULL;
                        uint8_t *ispin = NULL;
                        size_t nsvert = 0, si2;
                        if (ptx && pty && sidx && sverts) {
                            for (si2 = 0; si2 < V; ++si2) sidx[si2] = -1;
                            for (si2 = 0; si2 < np; ++si2) {
                                uint32_t vv[4];
                                int e;
                                vv[0] = pairs[si2].a0; vv[1] = pairs[si2].b0;
                                vv[2] = pairs[si2].a1; vv[3] = pairs[si2].b1;
                                for (e = 0; e < 4; ++e)
                                    if (sidx[vv[e]] < 0) { sidx[vv[e]] = (int)nsvert; sverts[nsvert++] = vv[e]; }
                            }
                            /* cone-to-lattice snap of cone copies (quad units) */
                            if (!metric_uv_applied && cones) {
                                for (si2 = 0; si2 < V; ++si2) {
                                    uint32_t ov = orig[si2];
                                    if (ov < work.vertex_count && cones[ov] != 0) {
                                        lscm.uvs[si2].x = (float)floor((double)lscm.uvs[si2].x + 0.5);
                                        lscm.uvs[si2].y = (float)floor((double)lscm.uvs[si2].y + 0.5);
                                    }
                                }
                            }
                            /* initial integer t from a-end */
                            for (si2 = 0; si2 < np; ++si2) {
                                fq_seam_pair *p = &pairs[si2];
                                int k = ((p->k % 4) + 4) % 4;
                                double ax = lscm.uvs[p->a0].x, ay = lscm.uvs[p->a0].y;
                                double a1x = lscm.uvs[p->a1].x, a1y = lscm.uvs[p->a1].y;
                                double rax, ray;
                                switch (k) {
                                    case 0: rax = ax; ray = ay; break;
                                    case 1: rax = -ay; ray = ax; break;
                                    case 2: rax = -ax; ray = -ay; break;
                                    default: rax = ay; ray = -ax; break;
                                }
                                ptx[si2] = floor((a1x - rax) + 0.5);
                                pty[si2] = floor((a1y - ray) + 0.5);
                            }
                            parent = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                            topar = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                            storoot = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                            sroot = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                            rcnt = (int *)calloc(nsvert ? nsvert : 1, sizeof(int));
                            repx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            repy = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            tgt_repx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            tgt_repy = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            rpin = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                            cone_rep = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                            pin_kind = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                            {
                                int *pin_node = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                double *pin_vx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                double *pin_vy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                if (parent && topar && pin_node && pin_vx && pin_vy) {
                                    {
                                        uint8_t *is_tree = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        double *D0 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        double *Arow = (double *)malloc((np ? 4 * np : 1) * (np ? 2 * np : 1) * sizeof(double));
                                        int *brow = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        int niter2 = 0;
                                        if (is_tree && D0 && Arow && brow) {
                                            size_t nvar = 2 * np;
                                            int nit;
                                            for (nit = 0; nit < 12; ++nit) {
                                                size_t nrow = 0, ii2, vv2;
                                                int e2, found_bad = 0;
                                                double maxdef = 0.0;
                                                niter2 = nit;
                                                fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree);
                                                for (ii2 = 0; ii2 < np; ++ii2) {
                                                    for (e2 = 0; e2 < 2; ++e2) {
                                                        size_t ci = 2 * ii2 + (size_t)e2;
                                                        fq_xform fx, fy, req;
                                                        int rx, ry;
                                                        if (is_tree[ci]) { brow[ci] = -1; continue; }
                                                        fq_dsu_constraint_xforms(pairs, sidx, ii2, e2, ptx, pty,
                                                                               parent, topar, &fx, &fy, &req, &rx, &ry);
                                                        if (fx.m != req.m) { brow[ci] = -1; continue; }
                                                        brow[ci] = (int)nrow;
                                                        D0[nrow] = fx.x - req.x;
                                                        D0[nrow + 1] = fy.x * 0.0 + (fx.y - req.y);
                                                        if (fabs(D0[nrow]) > maxdef) maxdef = fabs(D0[nrow]);
                                                        if (fabs(D0[nrow + 1]) > maxdef) maxdef = fabs(D0[nrow + 1]);
                                                        nrow += 2;
                                                    }
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: DSU newton iter=%d rows=%zu maxdef=%.6g\n", nit, nrow, maxdef);
                                                if (nrow == 0 || maxdef <= 1e-9) break;
                                                /* Jacobian by unit perturbations */
                                                for (vv2 = 0; vv2 < nvar; ++vv2) {
                                                    size_t jj = vv2 / 2;
                                                    int cc = (int)(vv2 % 2);
                                                    double basex = ptx[jj], basey = pty[jj];
                                                    if (cc == 0) ptx[jj] = basex + 1.0; else pty[jj] = basey + 1.0;
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    {
                                                        size_t ii3;
                                                        int e3;
                                                        for (ii3 = 0; ii3 < np; ++ii3) {
                                                            for (e3 = 0; e3 < 2; ++e3) {
                                                                size_t ci = 2 * ii3 + (size_t)e3;
                                                                fq_xform fx, fy, req;
                                                                int rx, ry;
                                                                if (brow[ci] < 0) continue;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii3, e3, ptx, pty,
                                                                                       parent, topar, &fx, &fy, &req, &rx, &ry);
                                                                Arow[(size_t)brow[ci] * nvar + vv2] = (fx.x - req.x) - D0[brow[ci]];
                                                                Arow[((size_t)brow[ci] + 1) * nvar + vv2] = (fx.y - req.y) - D0[brow[ci] + 1];
                                                            }
                                                        }
                                                    }
                                                    ptx[jj] = basex; pty[jj] = basey;
                                                }
                                                /* Exact integer t solve: Gauss-Jordan
                                                 * elimination on the cycle-defect
                                                 * system A delta = -D0 with free
                                                 * variables set to 0.  The matrix has
                                                 * 0, +-1 entries (quarter-turn
                                                 * transport); a pivot basis gives an
                                                 * integer solution when the system is
                                                 * consistent. */
                                                {
                                                    size_t augc = nvar + 1;
                                                    double *M = (double *)malloc((nrow ? nrow : 1) * augc * sizeof(double));
                                                    double *delta = (double *)calloc(nvar ? nvar : 1, sizeof(double));
                                                    size_t *pivcol = (size_t *)malloc((nrow && nrow < nvar ? nrow : (nvar ? nvar : 1)) * sizeof(size_t));
                                                    int solved = 0;
                                                    if (M && delta && pivcol) {
                                                        size_t r2, c2, rank = 0;
                                                        for (r2 = 0; r2 < nrow; ++r2) {
                                                            for (c2 = 0; c2 < nvar; ++c2)
                                                                M[r2 * augc + c2] = Arow[r2 * nvar + c2];
                                                            M[r2 * augc + nvar] = -D0[r2];
                                                        }
                                                        for (c2 = 0; c2 < nvar && rank < nrow; ++c2) {
                                                            size_t piv = rank, r3, k3;
                                                            double bestv = fabs(M[rank * augc + c2]);
                                                            for (r3 = rank + 1; r3 < nrow; ++r3) {
                                                                double v = fabs(M[r3 * augc + c2]);
                                                                if (v > bestv) { bestv = v; piv = r3; }
                                                            }
                                                            if (bestv < 1e-9) continue;
                                                            if (piv != rank) {
                                                                for (k3 = 0; k3 <= nvar; ++k3) {
                                                                    double tmp = M[rank * augc + k3];
                                                                    M[rank * augc + k3] = M[piv * augc + k3];
                                                                    M[piv * augc + k3] = tmp;
                                                                }
                                                            }
                                                            for (r3 = rank + 1; r3 < nrow; ++r3) {
                                                                double factor = M[r3 * augc + c2] / M[rank * augc + c2];
                                                                if (factor == 0.0) continue;
                                                                for (k3 = c2; k3 <= nvar; ++k3)
                                                                    M[r3 * augc + k3] -= factor * M[rank * augc + k3];
                                                            }
                                                            pivcol[rank++] = c2;
                                                        }
                                                        solved = 1;
                                                        {
                                                            size_t r3;
                                                            for (r3 = rank; r3 < nrow; ++r3)
                                                                if (fabs(M[r3 * augc + nvar]) > 1e-6) { solved = 0; break; }
                                                        }
                                                        if (solved) {
                                                            size_t ii9 = rank;
                                                            while (ii9 > 0) {
                                                                size_t pr = --ii9, pc = pivcol[pr], k3;
                                                                double sum = M[pr * augc + nvar];
                                                                for (k3 = pc + 1; k3 < nvar; ++k3)
                                                                    sum -= M[pr * augc + k3] * delta[k3];
                                                                delta[pc] = sum / M[pr * augc + pc];
                                                            }
                                                            /* verify and round to integer */
                                                            {
                                                                size_t r3, c3;
                                                                double maxres = 0.0, maxfrac = 0.0;
                                                                for (c3 = 0; c3 < nvar; ++c3) {
                                                                    double rd = floor(delta[c3] + 0.5);
                                                                    double fr = fabs(delta[c3] - rd);
                                                                    if (fr > maxfrac) maxfrac = fr;
                                                                    delta[c3] = rd;
                                                                }
                                                                for (r3 = 0; r3 < nrow; ++r3) {
                                                                    double rr = D0[r3];
                                                                    for (c3 = 0; c3 < nvar; ++c3)
                                                                        rr += Arow[r3 * nvar + c3] * delta[c3];
                                                                    if (fabs(rr) > maxres) maxres = fabs(rr);
                                                                }
                                                                if (maxfrac > 1e-5 || maxres > 1e-5) solved = 0;
                                                            }
                                                        }
                                                    }
                                                    if (solved) {
                                                        size_t v2;
                                                        int any = 0;
                                                        for (v2 = 0; v2 < nvar; ++v2) {
                                                            double rd = delta[v2];
                                                            if (rd != 0.0) {
                                                                any = 1;
                                                                if (v2 % 2 == 0) ptx[v2 / 2] += rd; else pty[v2 / 2] += rd;
                                                            }
                                                        }
                                                        if (!any) found_bad = 1;
                                                    } else found_bad = 1;
                                                    free(M); free(delta); free(pivcol);
                                                }
                                                if (found_bad) break;
                                            }
                                            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: DSU newton iterations=%d\n", niter2);
                                        }
                                        free(is_tree); free(D0); free(Arow); free(brow);
                                    }
                                    /* cycle-move local search over integer t: adjust a back-edge t
                                     * together with one tree-edge t on its fundamental cycle */
                                    {
                                        double *ovx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *ovy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *pinvx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *pinvy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *pinfl = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                        uint8_t *is_tree2 = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        int *adjnbr = NULL, *adjpair = NULL, *adjend = NULL;
                                        size_t *adjoff = NULL;
                                        int *bfs_prev = NULL, *bfs_ppair = NULL, *bfs_pend = NULL, *bfs_q = NULL;
                                        if (ovx && ovy && pinvx && pinvy && pinfl && is_tree2 && storoot && sroot && rcnt && repx && repy) {
                                            double cur = fq_dsu_score(pairs, np, sidx, sverts, nsvert, ptx, pty,
                                                                     parent, topar, storoot, sroot, rcnt, repx, repy,
                                                                     pinvx, pinvy, pinfl, &lscm, &cut, ovx, ovy);
                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree2);
                                            adjoff = (size_t *)calloc(nsvert + 1, sizeof(size_t));
                                            bfs_prev = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            bfs_ppair = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            bfs_pend = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            bfs_q = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            if (adjoff && bfs_prev && bfs_ppair && bfs_pend && bfs_q) {
                                                size_t ii3;
                                                int e3;
                                                size_t nedges = 0;
                                                for (ii3 = 0; ii3 < np; ++ii3)
                                                    for (e3 = 0; e3 < 2; ++e3)
                                                        if (is_tree2[2 * ii3 + (size_t)e3]) {
                                                            uint32_t yv = e3 == 0 ? pairs[ii3].a0 : pairs[ii3].b0;
                                                            uint32_t xv = e3 == 0 ? pairs[ii3].a1 : pairs[ii3].b1;
                                                            adjoff[sidx[xv] + 1]++;
                                                            adjoff[sidx[yv] + 1]++;
                                                            ++nedges;
                                                        }
                                                {
                                                    size_t s7;
                                                    for (s7 = 0; s7 < nsvert; ++s7) adjoff[s7 + 1] += adjoff[s7];
                                                }
                                                adjnbr = (int *)malloc((nedges ? 2 * nedges : 1) * sizeof(int));
                                                adjpair = (int *)malloc((nedges ? 2 * nedges : 1) * sizeof(int));
                                                adjend = (int *)malloc((nedges ? 2 * nedges : 1) * sizeof(int));
                                                if (adjnbr && adjpair && adjend) {
                                                    size_t *fillp = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                    if (fillp) {
                                                        size_t s7;
                                                        int pass3;
                                                        for (s7 = 0; s7 < nsvert; ++s7) fillp[s7] = adjoff[s7];
                                                        for (ii3 = 0; ii3 < np; ++ii3) {
                                                            for (e3 = 0; e3 < 2; ++e3) {
                                                                size_t ci = 2 * ii3 + (size_t)e3;
                                                                uint32_t yv, xv;
                                                                int xi, yi;
                                                                size_t pp1, pp2;
                                                                if (!is_tree2[ci]) continue;
                                                                yv = e3 == 0 ? pairs[ii3].a0 : pairs[ii3].b0;
                                                                xv = e3 == 0 ? pairs[ii3].a1 : pairs[ii3].b1;
                                                                xi = sidx[xv]; yi = sidx[yv];
                                                                pp1 = fillp[xi]++; adjnbr[pp1] = yi; adjpair[pp1] = (int)ii3; adjend[pp1] = e3;
                                                                pp2 = fillp[yi]++; adjnbr[pp2] = xi; adjpair[pp2] = (int)ii3; adjend[pp2] = e3;
                                                            }
                                                        }
                                                        free(fillp);
                                                        for (pass3 = 0; pass3 < 0; ++pass3) {
                                                            double bestsc = cur;
                                                            int bback_i = -1, bback_e = 0, bpath_j = -1, bpath_e = 0;
                                                            double bvx = 0, bvy = 0, bwx = 0, bwy = 0;
                                                            size_t bi;
                                                            int be;
                                                            if (cur < 0.0) break;
                                                            for (bi = 0; bi < np; ++bi) {
                                                                for (be = 0; be < 2; ++be) {
                                                                    size_t bci = 2 * bi + (size_t)be;
                                                                    uint32_t yv, xv;
                                                                    int xi, yi, src, dst, qh, qt, found2;
                                                                    int path_pairs[256], path_ends[256];
                                                                    size_t npath = 0, s8;
                                                                    int vdir, wdir;
                                                                    static const double dirs[4][2] = {{1,0},{-1,0},{0,1},{0,-1}};
                                                                    if (is_tree2[bci]) continue;
                                                                    yv = be == 0 ? pairs[bi].a0 : pairs[bi].b0;
                                                                    xv = be == 0 ? pairs[bi].a1 : pairs[bi].b1;
                                                                    xi = sidx[xv]; yi = sidx[yv];
                                                                    src = yi; dst = xi;
                                                                    for (s8 = 0; s8 < nsvert; ++s8) bfs_prev[s8] = -2;
                                                                    qh = 0; qt = 0; bfs_prev[src] = -1; bfs_q[qt++] = src; found2 = 0;
                                                                    while (qh < qt) {
                                                                        int cur2 = bfs_q[qh++];
                                                                        size_t ee;
                                                                        if (cur2 == dst) { found2 = 1; break; }
                                                                        for (ee = adjoff[cur2]; ee < adjoff[cur2 + 1]; ++ee) {
                                                                            int nb2 = adjnbr[ee];
                                                                            if (bfs_prev[nb2] != -2) continue;
                                                                            bfs_prev[nb2] = cur2;
                                                                            bfs_ppair[nb2] = adjpair[ee];
                                                                            bfs_pend[nb2] = adjend[ee];
                                                                            bfs_q[qt++] = nb2;
                                                                        }
                                                                    }
                                                                    if (!found2 && bfs_prev[dst] == -2) continue;
                                                                    {
                                                                        int node2 = dst;
                                                                        while (node2 != src && node2 >= 0 && npath < 256) {
                                                                            path_pairs[npath] = bfs_ppair[node2];
                                                                            path_ends[npath] = bfs_pend[node2];
                                                                            ++npath;
                                                                            node2 = bfs_prev[node2];
                                                                        }
                                                                    }
                                                                    for (s8 = 0; s8 < npath; ++s8) {
                                                                        int pj = path_pairs[s8];
                                                                        int pe = path_ends[s8];
                                                                        for (vdir = 0; vdir < 4; ++vdir) {
                                                                            for (wdir = 0; wdir < 4; ++wdir) {
                                                                                double trial;
                                                                                ptx[bi] += dirs[vdir][0]; pty[bi] += dirs[vdir][1];
                                                                                ptx[pj] += dirs[wdir][0]; pty[pj] += dirs[wdir][1];
                                                                                trial = fq_dsu_score(pairs, np, sidx, sverts, nsvert, ptx, pty,
                                                                                                     parent, topar, storoot, sroot, rcnt, repx, repy,
                                                                                                     pinvx, pinvy, pinfl, &lscm, &cut, ovx, ovy);
                                                                                if (trial >= 0.0 && trial < bestsc - 1e-9) {
                                                                                    bestsc = trial;
                                                                                    bback_i = (int)bi; bback_e = be;
                                                                                    bpath_j = pj; bpath_e = pe;
                                                                                    bvx = dirs[vdir][0]; bvy = dirs[vdir][1];
                                                                                    bwx = dirs[wdir][0]; bwy = dirs[wdir][1];
                                                                                }
                                                                                ptx[bi] -= dirs[vdir][0]; pty[bi] -= dirs[vdir][1];
                                                                                ptx[pj] -= dirs[wdir][0]; pty[pj] -= dirs[wdir][1];
                                                                            }
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                            if (bback_i < 0) break;
                                                            ptx[bback_i] += bvx; pty[bback_i] += bvy;
                                                            ptx[bpath_j] += bwx; pty[bpath_j] += bwy;
                                                            (void)bback_e; (void)bpath_e;
                                                            cur = bestsc;
                                                            if (getenv("FQ_DEBUG"))
                                                                fprintf(stderr, "fq: DSU cycle search pass=%d score=%.3f\n", pass3, cur);
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        free(ovx); free(ovy); free(pinvx); free(pinvy); free(pinfl); free(is_tree2);
                                        free(adjnbr); free(adjpair); free(adjend); free(adjoff);
                                        free(bfs_prev); free(bfs_ppair); free(bfs_pend); free(bfs_q);
                                        fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                    }
                                    {
                                        int crc = GEOMLIB_MESH_SUCCESS;
                                        if (gate_p5 && p->use_miq && chi0 == 0)
                                            crc = fq_p4_torus_translations(&cut, &work, orig, beta, quad, &lscm,
                                                                           pairs, np, sidx, nsvert, ptx, pty,
                                                                           &cand_tx, &cand_ty, &ncand);
                                        if (crc == GEOMLIB_MESH_SUCCESS && !ncand)
                                            crc = fq_p4_choose_transitions(&cut, &lscm, pairs, np,
                                                                           sidx, sverts, nsvert, ptx, pty,
                                                                           &cand_tx, &cand_ty, &ncand);
                                        if (crc != GEOMLIB_MESH_SUCCESS) { rc = crc; goto done; }
                                    }
                                }
                                if (getenv("FQ_CONT_PEN") && metric_uv_applied &&
                                    (getenv("FQ_CONT_PEN_PASSES")
                                         ? (passes == atoi(getenv("FQ_CONT_PEN_PASSES")) &&
                                            interior == (getenv("FQ_CONT_PEN_INTERIOR")
                                                             ? atoi(getenv("FQ_CONT_PEN_INTERIOR"))
                                                             : 0))
                                         : (interior == 0 &&
                                            ((passes == 0 && !p->use_miq) || passes == 2)))) {
                                    int nc_cont = (cand_tx && cand_ty && ncand > 0) ? ncand : 1;
                                    int cfirst = 0, clast = nc_cont, ci_cont;
                                    double best_min = -1.0;
                                    geomlib_accel *cacc = NULL;
                                    const char *cenv = getenv("FQ_CONT_CIDX");
                                    if (cenv) {
                                        int csel = atoi(cenv);
                                        if (csel >= 0 && csel < ncand) { cfirst = csel; clast = csel + 1; }
                                    }
                                    if (clast > 4) clast = 4;
                                    for (ci_cont = cfirst; ci_cont < clast; ++ci_cont) {
                                        double *pwx = NULL, *pwy = NULL;
                                        const double *ctx_tx = ptx, *ctx_ty = pty;
                                        int prc;
                                        if (cand_tx && cand_ty && ci_cont < ncand) {
                                            ctx_tx = cand_tx + (size_t)ci_cont * np;
                                            ctx_ty = cand_ty + (size_t)ci_cont * np;
                                        }
                                        prc = fq_p4_penalty_continue(&cut, &lscm, pairs, np,
                                                                     ctx_tx, ctx_ty, cones, orig,
                                                                     work.vertex_count,
                                                                     &pwx, &pwy);
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: CONT pen call cand=%d rc=%d\n", ci_cont, prc);
                                        if (prc == GEOMLIB_MESH_SUCCESS && pwx && pwy) {
                                            geomlib_vec3 *pbv = NULL;
                                            uint32_t *pbq = NULL;
                                            size_t pbn = 0, pbqn = 0;
                                            int okq = 0;
                                            double qmin = -1.0, qmean = 0.0;
                                            if (fq_pb_extract(&cut, pwx, pwy, pairs, np, chi0,
                                                              &pbv, &pbn, &pbq, &pbqn) == GEOMLIB_MESH_SUCCESS) {
                                                geomlib_quadmesh tm;
                                                geomlib_quadmesh_stats tst;
                                                memset(&tm, 0, sizeof(tm));
                                                tm.vertices = pbv; tm.vertex_count = pbn;
                                                tm.quads = pbq; tm.quad_count = pbqn;
                                                if (geomlib_quadmesh_compute_stats(&tm, &tst) == GEOMLIB_MESH_SUCCESS) {
                                                    okq = 1;
                                                    qmin = (double)tst.min_scaled_jacobian;
                                                    qmean = (double)tst.mean_scaled_jacobian;
                                                    if (qmin < 0.2) {
                                                        int sit = pbqn <= 256 ? 60 : (pbqn <= 1024 ? 20 : 8);
                                                        geomlib_quadmesh_stats tst2;
                                                        geomlib_vec3 *savev = (geomlib_vec3 *)malloc((pbn ? pbn : 1) * sizeof(geomlib_vec3));
                                                        uint8_t *locked = (uint8_t *)calloc(pbn ? pbn : 1, 1);
                                                        qm_corner *csq = (qm_corner *)malloc((pbqn * 4 + 1) * sizeof(qm_corner));
                                                        if (!cacc)
                                                            cacc = geomlib_accel_create(input, GEOMLIB_ACCEL_BUILTIN);
                                                        if (cacc && savev && locked && csq) {
                                                            size_t e, k;
                                                            for (e = 0; e < pbqn; ++e)
                                                                for (k = 0; k < 4; ++k) {
                                                                    uint32_t a = pbq[4 * e + k], b = pbq[4 * e + (k + 1) % 4];
                                                                    csq[4 * e + k].a = a < b ? a : b;
                                                                    csq[4 * e + k].b = a < b ? b : a;
                                                                    csq[4 * e + k].face = 0;
                                                                }
                                                            qm_sort_corners(csq, pbqn * 4);
                                                            for (e = 0; e < pbqn * 4;) {
                                                                size_t j = e + 1;
                                                                while (j < pbqn * 4 && csq[j].a == csq[e].a && csq[j].b == csq[e].b) ++j;
                                                                if (j - e == 1) { locked[csq[e].a] = 1; locked[csq[e].b] = 1; }
                                                                e = j;
                                                            }
                                                            for (e = 0; e < pbn; ++e) qm_project_vertex(&pbv[e], cacc);
                                                            qm_relax(&tm, locked, p->smoothing_iterations, p->planarize_iterations, cacc);
                                                            if (geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS) {
                                                                tst = tst2;
                                                                qmin = (double)tst.min_scaled_jacobian;
                                                                qmean = (double)tst.mean_scaled_jacobian;
                                                            }
                                                            if (qmin < 0.2 && p->smoothing_iterations >= 0 && p->smoothing_iterations < 24) {
                                                                memcpy(savev, pbv, pbn * sizeof(geomlib_vec3));
                                                                qm_relax(&tm, locked, 24 - p->smoothing_iterations, 0, cacc);
                                                                if (geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS &&
                                                                    tst2.min_scaled_jacobian >= tst.min_scaled_jacobian &&
                                                                    tst2.mean_scaled_jacobian >= tst.mean_scaled_jacobian &&
                                                                    (tst2.min_scaled_jacobian > tst.min_scaled_jacobian ||
                                                                     tst2.mean_scaled_jacobian > tst.mean_scaled_jacobian)) {
                                                                    tst = tst2;
                                                                    qmin = (double)tst.min_scaled_jacobian;
                                                                    qmean = (double)tst.mean_scaled_jacobian;
                                                                } else {
                                                                    memcpy(pbv, savev, pbn * sizeof(geomlib_vec3));
                                                                }
                                                            }
                                                            memcpy(savev, pbv, pbn * sizeof(geomlib_vec3));
                                                            if (fq_p5_shape_optimize(&tm, cacc, sit, 0) &&
                                                                geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS &&
                                                                tst2.min_scaled_jacobian >= tst.min_scaled_jacobian &&
                                                                tst2.mean_scaled_jacobian >= tst.mean_scaled_jacobian &&
                                                                (tst2.min_scaled_jacobian > tst.min_scaled_jacobian ||
                                                                 tst2.mean_scaled_jacobian > tst.mean_scaled_jacobian)) {
                                                                qmin = (double)tst2.min_scaled_jacobian;
                                                                qmean = (double)tst2.mean_scaled_jacobian;
                                                                tst = tst2;
                                                            } else {
                                                                memcpy(pbv, savev, pbn * sizeof(geomlib_vec3));
                                                            }
                                                            if (qmin < 0.2) {
                                                                memcpy(savev, pbv, pbn * sizeof(geomlib_vec3));
                                                                if (fq_p5_shape_optimize(&tm, cacc, 60, 1) &&
                                                                    geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS &&
                                                                    tst2.min_scaled_jacobian >= tst.min_scaled_jacobian &&
                                                                    tst2.mean_scaled_jacobian >= tst.mean_scaled_jacobian &&
                                                                    (tst2.min_scaled_jacobian > tst.min_scaled_jacobian ||
                                                                     tst2.mean_scaled_jacobian > tst.mean_scaled_jacobian)) {
                                                                    qmin = (double)tst2.min_scaled_jacobian;
                                                                    qmean = (double)tst2.mean_scaled_jacobian;
                                                                } else {
                                                                    memcpy(pbv, savev, pbn * sizeof(geomlib_vec3));
                                                                }
                                                            }
                                                        }
                                                        free(csq);
                                                        free(locked);
                                                        free(savev);
                                                    }
                                                }
                                            }
                                            free(pbv); free(pbq);
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: CONT pen cand=%d jac=%.3f/%.3f\n",
                                                        ci_cont, qmin, qmean);
                                            if (okq && qmin > best_min) {
                                                best_min = qmin;
                                                free(pen_u); free(pen_v);
                                                pen_u = pwx; pen_v = pwy;
                                                pwx = pwy = NULL;
                                                if (qmin >= 0.2) {
                                                    free(pwx); free(pwy);
                                                    break;
                                                }
                                            }
                                        }
                                        free(pwx);
                                        free(pwy);
                                    }
                                    geomlib_accel_free(cacc);
                                    if (pen_u && pen_v && best_min >= 0.2) {
                                        penalty_used = 1;
                                    } else {
                                        free(pen_u); free(pen_v);
                                        pen_u = pen_v = NULL;
                                    }
                                    if (penalty_used) {
                                        free(cand_tx);
                                        free(cand_ty);
                                        free(pin_node);
                                        free(pin_vx);
                                        free(pin_vy);
                                        goto cont_done;
                                    }
                                }
                                free(pin_node); free(pin_vx); free(pin_vy);
                            }
                            /* working UVs + smoothing on reps/interior */
                            wx = (double *)malloc((V ? V : 1) * sizeof(double));
                                    wy = (double *)malloc((V ? V : 1) * sizeof(double));
                                    origx = (double *)malloc((V ? V : 1) * sizeof(double));
                                    origy = (double *)malloc((V ? V : 1) * sizeof(double));
                                    snapx = (float *)malloc((V ? V : 1) * sizeof(float));
                                    snapy = (float *)malloc((V ? V : 1) * sizeof(float));
                                    ispin = (uint8_t *)calloc(V ? V : 1, 1);
                                    if (wx && wy && origx && origy && snapx && snapy && ispin && parent && topar && storoot && sroot && repx && repy && rpin) {
                                        size_t s3;
                                        double bestscore = 1e300;
                                        int sweep;
                                        size_t cand_i, ntry = (ncand > 0 && cand_tx && cand_ty) ? (size_t)ncand : 1;
                                        int want_p4 = (closed_input &&
                                                       gate_p4_early);
                                        size_t best_fl = SIZE_MAX, best_i = 0, done_i = 0;
                                        int have_best = 0;
                                        int cont_try = getenv("FQ_CONT_TRY") != NULL;
                                        size_t cont_max = getenv("FQ_CONT_MAX") ? (size_t)strtoul(getenv("FQ_CONT_MAX"), NULL, 10) : 8;
                                        int best_wm = 0;
                                        double *sav_wx = NULL, *sav_wy = NULL, *sav_repx = NULL, *sav_repy = NULL;
                                        double *sav_ptx = NULL, *sav_pty = NULL;
                                        int *sav_parent = NULL, *sav_sroot = NULL, *sav_rcnt = NULL;
                                        fq_xform *sav_topar = NULL, *sav_storoot = NULL;
                                        uint8_t *sav_rpin = NULL, *sav_cone = NULL, *sav_pkind = NULL;
                                        if (ntry > 1) {
                                            sav_wx = (double *)malloc((V ? V : 1) * sizeof(double));
                                            sav_wy = (double *)malloc((V ? V : 1) * sizeof(double));
                                            sav_repx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                            sav_repy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                            sav_ptx = (double *)malloc((np ? np : 1) * sizeof(double));
                                            sav_pty = (double *)malloc((np ? np : 1) * sizeof(double));
                                            sav_parent = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            sav_sroot = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            sav_rcnt = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            sav_topar = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            sav_storoot = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            sav_rpin = (uint8_t *)malloc(nsvert ? nsvert : 1);
                                            sav_cone = (uint8_t *)malloc(nsvert ? nsvert : 1);
                                            sav_pkind = (uint8_t *)malloc(nsvert ? nsvert : 1);
                                            if (!sav_wx || !sav_wy || !sav_repx || !sav_repy || !sav_ptx ||
                                                !sav_pty || !sav_parent || !sav_sroot || !sav_rcnt ||
                                                !sav_topar || !sav_storoot || !sav_rpin || !sav_cone ||
                                                !sav_pkind) {
                                                free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                                free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                                free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                                free(sav_rpin); free(sav_cone); free(sav_pkind);
                                                sav_wx = sav_wy = sav_repx = sav_repy = NULL;
                                                sav_ptx = sav_pty = NULL;
                                                sav_parent = sav_sroot = sav_rcnt = NULL;
                                                sav_topar = sav_storoot = NULL;
                                                sav_rpin = sav_cone = sav_pkind = NULL;
                                                ntry = 1;
                                            }
                                        }
                                        for (cand_i = 0; cand_i < ntry; ++cand_i) {
                                            size_t fl_now = cut.triangle_count + 1;
                                            int irc;
                                            int trial_wm = 0;
                                            if (ncand > 0 && cand_tx && cand_ty) {
                                                memcpy(ptx, cand_tx + cand_i * np, np * sizeof(double));
                                                memcpy(pty, cand_ty + cand_i * np, np * sizeof(double));
                                            }
                                            irc = fq_p4_init_candidate(&cut, &lscm, &work, cones, orig,
                                                                       pairs, np, sidx, sverts, nsvert,
                                                                       (int)pin0, (int)pin1, ptx, pty,
                                                                       parent, topar, storoot, sroot, rcnt,
                                                                       repx, repy, rpin, cone_rep, pin_kind,
                                                                       wx, wy);
                                            if (irc != GEOMLIB_MESH_SUCCESS) {
                                                free(cand_tx); free(cand_ty);
                                                free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                                free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                                free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                                free(sav_rpin); free(sav_cone); free(sav_pkind);
                                                rc = irc; goto done;
                                            }
                                            if (want_p4) {
                                                size_t ti2;
                                                irc = fq_p4_reduced_solve(&cut, nsvert, sidx, sverts,
                                                                          sroot, storoot, rpin, pin_kind,
                                                                          orig, work.vertex_count,
                                                                          repx, repy, wx, wy,
                                                                          metric_uv_applied ? cones : NULL,
                                                                          (passes || cont_try || getenv("FQ_CONT_WM")) ? &trial_wm : NULL);
                                                if (irc != GEOMLIB_MESH_SUCCESS) {
                                                    free(cand_tx); free(cand_ty);
                                                    free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                                    free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                                    free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                                    free(sav_rpin); free(sav_cone); free(sav_pkind);
                                                    rc = irc; goto done;
                                                }
                                                fl_now = 0;
                                                for (ti2 = 0; ti2 < cut.triangle_count; ++ti2) {
                                                    uint32_t qa = cut.indices[3 * ti2], qb = cut.indices[3 * ti2 + 1], qc = cut.indices[3 * ti2 + 2];
                                                    if ((wx[qb] - wx[qa]) * (wy[qc] - wy[qa]) -
                                                        (wx[qc] - wx[qa]) * (wy[qb] - wy[qa]) <= 0.0) ++fl_now;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: P4 attempt %zu/%zu flips=%zu wm=%d\n",
                                                        cand_i + 1, ntry, fl_now, trial_wm);
                                            if (!have_best || fl_now < best_fl ||
                                                (cont_try && fl_now == best_fl && trial_wm < best_wm)) {
                                                have_best = 1; best_fl = fl_now; best_i = cand_i;
                                                best_wm = trial_wm;
                                                if (sav_wx) {
                                                    memcpy(sav_wx, wx, (V ? V : 1) * sizeof(double));
                                                    memcpy(sav_wy, wy, (V ? V : 1) * sizeof(double));
                                                    memcpy(sav_repx, repx, (nsvert ? nsvert : 1) * sizeof(double));
                                                    memcpy(sav_repy, repy, (nsvert ? nsvert : 1) * sizeof(double));
                                                    memcpy(sav_ptx, ptx, (np ? np : 1) * sizeof(double));
                                                    memcpy(sav_pty, pty, (np ? np : 1) * sizeof(double));
                                                    memcpy(sav_parent, parent, (nsvert ? nsvert : 1) * sizeof(int));
                                                    memcpy(sav_sroot, sroot, (nsvert ? nsvert : 1) * sizeof(int));
                                                    memcpy(sav_rcnt, rcnt, (nsvert ? nsvert : 1) * sizeof(int));
                                                    memcpy(sav_topar, topar, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                                    memcpy(sav_storoot, storoot, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                                    memcpy(sav_rpin, rpin, nsvert ? nsvert : 1);
                                                    memcpy(sav_cone, cone_rep, nsvert ? nsvert : 1);
                                                    memcpy(sav_pkind, pin_kind, nsvert ? nsvert : 1);
                                                }
                                            }
                                            done_i = cand_i;
                                            if (cont_try) {
                                                if (fl_now == 0 && !trial_wm) break;
                                                if (cont_max > 0 && cand_i + 1 >= cont_max) break;
                                            } else if (!want_p4 || fl_now == 0) break;
                                        }
                                        if (cont_try) winding_mismatch = best_wm;
                                        if (have_best && best_i != done_i && sav_wx) {
                                            memcpy(wx, sav_wx, (V ? V : 1) * sizeof(double));
                                            memcpy(wy, sav_wy, (V ? V : 1) * sizeof(double));
                                            memcpy(repx, sav_repx, (nsvert ? nsvert : 1) * sizeof(double));
                                            memcpy(repy, sav_repy, (nsvert ? nsvert : 1) * sizeof(double));
                                            memcpy(ptx, sav_ptx, (np ? np : 1) * sizeof(double));
                                            memcpy(pty, sav_pty, (np ? np : 1) * sizeof(double));
                                            memcpy(parent, sav_parent, (nsvert ? nsvert : 1) * sizeof(int));
                                            memcpy(sroot, sav_sroot, (nsvert ? nsvert : 1) * sizeof(int));
                                            memcpy(rcnt, sav_rcnt, (nsvert ? nsvert : 1) * sizeof(int));
                                            memcpy(topar, sav_topar, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            memcpy(storoot, sav_storoot, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            memcpy(rpin, sav_rpin, nsvert ? nsvert : 1);
                                            memcpy(cone_rep, sav_cone, nsvert ? nsvert : 1);
                                            memcpy(pin_kind, sav_pkind, nsvert ? nsvert : 1);
                                        }
                                        free(cand_tx); free(cand_ty);
                                        free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                        free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                        free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                        free(sav_rpin); free(sav_cone); free(sav_pkind);
                                        for (si2 = 0; si2 < V; ++si2) {
                                            origx[si2] = lscm.uvs[si2].x; origy[si2] = lscm.uvs[si2].y;
                                        }
                                        ispin[pin0 < V ? pin0 : 0] = 1;
                                        ispin[pin1 < V ? pin1 : 0] = 1;
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: DSU baseline flips=%zu (scaled LSCM)\n", fq_uv_flip_count(&lscm, &cut));
                                if (getenv("FQ_DEBUG")) {
                                    size_t wxf = 0, tff, nmoved = 0;
                                    double maxd = 0.0;
                                    for (tff = 0; tff < cut.triangle_count; ++tff) {
                                        uint32_t ia = cut.indices[3*tff], ib = cut.indices[3*tff+1], ic = cut.indices[3*tff+2];
                                        if ((wx[ib]-wx[ia])*(wy[ic]-wy[ia]) - (wx[ic]-wx[ia])*(wy[ib]-wy[ia]) < 0.0) ++wxf;
                                    }
                                    for (s3 = 0; s3 < nsvert; ++s3) {
                                        uint32_t sv = sverts[s3];
                                        double d = hypot(wx[sv] - lscm.uvs[sv].x, wy[sv] - lscm.uvs[sv].y);
                                        if (d > 1e-4) ++nmoved;
                                        if (d > maxd) maxd = d;
                                    }
                                    fprintf(stderr, "fq: wx hard flips=%zu moved_seam=%zu/%zu maxd=%.3f\n",
                                            wxf, nmoved, nsvert, maxd);
                                }
                                if (getenv("FQ_DEBUG")) {
                                    size_t dbg_i, dbg_nf = 0; double dbg_res = 0.0;
                                    for (dbg_i = 0; dbg_i < cut.triangle_count; ++dbg_i) {
                                        uint32_t da = cut.indices[3*dbg_i], db = cut.indices[3*dbg_i+1], dc = cut.indices[3*dbg_i+2];
                                        if ((wx[db]-wx[da])*(wy[dc]-wy[da]) - (wx[dc]-wx[da])*(wy[db]-wy[da]) <= 0.0) ++dbg_nf;
                                    }
                                    for (dbg_i = 0; dbg_i < np; ++dbg_i) {
                                        fq_seam_pair *dp = &pairs[dbg_i];
                                        int dk = ((dp->k % 4) + 4) % 4;
                                        double dax = ((dk==0)?wx[dp->a0]:(dk==1)?-wy[dp->a0]:(dk==2)?-wx[dp->a0]:wy[dp->a0]);
                                        double day = ((dk==0)?wy[dp->a0]:(dk==1)?wx[dp->a0]:(dk==2)?-wy[dp->a0]:-wx[dp->a0]);
                                        double dbx = ((dk==0)?wx[dp->b0]:(dk==1)?-wy[dp->b0]:(dk==2)?-wx[dp->b0]:wy[dp->b0]);
                                        double dby = ((dk==0)?wy[dp->b0]:(dk==1)?wx[dp->b0]:(dk==2)?-wy[dp->b0]:-wx[dp->b0]);
                                        double dtx = floor(wx[dp->a1] - dax + 0.5), dty = floor(wy[dp->a1] - day + 0.5);
                                        double dr = hypot(wx[dp->a1]-(dax+dtx), wy[dp->a1]-(day+dty)) +
                                                    hypot(wx[dp->b1]-(dbx+dtx), wy[dp->b1]-(dby+dty));
                                        if (dr > dbg_res) dbg_res = dr;
                                    }
                                    fprintf(stderr, "fq: P4 post flips=%zu maxres=%.6g\n", dbg_nf, dbg_res);
                                }
                                /* P4-lite: flip repair on DSU-reduced variables.
                                 * Interior vertices move directly; seam copies move
                                 * via their rep (congruence preserved by construction).
                                 * Cone/holonomy/anchor reps stay pinned. */
                                {
                                    uint32_t *vcnt2 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                    uint32_t *voff2 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                    uint32_t *vtf2 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                    int *tstamp = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                    if (vcnt2 && voff2 && vtf2 && tstamp) {
                                        size_t tf9;
                                        int pass9, stamp9 = 0;
                                        for (tf9 = 0; tf9 < cut.triangle_count; ++tf9)
                                            for (si2 = 0; si2 < 3; ++si2) vcnt2[cut.indices[3 * tf9 + si2]]++;
                                        voff2[0] = 0;
                                        for (si2 = 0; si2 < V; ++si2) voff2[si2 + 1] = voff2[si2] + vcnt2[si2];
                                        memset(vcnt2, 0, V * sizeof(uint32_t));
                                        for (tf9 = 0; tf9 < cut.triangle_count; ++tf9)
                                            for (si2 = 0; si2 < 3; ++si2) {
                                                uint32_t vtx = cut.indices[3 * tf9 + si2];
                                                vtf2[voff2[vtx] + vcnt2[vtx]++] = (uint32_t)tf9;
                                            }
                                        for (pass9 = 0; pass9 < 100; ++pass9) {
                                            size_t nflips = 0, tf10;
                                            int any_move = 0;
                                            for (tf10 = 0; tf10 < cut.triangle_count; ++tf10) {
                                                uint32_t a10 = cut.indices[3 * tf10], b10 = cut.indices[3 * tf10 + 1], c10 = cut.indices[3 * tf10 + 2];
                                                if ((wx[b10] - wx[a10]) * (wy[c10] - wy[a10]) - (wx[c10] - wx[a10]) * (wy[b10] - wy[a10]) < 0.0) ++nflips;
                                            }
                                            if (nflips == 0) break;
                                            for (tf10 = 0; tf10 < cut.triangle_count; ++tf10) {
                                                uint32_t idx10[3];
                                                double a0_10;
                                                int k10;
                                                idx10[0] = cut.indices[3 * tf10];
                                                idx10[1] = cut.indices[3 * tf10 + 1];
                                                idx10[2] = cut.indices[3 * tf10 + 2];
                                                a0_10 = (wx[idx10[1]] - wx[idx10[0]]) * (wy[idx10[2]] - wy[idx10[0]]) -
                                                        (wx[idx10[2]] - wx[idx10[0]]) * (wy[idx10[1]] - wy[idx10[0]]);
                                                if (a0_10 >= 0.0) continue;
                                                for (k10 = 0; k10 < 3; ++k10) {
                                                    uint32_t vi10 = idx10[k10];
                                                    uint32_t va10 = idx10[(k10 + 1) % 3], vb10 = idx10[(k10 + 2) % 3];
                                                    double gu10 = wy[va10] - wy[vb10];
                                                    double gv10 = wx[vb10] - wx[va10];
                                                    double tstar10, denom = gu10 * gu10 + gv10 * gv10;
                                                    int sidx10 = sidx[vi10];
                                                    int root10 = sidx10 >= 0 ? sroot[sidx10] : -1;
                                                    int tfac10;
                                                    if (denom < 1e-30) continue;
                                                    if (sidx10 >= 0 && rpin[root10]) continue;
                                                    if (sidx10 < 0 && ispin[vi10]) continue;
                                                    tstar10 = -a0_10 / denom;
                                                    if (!(tstar10 > 0.0)) continue;
                                                    for (tfac10 = 0; tfac10 < 4; ++tfac10) {
                                                        double t10 = tfac10 == 0 ? 1.2 * tstar10 : 0.6 * tstar10;
                                                        double mx10 = t10 * gu10, my10 = t10 * gv10;
                                                        if (tfac10 >= 2) {
                                                            double cdu = 0.0, cdv = 0.0;
                                                            size_t tj10;
                                                            for (tj10 = voff2[vi10]; tj10 < voff2[vi10] + vcnt2[vi10]; ++tj10) {
                                                                uint32_t tt10 = vtf2[tj10];
                                                                uint32_t a10 = cut.indices[3 * (size_t)tt10], b10 = cut.indices[3 * (size_t)tt10 + 1], c10 = cut.indices[3 * (size_t)tt10 + 2];
                                                                cdu += (wx[a10] + wx[b10] + wx[c10]) / 3.0 - wx[vi10];
                                                                cdv += (wy[a10] + wy[b10] + wy[c10]) / 3.0 - wy[vi10];
                                                            }
                                                            if (vcnt2[vi10] > 0) { cdu /= (double)vcnt2[vi10]; cdv /= (double)vcnt2[vi10]; }
                                                            mx10 = (tfac10 == 2 ? 0.5 : 1.0) * cdu;
                                                            my10 = (tfac10 == 2 ? 0.5 : 1.0) * cdv;
                                                            if (fabs(mx10) + fabs(my10) < 1e-12) continue;
                                                        }
                                                        int before10 = 0, after10 = 0;
                                                        double saved_x = 0.0, saved_y = 0.0, saved_rx = 0.0, saved_ry = 0.0;
                                                        uint32_t affv[512];
                                                        size_t naff = 0, sj;
                                                        ++stamp9;
                                                        if (sidx10 >= 0) {
                                                            size_t ms;
                                                            for (ms = 0; ms < nsvert; ++ms)
                                                                if (sroot[ms] == root10 && naff < 512) affv[naff++] = sverts[ms];
                                                        } else {
                                                            affv[naff++] = vi10;
                                                        }
                                                        for (sj = 0; sj < naff; ++sj) {
                                                            size_t tj;
                                                            for (tj = voff2[affv[sj]]; tj < voff2[affv[sj]] + vcnt2[affv[sj]]; ++tj) {
                                                                uint32_t tt = vtf2[tj];
                                                                uint32_t aa, bb, cc;
                                                                if (tstamp[tt] == stamp9) continue;
                                                                tstamp[tt] = stamp9;
                                                                aa = cut.indices[3 * (size_t)tt]; bb = cut.indices[3 * (size_t)tt + 1]; cc = cut.indices[3 * (size_t)tt + 2];
                                                                if ((wx[bb] - wx[aa]) * (wy[cc] - wy[aa]) - (wx[cc] - wx[aa]) * (wy[bb] - wy[aa]) < 0.0) ++before10;
                                                            }
                                                        }
                                                        if (sidx10 >= 0) {
                                                            double drx = mx10, dry = my10;
                                                            int mm10 = storoot[sidx10].m;
                                                            saved_rx = repx[root10]; saved_ry = repy[root10];
                                                            fq_rot_vec((4 - mm10) & 3, &drx, &dry);
                                                            repx[root10] += drx;
                                                            repy[root10] += dry;
                                                            {
                                                                size_t ms;
                                                                for (ms = 0; ms < nsvert; ++ms) {
                                                                    if (sroot[ms] != root10) continue;
                                                                    fq_xf_apply(storoot[ms], repx[root10], repy[root10],
                                                                                &wx[sverts[ms]], &wy[sverts[ms]]);
                                                                }
                                                            }
                                                        } else {
                                                            saved_x = wx[vi10]; saved_y = wy[vi10];
                                                            wx[vi10] += mx10;
                                                            wy[vi10] += my10;
                                                        }
                                                        ++stamp9;
                                                        for (sj = 0; sj < naff; ++sj) {
                                                            size_t tj;
                                                            for (tj = voff2[affv[sj]]; tj < voff2[affv[sj]] + vcnt2[affv[sj]]; ++tj) {
                                                                uint32_t tt = vtf2[tj];
                                                                uint32_t aa, bb, cc;
                                                                if (tstamp[tt] == stamp9) continue;
                                                                tstamp[tt] = stamp9;
                                                                aa = cut.indices[3 * (size_t)tt]; bb = cut.indices[3 * (size_t)tt + 1]; cc = cut.indices[3 * (size_t)tt + 2];
                                                                if ((wx[bb] - wx[aa]) * (wy[cc] - wy[aa]) - (wx[cc] - wx[aa]) * (wy[bb] - wy[aa]) < 0.0) ++after10;
                                                            }
                                                        }
                                                        if (after10 < before10) {
                                                            any_move = 1;
                                                            break;
                                                        }
                                                        if (sidx10 >= 0) {
                                                            size_t ms;
                                                            repx[root10] = saved_rx;
                                                            repy[root10] = saved_ry;
                                                            for (ms = 0; ms < nsvert; ++ms) {
                                                                if (sroot[ms] != root10) continue;
                                                                fq_xf_apply(storoot[ms], repx[root10], repy[root10],
                                                                            &wx[sverts[ms]], &wy[sverts[ms]]);
                                                            }
                                                        } else {
                                                            wx[vi10] = saved_x;
                                                            wy[vi10] = saved_y;
                                                        }
                                                    }
                                                }
                                            }
                                            if (!any_move) {
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: reduced repair stuck pass=%d flips=%zu\n", pass9, nflips);
                                                break;
                                            }
                                        }
                                        {
                                            size_t nf2 = 0, tf11;
                                            for (tf11 = 0; tf11 < cut.triangle_count; ++tf11) {
                                                uint32_t a10 = cut.indices[3 * tf11], b10 = cut.indices[3 * tf11 + 1], c10 = cut.indices[3 * tf11 + 2];
                                                if ((wx[b10] - wx[a10]) * (wy[c10] - wy[a10]) - (wx[c10] - wx[a10]) * (wy[b10] - wy[a10]) < 0.0) ++nf2;
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: reduced repair flips=%zu\n", nf2);
                                        }
                                    }
                                    free(vcnt2); free(voff2); free(vtf2); free(tstamp);
                                }
                                /* P4 coordinated repair: pair-of-variables moves on flipped tris */
                                {
                                    uint32_t *vcnt3 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                    uint32_t *voff3 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                    uint32_t *vtf3 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                    int *tstamp3 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                    int stamp13 = 0;
                                    if (vcnt3 && voff3 && vtf3 && tstamp3) {
                                        size_t tf13;
                                        int pass13;
                                        for (tf13 = 0; tf13 < cut.triangle_count; ++tf13)
                                            for (si2 = 0; si2 < 3; ++si2) vcnt3[cut.indices[3 * tf13 + si2]]++;
                                        voff3[0] = 0;
                                        for (si2 = 0; si2 < V; ++si2) voff3[si2 + 1] = voff3[si2] + vcnt3[si2];
                                        memset(vcnt3, 0, V * sizeof(uint32_t));
                                        for (tf13 = 0; tf13 < cut.triangle_count; ++tf13)
                                            for (si2 = 0; si2 < 3; ++si2) {
                                                uint32_t vtx = cut.indices[3 * tf13 + si2];
                                                vtf3[voff3[vtx] + vcnt3[vtx]++] = (uint32_t)tf13;
                                            }
                                        for (pass13 = 0; pass13 < 60; ++pass13) {
                                            size_t nflips = 0, tf14;
                                            int any_move = 0;
                                            for (tf14 = 0; tf14 < cut.triangle_count; ++tf14) {
                                                uint32_t a14 = cut.indices[3 * tf14], b14 = cut.indices[3 * tf14 + 1], c14 = cut.indices[3 * tf14 + 2];
                                                if ((wx[b14] - wx[a14]) * (wy[c14] - wy[a14]) - (wx[c14] - wx[a14]) * (wy[b14] - wy[a14]) < 0.0) ++nflips;
                                            }
                                            if (nflips == 0) break;
                                            for (tf14 = 0; tf14 < cut.triangle_count && !any_move; ++tf14) {
                                                uint32_t idx14[3];
                                                double a0_14;
                                                int k1_14, k2_14;
                                                idx14[0] = cut.indices[3 * tf14];
                                                idx14[1] = cut.indices[3 * tf14 + 1];
                                                idx14[2] = cut.indices[3 * tf14 + 2];
                                                a0_14 = (wx[idx14[1]] - wx[idx14[0]]) * (wy[idx14[2]] - wy[idx14[0]]) -
                                                        (wx[idx14[2]] - wx[idx14[0]]) * (wy[idx14[1]] - wy[idx14[0]]);
                                                if (a0_14 >= 0.0) continue;
                                                for (k2_14 = 1; k2_14 < 3 && !any_move; ++k2_14) {
                                                    for (k1_14 = 0; k1_14 < k2_14 && !any_move; ++k1_14) {
                                                        uint32_t vids14[2];
                                                        int sidxs14[2];
                                                        int roots14[2];
                                                        double gus14[2] = {0.0, 0.0}, gvs14[2] = {0.0, 0.0}, tstars14[2] = {0.0, 0.0};
                                                        int ok14 = 1, cc14;
                                                        vids14[0] = idx14[k1_14];
                                                        vids14[1] = idx14[k2_14];
                                                        for (cc14 = 0; cc14 < 2; ++cc14) {
                                                            uint32_t vi14 = vids14[cc14];
                                                            uint32_t va14 = idx14[(cc14 == 0 ? k1_14 : k2_14 + 1) % 3];
                                                            uint32_t vb14 = idx14[(cc14 == 0 ? k1_14 : k2_14 + 2) % 3];
                                                            double denom14;
                                                            (void)va14; (void)vb14;
                                                            va14 = idx14[((cc14 == 0 ? k1_14 : k2_14) + 1) % 3];
                                                            vb14 = idx14[((cc14 == 0 ? k1_14 : k2_14) + 2) % 3];
                                                            gus14[cc14] = wy[va14] - wy[vb14];
                                                            gvs14[cc14] = wx[vb14] - wx[va14];
                                                            denom14 = gus14[cc14] * gus14[cc14] + gvs14[cc14] * gvs14[cc14];
                                                            sidxs14[cc14] = sidx[vi14];
                                                            roots14[cc14] = sidxs14[cc14] >= 0 ? sroot[sidxs14[cc14]] : -1;
                                                            if (denom14 < 1e-30) ok14 = 0;
                                                            else tstars14[cc14] = -a0_14 / denom14;
                                                            if (sidxs14[cc14] >= 0 && rpin[roots14[cc14]]) ok14 = 0;
                                                            if (sidxs14[cc14] < 0 && ispin[vi14]) ok14 = 0;
                                                            if (!(tstars14[cc14] > 0.0)) ok14 = 0;
                                                        }
                                                        if (roots14[0] >= 0 && roots14[0] == roots14[1]) continue;
                                                        if (!ok14) continue;
                                                        {
                                                            static const double scales14[3] = {1.2, 2.5, 4.0};
                                                            int sc14;
                                                            for (sc14 = 0; sc14 < 3 && !any_move; ++sc14) {
                                                                double scale14 = scales14[sc14];
                                                                uint32_t affv14[1024];
                                                                double savx14[1024], savy14[1024];
                                                                size_t naff14 = 0, sj14;
                                                                int before14 = 0, after14 = 0;
                                                                double saved_rep14[2][2];
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    if (sidxs14[cc14] >= 0) {
                                                                        size_t ms14;
                                                                        for (ms14 = 0; ms14 < nsvert; ++ms14)
                                                                            if (sroot[ms14] == roots14[cc14] && naff14 < 1024) affv14[naff14++] = sverts[ms14];
                                                                    } else if (naff14 < 1024) affv14[naff14++] = vids14[cc14];
                                                                }
                                                                for (sj14 = 0; sj14 < naff14; ++sj14) { savx14[sj14] = wx[affv14[sj14]]; savy14[sj14] = wy[affv14[sj14]]; }
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    saved_rep14[cc14][0] = roots14[cc14] >= 0 ? repx[roots14[cc14]] : 0.0;
                                                                    saved_rep14[cc14][1] = roots14[cc14] >= 0 ? repy[roots14[cc14]] : 0.0;
                                                                }
                                                                ++stamp13;
                                                                for (sj14 = 0; sj14 < naff14; ++sj14) {
                                                                    size_t tj14;
                                                                    for (tj14 = voff3[affv14[sj14]]; tj14 < voff3[affv14[sj14]] + vcnt3[affv14[sj14]]; ++tj14) {
                                                                        uint32_t tt14 = vtf3[tj14];
                                                                        uint32_t aa14, bb14, cc14v;
                                                                        if (tstamp3[tt14] == stamp13) continue;
                                                                        tstamp3[tt14] = stamp13;
                                                                        aa14 = cut.indices[3 * (size_t)tt14]; bb14 = cut.indices[3 * (size_t)tt14 + 1]; cc14v = cut.indices[3 * (size_t)tt14 + 2];
                                                                        if ((wx[bb14] - wx[aa14]) * (wy[cc14v] - wy[aa14]) - (wx[cc14v] - wx[aa14]) * (wy[bb14] - wy[aa14]) < 0.0) ++before14;
                                                                    }
                                                                }
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    double mx14 = scale14 * tstars14[cc14] * gus14[cc14];
                                                                    double my14 = scale14 * tstars14[cc14] * gvs14[cc14];
                                                                    if (sidxs14[cc14] >= 0) {
                                                                        double drx14 = mx14, dry14 = my14;
                                                                        int mm14 = storoot[sidxs14[cc14]].m;
                                                                        fq_rot_vec((4 - mm14) & 3, &drx14, &dry14);
                                                                        repx[roots14[cc14]] += drx14;
                                                                        repy[roots14[cc14]] += dry14;
                                                                    } else {
                                                                        wx[vids14[cc14]] += mx14;
                                                                        wy[vids14[cc14]] += my14;
                                                                    }
                                                                }
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    if (sidxs14[cc14] < 0) continue;
                                                                    {
                                                                        size_t ms14;
                                                                        for (ms14 = 0; ms14 < nsvert; ++ms14) {
                                                                            if (sroot[ms14] != roots14[cc14]) continue;
                                                                            fq_xf_apply(storoot[ms14], repx[roots14[cc14]], repy[roots14[cc14]],
                                                                                        &wx[sverts[ms14]], &wy[sverts[ms14]]);
                                                                        }
                                                                    }
                                                                }
                                                                ++stamp13;
                                                                for (sj14 = 0; sj14 < naff14; ++sj14) {
                                                                    size_t tj14;
                                                                    for (tj14 = voff3[affv14[sj14]]; tj14 < voff3[affv14[sj14]] + vcnt3[affv14[sj14]]; ++tj14) {
                                                                        uint32_t tt14 = vtf3[tj14];
                                                                        uint32_t aa14, bb14, cc14v;
                                                                        if (tstamp3[tt14] == stamp13) continue;
                                                                        tstamp3[tt14] = stamp13;
                                                                        aa14 = cut.indices[3 * (size_t)tt14]; bb14 = cut.indices[3 * (size_t)tt14 + 1]; cc14v = cut.indices[3 * (size_t)tt14 + 2];
                                                                        if ((wx[bb14] - wx[aa14]) * (wy[cc14v] - wy[aa14]) - (wx[cc14v] - wx[aa14]) * (wy[bb14] - wy[aa14]) < 0.0) ++after14;
                                                                    }
                                                                }
                                                                if (after14 < before14) {
                                                                    any_move = 1;
                                                                } else {
                                                                    for (sj14 = 0; sj14 < naff14; ++sj14) {
 wx[affv14[sj14]] = savx14[sj14]; wy[affv14[sj14]] = savy14[sj14];
                                                                    }
                                                                    for (cc14 = 0; cc14 < 2; ++cc14)
                                                                        if (roots14[cc14] >= 0) {
                                                                            repx[roots14[cc14]] = saved_rep14[cc14][0];
                                                                            repy[roots14[cc14]] = saved_rep14[cc14][1];
                                                                        }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                            if (!any_move) {
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: coordinated repair stuck pass=%d flips=%zu\n", pass13, nflips);
                                                break;
                                            }
                                        }
                                        {
                                            size_t nf3 = 0, tf15;
                                            for (tf15 = 0; tf15 < cut.triangle_count; ++tf15) {
                                                uint32_t a15 = cut.indices[3 * tf15], b15 = cut.indices[3 * tf15 + 1], c15 = cut.indices[3 * tf15 + 2];
                                                if ((wx[b15] - wx[a15]) * (wy[c15] - wy[a15]) - (wx[c15] - wx[a15]) * (wy[b15] - wy[a15]) < 0.0) ++nf3;
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: coordinated repair flips=%zu\n", nf3);
                                            if (getenv("FQ_DEBUG")) {
                                                size_t shown15 = 0, tf15b;
                                                for (tf15b = 0; tf15b < cut.triangle_count && shown15 < 10; ++tf15b) {
                                                    uint32_t a15 = cut.indices[3 * tf15b], b15 = cut.indices[3 * tf15b + 1], c15 = cut.indices[3 * tf15b + 2];
                                                    if ((wx[b15] - wx[a15]) * (wy[c15] - wy[a15]) - (wx[c15] - wx[a15]) * (wy[b15] - wy[a15]) < 0.0) {
                                                        int kk15;
                                                        fprintf(stderr, "fq: stuck tri=%zu", tf15b);
                                                        for (kk15 = 0; kk15 < 3; ++kk15) {
                                                            uint32_t vv15 = cut.indices[3 * tf15b + (size_t)kk15];
                                                            if (sidx[vv15] >= 0)
                                                                fprintf(stderr, " seam(root=%d,pin=%d)", sroot[sidx[vv15]], rpin[sroot[sidx[vv15]]] ? 1 : 0);
                                                            else
                                                                fprintf(stderr, " int(pin=%d)", ispin[vv15] ? 1 : 0);
                                                        }
                                                        fprintf(stderr, "\n");
                                                        ++shown15;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    free(vcnt3); free(voff3); free(vtf3); free(tstamp3);
                                }
                                /* Projected genus-2 inputs can restart with a new
                                 * metric. Bound the search on each folded map. */
                                const int can_retry_metric = gate_p5 && chi0 == -2 &&
                                                             p->project_to_surface;
                                const int repair_rounds = can_retry_metric ? 1 : 10;
                                const size_t lattice_budget = can_retry_metric ? 4096 : 100000;
                                for (int round16 = 0; round16 < repair_rounds; ++round16) {
                                {
                                    size_t nfchk16 = 0, tfchk16;
                                    for (tfchk16 = 0; tfchk16 < cut.triangle_count; ++tfchk16) {
                                        uint32_t ac16 = cut.indices[3 * tfchk16], bc16 = cut.indices[3 * tfchk16 + 1], cc16 = cut.indices[3 * tfchk16 + 2];
                                        if ((wx[bc16] - wx[ac16]) * (wy[cc16] - wy[ac16]) - (wx[cc16] - wx[ac16]) * (wy[bc16] - wy[ac16]) < 0.0) ++nfchk16;
                                    }
                                    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: round16=%d flips=%zu\n", round16, nfchk16);
                                    if (nfchk16 == 0) break;
                                }
                                /* Stochastic escape for stuck folded pockets */
                                {
                                    size_t nf5 = 0, tf20;
                                    for (tf20 = 0; tf20 < cut.triangle_count; ++tf20) {
                                        uint32_t a20 = cut.indices[3 * tf20], b20 = cut.indices[3 * tf20 + 1], c20 = cut.indices[3 * tf20 + 2];
                                        if ((wx[b20] - wx[a20]) * (wy[c20] - wy[a20]) - (wx[c20] - wx[a20]) * (wy[b20] - wy[a20]) < 0.0) ++nf5;
                                    }
                                    if (nf5 > 0 && cut.triangle_count > 0) {
                                        uint32_t *vcnt4 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff4 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf4 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *tstamp4 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                        double *bwx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *bwy4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *brepx4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *brepy4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *odx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *ody4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *dispv4 = (double *)calloc(V ? V : 1, sizeof(double));
                                        fq_xform *rowfx70 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        fq_xform *rowreq70 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        int *rowroot70 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        double *defcur70 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        size_t *rowoff70 = (size_t *)calloc(nsvert + 1, sizeof(size_t));
                                        size_t *rowlist70 = (size_t *)malloc((np ? 2 * np : 1) * sizeof(size_t));
                                        uint32_t *fliplist4 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *flippos4 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                                        if (vcnt4 && voff4 && vtf4 && tstamp4 && bwx4 && bwy4 && brepx4 && brepy4 && fliplist4 && flippos4 && odx4 && ody4 && dispv4 && rowfx70 && rowreq70 && rowroot70 && defcur70 && rowoff70 && rowlist70) {
                                            size_t tf21;
                                            int stamp21 = 0;
                                            uint32_t rng21 = 2463534242u;
                                            size_t bestflips21 = nf5;
                                            double dispcur21 = 0.0;
                                            double bestR70 = 1e300;
                                            double Rtot70 = 0.0;
                                            size_t nrows70 = 0;
                                            size_t nfl4 = nf5;
                                            size_t since_best21 = 0;
                                            size_t curflips21 = nf5;
                                            int iter21;
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt4[cut.indices[3 * tf21 + si2]]++;
                                            voff4[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff4[si2 + 1] = voff4[si2] + vcnt4[si2];
                                            memset(vcnt4, 0, V * sizeof(uint32_t));
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf21 + si2];
                                                    vtf4[voff4[vtx] + vcnt4[vtx]++] = (uint32_t)tf21;
                                                }
                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; odx4[si2] = wx[si2]; ody4[si2] = wy[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                            {
                                                size_t tf24;
                                                nfl4 = 0;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) flippos4[tf24] = -1;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) {
                                                    uint32_t a24 = cut.indices[3 * tf24], b24 = cut.indices[3 * tf24 + 1], c24 = cut.indices[3 * tf24 + 2];
                                                    if ((wx[b24] - wx[a24]) * (wy[c24] - wy[a24]) - (wx[c24] - wx[a24]) * (wy[b24] - wy[a24]) < 0.0) {
                                                        flippos4[tf24] = (int)nfl4;
                                                        fliplist4[nfl4++] = (uint32_t)tf24;
                                                    }
                                                }
                                                curflips21 = nfl4;
                                            }
                                            {
                                                size_t ii70;
                                                int e70;
                                                fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                for (ii70 = 0; ii70 < np; ++ii70) {
                                                    for (e70 = 0; e70 < 2; ++e70) {
                                                        fq_xform fx70, fy70, req70;
                                                        int rx70, ry70;
                                                        double ax70, ay70, bx70, by70;
                                                        fq_dsu_constraint_xforms(pairs, sidx, ii70, e70, ptx, pty,
                                                                               parent, topar, &fx70, &fy70, &req70, &rx70, &ry70);
                                                        if (fx70.m == req70.m) continue;
                                                        rowfx70[nrows70] = fx70;
                                                        rowreq70[nrows70] = req70;
                                                        rowroot70[nrows70] = rx70;
                                                        fq_xf_apply(fx70, repx[rx70], repy[rx70], &ax70, &ay70);
                                                        fq_xf_apply(req70, repx[rx70], repy[rx70], &bx70, &by70);
                                                        defcur70[2 * nrows70] = ax70 - bx70;
                                                        defcur70[2 * nrows70 + 1] = ay70 - by70;
                                                        Rtot70 += hypot(ax70 - bx70, ay70 - by70);
                                                        ++nrows70;
                                                    }
                                                }
                                                {
                                                    size_t r70i;
                                                    size_t *rowfill70 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                    for (r70i = 0; r70i < nrows70; ++r70i) rowoff70[rowroot70[r70i] + 1]++;
                                                    for (r70i = 0; r70i < nsvert; ++r70i) rowoff70[r70i + 1] += rowoff70[r70i];
                                                    if (rowfill70) {
                                                        for (r70i = 0; r70i < nsvert; ++r70i) rowfill70[r70i] = rowoff70[r70i];
                                                        for (r70i = 0; r70i < nrows70; ++r70i)
                                                            rowlist70[rowfill70[rowroot70[r70i]]++] = r70i;
                                                        free(rowfill70);
                                                    }
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: joint rows=%zu Rtot=%.6g\n", nrows70, Rtot70);
                                            }
                                            for (iter21 = 0; iter21 < 200000 && curflips21 > 0; ++iter21) {
                                                if (++since_best21 > 3000 && curflips21 > bestflips21) {
                                                    for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                                    for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                                    curflips21 = bestflips21;
                                                    since_best21 = 0;
                                                    {
                                                        size_t tf25;
                                                        nfl4 = 0;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) flippos4[tf25] = -1;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) {
                                                            uint32_t a25 = cut.indices[3 * tf25], b25 = cut.indices[3 * tf25 + 1], c25 = cut.indices[3 * tf25 + 2];
                                                            if ((wx[b25] - wx[a25]) * (wy[c25] - wy[a25]) - (wx[c25] - wx[a25]) * (wy[b25] - wy[a25]) < 0.0) {
                                                                flippos4[tf25] = (int)nfl4;
                                                                fliplist4[nfl4++] = (uint32_t)tf25;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                        dispcur21 = 0.0;
                                                        for (tf25 = 0; tf25 < V; ++tf25) {
                                                            dispv4[tf25] = hypot(wx[tf25] - odx4[tf25], wy[tf25] - ody4[tf25]);
                                                            dispcur21 += dispv4[tf25];
                                                        }
                                                        Rtot70 = 0.0;
                                                        for (tf25 = 0; tf25 < nrows70; ++tf25) {
                                                            double ax70, ay70, bx70, by70;
                                                            int rr70 = rowroot70[tf25];
                                                            fq_xf_apply(rowfx70[tf25], repx[rr70], repy[rr70], &ax70, &ay70);
                                                            fq_xf_apply(rowreq70[tf25], repx[rr70], repy[rr70], &bx70, &by70);
                                                            defcur70[2 * tf25] = ax70 - bx70;
                                                            defcur70[2 * tf25 + 1] = ay70 - by70;
                                                            Rtot70 += hypot(ax70 - bx70, ay70 - by70);
                                                        }
                                                    }
                                                }
                                                size_t pick;
                                                uint32_t tf22;
                                                int corner22, sidx22, root22, isrep22;
                                                uint32_t vi22, va22, vb22;
                                                double a0_22, gu22, gv22, tstar22, denom22, scale22, mx22, my22;
                                                uint32_t affv22[512];
                                                uint32_t afftri22[512];
                                                size_t nafftri22 = 0;
                                                double savx22[512], savy22[512];
                                                size_t naff22 = 0, sj22;
                                                int before22 = 0, after22 = 0, accept22 = 0;
                                                double newdisp21 = 0.0;
                                                double maxdisp21 = 0.0;
                                                double saved_rx22 = 0.0, saved_ry22 = 0.0, saved_x22 = 0.0, saved_y22 = 0.0;
                                                if (nfl4 == 0) { curflips21 = 0; break; }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                pick = (size_t)((rng21 >> 16) % (uint32_t)nfl4);
                                                tf22 = fliplist4[pick];
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                corner22 = (int)((rng21 >> 16) % 3u);
                                                vi22 = cut.indices[3 * (size_t)tf22 + (size_t)corner22];
                                                va22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 1) % 3)];
                                                vb22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 2) % 3)];
                                                sidx22 = sidx[vi22];
                                                root22 = sidx22 >= 0 ? sroot[sidx22] : -1;
                                                isrep22 = sidx22 >= 0;
                                                if (isrep22 && rpin[root22] && !(cone_rep && cone_rep[root22]) && !(pin_kind && pin_kind[root22] == 1)) continue;
                                                if (!isrep22 && ispin[vi22]) continue;
                                                a0_22 = (wx[cut.indices[3 * (size_t)tf22 + 1]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 2]] - wy[cut.indices[3 * (size_t)tf22]]) -
                                                        (wx[cut.indices[3 * (size_t)tf22 + 2]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 1]] - wy[cut.indices[3 * (size_t)tf22]]);
                                                gu22 = wy[va22] - wy[vb22];
                                                gv22 = wx[vb22] - wx[va22];
                                                denom22 = gu22 * gu22 + gv22 * gv22;
                                                if (denom22 < 1e-30 || !(a0_22 < 0.0)) continue;
                                                tstar22 = -a0_22 / denom22;
                                                if (!(tstar22 > 0.0)) continue;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                scale22 = 0.3 + 2.7 * (double)((rng21 >> 16) & 1023u) / 1023.0;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                if (((rng21 >> 16) & 3u) == 0) {
                                                    double ang22 = 6.283185307179586 * (double)((rng21 >> 8) & 1023u) / 1024.0;
                                                    double mag22 = scale22 * tstar22 * sqrt(denom22);
                                                    mx22 = mag22 * cos(ang22);
                                                    my22 = mag22 * sin(ang22);
                                                } else {
                                                    mx22 = scale22 * tstar22 * gu22;
                                                    my22 = scale22 * tstar22 * gv22;
                                                }
                                                {
                                                    double mag22c = hypot(mx22, my22);
                                                    if (mag22c > 4.0) { mx22 *= 4.0 / mag22c; my22 *= 4.0 / mag22c; }
                                                }
                                                if (isrep22) {
                                                    size_t ms22;
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22)
                                                        if (sroot[ms22] == root22 && naff22 < 512) affv22[naff22++] = sverts[ms22];
                                                } else affv22[naff22++] = vi22;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) { savx22[sj22] = wx[affv22[sj22]]; savy22[sj22] = wy[affv22[sj22]]; }
                                                if (isrep22) { saved_rx22 = repx[root22]; saved_ry22 = repy[root22]; }
                                                else { saved_x22 = wx[vi22]; saved_y22 = wy[vi22]; }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if (nafftri22 < 512) afftri22[nafftri22++] = tt22;
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++before22;
                                                    }
                                                }
                                                if (isrep22) {
                                                    double drx22 = mx22, dry22 = my22;
                                                    int mm22 = storoot[sidx22].m;
                                                    size_t ms22;
                                                    fq_rot_vec((4 - mm22) & 3, &drx22, &dry22);
                                                    repx[root22] += drx22;
                                                    repy[root22] += dry22;
                                                    if (cone_rep && cone_rep[root22]) {
                                                        repx[root22] = floor(repx[root22] + 0.5);
                                                        repy[root22] = floor(repy[root22] + 0.5);
                                                    }
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22) {
                                                        if (sroot[ms22] != root22) continue;
                                                        fq_xf_apply(storoot[ms22], repx[root22], repy[root22],
                                                                    &wx[sverts[ms22]], &wy[sverts[ms22]]);
                                                    }
                                                } else {
                                                    wx[vi22] += mx22;
                                                    wy[vi22] += my22;
                                                }
                                                newdisp21 = dispcur21;
                                                maxdisp21 = 0.0;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    double nd22 = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    newdisp21 += nd22 - dispv4[affv22[sj22]];
                                                    if (nd22 > maxdisp21) maxdisp21 = nd22;
                                                }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++after22;
                                                    }
                                                }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                {
                                                    double rbefore70 = 0.0, rafter70 = 0.0;
                                                    double sc_before70, sc_after70;
                                                    if (isrep22 && rowoff70 && rowlist70) {
                                                        size_t r70i;
                                                        for (r70i = rowoff70[root22]; r70i < rowoff70[root22 + 1]; ++r70i) {
                                                            size_t row70 = rowlist70[r70i];
                                                            double ax70, ay70, bx70, by70;
                                                            rbefore70 += hypot(defcur70[2 * row70], defcur70[2 * row70 + 1]);
                                                            fq_xf_apply(rowfx70[row70], repx[root22], repy[root22], &ax70, &ay70);
                                                            fq_xf_apply(rowreq70[row70], repx[root22], repy[root22], &bx70, &by70);
                                                            rafter70 += hypot(ax70 - bx70, ay70 - by70);
                                                        }
                                                    }
                                                    {
                                                        double w70 = 1.0 + (double)iter21 / 500.0;
                                                        if (w70 > 60.0) w70 = 60.0;
                                                        sc_before70 = (double)before22 * 10.0 + w70 * rbefore70;
                                                        sc_after70 = (double)after22 * 10.0 + w70 * rafter70;
                                                    }
                                                    if (sc_after70 < sc_before70 - 1e-12) {
                                                        if ((newdisp21 <= 4000.0 && maxdisp21 <= 20.0) || (after22 == 0 && newdisp21 <= 12000.0 && maxdisp21 <= 24.0)) accept22 = 1;
                                                    } else if (fabs(sc_after70 - sc_before70) <= 1e-12 && ((rng21 >> 16) & 1u) && newdisp21 <= 3500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                    else if (sc_after70 > sc_before70 && sc_after70 - sc_before70 <= 80.0 && ((rng21 >> 16) & 3u) == 0 && newdisp21 <= 2500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                    if (accept22 && isrep22 && rowoff70 && rowlist70) {
                                                        size_t r70i;
                                                        for (r70i = rowoff70[root22]; r70i < rowoff70[root22 + 1]; ++r70i) {
                                                            size_t row70 = rowlist70[r70i];
                                                            double ax70, ay70, bx70, by70;
                                                            fq_xf_apply(rowfx70[row70], repx[root22], repy[root22], &ax70, &ay70);
                                                            fq_xf_apply(rowreq70[row70], repx[root22], repy[root22], &bx70, &by70);
                                                            defcur70[2 * row70] = ax70 - bx70;
                                                            defcur70[2 * row70 + 1] = ay70 - by70;
                                                        }
                                                        Rtot70 += rafter70 - rbefore70;
                                                    }
                                                }
                                                if (accept22) {
                                                    curflips21 = curflips21 - (size_t)before22 + (size_t)after22;
                                                    dispcur21 = newdisp21;
                                                    for (sj22 = 0; sj22 < naff22; ++sj22)
                                                        dispv4[affv22[sj22]] = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    {
                                                        size_t at22;
                                                        for (at22 = 0; at22 < nafftri22; ++at22) {
                                                            uint32_t tt22 = afftri22[at22];
                                                            uint32_t aa22 = cut.indices[3 * (size_t)tt22], bb22 = cut.indices[3 * (size_t)tt22 + 1], cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                            int isf22 = (wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0;
                                                            if (isf22 && flippos4[tt22] < 0) {
                                                                flippos4[tt22] = (int)nfl4;
                                                                fliplist4[nfl4++] = tt22;
                                                            } else if (!isf22 && flippos4[tt22] >= 0) {
                                                                int pp22 = flippos4[tt22];
                                                                uint32_t last22 = fliplist4[nfl4 - 1];
                                                                fliplist4[pp22] = last22;
                                                                flippos4[last22] = pp22;
                                                                flippos4[tt22] = -1;
                                                                --nfl4;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                    }
                                                    if (curflips21 <= bestflips21) {
                                                        if (curflips21 < bestflips21 || Rtot70 < bestR70) {
                                                            bestflips21 = curflips21;
                                                            bestR70 = Rtot70;
                                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; }
                                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                                            since_best21 = 0;
                                                        }
                                                    }
                                                } else {
                                                    for (sj22 = 0; sj22 < naff22; ++sj22) { wx[affv22[sj22]] = savx22[sj22]; wy[affv22[sj22]] = savy22[sj22]; }
                                                    if (isrep22) { repx[root22] = saved_rx22; repy[root22] = saved_ry22; }
                                                    else { wx[vi22] = saved_x22; wy[vi22] = saved_y22; }
                                                }
                                            }
                                            for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                            if (tgt_repx && tgt_repy) {
                                                size_t ti81;
                                                for (ti81 = 0; ti81 < nsvert; ++ti81) { tgt_repx[ti81] = repx[ti81]; tgt_repy[ti81] = repy[ti81]; }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: stochastic repair flips=%zu (from %zu)\n", bestflips21, nf5);
                                        }
                                        free(vcnt4); free(voff4); free(vtf4); free(tstamp4);
                                        free(bwx4); free(bwy4); free(brepx4); free(brepy4); free(fliplist4); free(flippos4); free(odx4); free(ody4); free(dispv4);
                                        free(rowfx70); free(rowreq70); free(rowroot70); free(defcur70); free(rowoff70); free(rowlist70);
                                    }
                                }
                                /* Pocket-cluster coordinated moves */
                                {
                                    size_t nf6 = 0, tf24;
                                    for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) {
                                        uint32_t a24 = cut.indices[3 * tf24], b24 = cut.indices[3 * tf24 + 1], c24 = cut.indices[3 * tf24 + 2];
                                        if ((wx[b24] - wx[a24]) * (wy[c24] - wy[a24]) - (wx[c24] - wx[a24]) * (wy[b24] - wy[a24]) < 0.0) ++nf6;
                                    }
                                    if (nf6 > 0) {
                                        double *dirvx = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *dirvy = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *dirrx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *dirry = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        uint8_t *invv = (uint8_t *)calloc(V ? V : 1, 1);
                                        uint8_t *invr = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                        if (dirvx && dirvy && dirrx && dirry && invv && invr) {
                                            int pass24;
                                            for (pass24 = 0; pass24 < 40 && nf6 > 0; ++pass24) {
                                                uint32_t ftri24[4096];
                                                size_t ntf24 = 0, tf25;
                                                int any24 = 0;
                                                memset(dirvx, 0, V * sizeof(double));
                                                memset(dirvy, 0, V * sizeof(double));
                                                memset(dirrx, 0, nsvert * sizeof(double));
                                                memset(dirry, 0, nsvert * sizeof(double));
                                                memset(invv, 0, V);
                                                memset(invr, 0, nsvert);
                                                for (tf25 = 0; tf25 < cut.triangle_count && ntf24 < 4096; ++tf25) {
                                                    uint32_t idx25[3];
                                                    double a0_25;
                                                    int k25;
                                                    idx25[0] = cut.indices[3 * tf25];
                                                    idx25[1] = cut.indices[3 * tf25 + 1];
                                                    idx25[2] = cut.indices[3 * tf25 + 2];
                                                    a0_25 = (wx[idx25[1]] - wx[idx25[0]]) * (wy[idx25[2]] - wy[idx25[0]]) -
                                                            (wx[idx25[2]] - wx[idx25[0]]) * (wy[idx25[1]] - wy[idx25[0]]);
                                                    if (a0_25 >= 0.0) continue;
                                                    ftri24[ntf24++] = (uint32_t)tf25;
                                                    for (k25 = 0; k25 < 3; ++k25) {
                                                        uint32_t vi25 = idx25[k25];
                                                        uint32_t va25 = idx25[(k25 + 1) % 3], vb25 = idx25[(k25 + 2) % 3];
                                                        double gu25 = wy[va25] - wy[vb25];
                                                        double gv25 = wx[vb25] - wx[va25];
                                                        int si25 = sidx[vi25];
                                                        if (si25 >= 0) {
                                                            int rr25 = sroot[si25];
                                                            double tx25 = gu25, ty25 = gv25;
                                                            if (rpin[rr25] && !(cone_rep && cone_rep[rr25])) continue;
                                                            fq_rot_vec((4 - storoot[si25].m) & 3, &tx25, &ty25);
                                                            dirrx[rr25] += tx25;
                                                            dirry[rr25] += ty25;
                                                            invr[rr25] = 1;
                                                        } else if (!ispin[vi25]) {
                                                            dirvx[vi25] += gu25;
                                                            dirvy[vi25] += gv25;
                                                            invv[vi25] = 1;
                                                        }
                                                    }
                                                }
                                                (void)ftri24;
                                                if (ntf24 == 0) break;
                                                {
                                                    static const double scales24[5] = {0.25, 0.5, 1.0, 2.0, 4.0};
                                                    int sc24;
                                                    uint32_t affp24[4096];
                                                    double savx24[4096], savy24[4096];
                                                    size_t naff24 = 0, si24;
                                                    double saved_repx24[512], saved_repy24[512];
                                                    int saved_roots24[512];
                                                    size_t nsv24 = 0;
                                                    for (si24 = 0; si24 < nsvert; ++si24) {
                                                        if (!invr[si24]) continue;
                                                        if (nsv24 < 512) {
                                                            saved_roots24[nsv24] = (int)si24;
                                                            saved_repx24[nsv24] = repx[si24];
                                                            saved_repy24[nsv24] = repy[si24];
                                                            ++nsv24;
                                                        }
                                                        {
                                                            size_t ms24;
                                                            for (ms24 = 0; ms24 < nsvert; ++ms24)
                                                                if (sroot[ms24] == (int)si24 && naff24 < 4096) affp24[naff24++] = sverts[ms24];
                                                        }
                                                    }
                                                    for (si24 = 0; si24 < V; ++si24)
                                                        if (invv[si24] && naff24 < 4096) affp24[naff24++] = (uint32_t)si24;
                                                    for (si24 = 0; si24 < naff24; ++si24) { savx24[si24] = wx[affp24[si24]]; savy24[si24] = wy[affp24[si24]]; }
                                                    for (sc24 = 0; sc24 < 5 && !any24; ++sc24) {
                                                        double scale24 = scales24[sc24];
                                                        size_t nf_new = 0, tf26, sj24;
                                                        for (si24 = 0; si24 < nsvert; ++si24) {
                                                            double mx24, my24, mag24;
                                                            if (!invr[si24]) continue;
                                                            mx24 = scale24 * dirrx[si24];
                                                            my24 = scale24 * dirry[si24];
                                                            mag24 = hypot(mx24, my24);
                                                            if (mag24 > 6.0) { mx24 *= 6.0 / mag24; my24 *= 6.0 / mag24; }
                                                            repx[si24] += mx24;
                                                            repy[si24] += my24;
                                                        }
                                                        for (si24 = 0; si24 < V; ++si24) {
                                                            double mx24, my24, mag24;
                                                            if (!invv[si24]) continue;
                                                            mx24 = scale24 * dirvx[si24];
                                                            my24 = scale24 * dirvy[si24];
                                                            mag24 = hypot(mx24, my24);
                                                            if (mag24 > 6.0) { mx24 *= 6.0 / mag24; my24 *= 6.0 / mag24; }
                                                            wx[si24] += mx24;
                                                            wy[si24] += my24;
                                                        }
                                                        for (si24 = 0; si24 < nsv24; ++si24) {
                                                            size_t ms24;
                                                            int rr24 = saved_roots24[si24];
                                                            for (ms24 = 0; ms24 < nsvert; ++ms24) {
                                                                if (sroot[ms24] != rr24) continue;
                                                                fq_xf_apply(storoot[ms24], repx[rr24], repy[rr24],
                                                                            &wx[sverts[ms24]], &wy[sverts[ms24]]);
                                                            }
                                                        }
                                                        for (tf26 = 0; tf26 < cut.triangle_count; ++tf26) {
                                                            uint32_t a26 = cut.indices[3 * tf26], b26 = cut.indices[3 * tf26 + 1], c26 = cut.indices[3 * tf26 + 2];
                                                            if ((wx[b26] - wx[a26]) * (wy[c26] - wy[a26]) - (wx[c26] - wx[a26]) * (wy[b26] - wy[a26]) < 0.0) ++nf_new;
                                                        }
                                                        if (nf_new < nf6) {
                                                            nf6 = nf_new;
                                                            any24 = 1;
                                                        } else {
                                                            for (sj24 = 0; sj24 < naff24; ++sj24) { wx[affp24[sj24]] = savx24[sj24]; wy[affp24[sj24]] = savy24[sj24]; }
                                                            for (si24 = 0; si24 < nsv24; ++si24) {
                                                                repx[saved_roots24[si24]] = saved_repx24[si24];
                                                                repy[saved_roots24[si24]] = saved_repy24[si24];
                                                            }
                                                            /* restore copies of reverted reps */
                                                            for (si24 = 0; si24 < nsv24; ++si24) {
                                                                size_t ms24;
                                                                int rr24 = saved_roots24[si24];
                                                                for (ms24 = 0; ms24 < nsvert; ++ms24) {
                                                                    if (sroot[ms24] != rr24) continue;
                                                                    fq_xf_apply(storoot[ms24], repx[rr24], repy[rr24],
                                                                                &wx[sverts[ms24]], &wy[sverts[ms24]]);
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                                if (!any24) {
                                                    if (getenv("FQ_DEBUG"))
                                                        fprintf(stderr, "fq: pocket repair stuck pass=%d flips=%zu\n", pass24, nf6);
                                                    break;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: pocket repair flips=%zu\n", nf6);
                                        }
                                        free(dirvx); free(dirvy); free(dirrx); free(dirry);
                                        free(invv); free(invr);
                                    }
                                }
                                /* Pocket expansion: expand each chart cluster of the
                                 * flipped pocket around its own centroid (per-variable). */
                                {
                                    size_t nf7 = 0, tf30;
                                    for (tf30 = 0; tf30 < cut.triangle_count; ++tf30) {
                                        uint32_t a30 = cut.indices[3 * tf30], b30 = cut.indices[3 * tf30 + 1], c30 = cut.indices[3 * tf30 + 2];
                                        if ((wx[b30] - wx[a30]) * (wy[c30] - wy[a30]) - (wx[c30] - wx[a30]) * (wy[b30] - wy[a30]) < 0.0) ++nf7;
                                    }
                                    if (nf7 > 0) {
                                        double *vposx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *vposy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        int *vroot = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                        int *vrep_sidx = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                        uint8_t *vseen30 = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                        if (vposx && vposy && vroot && vrep_sidx && vseen30) {
                                            int pass30;
                                            for (pass30 = 0; pass30 < 30 && nf7 > 0; ++pass30) {
                                                size_t nvar30 = 0, tf31, si30;
                                                int any30 = 0;
                                                for (si30 = 0; si30 < nsvert; ++si30) vseen30[si30] = 0;
                                                for (tf31 = 0; tf31 < cut.triangle_count; ++tf31) {
                                                    uint32_t idx31[3];
                                                    double a0_31;
                                                    int k31;
                                                    idx31[0] = cut.indices[3 * tf31];
                                                    idx31[1] = cut.indices[3 * tf31 + 1];
                                                    idx31[2] = cut.indices[3 * tf31 + 2];
                                                    a0_31 = (wx[idx31[1]] - wx[idx31[0]]) * (wy[idx31[2]] - wy[idx31[0]]) -
                                                            (wx[idx31[2]] - wx[idx31[0]]) * (wy[idx31[1]] - wy[idx31[0]]);
                                                    if (a0_31 >= 0.0) continue;
                                                    for (k31 = 0; k31 < 3; ++k31) {
                                                        uint32_t vi31 = idx31[k31];
                                                        int si31 = sidx[vi31];
                                                        size_t slot31;
                                                        if (si31 >= 0) {
                                                            int rr31 = sroot[si31];
                                                            if (rpin[rr31] && !(cone_rep && cone_rep[rr31])) continue;
                                                            slot31 = (size_t)rr31;
                                                            if (vseen30[slot31]) continue;
                                                            vseen30[slot31] = 1;
                                                            vroot[nvar30] = rr31;
                                                            vrep_sidx[nvar30] = si31;
                                                            vposx[nvar30] = wx[vi31];
                                                            vposy[nvar30] = wy[vi31];
                                                            ++nvar30;
                                                        } else {
                                                            if (ispin[vi31]) continue;
                                                            slot31 = (size_t)vi31;
                                                            if (slot31 >= nsvert) continue;
                                                            if (vseen30[slot31]) continue;
                                                            vseen30[slot31] = 1;
                                                            vroot[nvar30] = -2 - (int)vi31;
                                                            vrep_sidx[nvar30] = -1;
                                                            vposx[nvar30] = wx[vi31];
                                                            vposy[nvar30] = wy[vi31];
                                                            ++nvar30;
                                                        }
                                                        if (nvar30 >= nsvert) break;
                                                    }
                                                    if (nvar30 >= nsvert) break;
                                                }
                                                if (nvar30 < 2) break;
                                                {
                                                    /* two-cluster split by representative positions */
                                                    double sax = vposx[0], say = vposy[0];
                                                    size_t ib30 = 0;
                                                    double bestd30 = -1.0;
                                                    double cax, cay, cbx, cby;
                                                    int rescales30[3];
                                                    int sc30;
                                                    static const double escales30[3] = {0.3, 0.7, 1.5};
                                                    for (si30 = 1; si30 < nvar30; ++si30) {
                                                        double dx30 = vposx[si30] - sax, dy30 = vposy[si30] - say;
                                                        double d30 = dx30 * dx30 + dy30 * dy30;
                                                        if (d30 > bestd30) { bestd30 = d30; ib30 = si30; }
                                                    }
                                                    cax = sax; cay = say;
                                                    cbx = vposx[ib30]; cby = vposy[ib30];
                                                    {
                                                        int it30, rep30;
                                                        for (it30 = 0; it30 < 3; ++it30) {
                                                            double sax2 = 0.0, say2 = 0.0, sbx2 = 0.0, sby2 = 0.0;
                                                            int na30 = 0, nb30 = 0;
                                                            for (rep30 = 0; rep30 < (int)nvar30; ++rep30) {
                                                                double da30 = (vposx[rep30] - cax) * (vposx[rep30] - cax) + (vposy[rep30] - cay) * (vposy[rep30] - cay);
                                                                double db30 = (vposx[rep30] - cbx) * (vposx[rep30] - cbx) + (vposy[rep30] - cby) * (vposy[rep30] - cby);
                                                                if (da30 <= db30) { sax2 += vposx[rep30]; say2 += vposy[rep30]; ++na30; }
                                                                else { sbx2 += vposx[rep30]; sby2 += vposy[rep30]; ++nb30; }
                                                            }
                                                            if (na30 > 0) { cax = sax2 / (double)na30; cay = say2 / (double)na30; }
                                                            if (nb30 > 0) { cbx = sbx2 / (double)nb30; cby = sby2 / (double)nb30; }
                                                        }
                                                    }
                                                    rescales30[0] = 0; rescales30[1] = 0; rescales30[2] = 0;
                                                    (void)rescales30;
                                                    for (sc30 = 0; sc30 < 3 && !any30; ++sc30) {
                                                        uint32_t affp30[4096];
                                                        double savx30[4096], savy30[4096];
                                                        size_t naff30 = 0, sj30;
                                                        double saved_repx30[512], saved_repy30[512];
                                                        int saved_roots30[512];
                                                        size_t nsv30 = 0;
                                                        double escale30 = escales30[sc30];
                                                        size_t nf_new30 = 0, tf32;
                                                        for (si30 = 0; si30 < nvar30; ++si30) {
                                                            int rr30 = vroot[si30];
                                                            double da30 = (vposx[si30] - cax) * (vposx[si30] - cax) + (vposy[si30] - cay) * (vposy[si30] - cay);
                                                            double db30 = (vposx[si30] - cbx) * (vposx[si30] - cbx) + (vposy[si30] - cby) * (vposy[si30] - cby);
                                                            double cenx30 = da30 <= db30 ? cax : cbx;
                                                            double ceny30 = da30 <= db30 ? cay : cby;
                                                            double mx30 = escale30 * (vposx[si30] - cenx30);
                                                            double my30 = escale30 * (vposy[si30] - ceny30);
                                                            double mag30 = hypot(mx30, my30);
                                                            if (mag30 > 6.0 && mag30 > 0.0) { mx30 *= 6.0 / mag30; my30 *= 6.0 / mag30; }
                                                            if (rr30 >= 0) {
                                                                double drx30 = mx30, dry30 = my30;
                                                                size_t ms30;
                                                                if (nsv30 < 512) {
                                                                    saved_roots30[nsv30] = rr30;
                                                                    saved_repx30[nsv30] = repx[rr30];
                                                                    saved_repy30[nsv30] = repy[rr30];
                                                                    ++nsv30;
                                                                }
                                                                fq_rot_vec((4 - storoot[vrep_sidx[si30]].m) & 3, &drx30, &dry30);
                                                                repx[rr30] += drx30;
                                                                repy[rr30] += dry30;
                                                                for (ms30 = 0; ms30 < nsvert; ++ms30)
                                                                    if (sroot[ms30] == rr30 && naff30 < 4096) affp30[naff30++] = sverts[ms30];
                                                            } else {
                                                                uint32_t vi30 = (uint32_t)(-2 - rr30);
                                                                wx[vi30] += mx30;
                                                                wy[vi30] += my30;
                                                                if (naff30 < 4096) affp30[naff30++] = vi30;
                                                            }
                                                            (void)sj30;
                                                        }
                                                        /* save/restore needs pre-move copies: capture before applying is required;
                                                         * copies were already moved for reps only via repx - recompute all vars' copies now,
                                                         * then if rejected restore reps and recompute again (wx interior saved below is post-move -
                                                         * handled by restoring interior from saved_snap arrays taken next pass via nsv/aff lists) */
                                                        for (si30 = 0; si30 < nsv30; ++si30) {
                                                            size_t ms30;
                                                            int rr30 = saved_roots30[si30];
                                                            for (ms30 = 0; ms30 < nsvert; ++ms30) {
                                                                if (sroot[ms30] != rr30) continue;
                                                                fq_xf_apply(storoot[ms30], repx[rr30], repy[rr30],
                                                                            &wx[sverts[ms30]], &wy[sverts[ms30]]);
                                                            }
                                                        }
                                                        for (tf32 = 0; tf32 < cut.triangle_count; ++tf32) {
                                                            uint32_t a32 = cut.indices[3 * tf32], b32 = cut.indices[3 * tf32 + 1], c32 = cut.indices[3 * tf32 + 2];
                                                            if ((wx[b32] - wx[a32]) * (wy[c32] - wy[a32]) - (wx[c32] - wx[a32]) * (wy[b32] - wy[a32]) < 0.0) ++nf_new30;
                                                        }
                                                        if (nf_new30 < nf7) {
                                                            nf7 = nf_new30;
                                                            any30 = 1;
                                                            (void)savx30; (void)savy30;
                                                        } else {
                                                            /* revert interior vars: recompute delta inverse is not stored; restore via saved reps + interior snapshot taken pre-move is unavailable,
                                                             * so revert by applying inverse expansion is inexact - instead snap interior from affp sav arrays if filled */
                                                            for (si30 = 0; si30 < nsv30; ++si30) {
                                                                size_t ms30;
                                                                int rr30 = saved_roots30[si30];
                                                                repx[rr30] = saved_repx30[si30];
                                                                repy[rr30] = saved_repy30[si30];
                                                                for (ms30 = 0; ms30 < nsvert; ++ms30) {
                                                                    if (sroot[ms30] != rr30) continue;
                                                                    fq_xf_apply(storoot[ms30], repx[rr30], repy[rr30],
                                                                                &wx[sverts[ms30]], &wy[sverts[ms30]]);
                                                                }
                                                            }
                                                            for (si30 = 0; si30 < nvar30; ++si30) {
                                                                int rr30 = vroot[si30];
                                                                double da30b, db30b, cenx30b, ceny30b, mx30b, my30b, mag30b;
                                                                uint32_t vi30;
                                                                if (rr30 >= 0) continue;
                                                                vi30 = (uint32_t)(-2 - rr30);
                                                                da30b = (vposx[si30] - cax) * (vposx[si30] - cax) + (vposy[si30] - cay) * (vposy[si30] - cay);
                                                                db30b = (vposx[si30] - cbx) * (vposx[si30] - cbx) + (vposy[si30] - cby) * (vposy[si30] - cby);
                                                                cenx30b = da30b <= db30b ? cax : cbx;
                                                                ceny30b = da30b <= db30b ? cay : cby;
                                                                mx30b = escale30 * (vposx[si30] - cenx30b);
                                                                my30b = escale30 * (vposy[si30] - ceny30b);
                                                                mag30b = hypot(mx30b, my30b);
                                                                if (mag30b > 6.0 && mag30b > 0.0) { mx30b *= 6.0 / mag30b; my30b *= 6.0 / mag30b; }
                                                                wx[vi30] -= mx30b;
                                                                wy[vi30] -= my30b;
                                                            }
                                                            (void)affp30; (void)naff30; (void)savx30; (void)savy30;
                                                        }
                                                    }
                                                }
                                                if (!any30) {
                                                    if (getenv("FQ_DEBUG"))
                                                        fprintf(stderr, "fq: pocket expansion stuck pass=%d flips=%zu\n", pass30, nf7);
                                                    break;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: pocket expansion flips=%zu\n", nf7);
                                        }
                                        free(vposx); free(vposy); free(vroot); free(vrep_sidx); free(vseen30);
                                    }
                                }
                                /* Pocket re-seed: Tutte-relax the flipped component
                                 * interior (boundary vars fixed), accept if flips drop. */
                                {
                                    size_t nf8 = 0, tf40;
                                    for (tf40 = 0; tf40 < cut.triangle_count; ++tf40) {
                                        uint32_t a40 = cut.indices[3 * tf40], b40 = cut.indices[3 * tf40 + 1], c40 = cut.indices[3 * tf40 + 2];
                                        if ((wx[b40] - wx[a40]) * (wy[c40] - wy[a40]) - (wx[c40] - wx[a40]) * (wy[b40] - wy[a40]) < 0.0) ++nf8;
                                    }
                                    if (nf8 > 0) {
                                        uint32_t *vcnt8 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff8 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf8 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        double *prevx8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *prevy8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwx8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx8 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy8 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *incomp8 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        uint8_t *inring8 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        if (vcnt8 && voff8 && vtf8 && prevx8 && prevy8 && savwx8 && savwy8 && savrepx8 && srepy8 && incomp8 && inring8) {
                                            int round8;
                                            for (tf40 = 0; tf40 < cut.triangle_count; ++tf40)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt8[cut.indices[3 * tf40 + si2]]++;
                                            voff8[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff8[si2 + 1] = voff8[si2] + vcnt8[si2];
                                            memset(vcnt8, 0, V * sizeof(uint32_t));
                                            for (tf40 = 0; tf40 < cut.triangle_count; ++tf40)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf40 + si2];
                                                    vtf8[voff8[vtx] + vcnt8[vtx]++] = (uint32_t)tf40;
                                                }
                                            for (round8 = 0; round8 < 3; ++round8) {
                                                size_t nfl8 = 0, tf41;
                                                size_t comp_list[4096];
                                                size_t ncomp8 = 0;
                                                int accepted8 = 0;
                                                for (tf41 = 0; tf41 < cut.triangle_count; ++tf41) incomp8[tf41] = 0;
                                                for (tf41 = 0; tf41 < cut.triangle_count; ++tf41) {
                                                    uint32_t a41 = cut.indices[3 * tf41], b41 = cut.indices[3 * tf41 + 1], c41 = cut.indices[3 * tf41 + 2];
                                                    if ((wx[b41] - wx[a41]) * (wy[c41] - wy[a41]) - (wx[c41] - wx[a41]) * (wy[b41] - wy[a41]) < 0.0) ++nfl8;
                                                }
                                                if (nfl8 == 0) break;
                                                /* largest flipped component via shared vertices */
                                                {
                                                    uint32_t *compid = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                                    size_t bestcomp_sz = 0;
                                                    uint32_t bestcomp_id = 0;
                                                    size_t ncomp_tot = 0;
                                                    if (compid) {
                                                        size_t tf42;
                                                        uint32_t cid = 0;
                                                        for (tf42 = 0; tf42 < cut.triangle_count; ++tf42) compid[tf42] = UINT32_MAX;
                                                        for (tf42 = 0; tf42 < cut.triangle_count; ++tf42) {
                                                            uint32_t a42 = cut.indices[3 * tf42], b42 = cut.indices[3 * tf42 + 1], c42 = cut.indices[3 * tf42 + 2];
                                                            uint32_t stack42[8192];
                                                            size_t sp42 = 0, sz42 = 0;
                                                            if ((wx[b42] - wx[a42]) * (wy[c42] - wy[a42]) - (wx[c42] - wx[a42]) * (wy[b42] - wy[a42]) >= 0.0) continue;
                                                            if (compid[tf42] != UINT32_MAX) continue;
                                                            stack42[sp42++] = (uint32_t)tf42;
                                                            compid[tf42] = cid;
                                                            while (sp42 > 0) {
                                                                uint32_t ct42 = stack42[--sp42];
                                                                size_t tj42;
                                                                ++sz42;
                                                                for (tj42 = voff8[cut.indices[3 * (size_t)ct42]]; tj42 < voff8[cut.indices[3 * (size_t)ct42]] + vcnt8[cut.indices[3 * (size_t)ct42]]; ++tj42) {
                                                                    uint32_t tt42 = vtf8[tj42];
                                                                    uint32_t aa42 = cut.indices[3 * (size_t)tt42], bb42 = cut.indices[3 * (size_t)tt42 + 1], cc42 = cut.indices[3 * (size_t)tt42 + 2];
                                                                    if (compid[tt42] != UINT32_MAX) continue;
                                                                    if ((wx[bb42] - wx[aa42]) * (wy[cc42] - wy[aa42]) - (wx[cc42] - wx[aa42]) * (wy[bb42] - wy[aa42]) < 0.0) {
                                                                        compid[tt42] = cid;
                                                                        if (sp42 < 8192) stack42[sp42++] = tt42;
                                                                    }
                                                                }
                                                                for (tj42 = voff8[cut.indices[3 * (size_t)ct42 + 1]]; tj42 < voff8[cut.indices[3 * (size_t)ct42 + 1]] + vcnt8[cut.indices[3 * (size_t)ct42 + 1]]; ++tj42) {
                                                                    uint32_t tt42 = vtf8[tj42];
                                                                    uint32_t aa42 = cut.indices[3 * (size_t)tt42], bb42 = cut.indices[3 * (size_t)tt42 + 1], cc42 = cut.indices[3 * (size_t)tt42 + 2];
                                                                    if (compid[tt42] != UINT32_MAX) continue;
                                                                    if ((wx[bb42] - wx[aa42]) * (wy[cc42] - wy[aa42]) - (wx[cc42] - wx[aa42]) * (wy[bb42] - wy[aa42]) < 0.0) {
                                                                        compid[tt42] = cid;
                                                                        if (sp42 < 8192) stack42[sp42++] = tt42;
                                                                    }
                                                                }
                                                                for (tj42 = voff8[cut.indices[3 * (size_t)ct42 + 2]]; tj42 < voff8[cut.indices[3 * (size_t)ct42 + 2]] + vcnt8[cut.indices[3 * (size_t)ct42 + 2]]; ++tj42) {
                                                                    uint32_t tt42 = vtf8[tj42];
                                                                    uint32_t aa42 = cut.indices[3 * (size_t)tt42], bb42 = cut.indices[3 * (size_t)tt42 + 1], cc42 = cut.indices[3 * (size_t)tt42 + 2];
                                                                    if (compid[tt42] != UINT32_MAX) continue;
                                                                    if ((wx[bb42] - wx[aa42]) * (wy[cc42] - wy[aa42]) - (wx[cc42] - wx[aa42]) * (wy[bb42] - wy[aa42]) < 0.0) {
                                                                        compid[tt42] = cid;
                                                                        if (sp42 < 8192) stack42[sp42++] = tt42;
                                                                    }
                                                                }
                                                            }
                                                            if (sz42 > bestcomp_sz) { bestcomp_sz = sz42; bestcomp_id = cid; }
                                                            ++cid;
                                                            ++ncomp_tot;
                                                        }
                                                        for (tf42 = 0; tf42 < cut.triangle_count; ++tf42) {
                                                            if (compid[tf42] == bestcomp_id && ncomp8 < 4096) {
                                                                incomp8[tf42] = 1;
                                                                comp_list[ncomp8++] = tf42;
                                                            }
                                                        }
                                                        free(compid);
                                                    }
                                                }
                                                if (ncomp8 == 0) break;
                                                /* ring = tris sharing a vertex with component */
                                                {
                                                    size_t tf43, sj43;
                                                    for (tf43 = 0; tf43 < ncomp8; ++tf43) {
                                                        int kk43;
                                                        for (kk43 = 0; kk43 < 3; ++kk43) {
                                                            uint32_t vv43 = cut.indices[3 * (size_t)comp_list[tf43] + (size_t)kk43];
                                                            for (sj43 = voff8[vv43]; sj43 < voff8[vv43] + vcnt8[vv43]; ++sj43) inring8[vtf8[sj43]] = 1;
                                                        }
                                                    }
                                                }
                                                /* interior vars + representative positions */
                                                {
                                                    double *vposx8 = (double *)malloc(((size_t)V + nsvert) * sizeof(double));
                                                    double *vposy8 = (double *)malloc(((size_t)V + nsvert) * sizeof(double));
                                                    int *vvar8 = (int *)malloc(((size_t)V + nsvert) * sizeof(int));
                                                    int *vreps8 = (int *)malloc(((size_t)V + nsvert) * sizeof(int));
                                                    uint8_t *varseen8 = (uint8_t *)calloc((size_t)V + (nsvert ? nsvert : 1), 1);
                                                    size_t nvar8 = 0, tf44;
                                                    if (vposx8 && vposy8 && vvar8 && vreps8 && varseen8) {
                                                        /* interior determination via incident-tris check */
                                                        for (tf44 = 0; tf44 < ncomp8; ++tf44) {
                                                            int kk44;
                                                            for (kk44 = 0; kk44 < 3; ++kk44) {
                                                                uint32_t vi44 = cut.indices[3 * (size_t)comp_list[tf44] + (size_t)kk44];
                                                                int si44 = sidx[vi44];
                                                                if (si44 >= 0) {
                                                                    int rr44 = sroot[si44];
                                                                    size_t ms44;
                                                                    int allin44 = 1;
                                                                    if (varseen8[(size_t)V + rr44]) continue;
                                                                    varseen8[(size_t)V + rr44] = 2;
                                                                    if (rpin[rr44] && !(cone_rep && cone_rep[rr44])) continue;
                                                                    for (ms44 = 0; ms44 < nsvert; ++ms44) {
                                                                        size_t tj44;
                                                                        if (sroot[ms44] != rr44) continue;
                                                                        for (tj44 = voff8[sverts[ms44]]; tj44 < voff8[sverts[ms44]] + vcnt8[sverts[ms44]]; ++tj44) {
                                                                            uint32_t tt44 = vtf8[tj44];
                                                                            if (!incomp8[tt44] && !inring8[tt44]) allin44 = 0;
                                                                        }
                                                                    }
                                                                    if (!allin44) continue;
                                                                    varseen8[(size_t)V + rr44] = 1;
                                                                    vvar8[nvar8] = rr44;
                                                                    vreps8[nvar8] = si44;
                                                                    vposx8[nvar8] = wx[vi44];
                                                                    vposy8[nvar8] = wy[vi44];
                                                                    ++nvar8;
                                                                } else {
                                                                    size_t tj44;
                                                                    int allin44 = 1;
                                                                    if (ispin[vi44]) continue;
                                                                    if (varseen8[vi44]) continue;
                                                                    varseen8[vi44] = 2;
                                                                    for (tj44 = voff8[vi44]; tj44 < voff8[vi44] + vcnt8[vi44]; ++tj44) {
                                                                        uint32_t tt44 = vtf8[tj44];
                                                                        if (!incomp8[tt44] && !inring8[tt44]) allin44 = 0;
                                                                    }
                                                                    if (!allin44) continue;
                                                                    /* dedup interior verts via vvar8 linear scan (small) */
                                                                    {
                                                                        size_t sv44;
                                                                        int dup44 = 0;
                                                                        for (sv44 = 0; sv44 < nvar8; ++sv44) if (vvar8[sv44] == -2 - (int)vi44) dup44 = 1;
                                                                        if (dup44) continue;
                                                                    }
                                                                    vvar8[nvar8] = -2 - (int)vi44;
                                                                    vreps8[nvar8] = -1;
                                                                    vposx8[nvar8] = wx[vi44];
                                                                    vposy8[nvar8] = wy[vi44];
                                                                    ++nvar8;
                                                                }
                                                                if (nvar8 >= (size_t)V + nsvert) break;
                                                            }
                                                            if (nvar8 >= (size_t)V + nsvert) break;
                                                        }
                                                        if (nvar8 >= 2) {
                                                            /* cluster centroids (2-means on representative positions) */
                                                            double cax8 = vposx8[0], cay8 = vposy8[0], cbx8, cby8;
                                                            size_t ib8 = 0, si45;
                                                            double bestd8 = -1.0;
                                                            double escale8 = 1.0;
                                                            int it8;
                                                            (void)escale8;
                                                            for (si45 = 1; si45 < nvar8; ++si45) {
                                                                double dx8 = vposx8[si45] - cax8, dy8 = vposy8[si45] - cay8;
                                                                double d8 = dx8 * dx8 + dy8 * dy8;
                                                                if (d8 > bestd8) { bestd8 = d8; ib8 = si45; }
                                                            }
                                                            cbx8 = vposx8[ib8]; cby8 = vposy8[ib8];
                                                            for (it8 = 0; it8 < 3; ++it8) {
                                                                double sax8 = 0.0, say8 = 0.0, sbx8 = 0.0, sby8 = 0.0;
                                                                int na8 = 0, nb8 = 0;
                                                                size_t vi45;
                                                                for (vi45 = 0; vi45 < nvar8; ++vi45) {
                                                                    double da8 = (vposx8[vi45] - cax8) * (vposx8[vi45] - cax8) + (vposy8[vi45] - cay8) * (vposy8[vi45] - cay8);
                                                                    double db8 = (vposx8[vi45] - cbx8) * (vposx8[vi45] - cbx8) + (vposy8[vi45] - cby8) * (vposy8[vi45] - cby8);
                                                                    if (da8 <= db8) { sax8 += vposx8[vi45]; say8 += vposy8[vi45]; ++na8; }
                                                                    else { sbx8 += vposx8[vi45]; sby8 += vposy8[vi45]; ++nb8; }
                                                                }
                                                                if (na8 > 0) { cax8 = sax8 / (double)na8; cay8 = say8 / (double)na8; }
                                                                if (nb8 > 0) { cbx8 = sbx8 / (double)nb8; cby8 = sby8 / (double)nb8; }
                                                            }
                                                            /* save state */
                                                            for (si45 = 0; si45 < V; ++si45) { savwx8[si45] = wx[si45]; savwy8[si45] = wy[si45]; }
                                                            for (si45 = 0; si45 < nsvert; ++si45) { savrepx8[si45] = repx[si45]; srepy8[si45] = repy[si45]; }
                                                            /* collapse interior vars to their cluster centroid */
                                                            for (si45 = 0; si45 < nvar8; ++si45) {
                                                                double da8 = (vposx8[si45] - cax8) * (vposx8[si45] - cax8) + (vposy8[si45] - cay8) * (vposy8[si45] - cay8);
                                                                double db8 = (vposx8[si45] - cbx8) * (vposx8[si45] - cbx8) + (vposy8[si45] - cby8) * (vposy8[si45] - cby8);
                                                                double cenx8 = da8 <= db8 ? cax8 : cbx8;
                                                                double ceny8 = da8 <= db8 ? cay8 : cby8;
                                                                if (vvar8[si45] >= 0) {
                                                                    int rr45 = vvar8[si45];
                                                                    double vx45, vy45;
                                                                    fq_xf_apply(fq_xf_inv(storoot[vreps8[si45]]), cenx8, ceny8, &vx45, &vy45);
                                                                    repx[rr45] = vx45;
                                                                    repy[rr45] = vy45;
                                                                } else {
                                                                    uint32_t vi45 = (uint32_t)(-2 - vvar8[si45]);
                                                                    wx[vi45] = cenx8;
                                                                    wy[vi45] = ceny8;
                                                                }
                                                            }
                                                            for (si45 = 0; si45 < nvar8; ++si45) {
                                                                size_t ms45;
                                                                if (vvar8[si45] < 0) continue;
                                                                for (ms45 = 0; ms45 < nsvert; ++ms45) {
                                                                    if (sroot[ms45] != vvar8[si45]) continue;
                                                                    fq_xf_apply(storoot[ms45], repx[vvar8[si45]], repy[vvar8[si45]],
                                                                                &wx[sverts[ms45]], &wy[sverts[ms45]]);
                                                                }
                                                            }
                                                            /* Tutte relaxation (Jacobi, boundary fixed) */
                                                            {
                                                                int tit8;
                                                                for (tit8 = 0; tit8 < 300; ++tit8) {
                                                                    size_t vi46;
                                                                    for (vi46 = 0; vi46 < V; ++vi46) { prevx8[vi46] = wx[vi46]; prevy8[vi46] = wy[vi46]; }
                                                                    for (vi46 = 0; vi46 < nvar8; ++vi46) {
                                                                        if (vvar8[vi46] >= 0) {
                                                                            int rr46 = vvar8[vi46];
                                                                            double tx46 = 0.0, ty46 = 0.0;
                                                                            int cnt46 = 0;
                                                                            size_t ms46;
                                                                            for (ms46 = 0; ms46 < nsvert; ++ms46) {
                                                                                uint32_t cv46;
                                                                                size_t tj46;
                                                                                double ax46 = 0.0, ay46 = 0.0;
                                                                                int cc46 = 0;
                                                                                if (sroot[ms46] != rr46) continue;
                                                                                cv46 = sverts[ms46];
                                                                                for (tj46 = voff8[cv46]; tj46 < voff8[cv46] + vcnt8[cv46]; ++tj46) {
                                                                                    uint32_t tt46 = vtf8[tj46];
                                                                                    int kk46;
                                                                                    for (kk46 = 0; kk46 < 3; ++kk46) {
                                                                                        uint32_t uu46 = cut.indices[3 * (size_t)tt46 + (size_t)kk46];
                                                                                        if (uu46 == cv46) continue;
                                                                                        ax46 += prevx8[uu46];
                                                                                        ay46 += prevy8[uu46];
                                                                                        ++cc46;
                                                                                    }
                                                                                }
                                                                                if (cc46 > 0) {
                                                                                    double vx46, vy46;
                                                                                    fq_xf_apply(fq_xf_inv(storoot[ms46]), ax46 / (double)cc46, ay46 / (double)cc46, &vx46, &vy46);
                                                                                    tx46 += vx46;
                                                                                    ty46 += vy46;
                                                                                    ++cnt46;
                                                                                }
                                                                            }
                                                                            if (cnt46 > 0) {
                                                                                repx[rr46] = 0.5 * repx[rr46] + 0.5 * (tx46 / (double)cnt46);
                                                                                repy[rr46] = 0.5 * repy[rr46] + 0.5 * (ty46 / (double)cnt46);
                                                                            }
                                                                        } else {
                                                                            uint32_t vv46 = (uint32_t)(-2 - vvar8[vi46]);
                                                                            double ax46 = 0.0, ay46 = 0.0;
                                                                            int cc46 = 0;
                                                                            size_t tj46;
                                                                            for (tj46 = voff8[vv46]; tj46 < voff8[vv46] + vcnt8[vv46]; ++tj46) {
                                                                                uint32_t tt46 = vtf8[tj46];
                                                                                int kk46;
                                                                                for (kk46 = 0; kk46 < 3; ++kk46) {
                                                                                    uint32_t uu46 = cut.indices[3 * (size_t)tt46 + (size_t)kk46];
                                                                                    if (uu46 == vv46) continue;
                                                                                    ax46 += prevx8[uu46];
                                                                                    ay46 += prevy8[uu46];
                                                                                    ++cc46;
                                                                                }
                                                                            }
                                                                            if (cc46 > 0) {
                                                                                wx[vv46] = 0.5 * wx[vv46] + 0.5 * (ax46 / (double)cc46);
                                                                                wy[vv46] = 0.5 * wy[vv46] + 0.5 * (ay46 / (double)cc46);
                                                                            }
                                                                        }
                                                                        (void)vi46;
                                                                    }
                                                                    for (vi46 = 0; vi46 < nvar8; ++vi46) {
                                                                        size_t ms46;
                                                                        if (vvar8[vi46] < 0) continue;
                                                                        for (ms46 = 0; ms46 < nsvert; ++ms46) {
                                                                            if (sroot[ms46] != vvar8[vi46]) continue;
                                                                            fq_xf_apply(storoot[ms46], repx[vvar8[vi46]], repy[vvar8[vi46]],
                                                                                        &wx[sverts[ms46]], &wy[sverts[ms46]]);
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                            /* evaluate global flips; accept if improved */
                                                            {
                                                                size_t nf_new8 = 0, tf47;
                                                                for (tf47 = 0; tf47 < cut.triangle_count; ++tf47) {
                                                                    uint32_t a47 = cut.indices[3 * tf47], b47 = cut.indices[3 * tf47 + 1], c47 = cut.indices[3 * tf47 + 2];
                                                                    if ((wx[b47] - wx[a47]) * (wy[c47] - wy[a47]) - (wx[c47] - wx[a47]) * (wy[b47] - wy[a47]) < 0.0) ++nf_new8;
                                                                }
                                                                if (nf_new8 < nfl8) {
                                                                    nf8 = nf_new8;
                                                                    accepted8 = 1;
                                                                } else {
                                                                    for (si45 = 0; si45 < V; ++si45) { wx[si45] = savwx8[si45]; wy[si45] = savwy8[si45]; }
                                                                    for (si45 = 0; si45 < nsvert; ++si45) { repx[si45] = savrepx8[si45]; repy[si45] = srepy8[si45]; }
                                                                }
                                                                if (getenv("FQ_DEBUG"))
                                                                    fprintf(stderr, "fq: pocket reseed round=%d flips %zu -> %zu accepted=%d\n",
                                                                            round8, nfl8, nf_new8, accepted8);
                                                            }
                                                        }
                                                    }
                                                    free(vposx8); free(vposy8); free(vvar8); free(vreps8); free(varseen8);
                                                }
                                                memset(incomp8, 0, cut.triangle_count);
                                                memset(inring8, 0, cut.triangle_count);
                                                if (!accepted8) break;
                                            }
                                        }
                                        free(vcnt8); free(voff8); free(vtf8); free(prevx8); free(prevy8);
                                        free(savwx8); free(savwy8); free(savrepx8); free(srepy8);
                                        free(incomp8); free(inring8);
                                    }
                                }
                                /* Pocket convex re-seed: move boundary vars of the
                                 * flipped component onto their cluster convex hull,
                                 * collapse interior to centroid, Tutte-relax. */
                                {
                                    size_t nf50 = 0, tf50;
                                    int accepted50 = 0;
                                    for (tf50 = 0; tf50 < cut.triangle_count; ++tf50) {
                                        uint32_t a50 = cut.indices[3 * tf50], b50 = cut.indices[3 * tf50 + 1], c50 = cut.indices[3 * tf50 + 2];
                                        if ((wx[b50] - wx[a50]) * (wy[c50] - wy[a50]) - (wx[c50] - wx[a50]) * (wy[b50] - wy[a50]) < 0.0) ++nf50;
                                    }
                                    if (nf50 > 0) {
                                        uint32_t *vcnt50 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff50 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf50 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        double *prevx50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *prevy50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwx50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx50 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy50 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *incomp50 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        uint8_t *inring50 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        if (vcnt50 && voff50 && vtf50 && prevx50 && prevy50 && savwx50 && savwy50 && savrepx50 && srepy50 && incomp50 && inring50) {
                                            size_t tf51;
                                            for (tf51 = 0; tf51 < cut.triangle_count; ++tf51)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt50[cut.indices[3 * tf51 + si2]]++;
                                            voff50[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff50[si2 + 1] = voff50[si2] + vcnt50[si2];
                                            memset(vcnt50, 0, V * sizeof(uint32_t));
                                            for (tf51 = 0; tf51 < cut.triangle_count; ++tf51)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf51 + si2];
                                                    vtf50[voff50[vtx] + vcnt50[vtx]++] = (uint32_t)tf51;
                                                }
                                            /* largest flipped component (BFS via shared verts) */
                                            {
                                                uint32_t *compid50 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                                size_t bestsz50 = 0;
                                                uint32_t bestid50 = 0, cid50 = 0;
                                                size_t ncomp50 = 0;
                                                if (compid50) {
                                                    size_t tf52;
                                                    for (tf52 = 0; tf52 < cut.triangle_count; ++tf52) compid50[tf52] = UINT32_MAX;
                                                    for (tf52 = 0; tf52 < cut.triangle_count; ++tf52) {
                                                        uint32_t a52 = cut.indices[3 * tf52], b52 = cut.indices[3 * tf52 + 1], c52 = cut.indices[3 * tf52 + 2];
                                                        uint32_t stack50[8192];
                                                        size_t sp50 = 0, sz50 = 0;
                                                        int kk52;
                                                        if ((wx[b52] - wx[a52]) * (wy[c52] - wy[a52]) - (wx[c52] - wx[a52]) * (wy[b52] - wy[a52]) >= 0.0) continue;
                                                        if (compid50[tf52] != UINT32_MAX) continue;
                                                        stack50[sp50++] = (uint32_t)tf52;
                                                        compid50[tf52] = cid50;
                                                        while (sp50 > 0) {
                                                            uint32_t ct50 = stack50[--sp50];
                                                            ++sz50;
                                                            for (kk52 = 0; kk52 < 3; ++kk52) {
                                                                uint32_t vv52 = cut.indices[3 * (size_t)ct50 + (size_t)kk52];
                                                                size_t tj52;
                                                                for (tj52 = voff50[vv52]; tj52 < voff50[vv52] + vcnt50[vv52]; ++tj52) {
                                                                    uint32_t tt52 = vtf50[tj52];
                                                                    uint32_t aa52 = cut.indices[3 * (size_t)tt52], bb52 = cut.indices[3 * (size_t)tt52 + 1], cc52 = cut.indices[3 * (size_t)tt52 + 2];
                                                                    if (compid50[tt52] != UINT32_MAX) continue;
                                                                    if ((wx[bb52] - wx[aa52]) * (wy[cc52] - wy[aa52]) - (wx[cc52] - wx[aa52]) * (wy[bb52] - wy[aa52]) < 0.0) {
                                                                        compid50[tt52] = cid50;
                                                                        if (sp50 < 8192) stack50[sp50++] = tt52;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                        if (sz50 > bestsz50) { bestsz50 = sz50; bestid50 = cid50; }
                                                        ++cid50;
                                                    }
                                                    for (tf52 = 0; tf52 < cut.triangle_count; ++tf52) {
                                                        if (compid50[tf52] == bestid50) {
                                                            incomp50[tf52] = 1;
                                                            ++ncomp50;
                                                        }
                                                    }
                                                    free(compid50);
                                                }
                                                if (ncomp50 > 0) {
                                                    size_t tf53, sj50;
                                                    for (tf53 = 0; tf53 < cut.triangle_count; ++tf53) {
                                                        int kk53;
                                                        if (!incomp50[tf53]) continue;
                                                        for (kk53 = 0; kk53 < 3; ++kk53) {
                                                            uint32_t vv53 = cut.indices[3 * tf53 + (size_t)kk53];
                                                            for (sj50 = voff50[vv53]; sj50 < voff50[vv53] + vcnt50[vv53]; ++sj50)
                                                                inring50[vtf50[sj50]] = 1;
                                                        }
                                                    }
                                                    /* collect vars from comp+ring tris */
                                                    {
                                                        size_t capv50 = V + nsvert;
                                                        double *vposx50 = (double *)malloc(capv50 * sizeof(double));
                                                        double *vposy50 = (double *)malloc(capv50 * sizeof(double));
                                                        int *vvoid50 = (int *)malloc(capv50 * sizeof(int)); /* rep root or -2-vid */
                                                        int *vreps50 = (int *)malloc(capv50 * sizeof(int));
                                                        uint8_t *vint50 = (uint8_t *)calloc(capv50, 1);
                                                        uint8_t *vseen50 = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                                        uint8_t *vseenV50 = (uint8_t *)calloc(V ? V : 1, 1);
                                                        if (vposx50 && vposy50 && vvoid50 && vreps50 && vint50 && vseen50 && vseenV50) {
                                                            size_t nvar50 = 0, tf54;
                                                            for (tf54 = 0; tf54 < cut.triangle_count; ++tf54) {
                                                                int kk54;
                                                                if (!incomp50[tf54] && !inring50[tf54]) continue;
                                                                for (kk54 = 0; kk54 < 3; ++kk54) {
                                                                    uint32_t vi54 = cut.indices[3 * tf54 + (size_t)kk54];
                                                                    int si54 = sidx[vi54];
                                                                    if (si54 >= 0) {
                                                                        int rr54 = sroot[si54];
                                                                        if (vseen50[rr54]) continue;
                                                                        vseen50[rr54] = 1;
                                                                        vvoid50[nvar50] = rr54;
                                                                        vreps50[nvar50] = si54;
                                                                        vposx50[nvar50] = wx[vi54];
                                                                        vposy50[nvar50] = wy[vi54];
                                                                        ++nvar50;
                                                                    } else {
                                                                        if (vseenV50[vi54]) continue;
                                                                        vseenV50[vi54] = 1;
                                                                        vvoid50[nvar50] = -2 - (int)vi54;
                                                                        vreps50[nvar50] = -1;
                                                                        vposx50[nvar50] = wx[vi54];
                                                                        vposy50[nvar50] = wy[vi54];
                                                                        ++nvar50;
                                                                    }
                                                                    if (nvar50 >= capv50) break;
                                                                }
                                                                if (nvar50 >= capv50) break;
                                                            }
                                                            /* classify interior: all incident tris in comp+ring */
                                                            {
                                                                size_t vi55;
                                                                for (vi55 = 0; vi55 < nvar50; ++vi55) {
                                                                    int allin55 = 1;
                                                                    if (vvoid50[vi55] >= 0) {
                                                                        int rr55 = vvoid50[vi55];
                                                                        size_t ms55, tj55;
                                                                        if (rpin[rr55] && !(cone_rep && cone_rep[rr55])) continue;
                                                                        for (ms55 = 0; ms55 < nsvert && allin55; ++ms55) {
                                                                            if (sroot[ms55] != rr55) continue;
                                                                            for (tj55 = voff50[sverts[ms55]]; tj55 < voff50[sverts[ms55]] + vcnt50[sverts[ms55]]; ++tj55) {
                                                                                uint32_t tt55 = vtf50[tj55];
                                                                                if (!incomp50[tt55] && !inring50[tt55]) allin55 = 0;
                                                                            }
                                                                        }
                                                                    } else {
                                                                        uint32_t vid55 = (uint32_t)(-2 - vvoid50[vi55]);
                                                                        size_t tj55;
                                                                        if (ispin[vid55]) continue;
                                                                        for (tj55 = voff50[vid55]; tj55 < voff50[vid55] + vcnt50[vid55]; ++tj55) {
                                                                            uint32_t tt55 = vtf50[tj55];
                                                                            if (!incomp50[tt55] && !inring50[tt55]) allin55 = 0;
                                                                        }
                                                                    }
                                                                    if (allin55) vint50[vi55] = 1;
                                                                }
                                                            }
                                                            if (nvar50 >= 4) {
                                                                /* cluster by representative position (2-means seeds) */
                                                                double cax50 = vposx50[0], cay50 = vposy50[0], cbx50, cby50;
                                                                size_t ib50 = 0, sv50;
                                                                double bestd50 = -1.0;
                                                                int *vclus50 = (int *)calloc(nvar50, sizeof(int));
                                                                double *tgtx50 = (double *)calloc(nvar50, sizeof(double));
                                                                double *tgty50 = (double *)calloc(nvar50, sizeof(double));
                                                                if (vclus50 && tgtx50 && tgty50) {
                                                                    int it50;
                                                                    for (sv50 = 1; sv50 < nvar50; ++sv50) {
                                                                        double dx50 = vposx50[sv50] - cax50, dy50 = vposy50[sv50] - cay50;
                                                                        double d50 = dx50 * dx50 + dy50 * dy50;
                                                                        if (d50 > bestd50) { bestd50 = d50; ib50 = sv50; }
                                                                    }
                                                                    cbx50 = vposx50[ib50]; cby50 = vposy50[ib50];
                                                                    for (it50 = 0; it50 < 3; ++it50) {
                                                                        double sax50 = 0.0, say50 = 0.0, sbx50 = 0.0, sby50 = 0.0;
                                                                        int na50 = 0, nb50 = 0;
                                                                        size_t vi56;
                                                                        for (vi56 = 0; vi56 < nvar50; ++vi56) {
                                                                            double da50 = (vposx50[vi56] - cax50) * (vposx50[vi56] - cax50) + (vposy50[vi56] - cay50) * (vposy50[vi56] - cay50);
                                                                            double db50 = (vposx50[vi56] - cbx50) * (vposx50[vi56] - cbx50) + (vposy50[vi56] - cby50) * (vposy50[vi56] - cby50);
                                                                            vclus50[vi56] = da50 <= db50 ? 0 : 1;
                                                                            if (da50 <= db50) { sax50 += vposx50[vi56]; say50 += vposy50[vi56]; ++na50; }
                                                                            else { sbx50 += vposx50[vi56]; sby50 += vposy50[vi56]; ++nb50; }
                                                                        }
                                                                        if (na50 > 0) { cax50 = sax50 / (double)na50; cay50 = say50 / (double)na50; }
                                                                        if (nb50 > 0) { cbx50 = sbx50 / (double)nb50; cby50 = sby50 / (double)nb50; }
                                                                    }
                                                                    /* save state */
                                                                    for (sv50 = 0; sv50 < V; ++sv50) { savwx50[sv50] = wx[sv50]; savwy50[sv50] = wy[sv50]; }
                                                                    for (sv50 = 0; sv50 < nsvert; ++sv50) { savrepx50[sv50] = repx[sv50]; srepy50[sv50] = repy[sv50]; }
                                                                    /* per-cluster convex hull targets for boundary vars */
                                                                    {
                                                                        int cl50;
                                                                        for (cl50 = 0; cl50 < 2; ++cl50) {
                                                                            size_t bidx50[4096];
                                                                            size_t nb50 = 0, bi50;
                                                                            double cenx50 = 0.0, ceny50 = 0.0;
                                                                            for (bi50 = 0; bi50 < nvar50; ++bi50) {
                                                                                if (vclus50[bi50] != cl50 || vint50[bi50]) continue;
                                                                                if (nb50 < 4096) bidx50[nb50++] = bi50;
                                                                            }
                                                                            if (nb50 < 3) continue;
                                                                            for (bi50 = 0; bi50 < nb50; ++bi50) {
                                                                                cenx50 += vposx50[bidx50[bi50]];
                                                                                ceny50 += vposy50[bidx50[bi50]];
                                                                            }
                                                                            cenx50 /= (double)nb50; ceny50 /= (double)nb50;
                                                                            /* sort boundary vars by (x,y) for monotone chain */
                                                                            {
                                                                                size_t ii56, jj56;
                                                                                for (ii56 = 0; ii56 < nb50; ++ii56)
                                                                                    for (jj56 = ii56 + 1; jj56 < nb50; ++jj56) {
                                                                                        size_t ia56 = bidx50[ii56], ib56 = bidx50[jj56];
                                                                                        if (vposx50[ib56] < vposx50[ia56] ||
                                                                                            (vposx50[ib56] == vposx50[ia56] && vposy50[ib56] < vposy50[ia56])) {
                                                                                            size_t tt56 = bidx50[ii56]; bidx50[ii56] = bidx50[jj56]; bidx50[jj56] = tt56;
                                                                                        }
                                                                                    }
                                                                            }
                                                                            /* monotone chain hull (var indices) */
                                                                            {
                                                                                size_t hull50[8192];
                                                                                size_t nh50 = 0, ii56;
                                                                                /* lower */
                                                                                for (ii56 = 0; ii56 < nb50; ++ii56) {
                                                                                    size_t cand56 = bidx50[ii56];
                                                                                    while (nh50 >= 2) {
                                                                                        size_t o1 = hull50[nh50 - 2], o2 = hull50[nh50 - 1];
                                                                                        double cr56 = (vposx50[o2] - vposx50[o1]) * (vposy50[cand56] - vposy50[o1]) -
                                                                                                      (vposy50[o2] - vposy50[o1]) * (vposx50[cand56] - vposx50[o1]);
                                                                                        if (cr56 <= 0.0) --nh50; else break;
                                                                                    }
                                                                                    if (nh50 < 8192) hull50[nh50++] = cand56;
                                                                                }
                                                                                {
                                                                                    size_t lower_n50 = nh50;
                                                                                    size_t jj56;
                                                                                    for (jj56 = nb50; jj56-- > 0;) {
                                                                                        size_t cand56 = bidx50[jj56];
                                                                                        while (nh50 > lower_n50) {
                                                                                            size_t o1 = hull50[nh50 - 2], o2 = hull50[nh50 - 1];
                                                                                            double cr56 = (vposx50[o2] - vposx50[o1]) * (vposy50[cand56] - vposy50[o1]) -
                                                                                                          (vposy50[o2] - vposy50[o1]) * (vposx50[cand56] - vposx50[o1]);
                                                                                            if (cr56 <= 0.0) --nh50; else break;
                                                                                        }
                                                                                        if (nh50 < 8192) hull50[nh50++] = cand56;
                                                                                    }
                                                                                    /* drop last point of each half (repeated) */
                                                                                    if (nh50 > 2) --nh50;
                                                                                    if (nh50 > 2) --nh50;
                                                                                }
                                                                                if (nh50 >= 3) {
                                                                                    double per50[8192];
                                                                                    double tot50 = 0.0;
                                                                                    size_t hi56;
                                                                                    /* ensure CCW (signed area > 0) */
                                                                                    {
                                                                                        double sa56 = 0.0;
                                                                                        for (hi56 = 0; hi56 < nh50; ++hi56) {
                                                                                            size_t hn56 = hull50[hi56], hn57 = hull50[(hi56 + 1) % nh50];
                                                                                            sa56 += vposx50[hn56] * vposy50[hn57] - vposx50[hn57] * vposy50[hn56];
                                                                                        }
                                                                                        if (sa56 < 0.0) {
                                                                                            size_t lo56 = 1, hi57 = nh50 - 1;
                                                                                            while (lo56 < hi57) {
                                                                                                size_t tt56 = hull50[lo56]; hull50[lo56] = hull50[hi57]; hull50[hi57] = tt56;
                                                                                                ++lo56; --hi57;
                                                                                            }
                                                                                        }
                                                                                    }
                                                                                    for (hi56 = 0; hi56 < nh50; ++hi56) {
                                                                                        size_t hn56 = hull50[hi56], hn57 = hull50[(hi56 + 1) % nh50];
                                                                                        double dx56 = vposx50[hn57] - vposx50[hn56];
                                                                                        double dy56 = vposy50[hn57] - vposy50[hn56];
                                                                                        tot50 += hypot(dx56, dy56);
                                                                                        per50[hi56] = tot50;
                                                                                    }
                                                                                    /* angle-sort boundary vars, assign hull arc targets */
                                                                                    {
                                                                                        double angs50[4096];
                                                                                        size_t ii57, jj57;
                                                                                        for (ii57 = 0; ii57 < nb50; ++ii57)
                                                                                            angs50[ii57] = atan2(vposy50[bidx50[ii57]] - ceny50, vposx50[bidx50[ii57]] - cenx50);
                                                                                        for (ii57 = 0; ii57 < nb50; ++ii57)
                                                                                            for (jj57 = ii57 + 1; jj57 < nb50; ++jj57)
                                                                                                if (angs50[jj57] < angs50[ii57]) {
                                                                                                    double td57 = angs50[ii57]; angs50[ii57] = angs50[jj57]; angs50[jj57] = td57;
                                                                                                    size_t ti57 = bidx50[ii57]; bidx50[ii57] = bidx50[jj57]; bidx50[jj57] = ti57;
                                                                                                }
                                                                                        {
                                                                                            double a0_50 = nb50 > 0 ? angs50[0] : 0.0;
                                                                                            size_t vi57;
                                                                                            for (vi57 = 0; vi57 < nb50; ++vi57) {
                                                                                                double frac50 = (angs50[vi57] - a0_50) / 6.283185307179586;
                                                                                double s50 = frac50 * tot50;
                                                                                                size_t ei57 = 0;
                                                                                                double prev50 = 0.0;
                                                                                                while (ei57 < nh50 && per50[ei57] < s50) { prev50 = per50[ei57]; ++ei57; }
                                                                                                if (ei57 >= nh50) ei57 = nh50 - 1;
                                                                                                {
                                                                                                    size_t hn56 = hull50[ei57], hn57 = hull50[(ei57 + 1) % nh50];
                                                                                                    double seg50 = per50[ei57] - prev50;
                                                                                                    double fr50 = seg50 > 0.0 ? (s50 - prev50) / seg50 : 0.0;
                                                                                                    size_t vv57 = bidx50[vi57];
                                                                                                    tgtx50[vv57] = vposx50[hn56] + fr50 * (vposx50[hn57] - vposx50[hn56]);
                                                                                                    tgty50[vv57] = vposy50[hn56] + fr50 * (vposy50[hn57] - vposy50[hn56]);
                                                                                                }
                                                                                            }
                                                                                        }
                                                                                    }
                                                                                }
                                                                            }
                                                                            (void)bi50;
                                                                        }
                                                                    }
                                                                    /* apply boundary targets + collapse interior to cluster centroids */
                                                                    {
                                                                        size_t vi58;
                                                                        for (vi58 = 0; vi58 < nvar50; ++vi58) {
                                                                            double tx58, ty58;
                                                                            if (!vint50[vi58]) {
                                                                                tx58 = tgtx50[vi58];
                                                                                ty58 = tgty50[vi58];
                                                                                if (tx58 == 0.0 && ty58 == 0.0) continue;
                                                                            } else {
                                                                                tx58 = vclus50[vi58] == 0 ? cax50 : cbx50;
                                                                                ty58 = vclus50[vi58] == 0 ? cay50 : cby50;
                                                                            }
                                                                            if (vvoid50[vi58] >= 0) {
                                                                                int rr58 = vvoid50[vi58];
                                                                                double vx58, vy58;
                                                                                fq_xf_apply(fq_xf_inv(storoot[vreps50[vi58]]), tx58, ty58, &vx58, &vy58);
                                                                                repx[rr58] = vx58;
                                                                                repy[rr58] = vy58;
                                                                            } else {
                                                                                uint32_t vid58 = (uint32_t)(-2 - vvoid50[vi58]);
                                                                                wx[vid58] = tx58;
                                                                                wy[vid58] = ty58;
                                                                            }
                                                                        }
                                                                        for (vi58 = 0; vi58 < nvar50; ++vi58) {
                                                                            size_t ms58;
                                                                            if (vvoid50[vi58] < 0) continue;
                                                                            for (ms58 = 0; ms58 < nsvert; ++ms58) {
                                                                                if (sroot[ms58] != vvoid50[vi58]) continue;
                                                                                fq_xf_apply(storoot[ms58], repx[vvoid50[vi58]], repy[vvoid50[vi58]],
                                                                                            &wx[sverts[ms58]], &wy[sverts[ms58]]);
                                                                            }
                                                                        }
                                                                    }
                                                                    /* Tutte relaxation of interior vars (boundary fixed) */
                                                                    {
                                                                        int tit50;
                                                                        for (tit50 = 0; tit50 < 300; ++tit50) {
                                                                            size_t vi59;
                                                                            for (vi59 = 0; vi59 < V; ++vi59) { prevx50[vi59] = wx[vi59]; prevy50[vi59] = wy[vi59]; }
                                                                            for (vi59 = 0; vi59 < nvar50; ++vi59) {
                                                                                if (!vint50[vi59]) continue;
                                                                                if (vvoid50[vi59] >= 0) {
                                                                                    int rr59 = vvoid50[vi59];
                                                                                    double tx59 = 0.0, ty59 = 0.0;
                                                                                    int cnt59 = 0;
                                                                                    size_t ms59;
                                                                                    for (ms59 = 0; ms59 < nsvert; ++ms59) {
                                                                                        uint32_t cv59;
                                                                                        size_t tj59;
                                                                                        double ax59 = 0.0, ay59 = 0.0;
                                                                                        int cc59 = 0;
                                                                                        if (sroot[ms59] != rr59) continue;
                                                                                        cv59 = sverts[ms59];
                                                                                        for (tj59 = voff50[cv59]; tj59 < voff50[cv59] + vcnt50[cv59]; ++tj59) {
                                                                                            uint32_t tt59 = vtf50[tj59];
                                                                                            int kk59;
                                                                                            for (kk59 = 0; kk59 < 3; ++kk59) {
                                                                                                uint32_t uu59 = cut.indices[3 * (size_t)tt59 + (size_t)kk59];
                                                                                                if (uu59 == cv59) continue;
                                                                                                ax59 += prevx50[uu59];
                                                                                                ay59 += prevy50[uu59];
                                                                                                ++cc59;
                                                                                            }
                                                                                        }
                                                                                        if (cc59 > 0) {
                                                                                            double vx59, vy59;
                                                                                            fq_xf_apply(fq_xf_inv(storoot[ms59]), ax59 / (double)cc59, ay59 / (double)cc59, &vx59, &vy59);
                                                                                            tx59 += vx59;
                                                                                            ty59 += vy59;
                                                                                            ++cnt59;
                                                                                        }
                                                                                    }
                                                                                    if (cnt59 > 0) {
                                                                                        repx[rr59] = 0.5 * repx[rr59] + 0.5 * (tx59 / (double)cnt59);
                                                                                        repy[rr59] = 0.5 * repy[rr59] + 0.5 * (ty59 / (double)cnt59);
                                                                                    }
                                                                                } else {
                                                                                    uint32_t vv59 = (uint32_t)(-2 - vvoid50[vi59]);
                                                                                    double ax59 = 0.0, ay59 = 0.0;
                                                                                    int cc59 = 0;
                                                                                    size_t tj59;
                                                                                    for (tj59 = voff50[vv59]; tj59 < voff50[vv59] + vcnt50[vv59]; ++tj59) {
                                                                                        uint32_t tt59 = vtf50[tj59];
                                                                                        int kk59;
                                                                                        for (kk59 = 0; kk59 < 3; ++kk59) {
                                                                                            uint32_t uu59 = cut.indices[3 * (size_t)tt59 + (size_t)kk59];
                                                                                            if (uu59 == vv59) continue;
                                                                                            ax59 += prevx50[uu59];
                                                                                            ay59 += prevy50[uu59];
                                                                                            ++cc59;
                                                                                        }
                                                                                    }
                                                                                    if (cc59 > 0) {
                                                                                        wx[vv59] = 0.5 * wx[vv59] + 0.5 * (ax59 / (double)cc59);
                                                                                        wy[vv59] = 0.5 * wy[vv59] + 0.5 * (ay59 / (double)cc59);
                                                                                    }
                                                                                }
                                                                            }
                                                                            for (vi59 = 0; vi59 < nvar50; ++vi59) {
                                                                                size_t ms59;
                                                                                if (vvoid50[vi59] < 0 || !vint50[vi59]) continue;
                                                                                for (ms59 = 0; ms59 < nsvert; ++ms59) {
                                                                                    if (sroot[ms59] != vvoid50[vi59]) continue;
                                                                                    fq_xf_apply(storoot[ms59], repx[vvoid50[vi59]], repy[vvoid50[vi59]],
                                                                                                &wx[sverts[ms59]], &wy[sverts[ms59]]);
                                                                                }
                                                                            }
                                                                        }
                                                                    }
                                                                    /* evaluate + accept/reject */
                                                                    {
                                                                        size_t nf_new50 = 0, tf60b;
                                                                        for (tf60b = 0; tf60b < cut.triangle_count; ++tf60b) {
                                                                            uint32_t a60 = cut.indices[3 * tf60b], b60 = cut.indices[3 * tf60b + 1], c60 = cut.indices[3 * tf60b + 2];
                                                                            if ((wx[b60] - wx[a60]) * (wy[c60] - wy[a60]) - (wx[c60] - wx[a60]) * (wy[b60] - wy[a60]) < 0.0) ++nf_new50;
                                                                        }
                                                                        if (nf_new50 < nf50) {
                                                                            nf50 = nf_new50;
                                                                            accepted50 = 1;
                                                                        } else {
                                                                            for (sv50 = 0; sv50 < V; ++sv50) { wx[sv50] = savwx50[sv50]; wy[sv50] = savwy50[sv50]; }
                                                                            for (sv50 = 0; sv50 < nsvert; ++sv50) { repx[sv50] = savrepx50[sv50]; repy[sv50] = srepy50[sv50]; }
                                                                        }
                                                                        if (getenv("FQ_DEBUG"))
                                                                            fprintf(stderr, "fq: pocket convex reseed flips -> %zu accepted=%d\n", nf_new50, accepted50);
                                                                    }
                                                                }
                                                                free(vclus50); free(tgtx50); free(tgty50);
                                                            }
                                                            free(vposx50); free(vposy50); free(vvoid50); free(vreps50); free(vint50); free(vseen50); free(vseenV50);
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        free(vcnt50); free(voff50); free(vtf50); free(prevx50); free(prevy50);
                                        free(savwx50); free(savwy50); free(savrepx50); free(srepy50);
                                        free(incomp50); free(inring50);
                                    }
                                }
                                /* Pocket re-seed v2: two-ring subregion, boundary fixed
                                 * two layers out, holonomy reps movable inside. */
                                {
                                    size_t nf90 = 0, tf90;
                                    for (tf90 = 0; tf90 < cut.triangle_count; ++tf90) {
                                        uint32_t a90 = cut.indices[3 * tf90], b90 = cut.indices[3 * tf90 + 1], c90 = cut.indices[3 * tf90 + 2];
                                        if ((wx[b90] - wx[a90]) * (wy[c90] - wy[a90]) - (wx[c90] - wx[a90]) * (wy[b90] - wy[a90]) < 0.0) ++nf90;
                                    }
                                    if (nf90 > 0) {
                                        uint32_t *vcnt90 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff90 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf90 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        double *prevx90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *prevy90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwx90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx90 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy90 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *incomp90 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        uint8_t *inring90 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        if (vcnt90 && voff90 && vtf90 && prevx90 && prevy90 && savwx90 && savwy90 && savrepx90 && srepy90 && incomp90 && inring90) {
                                            size_t tf91;
                                            for (tf91 = 0; tf91 < cut.triangle_count; ++tf91)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt90[cut.indices[3 * tf91 + si2]]++;
                                            voff90[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff90[si2 + 1] = voff90[si2] + vcnt90[si2];
                                            memset(vcnt90, 0, V * sizeof(uint32_t));
                                            for (tf91 = 0; tf91 < cut.triangle_count; ++tf91)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf91 + si2];
                                                    vtf90[voff90[vtx] + vcnt90[vtx]++] = (uint32_t)tf91;
                                                }
                                            /* largest flipped component */
                                            {
                                                uint32_t *compid90 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                                size_t bestsz90 = 0;
                                                uint32_t bestid90 = 0, cid90 = 0;
                                                if (compid90) {
                                                    size_t tf92;
                                                    for (tf92 = 0; tf92 < cut.triangle_count; ++tf92) compid90[tf92] = UINT32_MAX;
                                                    for (tf92 = 0; tf92 < cut.triangle_count; ++tf92) {
                                                        uint32_t a92 = cut.indices[3 * tf92], b92 = cut.indices[3 * tf92 + 1], c92 = cut.indices[3 * tf92 + 2];
                                                        uint32_t stack90[8192];
                                                        size_t sp90 = 0, sz90 = 0;
                                                        int kk92;
                                                        if ((wx[b92] - wx[a92]) * (wy[c92] - wy[a92]) - (wx[c92] - wx[a92]) * (wy[b92] - wy[a92]) >= 0.0) continue;
                                                        if (compid90[tf92] != UINT32_MAX) continue;
                                                        stack90[sp90++] = (uint32_t)tf92;
                                                        compid90[tf92] = cid90;
                                                        while (sp90 > 0) {
                                                            uint32_t ct90 = stack90[--sp90];
                                                            ++sz90;
                                                            for (kk92 = 0; kk92 < 3; ++kk92) {
                                                                uint32_t vv92 = cut.indices[3 * (size_t)ct90 + (size_t)kk92];
                                                                size_t tj92;
                                                                for (tj92 = voff90[vv92]; tj92 < voff90[vv92] + vcnt90[vv92]; ++tj92) {
                                                                    uint32_t tt92 = vtf90[tj92];
                                                                    uint32_t aa92 = cut.indices[3 * (size_t)tt92], bb92 = cut.indices[3 * (size_t)tt92 + 1], cc92 = cut.indices[3 * (size_t)tt92 + 2];
                                                                    if (compid90[tt92] != UINT32_MAX) continue;
                                                                    if ((wx[bb92] - wx[aa92]) * (wy[cc92] - wy[aa92]) - (wx[cc92] - wx[aa92]) * (wy[bb92] - wy[aa92]) < 0.0) {
                                                                        compid90[tt92] = cid90;
                                                                        if (sp90 < 8192) stack90[sp90++] = tt92;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                        if (sz90 > bestsz90) { bestsz90 = sz90; bestid90 = cid90; }
                                                        ++cid90;
                                                    }
                                                    for (tf92 = 0; tf92 < cut.triangle_count; ++tf92)
                                                        if (compid90[tf92] == bestid90) incomp90[tf92] = 1;
                                                    free(compid90);
                                                }
                                            }
                                            /* two rings (snapshot-based expansion) */
                                            {
                                                size_t tf93, sj90;
                                                int kk93, ring90;
                                                uint8_t *ring1snap90 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                                for (ring90 = 0; ring90 < 2; ++ring90) {
                                                    uint8_t *src90 = ring90 == 0 ? incomp90 : ring1snap90;
                                                    if (ring90 == 1 && ring1snap90) memcpy(ring1snap90, inring90, cut.triangle_count);
                                                    for (tf93 = 0; tf93 < cut.triangle_count; ++tf93) {
                                                        if (!src90[tf93]) continue;
                                                        for (kk93 = 0; kk93 < 3; ++kk93) {
                                                            uint32_t vv93 = cut.indices[3 * tf93 + (size_t)kk93];
                                                            for (sj90 = voff90[vv93]; sj90 < voff90[vv93] + vcnt90[vv93]; ++sj90)
                                                                inring90[vtf90[sj90]] = 1;
                                                        }
                                                    }
                                                }
                                                free(ring1snap90);
                                            }
                                            /* interior vars + representative positions */
                                            {
                                                size_t capv90 = V + nsvert;
                                                double *vposx90 = (double *)malloc(capv90 * sizeof(double));
                                                double *vposy90 = (double *)malloc(capv90 * sizeof(double));
                                                int *vvoid90 = (int *)malloc(capv90 * sizeof(int));
                                                int *vreps90 = (int *)malloc(capv90 * sizeof(int));
                                                uint8_t *vseen90 = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                                uint8_t *vseenV90 = (uint8_t *)calloc(V ? V : 1, 1);
                                                if (vposx90 && vposy90 && vvoid90 && vreps90 && vseen90 && vseenV90) {
                                                    size_t nvar90 = 0, tf94;
                                                    for (tf94 = 0; tf94 < cut.triangle_count; ++tf94) {
                                                        int kk94;
                                                        if (!incomp90[tf94] && !inring90[tf94]) continue;
                                                        for (kk94 = 0; kk94 < 3; ++kk94) {
                                                            uint32_t vi94 = cut.indices[3 * tf94 + (size_t)kk94];
                                                            int si94 = sidx[vi94];
                                                            if (si94 >= 0) {
                                                                int rr94 = sroot[si94];
                                                                if (vseen90[rr94]) continue;
                                                                vseen90[rr94] = 1;
                                                                vvoid90[nvar90] = rr94;
                                                                vreps90[nvar90] = si94;
                                                                vposx90[nvar90] = wx[vi94];
                                                                vposy90[nvar90] = wy[vi94];
                                                                ++nvar90;
                                                            } else {
                                                                if (vseenV90[vi94]) continue;
                                                                vseenV90[vi94] = 1;
                                                                vvoid90[nvar90] = -2 - (int)vi94;
                                                                vreps90[nvar90] = -1;
                                                                vposx90[nvar90] = wx[vi94];
                                                                vposy90[nvar90] = wy[vi94];
                                                                ++nvar90;
                                                            }
                                                            if (nvar90 >= capv90) break;
                                                        }
                                                        if (nvar90 >= capv90) break;
                                                    }
                                                    /* classify interior: all incident tris of var copies in comp+ring */
                                                    {
                                                        uint8_t *isint90 = (uint8_t *)calloc(nvar90 ? nvar90 : 1, 1);
                                                        size_t vi95;
                                                        if (isint90) {
                                                            for (vi95 = 0; vi95 < nvar90; ++vi95) {
                                                                int allin95 = 1;
                                                                if (vvoid90[vi95] >= 0) {
                                                                    int rr95 = vvoid90[vi95];
                                                                    size_t ms95, tj95;
                                                                    if (rpin[rr95] && !(cone_rep && cone_rep[rr95]) && !(pin_kind && pin_kind[rr95] == 1)) continue;
                                                                    for (ms95 = 0; ms95 < nsvert && allin95; ++ms95) {
                                                                        if (sroot[ms95] != rr95) continue;
                                                                        for (tj95 = voff90[sverts[ms95]]; tj95 < voff90[sverts[ms95]] + vcnt90[sverts[ms95]]; ++tj95) {
                                                                            uint32_t tt95 = vtf90[tj95];
                                                                            if (!incomp90[tt95] && !inring90[tt95]) allin95 = 0;
                                                                        }
                                                                    }
                                                                } else {
                                                                    uint32_t vid95 = (uint32_t)(-2 - vvoid90[vi95]);
                                                                    size_t tj95;
                                                                    if (ispin[vid95]) continue;
                                                                    for (tj95 = voff90[vid95]; tj95 < voff90[vid95] + vcnt90[vid95]; ++tj95) {
                                                                        uint32_t tt95 = vtf90[tj95];
                                                                        if (!incomp90[tt95] && !inring90[tt95]) allin95 = 0;
                                                                    }
                                                                }
                                                                if (allin95) isint90[vi95] = 1;
                                                            }
                                                            /* clusters over interior vars by representative pos */
                                                            {
                                                                double cax90 = 0.0, cay90 = 0.0, cbx90 = 0.0, cby90 = 0.0;
                                                                size_t ncla90 = 0, nclb90 = 0, vi96;
                                                                int *vclus90 = (int *)calloc(nvar90 ? nvar90 : 1, sizeof(int));
                                                                if (vclus90) {
                                                                    double sax90 = 0.0, say90 = 0.0;
                                                                    size_t ib90 = 0;
                                                                    double bestd90 = -1.0;
                                                                    int it90;
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) if (isint90[vi96]) { sax90 += vposx90[vi96]; say90 += vposy90[vi96]; ++ncla90; }
                                                                    if (ncla90 > 0) { cax90 = sax90 / (double)ncla90; cay90 = say90 / (double)ncla90; }
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                        double dx90, dy90, d90;
                                                                        if (!isint90[vi96]) continue;
                                                                        dx90 = vposx90[vi96] - cax90; dy90 = vposy90[vi96] - cay90;
                                                                        d90 = dx90 * dx90 + dy90 * dy90;
                                                                        if (d90 > bestd90) { bestd90 = d90; ib90 = vi96; }
                                                                    }
                                                                    cbx90 = vposx90[ib90]; cby90 = vposy90[ib90];
                                                                    for (it90 = 0; it90 < 3; ++it90) {
                                                                        double sax90b = 0.0, say90b = 0.0, sbx90 = 0.0, sby90 = 0.0;
                                                                        int na90 = 0, nb90 = 0;
                                                                        for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                            double da90, db90;
                                                                            if (!isint90[vi96]) continue;
                                                                            da90 = (vposx90[vi96] - cax90) * (vposx90[vi96] - cax90) + (vposy90[vi96] - cay90) * (vposy90[vi96] - cay90);
                                                                            db90 = (vposx90[vi96] - cbx90) * (vposx90[vi96] - cbx90) + (vposy90[vi96] - cby90) * (vposy90[vi96] - cby90);
                                                                            vclus90[vi96] = da90 <= db90 ? 0 : 1;
                                                                            if (da90 <= db90) { sax90b += vposx90[vi96]; say90b += vposy90[vi96]; ++na90; }
                                                                            else { sbx90 += vposx90[vi96]; sby90 += vposy90[vi96]; ++nb90; }
                                                                        }
                                                                        if (na90 > 0) { cax90 = sax90b / (double)na90; cay90 = say90b / (double)na90; }
                                                                        if (nb90 > 0) { cbx90 = sbx90 / (double)nb90; cby90 = sby90 / (double)nb90; }
                                                                        ncla90 = (size_t)na90; nclb90 = (size_t)nb90;
                                                                    }
                                                                    (void)nclb90; (void)ncla90;
                                                                    /* save state */
                                                                    for (vi96 = 0; vi96 < V; ++vi96) { savwx90[vi96] = wx[vi96]; savwy90[vi96] = wy[vi96]; }
                                                                    for (vi96 = 0; vi96 < nsvert; ++vi96) { savrepx90[vi96] = repx[vi96]; srepy90[vi96] = repy[vi96]; }
                                                                    /* collapse interior vars to cluster centroid */
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                        double cenx90, ceny90;
                                                                        if (!isint90[vi96]) continue;
                                                                        cenx90 = vclus90[vi96] == 0 ? cax90 : cbx90;
                                                                        ceny90 = vclus90[vi96] == 0 ? cay90 : cby90;
                                                                        if (vvoid90[vi96] >= 0) {
                                                                            int rr96 = vvoid90[vi96];
                                                                            double vx96, vy96;
                                                                            fq_xf_apply(fq_xf_inv(storoot[vreps90[vi96]]), cenx90, ceny90, &vx96, &vy96);
                                                                            repx[rr96] = vx96;
                                                                            repy[rr96] = vy96;
                                                                        } else {
                                                                            uint32_t vid96 = (uint32_t)(-2 - vvoid90[vi96]);
                                                                            wx[vid96] = cenx90;
                                                                            wy[vid96] = ceny90;
                                                                        }
                                                                    }
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                        size_t ms96;
                                                                        if (vvoid90[vi96] < 0 || !isint90[vi96]) continue;
                                                                        for (ms96 = 0; ms96 < nsvert; ++ms96) {
                                                                            if (sroot[ms96] != vvoid90[vi96]) continue;
                                                                            fq_xf_apply(storoot[ms96], repx[vvoid90[vi96]], repy[vvoid90[vi96]],
                                                                                        &wx[sverts[ms96]], &wy[sverts[ms96]]);
                                                                        }
                                                                    }
                                                                    /* Tutte relaxation of interior vars */
                                                                    {
                                                                        int tit90;
                                                                        for (tit90 = 0; tit90 < 300; ++tit90) {
                                                                            size_t vi97;
                                                                            for (vi97 = 0; vi97 < V; ++vi97) { prevx90[vi97] = wx[vi97]; prevy90[vi97] = wy[vi97]; }
                                                                            for (vi97 = 0; vi97 < nvar90; ++vi97) {
                                                                                if (!isint90[vi97]) continue;
                                                                                if (vvoid90[vi97] >= 0) {
                                                                                    int rr97 = vvoid90[vi97];
                                                                                    double tx97 = 0.0, ty97 = 0.0;
                                                                                    int cnt97 = 0;
                                                                                    size_t ms97;
                                                                                    for (ms97 = 0; ms97 < nsvert; ++ms97) {
                                                                                        uint32_t cv97;
                                                                                        size_t tj97;
                                                                                        double ax97 = 0.0, ay97 = 0.0;
                                                                                        int cc97 = 0;
                                                                                        if (sroot[ms97] != rr97) continue;
                                                                                        cv97 = sverts[ms97];
                                                                                        for (tj97 = voff90[cv97]; tj97 < voff90[cv97] + vcnt90[cv97]; ++tj97) {
                                                                                            uint32_t tt97 = vtf90[tj97];
                                                                                            int kk97;
                                                                                            for (kk97 = 0; kk97 < 3; ++kk97) {
                                                                                                uint32_t uu97 = cut.indices[3 * (size_t)tt97 + (size_t)kk97];
                                                                                                if (uu97 == cv97) continue;
                                                                                                ax97 += prevx90[uu97];
                                                                                                ay97 += prevy90[uu97];
                                                                                                ++cc97;
                                                                                            }
                                                                                        }
                                                                                        if (cc97 > 0) {
                                                                                            double vx97, vy97;
                                                                                            fq_xf_apply(fq_xf_inv(storoot[ms97]), ax97 / (double)cc97, ay97 / (double)cc97, &vx97, &vy97);
                                                                                            tx97 += vx97;
                                                                                            ty97 += vy97;
                                                                                            ++cnt97;
                                                                                        }
                                                                                    }
                                                                                    if (cnt97 > 0) {
                                                                                        repx[rr97] = 0.5 * repx[rr97] + 0.5 * (tx97 / (double)cnt97);
                                                                                        repy[rr97] = 0.5 * repy[rr97] + 0.5 * (ty97 / (double)cnt97);
                                                                                    }
                                                                                } else {
                                                                                    uint32_t vv97 = (uint32_t)(-2 - vvoid90[vi97]);
                                                                                    double ax97 = 0.0, ay97 = 0.0;
                                                                                    int cc97 = 0;
                                                                                    size_t tj97;
                                                                                    for (tj97 = voff90[vv97]; tj97 < voff90[vv97] + vcnt90[vv97]; ++tj97) {
                                                                                        uint32_t tt97 = vtf90[tj97];
                                                                                        int kk97;
                                                                                        for (kk97 = 0; kk97 < 3; ++kk97) {
                                                                                            uint32_t uu97 = cut.indices[3 * (size_t)tt97 + (size_t)kk97];
                                                                                            if (uu97 == vv97) continue;
                                                                                            ax97 += prevx90[uu97];
                                                                                            ay97 += prevy90[uu97];
                                                                                            ++cc97;
                                                                                        }
                                                                                    }
                                                                                    if (cc97 > 0) {
                                                                                        wx[vv97] = 0.5 * wx[vv97] + 0.5 * (ax97 / (double)cc97);
                                                                                        wy[vv97] = 0.5 * wy[vv97] + 0.5 * (ay97 / (double)cc97);
                                                                                    }
                                                                                }
                                                                            }
                                                                            for (vi97 = 0; vi97 < nvar90; ++vi97) {
                                                                                size_t ms97;
                                                                                if (vvoid90[vi97] < 0 || !isint90[vi97]) continue;
                                                                                for (ms97 = 0; ms97 < nsvert; ++ms97) {
                                                                                    if (sroot[ms97] != vvoid90[vi97]) continue;
                                                                                    fq_xf_apply(storoot[ms97], repx[vvoid90[vi97]], repy[vvoid90[vi97]],
                                                                                                &wx[sverts[ms97]], &wy[sverts[ms97]]);
                                                                                }
                                                                            }
                                                                        }
                                                                    }
                                                                    /* evaluate + accept/reject */
                                                                    {
                                                                        size_t nf_new90 = 0, tf98;
                                                                        for (tf98 = 0; tf98 < cut.triangle_count; ++tf98) {
                                                                            uint32_t a98 = cut.indices[3 * tf98], b98 = cut.indices[3 * tf98 + 1], c98 = cut.indices[3 * tf98 + 2];
                                                                            if ((wx[b98] - wx[a98]) * (wy[c98] - wy[a98]) - (wx[c98] - wx[a98]) * (wy[b98] - wy[a98]) < 0.0) ++nf_new90;
                                                                        }
                                                                        if (nf_new90 < nf90) {
                                                                            nf90 = nf_new90;
                                                                        } else {
                                                                            for (vi96 = 0; vi96 < V; ++vi96) { wx[vi96] = savwx90[vi96]; wy[vi96] = savwy90[vi96]; }
                                                                            for (vi96 = 0; vi96 < nsvert; ++vi96) { repx[vi96] = savrepx90[vi96]; repy[vi96] = srepy90[vi96]; }
                                                                        }
                                                                        if (getenv("FQ_DEBUG"))
                                                                            fprintf(stderr, "fq: pocket reseed2 flips -> %zu before=%zu\n", nf_new90, nf90);
                                                                    }
                                                                    free(vclus90);
                                                                }
                                                            }
                                                            free(isint90);
                                                        }
                                                        free(vposx90); free(vposy90); free(vvoid90); free(vreps90); free(vseen90); free(vseenV90);
                                                    }
                                                }
                                            }
                                        }
                                        free(vcnt90); free(voff90); free(vtf90); free(prevx90); free(prevy90);
                                        free(savwx90); free(savwy90); free(savrepx90); free(srepy90);
                                        free(incomp90); free(inring90);
                                    }
                                }
                                /* Joint (reps,t) penalized search: rep moves and integer
                                 * t deltas scored by flips*10 + total defect magnitude. */
                                {
                                    size_t nf80 = 0, tf80;
                                    for (tf80 = 0; tf80 < cut.triangle_count; ++tf80) {
                                        uint32_t a80 = cut.indices[3 * tf80], b80 = cut.indices[3 * tf80 + 1], c80 = cut.indices[3 * tf80 + 2];
                                        if ((wx[b80] - wx[a80]) * (wy[c80] - wy[a80]) - (wx[c80] - wx[a80]) * (wy[b80] - wy[a80]) < 0.0) ++nf80;
                                    }
                                    if (nf80 > 0 && parent && topar && storoot && sroot) {
                                        uint8_t *is_tree80 = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        fq_xform *rowfx80 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        fq_xform *rowreq80 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        int *rowroot80 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        double *defcur80 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        size_t *rowoff80 = (size_t *)calloc(nsvert + 1, sizeof(size_t));
                                        size_t *rowlist80 = (size_t *)malloc((np ? 2 * np : 1) * sizeof(size_t));
                                        uint32_t *vcnt80 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff80 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf80 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *tstamp80 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                        uint32_t *fliplist80 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *flippos80 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                                        double *odx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *ody80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *dispv80 = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *bwx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *bwy80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *brepx80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *brepy80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *savptx80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *savpty80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *tsavwx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *tsavwy80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *tsavrepx80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *tsavrepy80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *tsavptx80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *tsavpty80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        if (is_tree80 && rowfx80 && rowreq80 && rowroot80 && defcur80 && rowoff80 && rowlist80 &&
                                            vcnt80 && voff80 && vtf80 && tstamp80 && fliplist80 && flippos80 &&
                                            odx80 && ody80 && dispv80 && bwx80 && bwy80 && brepx80 && brepy80 && savptx80 && savpty80 &&
                                            tsavwx80 && tsavwy80 && tsavrepx80 && tsavrepy80 && tsavptx80 && tsavpty80) {
                                            size_t nrows80 = 0, nfl80 = 0;
                                            double Rtot80 = 0.0, curS80, bestS80;
                                            size_t curfl80 = 0;
                                            int stamp80 = 0;
                                            uint32_t rng80 = 987654321u;
                                            int iter80;
                                            size_t since_best80 = 0;
                                            /* CSR vert->tris */
                                            for (tf80 = 0; tf80 < cut.triangle_count; ++tf80)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt80[cut.indices[3 * tf80 + si2]]++;
                                            voff80[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff80[si2 + 1] = voff80[si2] + vcnt80[si2];
                                            memset(vcnt80, 0, V * sizeof(uint32_t));
                                            for (tf80 = 0; tf80 < cut.triangle_count; ++tf80)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf80 + si2];
                                                    vtf80[voff80[vtx] + vcnt80[vtx]++] = (uint32_t)tf80;
                                                }
                                            for (si2 = 0; si2 < V; ++si2) { odx80[si2] = wx[si2]; ody80[si2] = wy[si2]; }
                                            /* forest + defect rows (all back edges) */
                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree80);
                                            {
                                                size_t ii80;
                                                int e80;
                                                size_t *rowfill80 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                for (ii80 = 0; ii80 < np; ++ii80) {
                                                    for (e80 = 0; e80 < 2; ++e80) {
                                                        size_t ci80 = 2 * ii80 + (size_t)e80;
                                                        fq_xform fx80, fy80, req80;
                                                        int rx80, ry80;
                                                        double ax80, ay80, bx80, by80;
                                                        if (is_tree80[ci80]) continue;
                                                        fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                               parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                        rowfx80[nrows80] = fx80;
                                                        rowreq80[nrows80] = req80;
                                                        rowroot80[nrows80] = rx80;
                                                        fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                        fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                        defcur80[2 * nrows80] = ax80 - bx80;
                                                        defcur80[2 * nrows80 + 1] = ay80 - by80;
                                                        Rtot80 += hypot(ax80 - bx80, ay80 - by80);
                                                        ++nrows80;
                                                    }
                                                }
                                                for (ii80 = 0; ii80 < nrows80; ++ii80) rowoff80[rowroot80[ii80] + 1]++;
                                                for (ii80 = 0; ii80 < nsvert; ++ii80) rowoff80[ii80 + 1] += rowoff80[ii80];
                                                if (rowfill80) {
                                                    for (ii80 = 0; ii80 < nsvert; ++ii80) rowfill80[ii80] = rowoff80[ii80];
                                                    for (ii80 = 0; ii80 < nrows80; ++ii80)
                                                        rowlist80[rowfill80[rowroot80[ii80]]++] = ii80;
                                                    free(rowfill80);
                                                }
                                            }
                                            /* flipped list init */
                                            {
                                                size_t tf81;
                                                nfl80 = 0;
                                                for (tf81 = 0; tf81 < cut.triangle_count; ++tf81) flippos80[tf81] = -1;
                                                for (tf81 = 0; tf81 < cut.triangle_count; ++tf81) {
                                                    uint32_t a81 = cut.indices[3 * tf81], b81 = cut.indices[3 * tf81 + 1], c81 = cut.indices[3 * tf81 + 2];
                                                    if ((wx[b81] - wx[a81]) * (wy[c81] - wy[a81]) - (wx[c81] - wx[a81]) * (wy[b81] - wy[a81]) < 0.0) {
                                                        flippos80[tf81] = (int)nfl80;
                                                        fliplist80[nfl80++] = (uint32_t)tf81;
                                                    }
                                                }
                                                curfl80 = nfl80;
                                            }
                                            curS80 = (double)curfl80 * 10.0 + Rtot80;
                                            bestS80 = curS80;
                                            for (si2 = 0; si2 < V; ++si2) { bwx80[si2] = wx[si2]; bwy80[si2] = wy[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx80[si2] = repx[si2]; brepy80[si2] = repy[si2]; }
                                            for (si2 = 0; si2 < np; ++si2) { savptx80[si2] = ptx[si2]; savpty80[si2] = pty[si2]; }
                                            for (iter80 = 0; iter80 < 120000; ++iter80) {
                                                int is_t80;
                                                if (curfl80 == 0 && Rtot80 < 1e-9) break;
                                                if (++since_best80 > 4000) {
                                                    size_t tf82;
                                                    for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx80[si2]; wy[si2] = bwy80[si2]; }
                                                    for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx80[si2]; repy[si2] = brepy80[si2]; }
                                                    for (si2 = 0; si2 < np; ++si2) { ptx[si2] = savptx80[si2]; pty[si2] = savpty80[si2]; }
                                                    dispv80[0] = dispv80[0];
                                                    {
                                                        double dc80 = 0.0;
                                                        size_t vi80;
                                                        for (vi80 = 0; vi80 < V; ++vi80) {
                                                            dispv80[vi80] = hypot(wx[vi80] - odx80[vi80], wy[vi80] - ody80[vi80]);
                                                            dc80 += dispv80[vi80];
                                                        }
                                                        (void)dc80;
                                                    }
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree80);
                                                    {
                                                        size_t s80;
                                                        for (s80 = 0; s80 < nsvert; ++s80) {
                                                            double ox80, oy80;
                                                            sroot[s80] = fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                            fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80, &oy80);
                                                            wx[sverts[s80]] = ox80;
                                                            wy[sverts[s80]] = oy80;
                                                        }
                                                    }
                                                    /* rebuild rows/defects/flips for restored t */
                                                    nrows80 = 0;
                                                    Rtot80 = 0.0;
                                                    {
                                                        size_t ii80;
                                                        int e80;
                                                        size_t *rowfill80 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                        for (ii80 = 0; ii80 <= nsvert; ++ii80) rowoff80[ii80] = 0;
                                                        for (ii80 = 0; ii80 < np; ++ii80) {
                                                            for (e80 = 0; e80 < 2; ++e80) {
                                                                size_t ci80 = 2 * ii80 + (size_t)e80;
                                                                fq_xform fx80, fy80, req80;
                                                                int rx80, ry80;
                                                                double ax80, ay80, bx80, by80;
                                                                if (is_tree80[ci80]) continue;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                       parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                rowfx80[nrows80] = fx80;
                                                                rowreq80[nrows80] = req80;
                                                                rowroot80[nrows80] = rx80;
                                                                fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                                fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                                defcur80[2 * nrows80] = ax80 - bx80;
                                                                defcur80[2 * nrows80 + 1] = ay80 - by80;
                                                                Rtot80 += hypot(ax80 - bx80, ay80 - by80);
                                                                ++nrows80;
                                                            }
                                                        }
                                                        for (ii80 = 0; ii80 < nrows80; ++ii80) rowoff80[rowroot80[ii80] + 1]++;
                                                        for (ii80 = 1; ii80 <= nsvert; ++ii80) rowoff80[ii80] += rowoff80[ii80 - 1];
                                                        if (rowfill80) {
                                                            size_t rr80;
                                                            for (rr80 = 0; rr80 < nsvert; ++rr80) rowfill80[rr80] = rowoff80[rr80];
                                                            for (rr80 = 0; rr80 < nrows80; ++rr80)
                                                                rowlist80[rowfill80[rowroot80[rr80]]++] = rr80;
                                                            free(rowfill80);
                                                        }
                                                    }
                                                    nfl80 = 0;
                                                    for (tf82 = 0; tf82 < cut.triangle_count; ++tf82) flippos80[tf82] = -1;
                                                    for (tf82 = 0; tf82 < cut.triangle_count; ++tf82) {
                                                        uint32_t a82 = cut.indices[3 * tf82], b82 = cut.indices[3 * tf82 + 1], c82 = cut.indices[3 * tf82 + 2];
                                                        if ((wx[b82] - wx[a82]) * (wy[c82] - wy[a82]) - (wx[c82] - wx[a82]) * (wy[b82] - wy[a82]) < 0.0) {
                                                            flippos80[tf82] = (int)nfl80;
                                                            fliplist80[nfl80++] = (uint32_t)tf82;
                                                        }
                                                    }
                                                    curfl80 = nfl80;
                                                    curS80 = (double)curfl80 * 10.0 + Rtot80;
                                                    since_best80 = 0;
                                                }
                                                rng80 = rng80 * 1664525u + 1013904223u;
                                                is_t80 = ((rng80 >> 16) & 3u) == 0;
                                                if (is_t80) {
                                                    /* t-delta trial */
                                                    size_t var80 = (size_t)((rng80 >> 8) % (uint32_t)(2 * np));
                                                    double delta80 = ((rng80 >> 4) & 1u) ? 1.0 : -1.0;
                                                    double *savwx80 = tsavwx80, *savwy80 = tsavwy80;
                                                    size_t sj80;
                                                    double newR80 = 0.0;
                                                    size_t nf_new80 = 0, tf83;
                                                    (void)savwx80; (void)savwy80;
                                                    /* save full state into sav arrays (reuse bwx/bwy only for wx/wy; reps/ptx saved separately below) */
                                                    for (sj80 = 0; sj80 < V; ++sj80) { savwx80[sj80] = wx[sj80]; savwy80[sj80] = wy[sj80]; }
                                                    for (sj80 = 0; sj80 < nsvert; ++sj80) { tsavrepx80[sj80] = repx[sj80]; tsavrepy80[sj80] = repy[sj80]; }
                                                    for (sj80 = 0; sj80 < np; ++sj80) { tsavptx80[sj80] = ptx[sj80]; tsavpty80[sj80] = pty[sj80]; }
                                                    if (var80 % 2 == 0) ptx[var80 / 2] += delta80;
                                                    else pty[var80 / 2] += delta80;
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    /* pin recompute */
                                                    {
                                                        size_t ii80;
                                                        int e80;
                                                        for (ii80 = 0; ii80 < np; ++ii80) {
                                                            for (e80 = 0; e80 < 2; ++e80) {
                                                                fq_xform fx80, fy80, req80;
                                                                int rx80, ry80;
                                                                double a1_80, b1_80, c1_80, d1_80, a2_80, b2_80, c2_80, d2_80, det80, rhsx80, rhsy80;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                       parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                if (fx80.m == req80.m) continue;
                                                                fq_rot_matrix(fx80.m, &a1_80, &b1_80, &c1_80, &d1_80);
                                                                fq_rot_matrix(req80.m, &a2_80, &b2_80, &c2_80, &d2_80);
                                                                a1_80 -= a2_80; b1_80 -= b2_80; c1_80 -= c2_80; d1_80 -= d2_80;
                                                                rhsx80 = req80.x - fx80.x;
                                                                rhsy80 = req80.y - fx80.y;
                                                                det80 = a1_80 * d1_80 - b1_80 * c1_80;
                                                                if (fabs(det80) > 1e-12) {
                                                                    repx[rx80] = (rhsx80 * d1_80 - rhsy80 * b1_80) / det80;
                                                                    repy[rx80] = (a1_80 * rhsy80 - c1_80 * rhsx80) / det80;
                                                                }
                                                            }
                                                        }
                                                    }
                                                    {
                                                        size_t s80;
                                                        for (s80 = 0; s80 < nsvert; ++s80) {
                                                            double ox80, oy80;
                                                            sroot[s80] = fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                            fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80, &oy80);
                                                            wx[sverts[s80]] = ox80;
                                                            wy[sverts[s80]] = oy80;
                                                        }
                                                    }
                                                    /* defects under trial t */
                                                    {
                                                        size_t ii80;
                                                        int e80;
                                                        fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree80);
                                                        for (ii80 = 0; ii80 < np; ++ii80) {
                                                            for (e80 = 0; e80 < 2; ++e80) {
                                                                size_t ci80 = 2 * ii80 + (size_t)e80;
                                                                fq_xform fx80, fy80, req80;
                                                                int rx80, ry80;
                                                                double ax80, ay80, bx80, by80;
                                                                if (is_tree80[ci80]) continue;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                       parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                                fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                                newR80 += hypot(ax80 - bx80, ay80 - by80);
                                                            }
                                                        }
                                                    }
                                                    for (tf83 = 0; tf83 < cut.triangle_count; ++tf83) {
                                                        uint32_t a83 = cut.indices[3 * tf83], b83 = cut.indices[3 * tf83 + 1], c83 = cut.indices[3 * tf83 + 2];
                                                        if ((wx[b83] - wx[a83]) * (wy[c83] - wy[a83]) - (wx[c83] - wx[a83]) * (wy[b83] - wy[a83]) < 0.0) ++nf_new80;
                                                    }
                                                    {
                                                        double sc_new80 = (double)nf_new80 * 10.0 + newR80;
                                                        if (sc_new80 < curS80 - 1e-12 || (fabs(sc_new80 - curS80) <= 1e-12 && ((rng80 >> 16) & 1u))) {
                                                            curS80 = sc_new80;
                                                            curfl80 = nf_new80;
                                                            Rtot80 = newR80;
                                                            /* rebuild rows/defects/flip-list for new t */
                                                            {
                                                                size_t ii80;
                                                                int e80;
                                                                nrows80 = 0;
                                                                Rtot80 = 0.0;
                                                                for (ii80 = 0; ii80 < np; ++ii80) {
                                                                    for (e80 = 0; e80 < 2; ++e80) {
                                                                        size_t ci80 = 2 * ii80 + (size_t)e80;
                                                                        fq_xform fx80, fy80, req80;
                                                                        int rx80, ry80;
                                                                        double ax80, ay80, bx80, by80;
                                                                        if (is_tree80[ci80]) continue;
                                                                        fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                               parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                        rowfx80[nrows80] = fx80;
                                                                        rowreq80[nrows80] = req80;
                                                                        rowroot80[nrows80] = rx80;
                                                                        fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                                        fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                                        defcur80[2 * nrows80] = ax80 - bx80;
                                                                        defcur80[2 * nrows80 + 1] = ay80 - by80;
                                                                        Rtot80 += hypot(ax80 - bx80, ay80 - by80);
                                                                        ++nrows80;
                                                                    }
                                                                }
                                                                for (ii80 = 0; ii80 <= nsvert; ++ii80) rowoff80[ii80] = 0;
                                                                for (ii80 = 0; ii80 < nrows80; ++ii80) rowoff80[rowroot80[ii80] + 1]++;
                                                                for (ii80 = 0; ii80 < nsvert; ++ii80) rowoff80[ii80 + 1] += rowoff80[ii80];
                                                                {
                                                                    size_t *rowfill80 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                                    if (rowfill80) {
                                                                        size_t rr80;
                                                                        for (rr80 = 0; rr80 < nsvert; ++rr80) rowfill80[rr80] = rowoff80[rr80];
                                                                        for (rr80 = 0; rr80 < nrows80; ++rr80)
                                                                            rowlist80[rowfill80[rowroot80[rr80]]++] = rr80;
                                                                        free(rowfill80);
                                                                    }
                                                                }
                                                            }
                                                            nfl80 = 0;
                                                            for (tf83 = 0; tf83 < cut.triangle_count; ++tf83) flippos80[tf83] = -1;
                                                            for (tf83 = 0; tf83 < cut.triangle_count; ++tf83) {
                                                                uint32_t a83 = cut.indices[3 * tf83], b83 = cut.indices[3 * tf83 + 1], c83 = cut.indices[3 * tf83 + 2];
                                                                if ((wx[b83] - wx[a83]) * (wy[c83] - wy[a83]) - (wx[c83] - wx[a83]) * (wy[b83] - wy[a83]) < 0.0) {
                                                                    flippos80[tf83] = (int)nfl80;
                                                                    fliplist80[nfl80++] = (uint32_t)tf83;
                                                                }
                                                            }
                                                            curfl80 = nfl80;
                                                            curS80 = (double)curfl80 * 10.0 + Rtot80;
                                                            {
                                                                size_t s80d;
                                                                for (s80d = 0; s80d < nsvert; ++s80d)
                                                                    dispv80[sverts[s80d]] = hypot(wx[sverts[s80d]] - odx80[sverts[s80d]], wy[sverts[s80d]] - ody80[sverts[s80d]]);
                                                            }
                                                            if (curS80 < bestS80 - 1e-12) {
                                                                bestS80 = curS80;
                                                                for (sj80 = 0; sj80 < V; ++sj80) { bwx80[sj80] = wx[sj80]; bwy80[sj80] = wy[sj80]; }
                                                                for (sj80 = 0; sj80 < nsvert; ++sj80) { brepx80[sj80] = repx[sj80]; brepy80[sj80] = repy[sj80]; }
                                                                for (sj80 = 0; sj80 < np; ++sj80) { savptx80[sj80] = ptx[sj80]; savpty80[sj80] = pty[sj80]; }
                                                                since_best80 = 0;
                                                            }
                                                        } else {
                                                            for (sj80 = 0; sj80 < V; ++sj80) { wx[sj80] = savwx80[sj80]; wy[sj80] = savwy80[sj80]; }
                                                            for (sj80 = 0; sj80 < nsvert; ++sj80) { repx[sj80] = tsavrepx80[sj80]; repy[sj80] = tsavrepy80[sj80]; }
                                                            for (sj80 = 0; sj80 < np; ++sj80) { ptx[sj80] = tsavptx80[sj80]; pty[sj80] = tsavpty80[sj80]; }
                                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                            {
                                                                size_t s80;
                                                                for (s80 = 0; s80 < nsvert; ++s80)
                                                                    sroot[s80] = fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                            }
                                                        }
                                                    }
                                                } else {
                                                    /* rep move trial (like stochastic1 but joint score) */
                                                    uint32_t tf84;
                                                    int corner84, sidx84, root84, isrep84;
                                                    uint32_t vi84, va84, vb84;
                                                    double gu84, gv84, tstar84, denom84, scale84, mx84, my84;
                                                    uint32_t affv84[512];
                                                    double savx84[512], savy84[512];
                                                    size_t naff84 = 0, sj84;
                                                    int before84 = 0, after84 = 0;
                                                    double saved_rx84 = 0.0, saved_ry84 = 0.0, saved_x84 = 0.0, saved_y84 = 0.0;
                                                    double rbefore84 = 0.0, rafter84 = 0.0, newdisp84 = 0.0, maxdisp84 = 0.0;
                                                    uint32_t afftri84[512];
                                                    size_t nafftri84 = 0;
                                                    if (nfl80 == 0) { curfl80 = 0; break; }
                                                    rng80 = rng80 * 1664525u + 1013904223u;
                                                    tf84 = fliplist80[(size_t)((rng80 >> 16) % (uint32_t)nfl80)];
                                                    rng80 = rng80 * 1664525u + 1013904223u;
                                                    corner84 = (int)((rng80 >> 16) % 3u);
                                                    vi84 = cut.indices[3 * (size_t)tf84 + (size_t)corner84];
                                                    va84 = cut.indices[3 * (size_t)tf84 + (size_t)((corner84 + 1) % 3)];
                                                    vb84 = cut.indices[3 * (size_t)tf84 + (size_t)((corner84 + 2) % 3)];
                                                    sidx84 = sidx[vi84];
                                                    root84 = sidx84 >= 0 ? sroot[sidx84] : -1;
                                                    isrep84 = sidx84 >= 0;
                                                    if (!(isrep84 && rpin[root84] && !(cone_rep && cone_rep[root84]) && !(pin_kind && pin_kind[root84] == 1)) &&
                                                        !(!isrep84 && ispin[vi84])) {
                                                        double a0_84 = (wx[cut.indices[3 * (size_t)tf84 + 1]] - wx[cut.indices[3 * (size_t)tf84]]) * (wy[cut.indices[3 * (size_t)tf84 + 2]] - wy[cut.indices[3 * (size_t)tf84]]) -
                                                                       (wx[cut.indices[3 * (size_t)tf84 + 2]] - wx[cut.indices[3 * (size_t)tf84]]) * (wy[cut.indices[3 * (size_t)tf84 + 1]] - wy[cut.indices[3 * (size_t)tf84]]);
                                                        gu84 = wy[va84] - wy[vb84];
                                                        gv84 = wx[vb84] - wx[va84];
                                                        denom84 = gu84 * gu84 + gv84 * gv84;
                                                        if (denom84 >= 1e-30 && a0_84 < 0.0) {
                                                            tstar84 = -a0_84 / denom84;
                                                            if (tstar84 > 0.0) {
                                                                rng80 = rng80 * 1664525u + 1013904223u;
                                                                scale84 = 0.3 + 2.7 * (double)((rng80 >> 16) & 1023u) / 1023.0;
                                                                rng80 = rng80 * 1664525u + 1013904223u;
                                                                if (((rng80 >> 16) & 3u) == 0) {
                                                                    double ang84 = 6.283185307179586 * (double)((rng80 >> 8) & 1023u) / 1024.0;
                                                                    double mag84 = scale84 * tstar84 * sqrt(denom84);
                                                                    mx84 = mag84 * cos(ang84);
                                                                    my84 = mag84 * sin(ang84);
                                                                } else {
                                                                    mx84 = scale84 * tstar84 * gu84;
                                                                    my84 = scale84 * tstar84 * gv84;
                                                                }
                                                                {
                                                                    double mag84c = hypot(mx84, my84);
                                                                    if (mag84c > 4.0) { mx84 *= 4.0 / mag84c; my84 *= 4.0 / mag84c; }
                                                                }
                                                                if (isrep84) {
                                                                    size_t ms84;
                                                                    for (ms84 = 0; ms84 < nsvert; ++ms84)
                                                                        if (sroot[ms84] == root84 && naff84 < 512) affv84[naff84++] = sverts[ms84];
                                                                } else affv84[naff84++] = vi84;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) { savx84[sj84] = wx[affv84[sj84]]; savy84[sj84] = wy[affv84[sj84]]; }
                                                                if (isrep84) { saved_rx84 = repx[root84]; saved_ry84 = repy[root84]; }
                                                                else { saved_x84 = wx[vi84]; saved_y84 = wy[vi84]; }
                                                                ++stamp80;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) {
                                                                    size_t tj84;
                                                                    for (tj84 = voff80[affv84[sj84]]; tj84 < voff80[affv84[sj84]] + vcnt80[affv84[sj84]]; ++tj84) {
                                                                        uint32_t tt84 = vtf80[tj84];
                                                                        uint32_t aa84, bb84, cc84;
                                                                        if (tstamp80[tt84] == stamp80) continue;
                                                                        tstamp80[tt84] = stamp80;
                                                                        if (nafftri84 < 512) afftri84[nafftri84++] = tt84;
                                                                        aa84 = cut.indices[3 * (size_t)tt84]; bb84 = cut.indices[3 * (size_t)tt84 + 1]; cc84 = cut.indices[3 * (size_t)tt84 + 2];
                                                                        if ((wx[bb84] - wx[aa84]) * (wy[cc84] - wy[aa84]) - (wx[cc84] - wx[aa84]) * (wy[bb84] - wy[aa84]) < 0.0) ++before84;
                                                                    }
                                                                }
                                                                if (isrep84) {
                                                                    size_t r84i;
                                                                    for (r84i = rowoff80[root84]; r84i < rowoff80[root84 + 1]; ++r84i) {
                                                                        size_t row84 = rowlist80[r84i];
                                                                        rbefore84 += hypot(defcur80[2 * row84], defcur80[2 * row84 + 1]);
                                                                    }
                                                                }
                                                                if (isrep84) {
                                                                    double drx84 = mx84, dry84 = my84;
                                                                    size_t ms84;
                                                                    fq_rot_vec((4 - storoot[sidx84].m) & 3, &drx84, &dry84);
                                                                    repx[root84] += drx84;
                                                                    repy[root84] += dry84;
                                                                    if (cone_rep && cone_rep[root84]) {
                                                                        repx[root84] = floor(repx[root84] + 0.5);
                                                                        repy[root84] = floor(repy[root84] + 0.5);
                                                                    }
                                                                    for (ms84 = 0; ms84 < nsvert; ++ms84) {
                                                                        if (sroot[ms84] != root84) continue;
                                                                        fq_xf_apply(storoot[ms84], repx[root84], repy[root84],
                                                                                    &wx[sverts[ms84]], &wy[sverts[ms84]]);
                                                                    }
                                                                } else {
                                                                    wx[vi84] += mx84;
                                                                    wy[vi84] += my84;
                                                                }
                                                                newdisp84 = 0.0;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) {
                                                                    double nd84 = hypot(wx[affv84[sj84]] - odx80[affv84[sj84]], wy[affv84[sj84]] - ody80[affv84[sj84]]);
                                                                    newdisp84 += nd84 - dispv80[affv84[sj84]];
                                                                    if (nd84 > maxdisp84) maxdisp84 = nd84;
                                                                }
                                                                /* dispv80 is stale-prone: recompute dispcur delta via nd84 sum vs saved dispv */
                                                                {
                                                                    size_t sj84b;
                                                                    double ndisp84 = 0.0;
                                                                    for (sj84b = 0; sj84b < naff84; ++sj84b)
                                                                        ndisp84 += hypot(wx[affv84[sj84b]] - odx80[affv84[sj84b]], wy[affv84[sj84b]] - ody80[affv84[sj84b]]) - dispv80[affv84[sj84b]];
                                                                    newdisp84 = ndisp84;
                                                                }
                                                                ++stamp80;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) {
                                                                    size_t tj84;
                                                                    for (tj84 = voff80[affv84[sj84]]; tj84 < voff80[affv84[sj84]] + vcnt80[affv84[sj84]]; ++tj84) {
                                                                        uint32_t tt84 = vtf80[tj84];
                                                                        uint32_t aa84, bb84, cc84;
                                                                        if (tstamp80[tt84] == stamp80) continue;
                                                                        tstamp80[tt84] = stamp80;
                                                                        aa84 = cut.indices[3 * (size_t)tt84]; bb84 = cut.indices[3 * (size_t)tt84 + 1]; cc84 = cut.indices[3 * (size_t)tt84 + 2];
                                                                        if ((wx[bb84] - wx[aa84]) * (wy[cc84] - wy[aa84]) - (wx[cc84] - wx[aa84]) * (wy[bb84] - wy[aa84]) < 0.0) ++after84;
                                                                    }
                                                                }
                                                                if (isrep84) {
                                                                    size_t r84i;
                                                                    for (r84i = rowoff80[root84]; r84i < rowoff80[root84 + 1]; ++r84i) {
                                                                        size_t row84 = rowlist80[r84i];
                                                                        double ax84, ay84, bx84, by84;
                                                                        fq_xf_apply(rowfx80[row84], repx[root84], repy[root84], &ax84, &ay84);
                                                                        fq_xf_apply(rowreq80[row84], repx[root84], repy[root84], &bx84, &by84);
                                                                        rafter84 += hypot(ax84 - bx84, ay84 - by84);
                                                                    }
                                                                }
                                                                {
                                                                    double sc_before84 = (double)before84 * 10.0 + rbefore84;
                                                                    double sc_after84 = (double)after84 * 10.0 + rafter84;
                                                                    int accept84 = 0;
                                                                    double dispcur84 = 0.0;
                                                                    size_t di84;
                                                                    for (di84 = 0; di84 < V; ++di84) dispcur84 += dispv80[di84];
                                                                    dispcur84 += newdisp84;
                                                                    if (sc_after84 < sc_before84 - 1e-12) {
                                                                        if (dispcur84 <= 4000.0 && maxdisp84 <= 20.0) accept84 = 1;
                                                                    } else if (fabs(sc_after84 - sc_before84) <= 1e-12 && ((rng80 >> 16) & 1u) && dispcur84 <= 3500.0 && maxdisp84 <= 8.0) accept84 = 1;
                                                                    else if (sc_after84 > sc_before84 && sc_after84 - sc_before84 <= 20.0 && ((rng80 >> 16) & 3u) == 0 && dispcur84 <= 2500.0 && maxdisp84 <= 8.0) accept84 = 1;
                                                                    if (accept84) {
                                                                        size_t at84;
                                                                        curfl80 = curfl80 - (size_t)before84 + (size_t)after84;
                                                                        Rtot80 += rafter84 - rbefore84;
                                                                        for (sj84 = 0; sj84 < naff84; ++sj84)
                                                                            dispv80[affv84[sj84]] = hypot(wx[affv84[sj84]] - odx80[affv84[sj84]], wy[affv84[sj84]] - ody80[affv84[sj84]]);
                                                                        if (isrep84) {
                                                                            size_t r84i;
                                                                            for (r84i = rowoff80[root84]; r84i < rowoff80[root84 + 1]; ++r84i) {
                                                                                size_t row84 = rowlist80[r84i];
                                                                                double ax84, ay84, bx84, by84;
                                                                                fq_xf_apply(rowfx80[row84], repx[root84], repy[root84], &ax84, &ay84);
                                                                                fq_xf_apply(rowreq80[row84], repx[root84], repy[root84], &bx84, &by84);
                                                                                defcur80[2 * row84] = ax84 - bx84;
                                                                                defcur80[2 * row84 + 1] = ay84 - by84;
                                                                            }
                                                                        }
                                                                        for (at84 = 0; at84 < nafftri84; ++at84) {
                                                                            uint32_t tt84 = afftri84[at84];
                                                                            uint32_t aa84 = cut.indices[3 * (size_t)tt84], bb84 = cut.indices[3 * (size_t)tt84 + 1], cc84 = cut.indices[3 * (size_t)tt84 + 2];
                                                                            int isf84 = (wx[bb84] - wx[aa84]) * (wy[cc84] - wy[aa84]) - (wx[cc84] - wx[aa84]) * (wy[bb84] - wy[aa84]) < 0.0;
                                                                            if (isf84 && flippos80[tt84] < 0) {
                                                                                flippos80[tt84] = (int)nfl80;
                                                                                fliplist80[nfl80++] = tt84;
                                                                            } else if (!isf84 && flippos80[tt84] >= 0) {
                                                                                int pp84 = flippos80[tt84];
                                                                                uint32_t last84 = fliplist80[nfl80 - 1];
                                                                                fliplist80[pp84] = last84;
                                                                                flippos80[last84] = pp84;
                                                                                flippos80[tt84] = -1;
                                                                                --nfl80;
                                                                            }
                                                                        }
                                                                        curfl80 = nfl80;
                                                                        curS80 = (double)curfl80 * 10.0 + Rtot80;
                                                                        if (curS80 < bestS80 - 1e-12) {
                                                                            bestS80 = curS80;
                                                                            for (di84 = 0; di84 < V; ++di84) { bwx80[di84] = wx[di84]; bwy80[di84] = wy[di84]; }
                                                                            for (di84 = 0; di84 < nsvert; ++di84) { brepx80[di84] = repx[di84]; brepy80[di84] = repy[di84]; }
                                                                            for (di84 = 0; di84 < np; ++di84) { savptx80[di84] = ptx[di84]; savpty80[di84] = pty[di84]; }
                                                                            since_best80 = 0;
                                                                        }
                                                                    } else {
                                                                        for (sj84 = 0; sj84 < naff84; ++sj84) { wx[affv84[sj84]] = savx84[sj84]; wy[affv84[sj84]] = savy84[sj84]; }
                                                                        if (isrep84) { repx[root84] = saved_rx84; repy[root84] = saved_ry84; }
                                                                        else { wx[vi84] = saved_x84; wy[vi84] = saved_y84; }
                                                                    }
                                                                    (void)saved_x84; (void)saved_y84;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                            /* restore best snapshot */
                                            for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx80[si2]; wy[si2] = bwy80[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx80[si2]; repy[si2] = brepy80[si2]; }
                                            for (si2 = 0; si2 < np; ++si2) { ptx[si2] = savptx80[si2]; pty[si2] = savpty80[si2]; }
                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t s80;
                                                for (s80 = 0; s80 < nsvert; ++s80) {
                                                    double ox80, oy80;
                                                    sroot[s80] = fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                    fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80, &oy80);
                                                    wx[sverts[s80]] = ox80;
                                                    wy[sverts[s80]] = oy80;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG")) {
                                                size_t nf80b = 0, tf85;
                                                for (tf85 = 0; tf85 < cut.triangle_count; ++tf85) {
                                                    uint32_t a85 = cut.indices[3 * tf85], b85 = cut.indices[3 * tf85 + 1], c85 = cut.indices[3 * tf85 + 2];
                                                    if ((wx[b85] - wx[a85]) * (wy[c85] - wy[a85]) - (wx[c85] - wx[a85]) * (wy[b85] - wy[a85]) < 0.0) ++nf80b;
                                                }
                                                fprintf(stderr, "fq: joint search flips=%zu Rtot=%.6g bestS=%.6g\n", nf80b, Rtot80, bestS80);
                                            }
                                        }
                                        free(rowfx80); free(rowreq80); free(rowroot80); free(defcur80);
                                        free(rowoff80); free(rowlist80);
                                        free(vcnt80); free(voff80); free(vtf80); free(tstamp80);
                                        free(fliplist80); free(flippos80);
                                        free(odx80); free(ody80); free(dispv80);
                                        free(bwx80); free(bwy80); free(brepx80); free(brepy80);
                                        free(savptx80); free(savpty80);
                                        free(tsavwx80); free(tsavwy80); free(tsavrepx80); free(tsavrepy80); free(tsavptx80); free(tsavpty80);
                                    }
                                }
                                /* Analytic lattice solve: place holonomy fixed points
                                 * at unfolded rep targets via cycle-edge t deltas. */
                                {
                                    size_t nf12 = 0, tf80b;
                                    for (tf80b = 0; tf80b < cut.triangle_count; ++tf80b) {
                                        uint32_t a80b = cut.indices[3 * tf80b], b80b = cut.indices[3 * tf80b + 1], c80b = cut.indices[3 * tf80b + 2];
                                        if ((wx[b80b] - wx[a80b]) * (wy[c80b] - wy[a80b]) - (wx[c80b] - wx[a80b]) * (wy[b80b] - wy[a80b]) < 0.0) ++nf12;
                                    }
                                    if (nf12 > 0 && tgt_repx && tgt_repy && pin_kind && parent && topar && storoot && sroot) {
                                        /* refresh targets to current (joint-end) rep positions */
                                        {
                                            size_t ti81;
                                            for (ti81 = 0; ti81 < nsvert; ++ti81) { tgt_repx[ti81] = repx[ti81]; tgt_repy[ti81] = repy[ti81]; }
                                        }
                                        double *savwx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *savptx80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *savpty80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        if (savwx80 && savwy80 && savrepx80 && srepy80 && savptx80 && savpty80) {
                                            /* collect holonomy roots */
                                            int roots80[256];
                                            size_t nroots80 = 0, si80;
                                            for (si80 = 0; si80 < nsvert && nroots80 < 256; ++si80)
                                                if (pin_kind[si80] == 1) roots80[nroots80++] = (int)si80;
                                            {
                                                size_t ri80;
                                                for (ri80 = 0; ri80 < nroots80; ++ri80) {
                                                    int root80 = roots80[ri80];
                                                    /* first rotation constraint for this root (base forest) */
                                                    size_t con_i80 = 0;
                                                    int have_con80 = 0;
                                                    size_t ii80;
                                                    int e80;
                                                    double u0x80 = 0.0, u0y80 = 0.0;
                                                    double vx80[8192], vy80[8192];
                                                    int delta80[8192];
                                                    size_t nvar80 = 2 * np;
                                                    (void)0;
                                                    double curdist80;
                                                    /* base fixed point */
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    for (ii80 = 0; ii80 < np && !have_con80; ++ii80) {
                                                        for (e80 = 0; e80 < 2; ++e80) {
                                                            fq_xform fx80, fy80, req80;
                                                            int rx80, ry80;
                                                            double a1_80, b1_80, c1_80, d1_80, a2_80, b2_80, c2_80, d2_80, det80, rhsx80, rhsy80;
                                                            fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                   parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                            if (rx80 != root80 || fx80.m == req80.m) continue;
                                                            fq_rot_matrix(fx80.m, &a1_80, &b1_80, &c1_80, &d1_80);
                                                            fq_rot_matrix(req80.m, &a2_80, &b2_80, &c2_80, &d2_80);
                                                            a1_80 -= a2_80; b1_80 -= b2_80; c1_80 -= c2_80; d1_80 -= d2_80;
                                                            rhsx80 = req80.x - fx80.x;
                                                            rhsy80 = req80.y - fx80.y;
                                                            det80 = a1_80 * d1_80 - b1_80 * c1_80;
                                                            if (fabs(det80) < 1e-12) continue;
                                                            u0x80 = (rhsx80 * d1_80 - rhsy80 * b1_80) / det80;
                                                            u0y80 = (a1_80 * rhsy80 - c1_80 * rhsx80) / det80;
                                                            con_i80 = ii80;
                                                            have_con80 = 1;
                                                            break;
                                                        }
                                                    }
                                                    (void)con_i80;
                                                    if (!have_con80) continue;
                                                    curdist80 = hypot(u0x80 - tgt_repx[root80], u0y80 - tgt_repy[root80]);
                                                    if (curdist80 < 1e-9) continue;
                                                    /* finite-difference contributions per t var */
                                                    {
                                                        size_t vv80;
                                                        for (vv80 = 0; vv80 < nvar80; ++vv80) {
                                                            size_t jj80 = vv80 / 2;
                                                            int cc80 = (int)(vv80 % 2);
                                                            double base80 = cc80 == 0 ? ptx[jj80] : pty[jj80];
                                                            double ux80 = u0x80, uy80 = u0y80;
                                                            size_t ii81;
                                                            int e81;
                                                            if (cc80 == 0) ptx[jj80] = base80 + 1.0; else pty[jj80] = base80 + 1.0;
                                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                            for (ii81 = 0; ii81 < np && ux80 == u0x80 && uy80 == u0y80; ++ii81) {
                                                                for (e81 = 0; e81 < 2; ++e81) {
                                                                    fq_xform fx81, fy81, req81;
                                                                    int rx81, ry81;
                                                                    double a1_81, b1_81, c1_81, d1_81, a2_81, b2_81, c2_81, d2_81, det81, rhsx81, rhsy81;
                                                                    fq_dsu_constraint_xforms(pairs, sidx, ii81, e81, ptx, pty,
                                                                                           parent, topar, &fx81, &fy81, &req81, &rx81, &ry81);
                                                                    if (rx81 != root80 || fx81.m == req81.m) continue;
                                                                    fq_rot_matrix(fx81.m, &a1_81, &b1_81, &c1_81, &d1_81);
                                                                    fq_rot_matrix(req81.m, &a2_81, &b2_81, &c2_81, &d2_81);
                                                                    a1_81 -= a2_81; b1_81 -= b2_81; c1_81 -= c2_81; d1_81 -= d2_81;
                                                                    rhsx81 = req81.x - fx81.x;
                                                                    rhsy81 = req81.y - fx81.y;
                                                                    det81 = a1_81 * d1_81 - b1_81 * c1_81;
                                                                    if (fabs(det81) > 1e-12) {
                                                                        ux80 = (rhsx81 * d1_81 - rhsy81 * b1_81) / det81;
                                                                        uy80 = (a1_81 * rhsy81 - c1_81 * rhsx81) / det81;
                                                                    }
                                                                    break;
                                                                }
                                                            }
                                                            if (cc80 == 0) ptx[jj80] = base80; else pty[jj80] = base80;
                                                            vx80[vv80] = ux80 - u0x80;
                                                            vy80[vv80] = uy80 - u0y80;
                                                            delta80[vv80] = 0;
                                                        }
                                                    }
                                                    /* coordinate descent on deltas (affine model) */
                                                    {
                                                        double curx80 = u0x80, cury80 = u0y80;
                                                        int sw80;
                                                        size_t vv80;
                                                        for (sw80 = 0; sw80 < 3; ++sw80) {
                                                            for (vv80 = 0; vv80 < nvar80; ++vv80) {
                                                                int bestd80 = delta80[vv80];
                                                                double bestobj80 = hypot(curx80 - tgt_repx[root80], cury80 - tgt_repy[root80]);
                                                                int tryd80;
                                                                for (tryd80 = -4; tryd80 <= 4; ++tryd80) {
                                                                    double ox80 = curx80 + vx80[vv80] * (double)(tryd80 - delta80[vv80]);
                                                                    double oy80 = cury80 + vy80[vv80] * (double)(tryd80 - delta80[vv80]);
                                                                    double obj80 = hypot(ox80 - tgt_repx[root80], oy80 - tgt_repy[root80]);
                                                                    if (obj80 < bestobj80 - 1e-12) {
                                                                        bestobj80 = obj80;
                                                                        bestd80 = tryd80;
                                                                    }
                                                                }
                                                                if (bestd80 != delta80[vv80]) {
                                                                    curx80 += vx80[vv80] * (double)(bestd80 - delta80[vv80]);
                                                                    cury80 += vy80[vv80] * (double)(bestd80 - delta80[vv80]);
                                                                    delta80[vv80] = bestd80;
                                                                }
                                                            }
                                                            if (hypot(curx80 - tgt_repx[root80], cury80 - tgt_repy[root80]) < 1e-9) break;
                                                        }
                                                        curdist80 = hypot(curx80 - tgt_repx[root80], cury80 - tgt_repy[root80]);
                                                    }
                                                    /* apply deltas if any nonzero, recompute pins+copies, recount flips */
                                                    {
                                                        size_t vv80;
                                                        int anyd80 = 0;
                                                        for (vv80 = 0; vv80 < nvar80; ++vv80) if (delta80[vv80] != 0) anyd80 = 1;
                                                        if (anyd80) {
                                                            size_t sj80, tf82;
                                                            size_t nf_new80 = 0;
                                                            for (sj80 = 0; sj80 < V; ++sj80) { savwx80[sj80] = wx[sj80]; savwy80[sj80] = wy[sj80]; }
                                                            for (sj80 = 0; sj80 < nsvert; ++sj80) { savrepx80[sj80] = repx[sj80]; srepy80[sj80] = repy[sj80]; }
                                                            for (sj80 = 0; sj80 < np; ++sj80) { savptx80[sj80] = ptx[sj80]; savpty80[sj80] = pty[sj80]; }
                                                            for (vv80 = 0; vv80 < nvar80; ++vv80) {
                                                                if (delta80[vv80] == 0) continue;
                                                                if (vv80 % 2 == 0) ptx[vv80 / 2] += (double)delta80[vv80];
                                                                else pty[vv80 / 2] += (double)delta80[vv80];
                                                            }
                                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                            /* pin recompute all roots */
                                                            {
                                                                size_t ii82;
                                                                int e82;
                                                                for (ii82 = 0; ii82 < np; ++ii82) {
                                                                    for (e82 = 0; e82 < 2; ++e82) {
                                                                        fq_xform fx82, fy82, req82;
                                                                        int rx82, ry82;
                                                                        double a1_82, b1_82, c1_82, d1_82, a2_82, b2_82, c2_82, d2_82, det82, rhsx82, rhsy82;
                                                                        fq_dsu_constraint_xforms(pairs, sidx, ii82, e82, ptx, pty,
                                                                                               parent, topar, &fx82, &fy82, &req82, &rx82, &ry82);
                                                                        if (fx82.m == req82.m) continue;
                                                                        fq_rot_matrix(fx82.m, &a1_82, &b1_82, &c1_82, &d1_82);
                                                                        fq_rot_matrix(req82.m, &a2_82, &b2_82, &c2_82, &d2_82);
                                                                        a1_82 -= a2_82; b1_82 -= b2_82; c1_82 -= c2_82; d1_82 -= d2_82;
                                                                        rhsx82 = req82.x - fx82.x;
                                                                        rhsy82 = req82.y - fx82.y;
                                                                        det82 = a1_82 * d1_82 - b1_82 * c1_82;
                                                                        if (fabs(det82) > 1e-12) {
                                                                            repx[rx82] = (rhsx82 * d1_82 - rhsy82 * b1_82) / det82;
                                                                            repy[rx82] = (a1_82 * rhsy82 - c1_82 * rhsx82) / det82;
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                            {
                                                                size_t s80;
                                                                for (s80 = 0; s80 < nsvert; ++s80) {
                                                                    double ox80b, oy80b;
                                                                    sroot[s80] = fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                                    fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80b, &oy80b);
                                                                    wx[sverts[s80]] = ox80b;
                                                                    wy[sverts[s80]] = oy80b;
                                                                }
                                                            }
                                                            for (tf82 = 0; tf82 < cut.triangle_count; ++tf82) {
                                                                uint32_t a82 = cut.indices[3 * tf82], b82 = cut.indices[3 * tf82 + 1], c82 = cut.indices[3 * tf82 + 2];
                                                                if ((wx[b82] - wx[a82]) * (wy[c82] - wy[a82]) - (wx[c82] - wx[a82]) * (wy[b82] - wy[a82]) < 0.0) ++nf_new80;
                                                            }
                                                            if (nf_new80 <= nf12) {
                                                                nf12 = nf_new80;
                                                            } else {
                                                                for (sj80 = 0; sj80 < V; ++sj80) { wx[sj80] = savwx80[sj80]; wy[sj80] = savwy80[sj80]; }
                                                                for (sj80 = 0; sj80 < nsvert; ++sj80) { repx[sj80] = savrepx80[sj80]; repy[sj80] = srepy80[sj80]; }
                                                                for (sj80 = 0; sj80 < np; ++sj80) { ptx[sj80] = savptx80[sj80]; pty[sj80] = savpty80[sj80]; }
                                                                fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                                {
                                                                    size_t s80;
                                                                    for (s80 = 0; s80 < nsvert; ++s80)
                                                                        sroot[s80] = fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                                }
                                                            }
                                                        }
                                                    }
                                                    (void)curdist80;
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: analytic lattice flips=%zu roots=%zu\n", nf12, nroots80);
                                            }
                                        }
                                        free(savwx80); free(savwy80); free(savrepx80); free(srepy80);
                                        free(savptx80); free(savpty80);
                                    }
                                }
                                /* Flip-aware SLIM continuation: softened barrier allows
                                 * det crossing; t-resolve afterwards restores residual. */
                                {
                                    size_t nf60 = 0, tf60c;
                                    for (tf60c = 0; tf60c < cut.triangle_count; ++tf60c) {
                                        uint32_t a60c = cut.indices[3 * tf60c], b60c = cut.indices[3 * tf60c + 1], c60c = cut.indices[3 * tf60c + 2];
                                        if ((wx[b60c] - wx[a60c]) * (wy[c60c] - wy[a60c]) - (wx[c60c] - wx[a60c]) * (wy[b60c] - wy[a60c]) < 0.0) ++nf60;
                                    }
                                }
                                /* Newton re-solve of integer t after holonomy moves:
                                 * defects evaluated at current rep values (incl.
                                 * rotation-mismatch rows), reps fixed. */
                                {
                                    size_t nf9 = 0, tf50;
                                    for (tf50 = 0; tf50 < cut.triangle_count; ++tf50) {
                                        uint32_t a50 = cut.indices[3 * tf50], b50 = cut.indices[3 * tf50 + 1], c50 = cut.indices[3 * tf50 + 2];
                                        if ((wx[b50] - wx[a50]) * (wy[c50] - wy[a50]) - (wx[c50] - wx[a50]) * (wy[b50] - wy[a50]) < 0.0) ++nf9;
                                    }
                                    (void)nf9;
                                    if (parent && topar && storoot && sroot) {
                                        uint8_t *is_tree9 = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        double *D0_9 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        double *Arow9 = (double *)malloc((np ? 4 * np : 1) * (np ? 2 * np : 1) * sizeof(double));
                                        int *brow9 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        if (is_tree9 && D0_9 && Arow9 && brow9) {
                                            size_t nvar9 = 2 * np;
                                            int nit9;
                                            for (nit9 = 0; nit9 < 12; ++nit9) {
                                                size_t nrow9 = 0, ii9, vv9;
                                                int e9, bad9 = 0;
                                                double maxdef9 = 0.0;
                                                fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree9);
                                                for (ii9 = 0; ii9 < np; ++ii9) {
                                                    for (e9 = 0; e9 < 2; ++e9) {
                                                        size_t ci9 = 2 * ii9 + (size_t)e9;
                                                        fq_xform fx9, fy9, req9;
                                                        int rx9, ry9;
                                                        double ax9, ay9, bx9, by9;
                                                        if (is_tree9[ci9]) { brow9[ci9] = -1; continue; }
                                                        fq_dsu_constraint_xforms(pairs, sidx, ii9, e9, ptx, pty,
                                                                               parent, topar, &fx9, &fy9, &req9, &rx9, &ry9);
                                                        if (fx9.m != req9.m) { brow9[ci9] = -1; continue; }
                                                        fq_xf_apply(fx9, repx[rx9], repy[rx9], &ax9, &ay9);
                                                        fq_xf_apply(req9, repx[rx9], repy[rx9], &bx9, &by9);
                                                        brow9[ci9] = (int)nrow9;
                                                        D0_9[nrow9] = ax9 - bx9;
                                                        D0_9[nrow9 + 1] = ay9 - by9;
                                                        if (fabs(D0_9[nrow9]) > maxdef9) maxdef9 = fabs(D0_9[nrow9]);
                                                        if (fabs(D0_9[nrow9 + 1]) > maxdef9) maxdef9 = fabs(D0_9[nrow9 + 1]);
                                                        nrow9 += 2;
                                                    }
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: t-resolve iter=%d rows=%zu maxdef=%.6g\n", nit9, nrow9, maxdef9);
                                                if (nrow9 == 0 || maxdef9 <= 1e-9) break;
                                                for (vv9 = 0; vv9 < nvar9; ++vv9) {
                                                    size_t jj9 = vv9 / 2;
                                                    int cc9 = (int)(vv9 % 2);
                                                    double basex9 = ptx[jj9], basey9 = pty[jj9];
                                                    if (cc9 == 0) ptx[jj9] = basex9 + 1.0; else pty[jj9] = basey9 + 1.0;
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    {
                                                        size_t ii10;
                                                        int e10;
                                                        for (ii10 = 0; ii10 < np; ++ii10) {
                                                            for (e10 = 0; e10 < 2; ++e10) {
                                                                size_t ci9 = 2 * ii10 + (size_t)e10;
                                                                fq_xform fx9, fy9, req9;
                                                                int rx9, ry9;
                                                                double ax9, ay9, bx9, by9;
                                                                if (brow9[ci9] < 0) continue;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii10, e10, ptx, pty,
                                                                                       parent, topar, &fx9, &fy9, &req9, &rx9, &ry9);
                                                                fq_xf_apply(fx9, repx[rx9], repy[rx9], &ax9, &ay9);
                                                                fq_xf_apply(req9, repx[rx9], repy[rx9], &bx9, &by9);
                                                                Arow9[(size_t)brow9[ci9] * nvar9 + vv9] = (ax9 - bx9) - D0_9[brow9[ci9]];
                                                                Arow9[((size_t)brow9[ci9] + 1) * nvar9 + vv9] = (ay9 - by9) - D0_9[brow9[ci9] + 1];
                                                            }
                                                        }
                                                    }
                                                    ptx[jj9] = basex9; pty[jj9] = basey9;
                                                }
                                                {
                                                    double *M9 = (double *)calloc(nvar9 * (nvar9 + 1), sizeof(double));
                                                    double *delta9 = (double *)calloc(nvar9 ? nvar9 : 1, sizeof(double));
                                                    int solved9 = 0;
                                                    if (M9 && delta9) {
                                                        size_t r9, c9, k9;
                                                        for (r9 = 0; r9 < nrow9; ++r9) {
                                                            for (c9 = 0; c9 < nvar9; ++c9) {
                                                                double av9 = Arow9[r9 * nvar9 + c9];
                                                                if (av9 == 0.0) continue;
                                                                for (k9 = 0; k9 < nvar9; ++k9)
                                                                    M9[c9 * (nvar9 + 1) + k9] += av9 * Arow9[r9 * nvar9 + k9];
                                                                M9[c9 * (nvar9 + 1) + nvar9] += -av9 * D0_9[r9];
                                                            }
                                                        }
                                                        for (c9 = 0; c9 < nvar9; ++c9) M9[c9 * (nvar9 + 1) + c9] += 1e-6;
                                                        {
                                                            size_t col9;
                                                            int singular9 = 0;
                                                            for (col9 = 0; col9 < nvar9 && !singular9; ++col9) {
                                                                size_t piv9 = col9, r10;
                                                                double bestv9 = fabs(M9[col9 * (nvar9 + 1) + col9]);
                                                                for (r10 = col9 + 1; r10 < nvar9; ++r10) {
                                                                    double v9 = fabs(M9[r10 * (nvar9 + 1) + col9]);
                                                                    if (v9 > bestv9) { bestv9 = v9; piv9 = r10; }
                                                                }
                                                                if (bestv9 < 1e-12) { singular9 = 1; break; }
                                                                if (piv9 != col9) {
                                                                    size_t k10;
                                                                    for (k10 = col9; k10 <= nvar9; ++k10) {
                                                                        double tmp9 = M9[col9 * (nvar9 + 1) + k10];
                                                                        M9[col9 * (nvar9 + 1) + k10] = M9[piv9 * (nvar9 + 1) + k10];
                                                                        M9[piv9 * (nvar9 + 1) + k10] = tmp9;
                                                                    }
                                                                }
                                                                {
                                                                    size_t r10;
                                                                    for (r10 = col9 + 1; r10 < nvar9; ++r10) {
                                                                        double factor9 = M9[r10 * (nvar9 + 1) + col9] / M9[col9 * (nvar9 + 1) + col9];
                                                                        size_t k10;
                                                                        if (factor9 == 0.0) continue;
                                                                        for (k10 = col9; k10 <= nvar9; ++k10)
                                                                            M9[r10 * (nvar9 + 1) + k10] -= factor9 * M9[col9 * (nvar9 + 1) + k10];
                                                                    }
                                                                }
                                                            }
                                                            if (!singular9) {
                                                                size_t ii11 = nvar9;
                                                                solved9 = 1;
                                                                while (ii11 > 0) {
                                                                    size_t r10 = --ii11, k10;
                                                                    double sum9 = M9[r10 * (nvar9 + 1) + nvar9];
                                                                    for (k10 = r10 + 1; k10 < nvar9; ++k10)
                                                                        sum9 -= M9[r10 * (nvar9 + 1) + k10] * delta9[k10];
                                                                    delta9[r10] = sum9 / M9[r10 * (nvar9 + 1) + r10];
                                                                }
                                                            }
                                                        }
                                                    }
                                                    if (solved9) {
                                                        size_t v9;
                                                        int any9 = 0;
                                                        for (v9 = 0; v9 < nvar9; ++v9) {
                                                            double rd9 = floor(delta9[v9] + 0.5);
                                                            if (rd9 != 0.0) {
                                                                any9 = 1;
                                                                if (v9 % 2 == 0) ptx[v9 / 2] += rd9; else pty[v9 / 2] += rd9;
                                                            }
                                                        }
                                                        if (!any9) bad9 = 1;
                                                    } else bad9 = 1;
                                                    free(M9); free(delta9);
                                                }
                                                if (bad9) break;
                                            }
                                            /* recompute holonomy pins from resolved t (rotation rows -> 0) */
                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t ii12;
                                                int e12;
                                                for (ii12 = 0; ii12 < np; ++ii12) {
                                                    for (e12 = 0; e12 < 2; ++e12) {
                                                        fq_xform fx12, fy12, req12;
                                                        int rx12, ry12;
                                                        double a1_12, b1_12, c1_12, d1_12, a2_12, b2_12, c2_12, d2_12, det12, rhsx12, rhsy12;
                                                        fq_dsu_constraint_xforms(pairs, sidx, ii12, e12, ptx, pty,
                                                                               parent, topar, &fx12, &fy12, &req12, &rx12, &ry12);
                                                        if (fx12.m == req12.m) continue;
                                                        fq_rot_matrix(fx12.m, &a1_12, &b1_12, &c1_12, &d1_12);
                                                        fq_rot_matrix(req12.m, &a2_12, &b2_12, &c2_12, &d2_12);
                                                        a1_12 -= a2_12; b1_12 -= b2_12; c1_12 -= c2_12; d1_12 -= d2_12;
                                                        rhsx12 = req12.x - fx12.x;
                                                        rhsy12 = req12.y - fx12.y;
                                                        det12 = a1_12 * d1_12 - b1_12 * c1_12;
                                                        if (fabs(det12) > 1e-12) {
                                                            repx[rx12] = (rhsx12 * d1_12 - rhsy12 * b1_12) / det12;
                                                            repy[rx12] = (a1_12 * rhsy12 - c1_12 * rhsx12) / det12;
                                                        }
                                                    }
                                                }
                                            }
                                            /* rebuild transforms + copies with resolved t */
                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t s9;
                                                for (s9 = 0; s9 < nsvert; ++s9) {
                                                    double ox9, oy9;
                                                    sroot[s9] = fq_dsu_find(parent, topar, (int)s9, &storoot[s9]);
                                                    fq_xf_apply(storoot[s9], repx[sroot[s9]], repy[sroot[s9]], &ox9, &oy9);
                                                    wx[sverts[s9]] = ox9;
                                                    wy[sverts[s9]] = oy9;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG")) {
                                                size_t nf10 = 0, tf51;
                                                for (tf51 = 0; tf51 < cut.triangle_count; ++tf51) {
                                                    uint32_t a51 = cut.indices[3 * tf51], b51 = cut.indices[3 * tf51 + 1], c51 = cut.indices[3 * tf51 + 2];
                                                    if ((wx[b51] - wx[a51]) * (wy[c51] - wy[a51]) - (wx[c51] - wx[a51]) * (wy[b51] - wy[a51]) < 0.0) ++nf10;
                                                }
                                                fprintf(stderr, "fq: t-resolve done flips=%zu\n", nf10);
                                            }
                                        }
                                        free(is_tree9); free(D0_9); free(Arow9); free(brow9);
                                    }
                                }
                                /* Lattice descent over integer t deltas (defect-preserving),
                                 * scored by post-snap flip count. */
                                {
                                    size_t nf11 = 0, tf70;
                                    double dist_cur70 = 0.0;
                                    for (tf70 = 0; tf70 < cut.triangle_count; ++tf70) {
                                        uint32_t a70 = cut.indices[3 * tf70], b70 = cut.indices[3 * tf70 + 1], c70 = cut.indices[3 * tf70 + 2];
                                        if ((wx[b70] - wx[a70]) * (wy[c70] - wy[a70]) - (wx[c70] - wx[a70]) * (wy[b70] - wy[a70]) < 0.0) ++nf11;
                                    }
                                    if (nf11 > 0 && parent && topar && storoot && sroot) {
                                        double *savwx70 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy70 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx70 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy70 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *savptx70 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *savpty70 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        if (savwx70 && savwy70 && savrepx70 && srepy70 && savptx70 && savpty70) {
                                            if (tgt_repx && tgt_repy && pin_kind) {
                                                size_t ti70;
                                                dist_cur70 = 0.0;
                                                for (ti70 = 0; ti70 < nsvert; ++ti70)
                                                    if (pin_kind[ti70] == 1)
                                                        dist_cur70 += hypot(repx[ti70] - tgt_repx[ti70], repy[ti70] - tgt_repy[ti70]);
                                            }
                                            size_t nvar70 = 2 * np;
                                            size_t trials70 = 0;
                                            int pass70;
                                            int *relvar70 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                            int *tri_a70 = NULL, *tri_b70 = NULL, *tri_c70 = NULL;
                                            size_t nrel70 = 0, ntri70 = 0, tot70 = 0;
                                            if (relvar70 && pin_kind) {
                                                int *root_con_i70 = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                                int *root_con_e70 = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                                double *root_fpx70 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                                double *root_fpy70 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                                if (root_con_i70 && root_con_e70 && root_fpx70 && root_fpy70) {
                                                    size_t ii70r, vv70;
                                                    int e70r;
                                                    for (ii70r = 0; ii70r < nsvert; ++ii70r) root_con_i70[ii70r] = -1;
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    for (ii70r = 0; ii70r < np; ++ii70r) {
                                                        for (e70r = 0; e70r < 2; ++e70r) {
                                                            fq_xform fx70r, fy70r, req70r;
                                                            int rx70r, ry70r;
                                                            double a1r, b1r, c1r, d1r, a2r, b2r, c2r, d2r, detr, rhsxr, rhsyr;
                                                            fq_dsu_constraint_xforms(pairs, sidx, ii70r, e70r, ptx, pty, parent, topar, &fx70r, &fy70r, &req70r, &rx70r, &ry70r);
                                                            if (fx70r.m == req70r.m || rx70r < 0 || rx70r >= (int)nsvert) continue;
                                                            if (root_con_i70[rx70r] >= 0) continue;
                                                            fq_rot_matrix(fx70r.m, &a1r, &b1r, &c1r, &d1r);
                                                            fq_rot_matrix(req70r.m, &a2r, &b2r, &c2r, &d2r);
                                                            a1r -= a2r; b1r -= b2r; c1r -= c2r; d1r -= d2r;
                                                            rhsxr = req70r.x - fx70r.x;
                                                            rhsyr = req70r.y - fx70r.y;
                                                            detr = a1r * d1r - b1r * c1r;
                                                            if (fabs(detr) < 1e-12) continue;
                                                            root_con_i70[rx70r] = (int)ii70r;
                                                            root_con_e70[rx70r] = e70r;
                                                            root_fpx70[rx70r] = (rhsxr * d1r - rhsyr * b1r) / detr;
                                                            root_fpy70[rx70r] = (a1r * rhsyr - c1r * rhsxr) / detr;
                                                        }
                                                    }
                                                    for (vv70 = 0; vv70 < 2 * np; ++vv70) {
                                                        size_t jj70 = vv70 / 2;
                                                        int cc70 = (int)(vv70 % 2);
                                                        double base70 = cc70 == 0 ? ptx[jj70] : pty[jj70];
                                                        int relevant70 = 0;
                                                        size_t rr70;
                                                        if (cc70 == 0) ptx[jj70] = base70 + 1.0; else pty[jj70] = base70 + 1.0;
                                                        fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                        for (rr70 = 0; rr70 < nsvert && !relevant70; ++rr70) {
                                                            int ii70r, e70r;
                                                            fq_xform fx70r, fy70r, req70r;
                                                            int rx70r, ry70r;
                                                            double a1r, b1r, c1r, d1r, a2r, b2r, c2r, d2r, detr, rhsxr, rhsyr, ux70r, uy70r;
                                                            if (root_con_i70[rr70] < 0) continue;
                                                            ii70r = root_con_i70[rr70];
                                                            e70r = root_con_e70[rr70];
                                                            fq_dsu_constraint_xforms(pairs, sidx, (size_t)ii70r, e70r, ptx, pty, parent, topar, &fx70r, &fy70r, &req70r, &rx70r, &ry70r);
                                                            if (fx70r.m == req70r.m) continue;
                                                            fq_rot_matrix(fx70r.m, &a1r, &b1r, &c1r, &d1r);
                                                            fq_rot_matrix(req70r.m, &a2r, &b2r, &c2r, &d2r);
                                                            a1r -= a2r; b1r -= b2r; c1r -= c2r; d1r -= d2r;
                                                            rhsxr = req70r.x - fx70r.x;
                                                            rhsyr = req70r.y - fx70r.y;
                                                            detr = a1r * d1r - b1r * c1r;
                                                            if (fabs(detr) < 1e-12) continue;
                                                            ux70r = (rhsxr * d1r - rhsyr * b1r) / detr;
                                                            uy70r = (a1r * rhsyr - c1r * rhsxr) / detr;
                                                            if (hypot(ux70r - root_fpx70[rr70], uy70r - root_fpy70[rr70]) > 1e-9) relevant70 = 1;
                                                        }
                                                        if (cc70 == 0) ptx[jj70] = base70; else pty[jj70] = base70;
                                                        if (relevant70) relvar70[nrel70++] = (int)vv70;
                                                    }
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                }
                                                free(root_con_i70); free(root_con_e70); free(root_fpx70); free(root_fpy70);
                                            }
                                            if (nrel70 < 3) {
                                                size_t vv70;
                                                nrel70 = 0;
                                                for (vv70 = 0; vv70 < 2 * np; ++vv70) relvar70[nrel70++] = (int)vv70;
                                            }
                                            if (nrel70 >= 3) {
                                                size_t ntri_cap70 = nrel70 * nrel70 * nrel70 / 6 + 16;
                                                tri_a70 = (int *)malloc(ntri_cap70 * sizeof(int));
                                                tri_b70 = (int *)malloc(ntri_cap70 * sizeof(int));
                                                tri_c70 = (int *)malloc(ntri_cap70 * sizeof(int));
                                                if (tri_a70 && tri_b70 && tri_c70) {
                                                    size_t ia70, ib70, ic70;
                                                    for (ia70 = 0; ia70 < nrel70; ++ia70)
                                                        for (ib70 = ia70 + 1; ib70 < nrel70; ++ib70)
                                                            for (ic70 = ib70 + 1; ic70 < nrel70; ++ic70) {
                                                                if (ntri70 >= ntri_cap70) break;
                                                                tri_a70[ntri70] = relvar70[ia70];
                                                                tri_b70[ntri70] = relvar70[ib70];
                                                                tri_c70[ntri70] = relvar70[ic70];
                                                                ++ntri70;
                                                            }
                                                } else {
                                                    free(tri_a70); free(tri_b70); free(tri_c70);
                                                    tri_a70 = tri_b70 = tri_c70 = NULL;
                                                    ntri70 = 0;
                                                }
                                            }
                                            tot70 = 2 * nvar70 + 4 * (nvar70 * (nvar70 - 1) / 2) + 8 * ntri70;
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: lattice relevant vars=%zu triples=%zu tot=%zu\n", nrel70, ntri70, tot70);
                                            for (pass70 = 0; pass70 < 12 && nf11 > 0; ++pass70) {
                                                int improved70 = 0;
                                                size_t trial_idx;
                                                /* singles (idx < 2*nvar) then pairs encoded after */
                                                for (trial_idx = 0; trial_idx < tot70 && !improved70; ++trial_idx) {
                                                    int va70, vb70, vc70 = -1, da70, db70, dc70 = 0;
                                                    size_t sj70;
                                                    double maxdef70 = 0.0;
                                                    size_t nf_new70 = 0, tf71;
                                                    int ii70;
                                                    if (trial_idx < 2 * nvar70) {
                                                        va70 = (int)(trial_idx / 2);
                                                        vb70 = -1;
                                                        da70 = (trial_idx % 2) ? -1 : 1;
                                                        db70 = 0;
                                                    } else {
                                                        size_t rel70 = trial_idx - 2 * nvar70;
                                                        size_t npairs70 = nvar70 * (nvar70 - 1) / 2;
                                                        size_t acc70 = 0;
                                                        int found70 = 0;
                                                        int i70, j70;
                                                        if (rel70 >= npairs70 * 4) {
                                                            size_t trel70 = rel70 - npairs70 * 4;
                                                            size_t combo70 = trel70 / 8;
                                                            unsigned int sign70 = (unsigned int)(trel70 % 8);
                                                            if (combo70 >= ntri70) break;
                                                            va70 = tri_a70[combo70];
                                                            vb70 = tri_b70[combo70];
                                                            vc70 = tri_c70[combo70];
                                                            da70 = (sign70 & 1u) ? 1 : -1;
                                                            db70 = (sign70 & 2u) ? 1 : -1;
                                                            dc70 = (sign70 & 4u) ? 1 : -1;
                                                        } else {
                                                        for (i70 = 0; i70 < (int)nvar70 && !found70; ++i70) {
                                                            for (j70 = i70 + 1; j70 < (int)nvar70; ++j70) {
                                                                if (acc70 + 4 > rel70) {
                                                                    size_t rem70 = rel70 - acc70;
                                                                    va70 = i70; vb70 = j70;
                                                                    da70 = (rem70 == 0 || rem70 == 1) ? 1 : -1;
                                                                    db70 = (rem70 < 2) ? ((rem70 == 0) ? 1 : -1) : ((rem70 == 2) ? 1 : -1);
                                                                    if (rem70 == 0) { da70 = 1; db70 = 1; }
                                                                    else if (rem70 == 1) { da70 = 1; db70 = -1; }
                                                                    else if (rem70 == 2) { da70 = -1; db70 = 1; }
                                                                    else { da70 = -1; db70 = -1; }
                                                                    found70 = 1;
                                                                    break;
                                                                }
                                                                acc70 += 4;
                                                            }
                                                        }
                                                        if (!found70) break;
                                                        }
                                                    }
                                                    if (trials70++ > lattice_budget) break;
                                                    for (sj70 = 0; sj70 < V; ++sj70) { savwx70[sj70] = wx[sj70]; savwy70[sj70] = wy[sj70]; }
                                                    for (sj70 = 0; sj70 < nsvert; ++sj70) { savrepx70[sj70] = repx[sj70]; srepy70[sj70] = repy[sj70]; }
                                                    for (sj70 = 0; sj70 < np; ++sj70) { savptx70[sj70] = ptx[sj70]; savpty70[sj70] = pty[sj70]; }
                                                    if (va70 >= 0) {
                                                        if (va70 % 2 == 0) ptx[va70 / 2] += (double)da70;
                                                        else pty[va70 / 2] += (double)da70;
                                                    }
                                                    if (vb70 >= 0) {
                                                        if (vb70 % 2 == 0) ptx[vb70 / 2] += (double)db70;
                                                        else pty[vb70 / 2] += (double)db70;
                                                    }
                                                    if (vc70 >= 0) {
                                                        if (vc70 % 2 == 0) ptx[vc70 / 2] += (double)dc70;
                                                        else pty[vc70 / 2] += (double)dc70;
                                                    }
                                                    fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    /* pin recompute (rotation rows) */
                                                    {
                                                        size_t ii71;
                                                        int e71;
                                                        for (ii71 = 0; ii71 < np; ++ii71) {
                                                            for (e71 = 0; e71 < 2; ++e71) {
                                                                fq_xform fx71, fy71, req71;
                                                                int rx71, ry71;
                                                                double a1_71, b1_71, c1_71, d1_71, a2_71, b2_71, c2_71, d2_71, det71, rhsx71, rhsy71;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii71, e71, ptx, pty,
                                                                                       parent, topar, &fx71, &fy71, &req71, &rx71, &ry71);
                                                                if (fx71.m == req71.m) continue;
                                                                fq_rot_matrix(fx71.m, &a1_71, &b1_71, &c1_71, &d1_71);
                                                                fq_rot_matrix(req71.m, &a2_71, &b2_71, &c2_71, &d2_71);
                                                                a1_71 -= a2_71; b1_71 -= b2_71; c1_71 -= c2_71; d1_71 -= d2_71;
                                                                rhsx71 = req71.x - fx71.x;
                                                                rhsy71 = req71.y - fx71.y;
                                                                det71 = a1_71 * d1_71 - b1_71 * c1_71;
                                                                if (fabs(det71) > 1e-12) {
                                                                    repx[rx71] = (rhsx71 * d1_71 - rhsy71 * b1_71) / det71;
                                                                    repy[rx71] = (a1_71 * rhsy71 - c1_71 * rhsx71) / det71;
                                                                }
                                                            }
                                                        }
                                                    }
                                                    if (cone_rep) {
                                                        size_t sc70;
                                                        for (sc70 = 0; sc70 < nsvert; ++sc70)
                                                            if (cone_rep[sc70]) {
                                                                repx[sc70] = floor(repx[sc70] + 0.5);
                                                                repy[sc70] = floor(repy[sc70] + 0.5);
                                                            }
                                                    }
                                                    /* storoot + copies */
                                                    {
                                                        size_t s70;
                                                        for (s70 = 0; s70 < nsvert; ++s70) {
                                                            double ox70, oy70;
                                                            sroot[s70] = fq_dsu_find(parent, topar, (int)s70, &storoot[s70]);
                                                            fq_xf_apply(storoot[s70], repx[sroot[s70]], repy[sroot[s70]], &ox70, &oy70);
                                                            wx[sverts[s70]] = ox70;
                                                            wy[sverts[s70]] = oy70;
                                                        }
                                                    }
                                                    /* defects (all rows at current reps) */
                                                    {
                                                        size_t ii72;
                                                        int e72;
                                                        fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                        for (ii72 = 0; ii72 < np; ++ii72) {
                                                            for (e72 = 0; e72 < 2; ++e72) {
                                                                fq_xform fx72, fy72, req72;
                                                                int rx72, ry72;
                                                                double ax72, ay72, bx72, by72, dd72;
                                                                fq_dsu_constraint_xforms(pairs, sidx, ii72, e72, ptx, pty,
                                                                                       parent, topar, &fx72, &fy72, &req72, &rx72, &ry72);
                                                                fq_xf_apply(fx72, repx[rx72], repy[rx72], &ax72, &ay72);
                                                                fq_xf_apply(req72, repx[rx72], repy[rx72], &bx72, &by72);
                                                                dd72 = hypot(ax72 - bx72, ay72 - by72);
                                                                if (dd72 > maxdef70) maxdef70 = dd72;
                                                            }
                                                        }
                                                    }
                                                    for (tf71 = 0; tf71 < cut.triangle_count; ++tf71) {
                                                        uint32_t a71 = cut.indices[3 * tf71], b71 = cut.indices[3 * tf71 + 1], c71 = cut.indices[3 * tf71 + 2];
                                                        if ((wx[b71] - wx[a71]) * (wy[c71] - wy[a71]) - (wx[c71] - wx[a71]) * (wy[b71] - wy[a71]) < 0.0) ++nf_new70;
                                                    }
                                                    (void)ii70;
                                                    {
                                                        double dist_new70 = 0.0;
                                                        if (tgt_repx && tgt_repy && pin_kind) {
                                                            size_t ti70;
                                                            for (ti70 = 0; ti70 < nsvert; ++ti70)
                                                                if (pin_kind[ti70] == 1)
                                                                    dist_new70 += hypot(repx[ti70] - tgt_repx[ti70], repy[ti70] - tgt_repy[ti70]);
                                                        }
                                                        if (maxdef70 <= 1e-7 &&
                                                            ((double)nf_new70 * 1000.0 + dist_new70) < ((double)nf11 * 1000.0 + dist_cur70) - 1e-9) {
                                                            nf11 = nf_new70;
                                                            dist_cur70 = dist_new70;
                                                            improved70 = 1;
                                                        } else {
                                                        for (sj70 = 0; sj70 < V; ++sj70) { wx[sj70] = savwx70[sj70]; wy[sj70] = savwy70[sj70]; }
                                                        for (sj70 = 0; sj70 < nsvert; ++sj70) { repx[sj70] = savrepx70[sj70]; repy[sj70] = srepy70[sj70]; }
                                                        for (sj70 = 0; sj70 < np; ++sj70) { ptx[sj70] = savptx70[sj70]; pty[sj70] = savpty70[sj70]; }
                                                        /* restore transforms for saved t */
                                                        fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                        {
                                                            size_t s70;
                                                            for (s70 = 0; s70 < nsvert; ++s70)
                                                                sroot[s70] = fq_dsu_find(parent, topar, (int)s70, &storoot[s70]);
                                                        }
                                                        }
                                                    }
                                                }
                                                if (!improved70) break;
                                            }
                                            /* final rebuild for current (accepted) t */
                                            fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t s70;
                                                for (s70 = 0; s70 < nsvert; ++s70) {
                                                    double ox70, oy70;
                                                    sroot[s70] = fq_dsu_find(parent, topar, (int)s70, &storoot[s70]);
                                                    fq_xf_apply(storoot[s70], repx[sroot[s70]], repy[sroot[s70]], &ox70, &oy70);
                                                    wx[sverts[s70]] = ox70;
                                                    wy[sverts[s70]] = oy70;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: lattice descent flips=%zu trials=%zu\n", nf11, trials70);
                                            free(relvar70); free(tri_a70); free(tri_b70); free(tri_c70);
                                        }
                                        free(savwx70); free(savwy70); free(savrepx70); free(srepy70);
                                        free(savptx70); free(savpty70);
                                                                            }
                                }
                                /* Stochastic escape round 2 (holonomy reps pinned; residual-safe) */
                                {
                                    size_t nf5 = 0, tf20;
                                    for (tf20 = 0; tf20 < cut.triangle_count; ++tf20) {
                                        uint32_t a20 = cut.indices[3 * tf20], b20 = cut.indices[3 * tf20 + 1], c20 = cut.indices[3 * tf20 + 2];
                                        if ((wx[b20] - wx[a20]) * (wy[c20] - wy[a20]) - (wx[c20] - wx[a20]) * (wy[b20] - wy[a20]) < 0.0) ++nf5;
                                    }
                                    if (nf5 > 0 && cut.triangle_count > 0) {
                                        uint32_t *vcnt4 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff4 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf4 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *tstamp4 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                        double *bwx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *bwy4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *brepx4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *brepy4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *odx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *ody4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *dispv4 = (double *)calloc(V ? V : 1, sizeof(double));
                                        uint32_t *fliplist4 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *flippos4 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                                        if (vcnt4 && voff4 && vtf4 && tstamp4 && bwx4 && bwy4 && brepx4 && brepy4 && fliplist4 && flippos4 && odx4 && ody4 && dispv4) {
                                            size_t tf21;
                                            int stamp21 = 0;
                                            uint32_t rng21 = 2463534242u;
                                            size_t bestflips21 = nf5;
                                            double dispcur21 = 0.0;
                                            double bestdisp21 = 1e300;
                                            size_t nfl4 = nf5;
                                            size_t since_best21 = 0;
                                            size_t curflips21 = nf5;
                                            int iter21;
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt4[cut.indices[3 * tf21 + si2]]++;
                                            voff4[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff4[si2 + 1] = voff4[si2] + vcnt4[si2];
                                            memset(vcnt4, 0, V * sizeof(uint32_t));
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf21 + si2];
                                                    vtf4[voff4[vtx] + vcnt4[vtx]++] = (uint32_t)tf21;
                                                }
                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; odx4[si2] = wx[si2]; ody4[si2] = wy[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                            {
                                                size_t tf24;
                                                nfl4 = 0;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) flippos4[tf24] = -1;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) {
                                                    uint32_t a24 = cut.indices[3 * tf24], b24 = cut.indices[3 * tf24 + 1], c24 = cut.indices[3 * tf24 + 2];
                                                    if ((wx[b24] - wx[a24]) * (wy[c24] - wy[a24]) - (wx[c24] - wx[a24]) * (wy[b24] - wy[a24]) < 0.0) {
                                                        flippos4[tf24] = (int)nfl4;
                                                        fliplist4[nfl4++] = (uint32_t)tf24;
                                                    }
                                                }
                                                curflips21 = nfl4;
                                            }
                                            for (iter21 = 0; iter21 < 40000 && curflips21 > 0; ++iter21) {
                                                if (++since_best21 > 3000 && curflips21 > bestflips21) {
                                                    for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                                    for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                                    curflips21 = bestflips21;
                                                    since_best21 = 0;
                                                    {
                                                        size_t tf25;
                                                        nfl4 = 0;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) flippos4[tf25] = -1;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) {
                                                            uint32_t a25 = cut.indices[3 * tf25], b25 = cut.indices[3 * tf25 + 1], c25 = cut.indices[3 * tf25 + 2];
                                                            if ((wx[b25] - wx[a25]) * (wy[c25] - wy[a25]) - (wx[c25] - wx[a25]) * (wy[b25] - wy[a25]) < 0.0) {
                                                                flippos4[tf25] = (int)nfl4;
                                                                fliplist4[nfl4++] = (uint32_t)tf25;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                        dispcur21 = 0.0;
                                                        for (tf25 = 0; tf25 < V; ++tf25) {
                                                            dispv4[tf25] = hypot(wx[tf25] - odx4[tf25], wy[tf25] - ody4[tf25]);
                                                            dispcur21 += dispv4[tf25];
                                                        }
                                                    }
                                                }
                                                size_t pick;
                                                uint32_t tf22;
                                                int corner22, sidx22, root22, isrep22;
                                                uint32_t vi22, va22, vb22;
                                                double a0_22, gu22, gv22, tstar22, denom22, scale22, mx22, my22;
                                                uint32_t affv22[512];
                                                uint32_t afftri22[512];
                                                size_t nafftri22 = 0;
                                                double savx22[512], savy22[512];
                                                size_t naff22 = 0, sj22;
                                                int before22 = 0, after22 = 0, accept22 = 0;
                                                double newdisp21 = 0.0;
                                                double maxdisp21 = 0.0;
                                                double saved_rx22 = 0.0, saved_ry22 = 0.0, saved_x22 = 0.0, saved_y22 = 0.0;
                                                if (nfl4 == 0) { curflips21 = 0; break; }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                pick = (size_t)((rng21 >> 16) % (uint32_t)nfl4);
                                                tf22 = fliplist4[pick];
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                corner22 = (int)((rng21 >> 16) % 3u);
                                                vi22 = cut.indices[3 * (size_t)tf22 + (size_t)corner22];
                                                va22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 1) % 3)];
                                                vb22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 2) % 3)];
                                                sidx22 = sidx[vi22];
                                                root22 = sidx22 >= 0 ? sroot[sidx22] : -1;
                                                isrep22 = sidx22 >= 0;
                                                if (isrep22 && rpin[root22] && !(cone_rep && cone_rep[root22])) continue;
                                                if (!isrep22 && ispin[vi22]) continue;
                                                a0_22 = (wx[cut.indices[3 * (size_t)tf22 + 1]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 2]] - wy[cut.indices[3 * (size_t)tf22]]) -
                                                        (wx[cut.indices[3 * (size_t)tf22 + 2]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 1]] - wy[cut.indices[3 * (size_t)tf22]]);
                                                gu22 = wy[va22] - wy[vb22];
                                                gv22 = wx[vb22] - wx[va22];
                                                denom22 = gu22 * gu22 + gv22 * gv22;
                                                if (denom22 < 1e-30 || !(a0_22 < 0.0)) continue;
                                                tstar22 = -a0_22 / denom22;
                                                if (!(tstar22 > 0.0)) continue;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                scale22 = 0.3 + 2.7 * (double)((rng21 >> 16) & 1023u) / 1023.0;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                if (((rng21 >> 16) & 3u) == 0) {
                                                    double ang22 = 6.283185307179586 * (double)((rng21 >> 8) & 1023u) / 1024.0;
                                                    double mag22 = scale22 * tstar22 * sqrt(denom22);
                                                    mx22 = mag22 * cos(ang22);
                                                    my22 = mag22 * sin(ang22);
                                                } else {
                                                    mx22 = scale22 * tstar22 * gu22;
                                                    my22 = scale22 * tstar22 * gv22;
                                                }
                                                {
                                                    double mag22c = hypot(mx22, my22);
                                                    if (mag22c > 4.0) { mx22 *= 4.0 / mag22c; my22 *= 4.0 / mag22c; }
                                                }
                                                if (isrep22) {
                                                    size_t ms22;
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22)
                                                        if (sroot[ms22] == root22 && naff22 < 512) affv22[naff22++] = sverts[ms22];
                                                } else affv22[naff22++] = vi22;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) { savx22[sj22] = wx[affv22[sj22]]; savy22[sj22] = wy[affv22[sj22]]; }
                                                if (isrep22) { saved_rx22 = repx[root22]; saved_ry22 = repy[root22]; }
                                                else { saved_x22 = wx[vi22]; saved_y22 = wy[vi22]; }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if (nafftri22 < 512) afftri22[nafftri22++] = tt22;
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++before22;
                                                    }
                                                }
                                                if (isrep22) {
                                                    double drx22 = mx22, dry22 = my22;
                                                    int mm22 = storoot[sidx22].m;
                                                    size_t ms22;
                                                    fq_rot_vec((4 - mm22) & 3, &drx22, &dry22);
                                                    repx[root22] += drx22;
                                                    repy[root22] += dry22;
                                                    if (cone_rep && cone_rep[root22]) {
                                                        repx[root22] = floor(repx[root22] + 0.5);
                                                        repy[root22] = floor(repy[root22] + 0.5);
                                                    }
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22) {
                                                        if (sroot[ms22] != root22) continue;
                                                        fq_xf_apply(storoot[ms22], repx[root22], repy[root22],
                                                                    &wx[sverts[ms22]], &wy[sverts[ms22]]);
                                                    }
                                                } else {
                                                    wx[vi22] += mx22;
                                                    wy[vi22] += my22;
                                                }
                                                newdisp21 = dispcur21;
                                                maxdisp21 = 0.0;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    double nd22 = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    newdisp21 += nd22 - dispv4[affv22[sj22]];
                                                    if (nd22 > maxdisp21) maxdisp21 = nd22;
                                                }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++after22;
                                                    }
                                                }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                if (after22 < before22) {
                                                    if ((newdisp21 <= 4000.0 && maxdisp21 <= 20.0) || (after22 == 0 && newdisp21 <= 12000.0 && maxdisp21 <= 24.0)) accept22 = 1;
                                                } else if (after22 == before22 && ((rng21 >> 16) & 1u) && newdisp21 <= 3500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                else if (after22 > before22 && after22 - before22 <= 2 && ((rng21 >> 16) & 3u) == 0 && newdisp21 <= 2500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                if (accept22) {
                                                    curflips21 = curflips21 - (size_t)before22 + (size_t)after22;
                                                    dispcur21 = newdisp21;
                                                    for (sj22 = 0; sj22 < naff22; ++sj22)
                                                        dispv4[affv22[sj22]] = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    {
                                                        size_t at22;
                                                        for (at22 = 0; at22 < nafftri22; ++at22) {
                                                            uint32_t tt22 = afftri22[at22];
                                                            uint32_t aa22 = cut.indices[3 * (size_t)tt22], bb22 = cut.indices[3 * (size_t)tt22 + 1], cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                            int isf22 = (wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0;
                                                            if (isf22 && flippos4[tt22] < 0) {
                                                                flippos4[tt22] = (int)nfl4;
                                                                fliplist4[nfl4++] = tt22;
                                                            } else if (!isf22 && flippos4[tt22] >= 0) {
                                                                int pp22 = flippos4[tt22];
                                                                uint32_t last22 = fliplist4[nfl4 - 1];
                                                                fliplist4[pp22] = last22;
                                                                flippos4[last22] = pp22;
                                                                flippos4[tt22] = -1;
                                                                --nfl4;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                    }
                                                    if (curflips21 <= bestflips21) {
                                                        double disp22 = dispcur21;
                                                        if (curflips21 < bestflips21 || disp22 < bestdisp21) {
                                                            bestflips21 = curflips21;
                                                            bestdisp21 = disp22;
                                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; }
                                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                                            since_best21 = 0;
                                                        }
                                                    }
                                                } else {
                                                    for (sj22 = 0; sj22 < naff22; ++sj22) { wx[affv22[sj22]] = savx22[sj22]; wy[affv22[sj22]] = savy22[sj22]; }
                                                    if (isrep22) { repx[root22] = saved_rx22; repy[root22] = saved_ry22; }
                                                    else { wx[vi22] = saved_x22; wy[vi22] = saved_y22; }
                                                }
                                            }
                                            for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: stochastic repair flips=%zu (from %zu)\n", bestflips21, nf5);
                                        }
                                        free(vcnt4); free(voff4); free(vtf4); free(tstamp4);
                                        free(bwx4); free(bwy4); free(brepx4); free(brepy4); free(fliplist4); free(flippos4); free(odx4); free(ody4); free(dispv4);
                                    }
                                }
                                }
                                /* Exhaustive final-flip search (small flip counts) */
                                {
                                    size_t nf17 = 0, tf60;
                                    for (tf60 = 0; tf60 < cut.triangle_count; ++tf60) {
                                        uint32_t a60 = cut.indices[3 * tf60], b60 = cut.indices[3 * tf60 + 1], c60 = cut.indices[3 * tf60 + 2];
                                        if ((wx[b60] - wx[a60]) * (wy[c60] - wy[a60]) - (wx[c60] - wx[a60]) * (wy[b60] - wy[a60]) < 0.0) ++nf17;
                                    }
                                    if (nf17 > 0 && nf17 <= 24) {
                                        int pass60;
                                        for (pass60 = 0; pass60 < 12 && nf17 > 0; ++pass60) {
                                            size_t tf61;
                                            int improved60 = 0;
                                            for (tf61 = 0; tf61 < cut.triangle_count && nf17 > 0; ++tf61) {
                                                uint32_t idx61[3];
                                                double a0_61;
                                                int k61;
                                                idx61[0] = cut.indices[3 * tf61];
                                                idx61[1] = cut.indices[3 * tf61 + 1];
                                                idx61[2] = cut.indices[3 * tf61 + 2];
                                                a0_61 = (wx[idx61[1]] - wx[idx61[0]]) * (wy[idx61[2]] - wy[idx61[0]]) -
                                                        (wx[idx61[2]] - wx[idx61[0]]) * (wy[idx61[1]] - wy[idx61[0]]);
                                                if (a0_61 >= 0.0) continue;
                                                for (k61 = 0; k61 < 3 && nf17 > 0; ++k61) {
                                                    uint32_t vi61 = idx61[k61];
                                                    int si61 = sidx[vi61];
                                                    int root61 = si61 >= 0 ? sroot[si61] : -1;
                                                    int ang61, mag61;
                                                    static const double mags61[6] = {0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
                                                    if (si61 >= 0 && rpin[root61] && !(cone_rep && cone_rep[root61])) continue;
                                                    if (si61 < 0 && ispin[vi61]) continue;
                                                    for (ang61 = 0; ang61 < 16 && nf17 > 0; ++ang61) {
                                                        double angd61 = 6.283185307179586 * (double)ang61 / 16.0;
                                                        double cdirx61 = cos(angd61), cdiry61 = sin(angd61);
                                                        for (mag61 = 0; mag61 < 6 && nf17 > 0; ++mag61) {
                                                            double mx61 = mags61[mag61] * cdirx61;
                                                            double my61 = mags61[mag61] * cdiry61;
                                                            uint32_t affv61[512];
                                                            double savx61[512], savy61[512];
                                                            size_t naff61 = 0, sj61, nf_new61 = 0, tf62;
                                                            double saved_rx61 = 0.0, saved_ry61 = 0.0, saved_x61 = 0.0, saved_y61 = 0.0;
                                                            if (si61 >= 0) {
                                                                size_t ms61;
                                                                for (ms61 = 0; ms61 < nsvert; ++ms61)
                                                                    if (sroot[ms61] == root61 && naff61 < 512) affv61[naff61++] = sverts[ms61];
                                                            } else affv61[naff61++] = vi61;
                                                            for (sj61 = 0; sj61 < naff61; ++sj61) { savx61[sj61] = wx[affv61[sj61]]; savy61[sj61] = wy[affv61[sj61]]; }
                                                            if (si61 >= 0) {
                                                                double drx61 = mx61, dry61 = my61;
                                                                size_t ms61;
                                                                saved_rx61 = repx[root61]; saved_ry61 = repy[root61];
                                                                fq_rot_vec((4 - storoot[si61].m) & 3, &drx61, &dry61);
                                                                repx[root61] += drx61;
                                                                repy[root61] += dry61;
                                                                for (ms61 = 0; ms61 < nsvert; ++ms61) {
                                                                    if (sroot[ms61] != root61) continue;
                                                                    fq_xf_apply(storoot[ms61], repx[root61], repy[root61],
                                                                                &wx[sverts[ms61]], &wy[sverts[ms61]]);
                                                                }
                                                            } else {
                                                                saved_x61 = wx[vi61]; saved_y61 = wy[vi61];
                                                                wx[vi61] += mx61;
                                                                wy[vi61] += my61;
                                                            }
                                                            for (tf62 = 0; tf62 < cut.triangle_count; ++tf62) {
                                                                uint32_t a62 = cut.indices[3 * tf62], b62 = cut.indices[3 * tf62 + 1], c62 = cut.indices[3 * tf62 + 2];
                                                                if ((wx[b62] - wx[a62]) * (wy[c62] - wy[a62]) - (wx[c62] - wx[a62]) * (wy[b62] - wy[a62]) < 0.0) ++nf_new61;
                                                            }
                                                            if (nf_new61 < nf17) {
                                                                nf17 = nf_new61;
                                                                improved60 = 1;
                                                            } else {
                                                                for (sj61 = 0; sj61 < naff61; ++sj61) { wx[affv61[sj61]] = savx61[sj61]; wy[affv61[sj61]] = savy61[sj61]; }
                                                                if (si61 >= 0) { repx[root61] = saved_rx61; repy[root61] = saved_ry61; }
                                                                else { wx[vi61] = saved_x61; wy[vi61] = saved_y61; }
                                                            }
                                                            (void)saved_x61; (void)saved_y61;
                                                        }
                                                    }
                                                }
                                            }
                                            if (!improved60) break;
                                        }
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: exhaustive repair flips=%zu\n", nf17);
                                    }
                                }
                                /* P4 SLIM-lite on reduced variables (only when fold-free) */
                                {
                                    size_t nf4 = 0, tf16;
                                    for (tf16 = 0; tf16 < cut.triangle_count; ++tf16) {
                                        uint32_t a16 = cut.indices[3 * tf16], b16 = cut.indices[3 * tf16 + 1], c16 = cut.indices[3 * tf16 + 2];
                                        if ((wx[b16] - wx[a16]) * (wy[c16] - wy[a16]) - (wx[c16] - wx[a16]) * (wy[b16] - wy[a16]) < 0.0) ++nf4;
                                    }
                                    if (nf4 == 0 && cut.triangle_count > 0 &&
                                        !(gate_qex && gate_cone_cut && gate_hard_seam)) {
                                        double *tpx = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tpy = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tqx = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tqy = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tinv00 = (double *)malloc(cut.triangle_count * sizeof(double)), *tinv01 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tinv10 = (double *)malloc(cut.triangle_count * sizeof(double)), *tinv11 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tarea = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *gwx2 = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *gwy2 = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *grepx2 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *grepy2 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *svx = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *svy = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *srepx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        if (tpx && tpy && tqx && tqy && tinv00 && tinv01 && tinv10 && tinv11 && tarea &&
                                            gwx2 && gwy2 && grepx2 && grepy2 && svx && svy && srepx && srepy) {
                                            size_t tf17;
                                            int slim_ok = 1;
                                            for (tf17 = 0; tf17 < cut.triangle_count && slim_ok; ++tf17) {
                                                uint32_t i0 = cut.indices[3 * tf17], i1 = cut.indices[3 * tf17 + 1], i2 = cut.indices[3 * tf17 + 2];
                                                geomlib_vec3 p0 = cut.vertices[i0], p1 = cut.vertices[i1], p2 = cut.vertices[i2];
                                                geomlib_vec3 e1v = geomlib_vec3_sub(p1, p0);
                                                geomlib_vec3 e2v = geomlib_vec3_sub(p2, p0);
                                                geomlib_vec3 nn17 = geomlib_vec3_cross(e1v, e2v);
                                                double nl17 = geomlib_vec3_length(nn17);
                                                double l1 = geomlib_vec3_length(e1v);
                                                double detp;
                                                if (nl17 < 1e-20 || l1 < 1e-20) { tarea[tf17] = 0.0; continue; }
                                                nn17 = geomlib_vec3_mul(nn17, 1.0 / nl17);
                                                e1v = geomlib_vec3_mul(e1v, 1.0 / l1);
                                                {
                                                    geomlib_vec3 e2n = geomlib_vec3_cross(nn17, e1v);
                                                    tpx[tf17] = l1;
                                                    tpy[tf17] = 0.0;
                                                    tqx[tf17] = geomlib_vec3_dot(e2v, e1v);
                                                    tqy[tf17] = geomlib_vec3_dot(e2v, e2n);
                                                }
                                                detp = tpx[tf17] * tqy[tf17] - tqx[tf17] * tpy[tf17];
                                                if (fabs(detp) < 1e-20) { tarea[tf17] = 0.0; continue; }
                                                tinv00[tf17] = tqy[tf17] / detp;
                                                tinv01[tf17] = -tqx[tf17] / detp;
                                                tinv10[tf17] = -tpy[tf17] / detp;
                                                tinv11[tf17] = tpx[tf17] / detp;
                                                tarea[tf17] = 0.5 * fabs(detp);
                                            }
                                            {
                                                int iter16;
                                                double energy16 = 1e300;
                                                for (iter16 = 0; iter16 < 150; ++iter16) {
                                                    double energy_new = 0.0, maxgrad = 0.0;
                                                    double mindet16 = 1e300;
                                                    size_t vi16;
                                                    for (vi16 = 0; vi16 < V; ++vi16) { gwx2[vi16] = 0.0; gwy2[vi16] = 0.0; }
                                                    for (vi16 = 0; vi16 < nsvert; ++vi16) { grepx2[vi16] = 0.0; grepy2[vi16] = 0.0; }
                                                    for (tf17 = 0; tf17 < cut.triangle_count; ++tf17) {
                                                        uint32_t i0, i1, i2;
                                                        double d00, d01, d10, d11, j00, j01, j10, j11, detj, jf2, ar;
                                                        double gj00, gj01, gj10, gj11, gd00, gd01, gd10, gd11;
                                                        double gg[3][2];
                                                        int kk16;
                                                        if (tarea[tf17] <= 0.0) continue;
                                                        i0 = cut.indices[3 * tf17]; i1 = cut.indices[3 * tf17 + 1]; i2 = cut.indices[3 * tf17 + 2];
                                                        d00 = wx[i1] - wx[i0]; d01 = wx[i2] - wx[i0];
                                                        d10 = wy[i1] - wy[i0]; d11 = wy[i2] - wy[i0];
                                                        j00 = d00 * tinv00[tf17] + d01 * tinv10[tf17];
                                                        j01 = d00 * tinv01[tf17] + d01 * tinv11[tf17];
                                                        j10 = d10 * tinv00[tf17] + d11 * tinv10[tf17];
                                                        j11 = d10 * tinv01[tf17] + d11 * tinv11[tf17];
                                                        detj = j00 * j11 - j01 * j10;
                                                        if (detj < mindet16) mindet16 = detj;
                                                        jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
                                                        ar = tarea[tf17];
                                                        energy_new += ar * jf2 * (1.0 + 1.0 / (detj * detj));
                                                        {
                                                            double c2 = 2.0 * (1.0 + 1.0 / (detj * detj));
                                                            double c3 = 2.0 * jf2 / (detj * detj);
                                                            double it00 = j11 / detj, it01 = -j10 / detj, it10 = -j01 / detj, it11 = j00 / detj;
                                                            gj00 = c2 * j00 - c3 * it00;
                                                            gj01 = c2 * j01 - c3 * it01;
                                                            gj10 = c2 * j10 - c3 * it10;
                                                            gj11 = c2 * j11 - c3 * it11;
                                                        }
                                                        gd00 = gj00 * tinv00[tf17] + gj01 * tinv01[tf17];
                                                        gd01 = gj00 * tinv10[tf17] + gj01 * tinv11[tf17];
                                                        gd10 = gj10 * tinv00[tf17] + gj11 * tinv01[tf17];
                                                        gd11 = gj10 * tinv10[tf17] + gj11 * tinv11[tf17];
                                                        gg[0][0] = -(gd00 + gd01) * ar; gg[0][1] = -(gd10 + gd11) * ar;
                                                        gg[1][0] = gd00 * ar; gg[1][1] = gd10 * ar;
                                                        gg[2][0] = gd01 * ar; gg[2][1] = gd11 * ar;
                                                        for (kk16 = 0; kk16 < 3; ++kk16) {
                                                            uint32_t vv16 = cut.indices[3 * tf17 + (size_t)kk16];
                                                            int si16 = sidx[vv16];
                                                            double gx16 = gg[kk16][0], gy16 = gg[kk16][1];
                                                            if (fabs(gx16) > maxgrad) maxgrad = fabs(gx16);
                                                            if (fabs(gy16) > maxgrad) maxgrad = fabs(gy16);
                                                            if (si16 >= 0) {
                                                                int rr16 = sroot[si16];
                                                                int mm16 = storoot[si16].m;
                                                                double tx16 = gx16, ty16 = gy16;
                                                                fq_rot_vec((4 - mm16) & 3, &tx16, &ty16);
                                                                if (!rpin[rr16] || (cone_rep && cone_rep[rr16])) { grepx2[rr16] += tx16; grepy2[rr16] += ty16; }
                                                            } else if (!ispin[vv16]) {
                                                                gwx2[vv16] += gx16;
                                                                gwy2[vv16] += gy16;
                                                            }
                                                        }
                                                    }
                                                    if (!(mindet16 > 1e-9)) break;
                                                    if (iter16 > 0 && energy_new >= energy16 - 1e-12) {
                                                        /* resumed from worse point: restore handled by line search below */
                                                    }
                                                    {
                                                        double hh = maxgrad > 0.0 ? 0.5 / maxgrad : 0.0;
                                                        int accepted = 0, ls17;
                                                        for (vi16 = 0; vi16 < V; ++vi16) { svx[vi16] = wx[vi16]; svy[vi16] = wy[vi16]; }
                                                        for (vi16 = 0; vi16 < nsvert; ++vi16) { srepx[vi16] = repx[vi16]; srepy[vi16] = repy[vi16]; }
                                                        for (ls17 = 0; ls17 < 25 && !accepted; ++ls17) {
                                                            double enew2 = 0.0, md2 = 1e300;
                                                            size_t tf18;
                                                            for (vi16 = 0; vi16 < V; ++vi16) {
                                                                if (sidx[vi16] < 0 && !ispin[vi16]) {
                                                                    wx[vi16] = svx[vi16] - hh * gwx2[vi16];
                                                                    wy[vi16] = svy[vi16] - hh * gwy2[vi16];
                                                                }
                                                            }
                                                            for (vi16 = 0; vi16 < nsvert; ++vi16)
                                                                if (!rpin[vi16] || (cone_rep && cone_rep[vi16])) { repx[vi16] = srepx[vi16] - hh * grepx2[vi16]; repy[vi16] = srepy[vi16] - hh * grepy2[vi16]; }
                                                            for (vi16 = 0; vi16 < nsvert; ++vi16)
                                                                if (cone_rep && cone_rep[vi16]) { repx[vi16] = floor(repx[vi16] + 0.5); repy[vi16] = floor(repy[vi16] + 0.5); }
                                                            for (vi16 = 0; vi16 < nsvert; ++vi16) {
                                                                double ox16, oy16;
                                                                fq_xf_apply(storoot[vi16], repx[sroot[vi16]], repy[sroot[vi16]], &ox16, &oy16);
                                                                wx[sverts[vi16]] = ox16;
                                                                wy[sverts[vi16]] = oy16;
                                                            }
                                                            for (tf18 = 0; tf18 < cut.triangle_count; ++tf18) {
                                                                uint32_t i0, i1, i2;
                                                                double d00, d01, d10, d11, j00, j01, j10, j11, detj, jf2;
                                                                if (tarea[tf18] <= 0.0) continue;
                                                                i0 = cut.indices[3 * tf18]; i1 = cut.indices[3 * tf18 + 1]; i2 = cut.indices[3 * tf18 + 2];
                                                                d00 = wx[i1] - wx[i0]; d01 = wx[i2] - wx[i0];
                                                                d10 = wy[i1] - wy[i0]; d11 = wy[i2] - wy[i0];
                                                                j00 = d00 * tinv00[tf18] + d01 * tinv10[tf18];
                                                                j01 = d00 * tinv01[tf18] + d01 * tinv11[tf18];
                                                                j10 = d10 * tinv00[tf18] + d11 * tinv10[tf18];
                                                                j11 = d10 * tinv01[tf18] + d11 * tinv11[tf18];
                                                                detj = j00 * j11 - j01 * j10;
                                                                if (detj < md2) md2 = detj;
                                                                jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
                                                                enew2 += tarea[tf18] * jf2 * (1.0 + 1.0 / (detj * detj));
                                                            }
                                                            if (md2 > 1e-9 && enew2 < energy_new) {
                                                                accepted = 1;
                                                                energy16 = enew2;
                                                            } else {
                                                                hh *= 0.5;
                                                            }
                                                        }
                                                        if (!accepted) {
                                                            for (vi16 = 0; vi16 < V; ++vi16) { wx[vi16] = svx[vi16]; wy[vi16] = svy[vi16]; }
                                                            for (vi16 = 0; vi16 < nsvert; ++vi16) { repx[vi16] = srepx[vi16]; repy[vi16] = srepy[vi16]; }
                                                            break;
                                                        }
                                                    }
                                                    if (getenv("FQ_DEBUG") && iter16 % 25 == 0)
                                                        fprintf(stderr, "fq: SLIM iter=%d energy=%.6g mindet=%.6g\n", iter16, energy16, mindet16);
                                                }
                                            }
                                        }
                                        free(tpx); free(tpy); free(tqx); free(tqy);
                                        free(tinv00); free(tinv01); free(tinv10); free(tinv11); free(tarea);
                                        free(gwx2); free(gwy2); free(grepx2); free(grepy2);
                                        free(svx); free(svy); free(srepx); free(srepy);
                                    }
                                }
                                /* re-snap cone reps to integer lattice after repair/SLIM */
                                if (cone_rep &&
                                    !(gate_qex && gate_cone_cut && gate_hard_seam)) {
                                    size_t s8;
                                    for (s8 = 0; s8 < nsvert; ++s8) {
                                        size_t ms8;
                                        if (!cone_rep[s8]) continue;
                                        repx[s8] = floor(repx[s8] + 0.5);
                                        repy[s8] = floor(repy[s8] + 0.5);
                                        for (ms8 = 0; ms8 < nsvert; ++ms8) {
                                            if (sroot[ms8] != (int)s8) continue;
                                            fq_xf_apply(storoot[ms8], repx[s8], repy[s8],
                                                        &wx[sverts[ms8]], &wy[sverts[ms8]]);
                                        }
                                    }
                                }
                                /* P4: fold-free reduced-variable solve (symmetric
                                 * Dirichlet + fold hinge, L-BFGS) while keeping
                                 * the hard seam transitions exact.  Cone reps are
                                 * free here (they start on the lattice); only
                                 * rotation-holonomy classes stay pinned. */
                                if (!gate_p4_early) {
                                    int p4rc = fq_p4_reduced_solve(&cut, nsvert, sidx, sverts,
                                                                   sroot, storoot, rpin, pin_kind,
                                                                   orig, work.vertex_count,
                                                                   repx, repy, wx, wy, NULL, NULL);
                                    if (p4rc != GEOMLIB_MESH_SUCCESS) {
                                        rc = p4rc;
                                        goto done;
                                    }
                                }
                                for (sweep = 0; sweep <= 0; ++sweep) {
                                    if (sweep % 5 == 0 || sweep == 0) {
                                        double res, disp = 0.0, score;
                                        size_t flips;
                                        for (si2 = 0; si2 < V; ++si2) {
                                            lscm.uvs[si2].x = (float)wx[si2];
                                            lscm.uvs[si2].y = (float)wy[si2];
                                            disp += hypot(wx[si2] - origx[si2], wy[si2] - origy[si2]);
                                        }
                                        res = fq_seam_residual(&lscm, pairs, np);
                                        flips = fq_uv_flip_count(&lscm, &cut);
                                        score = res * 1000000.0 + (double)flips * 1000.0 + disp;
                                        if (score < bestscore - 1e-9) {
                                            bestscore = score;
                                            for (si2 = 0; si2 < V; ++si2) { snapx[si2] = lscm.uvs[si2].x; snapy[si2] = lscm.uvs[si2].y; }
                                        }
                                        if (getenv("FQ_DEBUG") && sweep % 100 == 0)
                                            fprintf(stderr, "fq: DSU sweep=%d res=%.6g flips=%zu disp=%.3f\n", sweep, res, flips, disp);
                                    }
                                    if (sweep == 0) break;
                                    {
                                        double *nx = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *ny = (double *)calloc(V ? V : 1, sizeof(double));
                                        uint16_t *vcnt = (uint16_t *)calloc(V ? V : 1, sizeof(uint16_t));
                                        double *rtx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *rty = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        int *rcnt2 = (int *)calloc(nsvert ? nsvert : 1, sizeof(int));
                                        if (nx && ny && vcnt && rtx && rty && rcnt2) {
                                            size_t t2, s4;
                                            size_t npairs_dbg = 0;
                                            (void)npairs_dbg;
                                            for (t2 = 0; t2 < cut.triangle_count; ++t2) {
                                                uint32_t a = cut.indices[3 * t2 + 0], b = cut.indices[3 * t2 + 1], c = cut.indices[3 * t2 + 2];
                                                uint32_t vv[3];
                                                int e;
                                                vv[0] = a; vv[1] = b; vv[2] = c;
                                                for (e = 0; e < 3; ++e) {
                                                    uint32_t v0 = vv[e], v1 = vv[(e + 1) % 3];
                                                    nx[v0] += wx[v1]; ny[v0] += wy[v1]; vcnt[v0]++;
                                                    nx[v1] += wx[v0]; ny[v1] += wy[v0]; vcnt[v1]++;
                                                }
                                            }
                                            /* interior vertices stay at scaled LSCM (replaced downstream); only reps move */
                                            (void)vcnt;
                                            /* rep targets from seam copies */
                                            for (s4 = 0; s4 < nsvert; ++s4) {
                                                uint32_t cv = sverts[s4];
                                                double ax, ay, vx, vy;
                                                if (vcnt[cv] == 0) continue;
                                                ax = nx[cv] / (double)vcnt[cv];
                                                ay = ny[cv] / (double)vcnt[cv];
                                                fq_xf_apply(fq_xf_inv(storoot[s4]), ax, ay, &vx, &vy);
                                                rtx[sroot[s4]] += vx; rty[sroot[s4]] += vy;
                                                rcnt2[sroot[s4]]++;
                                            }
                                            for (s4 = 0; s4 < nsvert; ++s4) {
                                                if (rcnt2[s4] == 0 || rpin[s4]) continue;
                                                repx[s4] = 0.3 * repx[s4] + 0.7 * rtx[s4] / (double)rcnt2[s4];
                                                repy[s4] = 0.3 * repy[s4] + 0.7 * rty[s4] / (double)rcnt2[s4];
                                            }
                                            for (s4 = 0; s4 < nsvert; ++s4) {
                                                double ox, oy;
                                                fq_xf_apply(storoot[s4], repx[sroot[s4]], repy[sroot[s4]], &ox, &oy);
                                                wx[sverts[s4]] = ox; wy[sverts[s4]] = oy;
                                            }
                                        }
                                        free(nx); free(ny); free(vcnt); free(rtx); free(rty); free(rcnt2);
                                    }
                                }
                                for (si2 = 0; si2 < V; ++si2) {
                                    lscm.uvs[si2].x = snapx[si2];
                                    lscm.uvs[si2].y = snapy[si2];
                                }
                            }
cont_done:
                            (void)0;
                        }
                        free(ptx); free(pty); free(sidx); free(sverts);
                        free(parent); free(topar); free(storoot); free(sroot); free(rcnt);
                        free(repx); free(repy); free(rpin); free(cone_rep); free(pin_kind); free(tgt_repx); free(tgt_repy);
                        free(wx); free(wy); free(origx); free(origy); free(snapx); free(snapy); free(ispin);

                        if (getenv("FQ_DEBUG")) {
                            size_t nconflict=0, di;
                            for (di=0;di<np;++di) {
                                fq_seam_pair *pp=&pairs[di]; int kk=((pp->k%4)+4)%4;
                                double ax=lscm.uvs[pp->a0].x,ay=lscm.uvs[pp->a0].y,bx=lscm.uvs[pp->b0].x,by=lscm.uvs[pp->b0].y;
                                double a1x=lscm.uvs[pp->a1].x,a1y=lscm.uvs[pp->a1].y,b1x=lscm.uvs[pp->b1].x,b1y=lscm.uvs[pp->b1].y;
                                double rax,ray,rbx,rby,txe,tye;
                                switch(kk){case 0:rax=ax;ray=ay;rbx=bx;rby=by;break;case 1:rax=-ay;ray=ax;rbx=-by;rby=bx;break;case 2:rax=-ax;ray=-ay;rbx=-bx;rby=-by;break;default:rax=ay;ray=-ax;rbx=by;rby=-bx;break;}
                                txe=floor((a1x-rax)+0.5); tye=floor((a1y-ray)+0.5);
                                { double r0=hypot(a1x-(rax+txe),a1y-(ray+tye)); double r1=hypot(b1x-(rbx+txe),b1y-(rby+tye)); if(r0+r1>1e-6) { nconflict++; fprintf(stderr,"fq: conflict %zu k=%d r=%.3g t=(%.0f,%.0f) d0=(%.3g,%.3g) d1=(%.3g,%.3g)\\n",di,kk,r0+r1,txe,tye,a1x-(rax+txe),a1y-(ray+tye),b1x-(rbx+txe),b1y-(rby+tye)); } }
                            }
                            fprintf(stderr, "fq: seam propagate conflicts=%zu/%zu\\n", nconflict, np);
                        }
                    }
                    /* Measure residual. */
                    for (pi = 0; pi < np; ++pi) {
                        fq_seam_pair *p = &pairs[pi];
                        int k = ((p->k % 4) + 4) % 4;
                        double ax = lscm.uvs[p->a0].x, ay = lscm.uvs[p->a0].y;
                        double bx = lscm.uvs[p->b0].x, by = lscm.uvs[p->b0].y;
                        double a1x = lscm.uvs[p->a1].x, a1y = lscm.uvs[p->a1].y;
                        double b1x = lscm.uvs[p->b1].x, b1y = lscm.uvs[p->b1].y;
                        double rax, ray, rbx, rby, tx, ty, rx0, ry0, rx1, ry1, res;
                        switch (k) { case 0: rax=ax; ray=ay; rbx=bx; rby=by; break; case 1: rax=-ay; ray=ax; rbx=-by; rby=bx; break; case 2: rax=-ax; ray=-ay; rbx=-bx; rby=-by; break; default: rax=ay; ray=-ax; rbx=by; rby=-bx; break; }
                        tx = floor((a1x - rax) + 0.5);
                        ty = floor((a1y - ray) + 0.5);
                        rx0 = a1x - (rax + tx); ry0 = a1y - (ray + ty);
                        rx1 = b1x - (rbx + tx); ry1 = b1y - (rby + ty);
                        res = sqrt(rx0*rx0+ry0*ry0) + sqrt(rx1*rx1+ry1*ry1);
                        if (res > max_res) max_res = res;
                    }
                    if (getenv("FQ_DEBUG"))
                        fprintf(stderr, "fq: hard seam pairs=%zu max_residual=%.6g\n", np, max_res);
                    /* Diagnostic: dump the final cut-mesh UV and seam pairs
                     * for offline extraction experiments (FQ_DUMP_UV=prefix
                     * writes prefix.mesh, prefix.uv and prefix.pairs). */
                    if (getenv("FQ_DUMP_UV")) {
                        const char *prefix = getenv("FQ_DUMP_UV");
                        char path[1024];
                        FILE *mf, *ufp, *pfp;
                        snprintf(path, sizeof(path), "%s.mesh", prefix);
                        mf = fopen(path, "w");
                        snprintf(path, sizeof(path), "%s.uv", prefix);
                        ufp = fopen(path, "w");
                        snprintf(path, sizeof(path), "%s.pairs", prefix);
                        pfp = fopen(path, "w");
                        if (mf && ufp && pfp) {
                            size_t i2, f2, pi2;
                            fprintf(mf, "%zu %zu\n", V, cut.triangle_count);
                            for (i2 = 0; i2 < V; ++i2)
                                fprintf(mf, "%.9g %.9g %.9g %u\n",
                                        (double)cut.vertices[i2].x,
                                        (double)cut.vertices[i2].y,
                                        (double)cut.vertices[i2].z,
                                        orig[i2]);
                            for (f2 = 0; f2 < cut.triangle_count; ++f2)
                                fprintf(mf, "%u %u %u\n",
                                        cut.indices[3 * f2],
                                        cut.indices[3 * f2 + 1],
                                        cut.indices[3 * f2 + 2]);
                            for (i2 = 0; i2 < V; ++i2)
                                fprintf(ufp, "%.17g %.17g\n",
                                        (double)lscm.uvs[i2].x,
                                        (double)lscm.uvs[i2].y);
                            fprintf(pfp, "%zu\n", np);
                            for (pi2 = 0; pi2 < np; ++pi2)
                                fprintf(pfp, "%u %u %u %u %d %u %u\n",
                                        pairs[pi2].a0, pairs[pi2].b0,
                                        pairs[pi2].a1, pairs[pi2].b1,
                                        (int)pairs[pi2].k,
                                        pairs[pi2].orig_a, pairs[pi2].orig_b);
                        }
                        if (mf) fclose(mf);
                        if (ufp) fclose(ufp);
                        if (pfp) fclose(pfp);
                    }
                    if (!(gate_qex && gate_cone_cut && gate_hard_seam)) {
                        double *su = (double *)malloc(V * sizeof(double));
                        double *sv = (double *)malloc(V * sizeof(double));
                        double *ou = (double *)malloc(V * sizeof(double));
                        double *ov = (double *)malloc(V * sizeof(double));
                        if (su && sv && ou && ov) {
                            size_t vi;
                            double res_before = fq_seam_residual(&lscm, pairs, np);
                            size_t flips_before = fq_uv_flip_count(&lscm, &cut);
                            size_t moved, flips_after;
                            for (vi = 0; vi < V; ++vi) {
                                su[vi] = ou[vi] = lscm.uvs[vi].x;
                                sv[vi] = ov[vi] = lscm.uvs[vi].y;
                            }
                            moved = fq_untangle_seam(&cut, su, sv, pairs, np, 20);
                            for (vi = 0; vi < V; ++vi) {
                                lscm.uvs[vi].x = (float)su[vi];
                                lscm.uvs[vi].y = (float)sv[vi];
                            }
                            flips_after = fq_uv_flip_count(&lscm, &cut);
                            if (flips_after > flips_before) {
                                /* No gain: keep the previous map. */
                                for (vi = 0; vi < V; ++vi) {
                                    lscm.uvs[vi].x = (float)ou[vi];
                                    lscm.uvs[vi].y = (float)ov[vi];
                                }
                                flips_after = flips_before;
                            }
                            fprintf(stderr,
                                    "fq: seam untangle moved=%zu residual %.3g -> %.3g flips %zu -> %zu\n",
                                    moved, res_before, fq_seam_residual(&lscm, pairs, np),
                                    flips_before, flips_after);
                        }
                        free(su);
                        free(sv);
                        free(ou);
                        free(ov);
                    }
                    hard_seam_applied = 1;
                    if (gate_qex && pairs && np > 0) {
                        fq_seam_pair *dup = (fq_seam_pair *)malloc(np * sizeof(fq_seam_pair));
                        if (dup) {
                            memcpy(dup, pairs, np * sizeof(fq_seam_pair));
                            free(pairs_pb);
                            pairs_pb = dup;
                            np_pb = np;
                        }
                    }
                    free(pairs);
                }
            }
        }
        /* Interior-only reduced system with the boundary values fixed. */
        if (penalty_used && pen_u && pen_v) {
            for (i = 0; i < V; ++i) { u[i] = pen_u[i]; v[i] = pen_v[i]; }
            free(pen_u); free(pen_v);
            pen_u = pen_v = NULL;
        } else if (hard_seam_applied) {
            for (i = 0; i < V; ++i) { u[i] = lscm.uvs[i].x; v[i] = lscm.uvs[i].y; }
        } else {
            uint32_t *iidx = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
            size_t nred = 0;
            if (!iidx) { free(isb); geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            for (i = 0; i < V; ++i) iidx[i] = isb[i] ? UINT32_MAX : (uint32_t)nred++;
            for (i = 0; i < V; ++i) {
                size_t j;
                if (isb[i]) continue;
                for (j = L.rowptr[i]; j < L.rowptr[i + 1]; ++j) {
                    uint32_t col = L.colidx[j];
                    if (!isb[col]) ++nnz_red;
                }
            }
            rows = (uint32_t *)malloc((nnz_red ? nnz_red : 1) * sizeof(uint32_t));
            cols = (uint32_t *)malloc((nnz_red ? nnz_red : 1) * sizeof(uint32_t));
            vals = (double *)malloc((nnz_red ? nnz_red : 1) * sizeof(double));
            if (!rows || !cols || !vals) { free(iidx); free(isb); geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            nnz = 0;
            for (i = 0; i < V; ++i) {
                size_t j;
                if (isb[i]) continue;
                for (j = L.rowptr[i]; j < L.rowptr[i + 1]; ++j) {
                    uint32_t col = L.colidx[j];
                    if (isb[col]) {
                        bu[i] -= L.values[j] * (double)lscm.uvs[col].x;
                        bv[i] -= L.values[j] * (double)lscm.uvs[col].y;
                        continue;
                    }
                    rows[nnz] = iidx[i];
                    cols[nnz] = iidx[col];
                    vals[nnz] = L.values[j];
                    ++nnz;
                }
            }
            rc = GEOMLIB_SPARSE_SUCCESS;
            if (nred > 0)
                rc = geomlib_spmat_from_triplets(rows, cols, vals, nnz, nred, nred, &Lred);
            if (rc != GEOMLIB_SPARSE_SUCCESS) { free(iidx); free(isb); geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            {
                double *xu = (double *)calloc(nred ? nred : 1, sizeof(double));
                double *xv = (double *)calloc(nred ? nred : 1, sizeof(double));
                double *bu_red = (double *)malloc((nred ? nred : 1) * sizeof(double));
                double *bv_red = (double *)malloc((nred ? nred : 1) * sizeof(double));
                geomlib_sparse_solve_params sp = geomlib_sparse_solve_params_default();
                int s1 = GEOMLIB_SPARSE_SUCCESS, s2 = GEOMLIB_SPARSE_SUCCESS;
                sp.tolerance = 1e-6;
                if (!xu || !xv || !bu_red || !bv_red) {
                    free(xu); free(xv); free(bu_red); free(bv_red); free(iidx); free(isb);
                    geomlib_uv_coords_free(&lscm);
                    rc = GEOMLIB_MESH_ERROR_MEMORY;
                    goto done;
                }
                for (i = 0; i < V; ++i) {
                    if (isb[i]) { u[i] = lscm.uvs[i].x; v[i] = lscm.uvs[i].y; }
                    else { bu_red[iidx[i]] = bu[i]; bv_red[iidx[i]] = bv[i]; }
                }
                if (nred) {
                    s1 = geomlib_solve_cg_sparse(&Lred, bu_red, xu, &sp);
                    s2 = geomlib_solve_cg_sparse(&Lred, bv_red, xv, &sp);
                }
                for (i = 0; i < V; ++i)
                    if (!isb[i]) { u[i] = xu[iidx[i]]; v[i] = xv[iidx[i]]; }
                free(xu); free(xv); free(bu_red); free(bv_red);
                if (s1 != GEOMLIB_SPARSE_SUCCESS || s2 != GEOMLIB_SPARSE_SUCCESS) {
                    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: cg failed u=%d v=%d, Tutte fallback\n", s1, s2);
                    if (fq_tutte(&cut, isb, u, v) != GEOMLIB_MESH_SUCCESS) {
                        free(iidx); free(isb); geomlib_uv_coords_free(&lscm);
                        rc = GEOMLIB_MESH_ERROR_INVALID;
                        goto done;
                    }
                }
            }
            free(iidx);
        }
        /* Local injectivity: the extraction covers only positively oriented
         * triangles, so a remaining fold leaves a hole (or a fragment) in the
         * output patch. Untangle fixes local slivers; if folds survive, blend
         * toward the guaranteed-injective Tutte map as little as possible.
         * The P5 pullback consumes the exact P4 lattice map, so leave it
         * untouched on that gated path. */
        if (!(gate_qex && gate_cone_cut && gate_hard_seam)) {
            size_t before = fq_count_flips(&cut, u, v);
            size_t after, f2;
            double auv2 = 0.0;
            double alpha_used = 0.0;
            for (f2 = 0; f2 < cut.triangle_count; ++f2) {
                uint32_t a = cut.indices[3 * f2], b = cut.indices[3 * f2 + 1],
                         c = cut.indices[3 * f2 + 2];
                auv2 += fabs((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]));
            }
            fq_untangle(&cut, isb, u, v, 50);
            after = fq_repair_flips(&cut, isb, u, v, 50);
            /* Never overwrite a hard-seam map with the Tutte map: Tutte does
             * not preserve the seam transitions u(side1) = R^k u(side0) + t,
             * so the extraction can no longer identify the seam sides (measured on the
             * torus: seam unmatched and deg1 jump, the leftover seam loop is
             * then capped into a sphere). FQ_HARD_TUTTE restores the old
             * behaviour for A/B testing. */
            if ((!(auv2 > 1e-12) || after > 0) && !hard_seam_applied) {
                double *tu = (double *)malloc((V ? V : 1) * sizeof(double));
                double *tv = (double *)malloc((V ? V : 1) * sizeof(double));
                if (tu && tv) {
                    memcpy(tu, u, V * sizeof(double));
                    memcpy(tv, v, V * sizeof(double));
                    if (fq_tutte(&cut, isb, tu, tv) == GEOMLIB_MESH_SUCCESS &&
                        fq_count_flips(&cut, tu, tv) == 0) {
                        /* Normalize the Tutte map to the LSCM scale (and
                         * centre) so the blend is a shape blend; the Tutte
                         * circle is otherwise ~1000x smaller at 64x32 and
                         * contributes nothing below alpha = 1. */
                        double area_l = 0.0, area_t = 0.0, cl_u = 0.0, cl_v = 0.0,
                               ct_u = 0.0, ct_v = 0.0;
                        for (f2 = 0; f2 < cut.triangle_count; ++f2) {
                            uint32_t a = cut.indices[3 * f2], b = cut.indices[3 * f2 + 1],
                                     c = cut.indices[3 * f2 + 2];
                            area_l += fabs((u[b] - u[a]) * (v[c] - v[a]) -
                                           (u[c] - u[a]) * (v[b] - v[a]));
                            area_t += fabs((tu[b] - tu[a]) * (tv[c] - tv[a]) -
                                           (tu[c] - tu[a]) * (tv[b] - tv[a]));
                        }
                        for (f2 = 0; f2 < V; ++f2) {
                            cl_u += u[f2]; cl_v += v[f2];
                            ct_u += tu[f2]; ct_v += tv[f2];
                        }
                        if (auv2 > 1e-12 && V && area_l > 1e-20 && area_t > 1e-20) {
                            double sc2 = sqrt(area_l / area_t);
                            cl_u /= (double)V; cl_v /= (double)V;
                            ct_u /= (double)V; ct_v /= (double)V;
                            for (f2 = 0; f2 < V; ++f2) {
                                tu[f2] = (tu[f2] - ct_u) * sc2 + cl_u;
                                tv[f2] = (tv[f2] - ct_v) * sc2 + cl_v;
                            }
                        }
                        if (!(auv2 > 1e-12)) {
                            memcpy(u, tu, V * sizeof(double));
                            memcpy(v, tv, V * sizeof(double));
                            alpha_used = 1.0;
                        } else {
                            int s;
                            for (s = 1; s <= 10; ++s) {
                                double al = 0.1 * (double)s;
                                for (f2 = 0; f2 < V; ++f2) {
                                    bu[f2] = (1.0 - al) * u[f2] + al * tu[f2];
                                    bv[f2] = (1.0 - al) * v[f2] + al * tv[f2];
                                }
                                if (fq_count_flips(&cut, bu, bv) == 0) {
                                    memcpy(u, bu, V * sizeof(double));
                                    memcpy(v, bv, V * sizeof(double));
                                    alpha_used = al;
                                    break;
                                }
                            }
                            if (s > 10) {
                                memcpy(u, tu, V * sizeof(double));
                                memcpy(v, tv, V * sizeof(double));
                                alpha_used = 1.0;
                            }
                        }
                    }
                    free(tu);
                    free(tv);
                }
            }
            if (getenv("FQ_DEBUG"))
                fprintf(stderr,
                        "fq: untangle flips %zu -> %zu, tutte blend alpha=%.1f flips=%zu\n",
                        before, after, alpha_used, fq_count_flips(&cut, u, v));
        }
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: boundary nb=%zu interior=%zu scale=%.4f rot=%.3f hard=%d\n", nb, nint, sc, th, hard_seam_applied);
        free(isb);
        geomlib_uv_coords_free(&lscm);
    }
    free(alpha);
    free(beta);
    }

    /* The zero-flip solve selected this map. All seam and UV scratch
     * storage has been released, so the normal attempt cleanup is safe. */
    if (winding_mismatch) {
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: retry rejected winding mismatch\n");
        rc = GEOMLIB_MESH_ERROR_INVALID;
        goto done;
    }

    /* Normalize the grid density: scale the UV so the covered area matches
     * the target quad count (the field is only fit in the least-squares
     * sense, so the solved map covers less area than requested). */
    {
        double abs_area = 0.0, target = 0.0;
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            double a = 0.5 * ((u[i1] - u[i0]) * (v[i2] - v[i0]) - (u[i2] - u[i0]) * (v[i1] - v[i0]));
            geomlib_vec3 q0 = cut.vertices[i0], q1 = cut.vertices[i1], q2 = cut.vertices[i2];
            abs_area += fabs(a);
            target += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(q1, q0), geomlib_vec3_sub(q2, q0)));
        }
        target /= (double)quad * quad;
        if (abs_area > 1e-12 && target > 0.0 &&
            !(gate_hard_seam && hard_seam_applied)) {
            float sc2 = (float)sqrt(target / abs_area);
            for (i = 0; i < V; ++i) { u[i] *= sc2; v[i] *= sc2; }
            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: rescale %.4f (area %.2f -> target %.2f)\n", sc2, abs_area, target);
        }
    }

    /* Integer-grid extraction. */
    rc = fq_map_init(&cells, cut.triangle_count * 2, 0);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = fq_map_init(&corners, cut.triangle_count * 2, 1);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    triu = (float *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(float));
    triv = (float *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(float));
    if (!triu || !triv) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t tf;
        for (tf = 0; tf < cut.triangle_count; ++tf) {
            int kk2;
            for (kk2 = 0; kk2 < 3; ++kk2) {
                uint32_t vi = cut.indices[3 * tf + (size_t)kk2];
                triu[3 * tf + (size_t)kk2] = (float)u[vi];
                triv[3 * tf + (size_t)kk2] = (float)v[vi];
            }
        }
        /* P5 fold: triangles touching a side1 seam edge are generated in the
         * canonical (side0) plane via the inverse transition, completing
         * seam-straddling cells on the side0 side. */
            }
    {
        size_t max_cells = (size_t)(4.0 * (double)cut.triangle_count + 1000000.0);
        int pass5;
        for (pass5 = 0; pass5 < 2; ++pass5) {
        for (f = 0; f < cut.triangle_count; ++f) {
            if (pass5 == 1 && !(foldpair5 && foldpair5[f] >= 0)) continue;
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            (void)i0; (void)i1; (void)i2;
            float ux[3], uy[3], lo0, lo1, hi0, hi1;
            int32_t ci, cj;
            if (pass5 == 1 && foldpair5 && foldpair5[f] >= 0 && pairs5g && ptx5g && pty5g) {
                int fe = foldpair5[f];
                int kk = ((pairs5g[fe].k % 4) + 4) % 4;
                int invk = (4 - kk) & 3;
                uint32_t vv[3];
                int cc5;
                vv[0] = i0; vv[1] = i1; vv[2] = i2;
                for (cc5 = 0; cc5 < 3; ++cc5) {
                    double qx = u[vv[cc5]] - (double)ptx5g[fe];
                    double qy = v[vv[cc5]] - (double)pty5g[fe];
                    double tx2, ty2;
                    switch (invk) {
                        case 0: tx2 = qx; ty2 = qy; break;
                        case 1: tx2 = -qy; ty2 = qx; break;
                        case 2: tx2 = -qx; ty2 = -qy; break;
                        default: tx2 = qy; ty2 = -qx; break;
                    }
                    ux[cc5] = (float)tx2; uy[cc5] = (float)ty2;
                }
            } else {
                ux[0] = triu[3 * f + 0]; uy[0] = triv[3 * f + 0];
                ux[1] = triu[3 * f + 1]; uy[1] = triv[3 * f + 1];
                ux[2] = triu[3 * f + 2]; uy[2] = triv[3 * f + 2];
            }
            if (!isfinite(ux[0]) || !isfinite(uy[0]) || !isfinite(ux[1]) || !isfinite(uy[1]) ||
                !isfinite(ux[2]) || !isfinite(uy[2]))
                continue;
            /* Folded sheets (negative UV orientation) must not contribute
             * cells or corner lifts. */
            if (fq_cross2(ux[1] - ux[0], uy[1] - uy[0], ux[2] - ux[0], uy[2] - uy[0]) <= 0.0f)
                continue;
            lo0 = fminf(ux[0], fminf(ux[1], ux[2]));
            hi0 = fmaxf(ux[0], fmaxf(ux[1], ux[2]));
            lo1 = fminf(uy[0], fminf(uy[1], uy[2]));
            hi1 = fmaxf(uy[0], fmaxf(uy[1], uy[2]));
            /* Bound a single degenerate triangle's cell range. */
            if ((hi0 - lo0) > 1e5f || (hi1 - lo1) > 1e5f) continue;
            for (ci = (int32_t)floorf(lo0); (float)ci < hi0; ++ci)
                for (cj = (int32_t)floorf(lo1); (float)cj < hi1; ++cj) {
                    float w[3], cx = ci + 0.5f, cy = cj + 0.5f;
                    int created = 0, k;
                    size_t slot;
                    if (fq_bary(cx, cy, ux[0], uy[0], ux[1], uy[1], ux[2], uy[2], w) < 0.0f)
                        continue;
                    slot = fq_map_slot(&cells, fq_key(ci, cj), &created);
                    if (slot == SIZE_MAX) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                    if (cells.count > max_cells) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                    if (!created) continue;
                    for (k = 0; k < 4; ++k) {
                        int32_t gi = ci + (k == 1 || k == 2), gj = cj + (k >= 2);
                        int created2 = 0;
                        float gw[3], gs;
                        size_t s2 = fq_map_slot(&corners, fq_key(gi, gj), &created2);
                        if (s2 == SIZE_MAX) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                        gs = fq_bary((float)gi, (float)gj, ux[0], uy[0], ux[1], uy[1], ux[2], uy[2], gw);
                        if (created2 || gs > corners.score[s2]) {
                            corners.tri[s2] = (uint32_t)f;
                            corners.score[s2] = gs;
                            if (pass5 == 1 && corners.fold) corners.fold[s2] = 1;
                        }
                    }
                }
        }
        }
    }

    /* Lift grid corners to 3D with the best covering triangle. */
    overts = (geomlib_vec3 *)malloc((corners.count ? corners.count : 1) * sizeof(geomlib_vec3));
    oquads = (uint32_t *)malloc((cells.count ? cells.count : 1) * 4 * sizeof(uint32_t));
    if (!overts || !oquads) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t slot;
        for (slot = 0; slot < corners.cap; ++slot) {
            uint32_t t;
            float gw[3];
            const uint32_t *fv;
            if (!corners.used[slot]) continue;
            corners.val[slot] = UINT32_MAX;
            t = corners.tri[slot];
            fv = &cut.indices[3 * t];
            {
                float lux[3], luy[3];
                int cc6;
                if (corners.fold && corners.fold[slot] && foldpair5 && foldpair5[t] >= 0 && pairs5g && ptx5g && pty5g) {
                    int fe = foldpair5[t];
                    int kk = ((pairs5g[fe].k % 4) + 4) % 4;
                    int invk = (4 - kk) & 3;
                    for (cc6 = 0; cc6 < 3; ++cc6) {
                        uint32_t vi = fv[cc6];
                        double qx = u[vi] - (double)ptx5g[fe];
                        double qy = v[vi] - (double)pty5g[fe];
                        double tx2, ty2;
                        switch (invk) {
                            case 0: tx2 = qx; ty2 = qy; break;
                            case 1: tx2 = -qy; ty2 = qx; break;
                            case 2: tx2 = -qx; ty2 = -qy; break;
                            default: tx2 = qy; ty2 = -qx; break;
                        }
                        lux[cc6] = (float)tx2; luy[cc6] = (float)ty2;
                    }
                } else {
                    for (cc6 = 0; cc6 < 3; ++cc6) {
                        lux[cc6] = triu[3 * t + (size_t)cc6];
                        luy[cc6] = triv[3 * t + (size_t)cc6];
                    }
                }
                fq_bary((float)fq_key_i(corners.keys[slot]), (float)fq_key_j(corners.keys[slot]),
                        lux[0], luy[0], lux[1], luy[1], lux[2], luy[2], gw);
            }
            gw[0] = fmaxf(gw[0], 0.0f);
            gw[1] = fmaxf(gw[1], 0.0f);
            gw[2] = fmaxf(gw[2], 0.0f);
            {
                float sw = gw[0] + gw[1] + gw[2];
                if (sw <= 1e-20f) { gw[0] = 1.0f; gw[1] = gw[2] = 0.0f; sw = 1.0f; }
                gw[0] /= sw; gw[1] /= sw; gw[2] /= sw;
            }
            overts[nverts] = geomlib_vec3_add(
                geomlib_vec3_add(geomlib_vec3_mul(cut.vertices[fv[0]], gw[0]),
                                 geomlib_vec3_mul(cut.vertices[fv[1]], gw[1])),
                geomlib_vec3_mul(cut.vertices[fv[2]], gw[2]));
            corners.val[slot] = (uint32_t)nverts;
            ++nverts;
        }
    }
    /* P5 exact unit-cell pullback on the doubled quad UV grid (gated by
     * FQ_QEX on the hard-seam path). Emits the closed manifold quad complex
     * directly. */
    if (gate_qex && pairs_pb && np_pb > 0) {
        geomlib_vec3 *pbv = NULL;
        uint32_t *pbq = NULL;
        size_t pbv_n = 0, pbq_n = 0;
        if (fq_pb_extract(&cut, u, v, pairs_pb, np_pb, chi0,
                          &pbv, &pbv_n, &pbq, &pbq_n) == GEOMLIB_MESH_SUCCESS) {
            free(overts);
            overts = pbv;
            free(oquads);
            oquads = pbq;
            nverts = pbv_n;
            nquads = pbq_n;
            qex_done = 1;
            pb_done = 1;
        } else if (getenv("FQ_DEBUG")) {
            fprintf(stderr, "fq: PB rejected\n");
        }
    }

    if (gate_p5 && chi0 == -2 && !pb_done) {
        if (passes) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        if (retry && p->project_to_surface) *retry = 1;
    }

    /* Legacy QEx tracer fallback is retired; the gated P5 path emits only
     * the exact unit-cell pullback and the default path is untouched. */

    /* Emit one quad per covered cell whose four corners exist. */
    if (!qex_done) {
        size_t slot, drop_empty = 0, drop_big = 0;
        float big_factor = 5.0f;
        for (slot = 0; slot < cells.cap; ++slot) {
            int32_t i0, j0;
            uint32_t vid[4];
            int k, ok = 1;
            if (!cells.used[slot]) continue;
            i0 = fq_key_i(cells.keys[slot]);
            j0 = fq_key_j(cells.keys[slot]);
            for (k = 0; k < 4; ++k) {
                int32_t gi = i0 + (k == 1 || k == 2), gj = j0 + (k >= 2);
                size_t rs = fq_map_find(&corners, fq_key(gi, gj));
                if (rs == SIZE_MAX) { ok = 0; break; }
                if (seam_welded) {
                    size_t cs2 = fq_map_find(&ccon, ckeys5[rs]);
                    if (cs2 == SIZE_MAX) { ok = 0; break; }
                    vid[k] = ccon.val[cs2];
                } else {
                    if (corners.val[rs] == UINT32_MAX) { ok = 0; break; }
                    vid[k] = corners.val[rs];
                }
            }
            if (!ok) { ++drop_empty; continue; }
            {
                /* Reject quads spanning different UV sheets: a valid cell has
                 * all four 3D edges near the target size. */
                int kk, big = 0;
                for (kk = 0; kk < 4; ++kk) {
                    geomlib_vec3 a = overts[vid[kk]];
                    geomlib_vec3 b = overts[vid[(kk + 1) & 3]];
                    if (geomlib_vec3_length(geomlib_vec3_sub(a, b)) > big_factor * quad) big = 1;
                }
                if (big) { ++drop_big; continue; }
            }
            for (k = 0; k < 4; ++k) oquads[nquads * 4 + k] = vid[k];
            ++nquads;
        }
        if (seam_welded && nquads > 1) {
            fq_quadent *qe = (fq_quadent *)malloc(nquads * sizeof(fq_quadent));
            uint32_t *tmpq = (uint32_t *)malloc(4 * nquads * sizeof(uint32_t));
            if (qe && tmpq) {
                size_t zq2, zn = 0;
                memcpy(tmpq, oquads, 4 * nquads * sizeof(uint32_t));
                for (zq2 = 0; zq2 < nquads; ++zq2) {
                    uint32_t vv[4];
                    int a2, b2;
                    for (a2 = 0; a2 < 4; ++a2) vv[a2] = tmpq[4 * zq2 + (size_t)a2];
                    for (a2 = 0; a2 < 4; ++a2)
                        for (b2 = a2 + 1; b2 < 4; ++b2)
                            if (vv[b2] < vv[a2]) { uint32_t tt = vv[a2]; vv[a2] = vv[b2]; vv[b2] = tt; }
                    if (vv[0] == vv[1] || vv[1] == vv[2] || vv[2] == vv[3]) continue;
                    memcpy(qe[zn].v, vv, sizeof(vv));
                    qe[zn].q = (uint32_t)zq2;
                    ++zn;
                }
                qsort(qe, zn, sizeof(fq_quadent), fq_quadent_cmp);
                {
                    size_t read2 = 0, write2 = 0;
                    while (read2 < zn) {
                        size_t read3 = read2 + 1;
                        while (read3 < zn && memcmp(qe[read3].v, qe[read2].v, sizeof(qe[read2].v)) == 0) ++read3;
                        memcpy(&oquads[4 * write2], &tmpq[4 * (size_t)qe[read2].q], 4 * sizeof(uint32_t));
                        ++write2;
                        read2 = read3;
                    }
                    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: seam dedup quads %zu -> %zu\n", nquads, write2);
                    nquads = write2;
                }
            }
            free(qe); free(tmpq);
        }
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: emit quads=%zu drop(no corners)=%zu drop(big edge>%g)=%zu loops=%zu\n",
                    nquads, drop_empty, big_factor * quad, drop_big,
                    fq_debug_loops(oquads, nquads, nverts));
    }

    /* Keep only the significant components: isolated 1-2 quad sheets are
     * extraction noise (they overlap the main patch) and inflate the Euler
     * characteristic. Vertices left unreferenced are removed, so the reported
     * topology describes the actual quad set. */
    if (!pb_done && nquads > 1 && nverts > 0) {
        fq_qkey *qk = (fq_qkey *)malloc(4 * nquads * sizeof(fq_qkey));
        uint32_t *qf = (uint32_t *)malloc(nquads * sizeof(uint32_t));
        if (qk && qf) {
            size_t nk = 0, zq, zi, zqq = 0, zv = 0, zlargest = 0;
            uint32_t *used = (uint32_t *)calloc(nverts ? nverts : 1, sizeof(uint32_t));
            uint32_t *rmap = (uint32_t *)malloc(nverts * sizeof(uint32_t));
            uint8_t *qbound = (uint8_t *)calloc(nquads, 1);
            if (used && rmap) {
                size_t ncomp = 0, drop_small = 0, drop_bowtie = 0;
                size_t loops_raw = getenv("FQ_DEBUG")
                                       ? fq_debug_loops(oquads, nquads, nverts)
                                       : 0;
                for (zq = 0; zq < nquads; ++zq)
                    for (zi = 0; zi < 4; ++zi) {
                        uint32_t a = oquads[4 * zq + zi], b = oquads[4 * zq + (zi + 1) % 4];
                        qk[nk].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                        qk[nk].quad = (uint32_t)zq;
                        ++nk;
                    }
                qsort(qk, nk, sizeof(fq_qkey), fq_qkey_cmp);
                /* Mark quads that touch the boundary of the emitted set: an
                 * edge with a single incident quad is a patch boundary edge. */
                if (qbound) {
                    for (zq = 0; zq < nk;) {
                        size_t j = zq + 1;
                        while (j < nk && qk[j].key == qk[zq].key) ++j;
                        if (j - zq == 1) qbound[qk[zq].quad] = 1;
                        zq = j;
                    }
                }
                for (zq = 0; zq < nquads; ++zq) qf[zq] = (uint32_t)zq;
                for (zq = 1; zq < nk; ++zq)
                    if (qk[zq].key == qk[zq - 1].key) {
                        uint32_t r1 = qk[zq].quad, r2 = qk[zq - 1].quad;
                        while (qf[r1] != r1) r1 = qf[r1];
                        while (qf[r2] != r2) r2 = qf[r2];
                        if (r1 != r2) qf[r1] = r2;
                    }
                {
                    uint32_t *sz = (uint32_t *)calloc(nquads, sizeof(uint32_t));
                    if (sz) {
                        for (zq = 0; zq < nquads; ++zq) {
                            uint32_t r = (uint32_t)zq;
                            while (qf[r] != r) r = qf[r];
                            sz[r]++;
                        }
                        for (zq = 0; zq < nquads; ++zq)
                            if (sz[zq] > zlargest) zlargest = sz[zq];
                        for (zq = 0; zq < nquads; ++zq) {
                            uint32_t r = (uint32_t)zq;
                            geomlib_vec3 c0, c1, c2, c3, n1, n2, navg;
                            while (qf[r] != r) r = qf[r];
                            if ((size_t)sz[r] * 4 < zlargest) { ++drop_small; continue; }
                            c0 = overts[oquads[4 * zq + 0]];
                            c1 = overts[oquads[4 * zq + 1]];
                            c2 = overts[oquads[4 * zq + 2]];
                            c3 = overts[oquads[4 * zq + 3]];
                            n1 = geomlib_vec3_cross(geomlib_vec3_sub(c1, c0), geomlib_vec3_sub(c2, c0));
                            n2 = geomlib_vec3_cross(geomlib_vec3_sub(c2, c0), geomlib_vec3_sub(c3, c0));
                            navg = geomlib_vec3_add(n1, n2);
                            /* Bow-tie cells are topologically valid, but an
                             * interior one must be kept: dropping it punches a
                             * hole (measured: 11 interior drops take the 64x32
                             * sphere from 1 boundary loop to 8). Boundary
                             * bow-ties are dropped instead, so the degenerate
                             * quad does not reach the output. */
                            if (!qex_done && (qbound && qbound[zq]) &&
                                (geomlib_vec3_dot(n1, navg) <= 0.0 ||
                                 geomlib_vec3_dot(n2, navg) <= 0.0 ||
                                 geomlib_vec3_length(navg) < 1e-6 * (double)quad * (double)quad)) {
                                ++drop_bowtie;
                                continue;
                            }
                            for (zi = 0; zi < 4; ++zi) oquads[4 * zqq + zi] = oquads[4 * zq + zi];
                            ++zqq;
                        }
                        for (zq = 0; zq < nquads; ++zq)
                            if (sz[zq] > 0) ++ncomp;
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: cleanup components=%zu largest=%zu drop(small)=%zu "
                                    "drop(bowtie)=%zu kept=%zu loops %zu -> %zu\n",
                                    ncomp, zlargest, drop_small, drop_bowtie, zqq,
                                    loops_raw,
                                    fq_debug_loops(oquads, zqq, nverts));
                        free(sz);
                    }
                }
                for (zq = 0; zq < 4 * zqq; ++zq) used[oquads[zq]] = 1;
                for (zq = 0; zq < nverts; ++zq)
                    if (used[zq]) {
                        rmap[zq] = (uint32_t)zv;
                        overts[zv] = overts[zq];
                        ++zv;
                    }
                for (zq = 0; zq < 4 * zqq; ++zq) oquads[zq] = rmap[oquads[zq]];
                nquads = zqq;
                nverts = zv;
            }
            free(used);
            free(rmap);
            free(qbound);
        }
        free(qk);
        free(qf);
    }
    output->vertices = overts;
    output->vertex_count = nverts;
    output->quads = oquads;
    output->quad_count = nquads;
    output->triangles = NULL;
    output->triangle_count = 0;
    overts = NULL;
    oquads = NULL;
    if (getenv("FQ_DEBUG")) {
        double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
        for (i = 0; i < V; ++i) {
            lo[0] = fmin(lo[0], u[i]); hi[0] = fmax(hi[0], u[i]);
            lo[1] = fmin(lo[1], v[i]); hi[1] = fmax(hi[1], v[i]);
        }
        double area_signed = 0.0, area_abs = 0.0;
        size_t flips = 0;
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            double a = 0.5 * ((u[i1] - u[i0]) * (v[i2] - v[i0]) - (u[i2] - u[i0]) * (v[i1] - v[i0]));
            area_signed += a;
            area_abs += fabs(a);
            if (a < 0) ++flips;
        }
        fprintf(stderr, "fq: V=%zu T=%zu quad=%.4f uv=[%.3f,%.3f]x[%.3f,%.3f] area=%+.2f |area|=%.2f flips=%zu/%zu cells=%zu quads=%zu\n",
                V, cut.triangle_count, quad, lo[0], hi[0], lo[1], hi[1], area_signed, area_abs, flips,
                cut.triangle_count, cells.count, nquads);
    }
    if (nquads == 0) rc = GEOMLIB_MESH_ERROR_INVALID;

    /* Post-process like the pairing path: project onto the surface and relax
     * with the seam boundary locked. */
    if (rc == GEOMLIB_MESH_SUCCESS &&
        (p->project_to_surface || p->smoothing_iterations > 0 || p->planarize_iterations > 0)) {
        geomlib_accel *acc = geomlib_accel_create(input, GEOMLIB_ACCEL_BUILTIN);
        uint8_t *locked = (uint8_t *)calloc(nverts ? nverts : 1, 1);
        qm_corner *cs = (qm_corner *)malloc((nquads * 4 + 1) * sizeof(qm_corner));
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: post acc=%d locked=%d\\n", acc != NULL, locked != NULL);
        if (locked && cs && acc) {
            size_t e, k;
            for (e = 0; e < nquads; ++e)
                for (k = 0; k < 4; ++k) {
                    uint32_t a = output->quads[4 * e + k], b = output->quads[4 * e + (k + 1) % 4];
                    cs[4 * e + k].a = a < b ? a : b;
                    cs[4 * e + k].b = a < b ? b : a;
                    cs[4 * e + k].face = 0;
                }
            qm_sort_corners(cs, nquads * 4);
            for (e = 0; e < nquads * 4;) {
                size_t j = e + 1;
                while (j < nquads * 4 && cs[j].a == cs[e].a && cs[j].b == cs[e].b) ++j;
                if (j - e == 1) { locked[cs[e].a] = 1; locked[cs[e].b] = 1; }
                e = j;
            }
        }
        if (passes && !acc) rc = GEOMLIB_MESH_ERROR_MEMORY;
        if (acc) {
            for (i = 0; i < nverts; ++i) qm_project_vertex(&output->vertices[i], acc);
            if (locked) qm_relax(output, locked, p->smoothing_iterations, p->planarize_iterations, acc);
            /* P5 pullback output benefits from a longer relaxation on curved
             * surfaces, but oversmoothing can hurt genus-2 singular rows.
             * Try 24 total smoothing iterations and keep it only when both
             * the minimum and mean scaled Jacobian improve. */
            if (pb_done && gate_qex && gate_cone_cut && gate_hard_seam &&
                locked && nverts > 0 && p->smoothing_iterations >= 0 &&
                p->smoothing_iterations < 24) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                geomlib_vec3 *bestv = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                if (saved && bestv &&
                    geomlib_quadmesh_compute_stats(output, &before) ==
                        GEOMLIB_MESH_SUCCESS) {
                    int total_relax = 24 - p->smoothing_iterations;
                    int done = 0, have_best = 0, accepted = 0;
                    double best_score = 0.0, best_min = 0.0, best_mean = 0.0;
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (nquads <= 512) {
                        /* Keep the original full relaxation schedule for small
                         * fixtures where quality is sensitive to exact iterate. */
                        qm_relax(output, locked, total_relax,
                                 p->planarize_iterations, acc);
                        if (geomlib_quadmesh_compute_stats(output, &after) ==
                                GEOMLIB_MESH_SUCCESS &&
                            after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                            after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                            (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                             after.mean_scaled_jacobian > before.mean_scaled_jacobian))
                            accepted = 1;
                    } else {
                        /* Chunked relaxation with early stopping: smooth a few
                         * iterations at a time and keep the best state that
                         * improves on the pre-relax result. Avoids spending 20+
                         * full BVH projection passes when the map has plateaued
                         * or starts to oversmooth. */
                        while (done < total_relax) {
                            int chunk = total_relax - done;
                            geomlib_quadmesh_stats mid = {0};
                            double score;
                            if (chunk > 4) chunk = 4;
                            qm_relax(output, locked, chunk, 0, acc);
                            done += chunk;
                            if (geomlib_quadmesh_compute_stats(output, &mid) !=
                                    GEOMLIB_MESH_SUCCESS)
                                break;
                            if (!(mid.min_scaled_jacobian >= before.min_scaled_jacobian &&
                                  mid.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                                  (mid.min_scaled_jacobian > before.min_scaled_jacobian ||
                                   mid.mean_scaled_jacobian > before.mean_scaled_jacobian)))
                                break;
                            score = (double)mid.min_scaled_jacobian +
                                    (double)mid.mean_scaled_jacobian;
                            if (!have_best || score > best_score + 1e-9) {
                                have_best = 1;
                                best_score = score;
                                best_min = mid.min_scaled_jacobian;
                                best_mean = mid.mean_scaled_jacobian;
                                memcpy(bestv, output->vertices, nverts * sizeof(geomlib_vec3));
                            } else {
                                break;
                            }
                        }
                        if (have_best) {
                            memcpy(output->vertices, bestv, nverts * sizeof(geomlib_vec3));
                            if (p->planarize_iterations > 0)
                                qm_relax(output, locked, 0, p->planarize_iterations, acc);
                            if (geomlib_quadmesh_compute_stats(output, &after) ==
                                    GEOMLIB_MESH_SUCCESS &&
                                after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                                after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                                (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                                 after.mean_scaled_jacobian > before.mean_scaled_jacobian)) {
                                accepted = 1;
                            } else {
                                memcpy(output->vertices, bestv, nverts * sizeof(geomlib_vec3));
                                after.min_scaled_jacobian = best_min;
                                after.mean_scaled_jacobian = best_mean;
                                accepted = 1;
                            }
                        }
                    }
                    if (accepted) {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: P5 relax kept jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                    } else {
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
                    }
                }
                free(saved);
                free(bestv);
            }
            /* Shape-targeted P5 polish: raise the mean scaled Jacobian
             * (per-quad min triangle shape measure) with surface projection.
             * Keep only when both min and mean scaled Jacobian improve. */
            if ((pb_done || gate_open_p5) && gate_flags_all && acc &&
                nquads > 0 && nverts > 0) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                int siters = nquads <= 256 ? 60 : (nquads <= 1024 ? 20 : 8);
                if (saved && geomlib_quadmesh_compute_stats(output, &before) ==
                                 GEOMLIB_MESH_SUCCESS) {
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (fq_p5_shape_optimize(output, acc, siters, 0) &&
                        geomlib_quadmesh_compute_stats(output, &after) ==
                            GEOMLIB_MESH_SUCCESS &&
                        after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                        after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                        (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                         after.mean_scaled_jacobian > before.mean_scaled_jacobian)) {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: P5 shape kept jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                    } else {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr, "fq: P5 shape rejected jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
                    }
                }
                free(saved);
            }
            /* P5 min-shape repair: focus on the worst quads so a few
             * near-degenerate cells do not fail the min-Jacobian gate. */
            if ((pb_done || gate_open_p5) && gate_flags_all && acc &&
                nquads > 0 && nverts > 0) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                int siters = 60;
                if (saved && geomlib_quadmesh_compute_stats(output, &before) ==
                                 GEOMLIB_MESH_SUCCESS &&
                    before.min_scaled_jacobian < 0.2f) {
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (fq_p5_shape_optimize(output, acc, siters, 1) &&
                        geomlib_quadmesh_compute_stats(output, &after) ==
                            GEOMLIB_MESH_SUCCESS &&
                        after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                        after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                        (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                         after.mean_scaled_jacobian > before.mean_scaled_jacobian)) {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: P5 min-shape kept jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                    } else {
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
                    }
                }
                free(saved);
            }
            geomlib_accel_free(acc);
        }
        free(locked);
        free(cs);
    }

    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats vst;
        int vrc = geomlib_quadmesh_validate(output, &vst);
        if (vrc != GEOMLIB_MESH_SUCCESS) {
            if (getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: output validation failed rc=%d; %s\n", vrc,
                        p->field_p5 && !passes ? "retrying without P5" : "rejecting");
            geomlib_quadmesh_free(output);
            if (p->field_p5 && !passes) {
                geomlib_quadremesh_params fb = *p;
                fb.field_p5 = 0;
                rc = geomlib_quadrangulate_field(input, &fb, output);
                goto done;
            }
            rc = vrc == GEOMLIB_MESH_ERROR_DEGENERATE
                     ? GEOMLIB_MESH_ERROR_DEGENERATE
                     : GEOMLIB_MESH_ERROR_INVALID;
        }
    }

done:
    free(cones);
    fq_map_free(&cells);
    fq_map_free(&corners);
    fq_map_free(&ccells);
    fq_map_free(&ccon);
    free(triu);
    free(triv);
    free(ckeys5);
    free(foldpair5);
    free(ptx5g);
    free(pty5g);
    free(pairs5g);
    free(pairs_pb);
    free(overts);
    free(oquads);
    free(seams);
    free(orig);
    free(pen_u);
    free(pen_v);
    free(rows);
    free(cols);
    free(vals);
    free(ioff);
    free(bu);
    free(bv);
    free(u);
    free(v);
    geomlib_spmat_free(&L);
    geomlib_spmat_free(&Lred);
    geomlib_orientation_field_free(&field);
    geomlib_trimesh_free(&cut);
    geomlib_trimesh_free(&work);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(output);
    return rc;
}

/* A different intrinsic metric can avoid the extra winding introduced by
 * rounding seam periods. Only the working copy is regularized. Projection
 * and all quality comparisons still use the original surface. */
int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output)
{
    int retry = 0, attempt;
    int rc = fq_field_attempt(input, params, output, 0, 0, &retry);
    geomlib_quadmesh pair = {0};
    geomlib_quadmesh_stats ref;
    geomlib_quadremesh_params defaults;
    if (!retry || rc != GEOMLIB_MESH_SUCCESS) return rc;

    defaults = geomlib_quadremesh_params_default();
    defaults.max_memory_bytes = params->max_memory_bytes;
    if (geomlib_remesh_to_quads(input, &defaults, &pair) != GEOMLIB_MESH_SUCCESS ||
        geomlib_quadmesh_validate(&pair, &ref) != GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_free(&pair);
        return rc;
    }
    geomlib_quadmesh_free(&pair);
    /* If both metrics fail, use the two-pass metric with MIQ cones
     * restricted to interior vertices of valence four through six. */
    for (attempt = 0; attempt < 3; ++attempt) {
        int interior = attempt == 2;
        int passes = attempt == 1 ? 3 : 2;
        geomlib_quadmesh candidate = {0};
        geomlib_quadmesh_stats st = {0};
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: retry metric passes=%d interior=%d\n", passes, interior);
        if (fq_field_attempt(input, params, &candidate, passes, interior, NULL) ==
                GEOMLIB_MESH_SUCCESS &&
            geomlib_quadmesh_validate(&candidate, &st) == GEOMLIB_MESH_SUCCESS &&
            st.is_manifold && st.is_oriented && !st.boundary_edges &&
            !candidate.triangle_count && st.euler_characteristic == -2 &&
            st.irregular_vertices == 8 && st.valence_histogram[5] == 8 &&
            st.min_scaled_jacobian > 0.2f &&
            st.mean_scaled_jacobian >= ref.mean_scaled_jacobian) {
            geomlib_quadmesh_free(output);
            *output = candidate;
            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: retry accepted\n");
            break;
        }
        geomlib_quadmesh_free(&candidate);
    }
    return rc;
}
