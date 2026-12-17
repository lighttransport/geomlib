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

static int fq_diredge_cmp(const void *pa, const void *pb)
{
    const fq_diredge *x = (const fq_diredge *)pa;
    const fq_diredge *y = (const fq_diredge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return 0;
}

static int fq_build_diredges(const geomlib_trimesh *m, fq_diredge **out, size_t *n)
{
    size_t nc = m->triangle_count * 3, i;
    fq_diredge *de = (fq_diredge *)malloc((nc ? nc : 1) * sizeof(fq_diredge));
    if (!de) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < nc; ++i) {
        de[i].a = m->indices[i];
        de[i].b = m->indices[(i / 3) * 3 + ((i + 1) % 3)];
        de[i].corner = (uint32_t)i;
    }
    qsort(de, nc, sizeof(fq_diredge), fq_diredge_cmp);
    *out = de;
    *n = nc;
    return GEOMLIB_MESH_SUCCESS;
}

static const fq_diredge *fq_find_diredge(const fq_diredge *de, size_t n, uint32_t a, uint32_t b)
{
    fq_diredge key;
    key.a = a; key.b = b; key.corner = 0;
    return (const fq_diredge *)bsearch(&key, de, n, sizeof(fq_diredge), fq_diredge_cmp);
}

/* Ordered one-ring of v (neighbour vertices, cyclic if the fan is closed).
 * Returns the count written, or 0 if the vertex has no corners. */
static size_t fq_ring(const geomlib_trimesh *m, const fq_diredge *de, size_t nde,
                      uint32_t v, uint32_t *ring, size_t cap)
{
    uint32_t start = UINT32_MAX, cur;
    size_t n = 0;
    size_t i;
    for (i = 0; i < nde; ++i)
        if (de[i].a == v) { start = de[i].corner; break; }
    if (start == UINT32_MAX) return 0;
    cur = start;
    do {
        uint32_t f = cur / 3, k = cur % 3;
        uint32_t nxt = m->indices[3 * f + (k + 1) % 3];
        const fq_diredge *t;
        if (n < cap) ring[n] = nxt;
        ++n;
        t = fq_find_diredge(de, nde, nxt, v);
        if (!t) break;                       /* boundary: fan is a path */
        /* In the adjacent face the half-edge is (nxt, v), so v is the next corner. */
        cur = (t->corner / 3) * 3 + (t->corner % 3 + 1) % 3;
    } while (cur != start && n <= cap);
    return n < cap ? n : cap;
}

/* Quarter index of the 4-RoSy field at every vertex (0 = regular). The
 * winding of the field around the ordered ring, measured after transporting
 * each neighbour's direction into v's frame, is 4 * index. */
static int fq_singular_vertices(const geomlib_trimesh *m,
                                const geomlib_orientation_field *field,
                                int32_t **quart_out)
{
    size_t V = m->vertex_count, v, i;
    fq_diredge *de = NULL;
    size_t nde = 0;
    enum { RING_CAP = 64 };
    uint32_t *ring = NULL;
    uint32_t *from = NULL, *to = NULL;
    float *ta = NULL;
    int32_t *quart = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (field->count != V) return GEOMLIB_MESH_ERROR_INVALID;
    ring = (uint32_t *)malloc(RING_CAP * sizeof(uint32_t));
    from = (uint32_t *)malloc(RING_CAP * sizeof(uint32_t));
    to = (uint32_t *)malloc(RING_CAP * sizeof(uint32_t));
    ta = (float *)malloc(RING_CAP * sizeof(float));
    quart = (int32_t *)calloc(V ? V : 1, sizeof(int32_t));
    if (!ring || !from || !to || !ta || !quart) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    rc = fq_build_diredges(m, &de, &nde);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (v = 0; v < V; ++v) {
        size_t n = fq_ring(m, de, nde, (uint32_t)v, ring, RING_CAP), k;
        double sum = 0.0;
        if (n < 3) continue;
        /* Transport every ring neighbour's frame into v's frame once. */
        for (k = 0; k < n; ++k) { from[k] = (uint32_t)v; to[k] = ring[k]; }
        if (geomlib_transport_angles(m, from, to, n, ta) != GEOMLIB_MESH_SUCCESS) continue;
        for (k = 0; k < n; ++k) {
            uint32_t a = ring[k], b = ring[(k + 1) % n];
            /* Field angles in each vertex's own frame, transported into v's. */
            float tha = atan2f(geomlib_vec3_dot(field->directions[a], field->frame_y[a]),
                               geomlib_vec3_dot(field->directions[a], field->frame_x[a])) + ta[k];
            float thb = atan2f(geomlib_vec3_dot(field->directions[b], field->frame_y[b]),
                               geomlib_vec3_dot(field->directions[b], field->frame_x[b])) + ta[(k + 1) % n];
            float d = 4.0f * (thb - tha);
            d -= floorf(d / (2.0f * (float)M_PI) + 0.5f) * 2.0f * (float)M_PI;
            sum += (double)d;
        }
        quart[v] = (int32_t)lround(sum / (2.0 * M_PI));
    }

done:
    free(de);
    free(ring);
    free(from);
    free(to);
    free(ta);
    if (rc != GEOMLIB_MESH_SUCCESS) free(quart);
    else *quart_out = quart;
    (void)i;
    return rc;
}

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
    if (getenv("FQ_RAWINDEX"))
        rc = fq_singular_vertices(m, field, &quart);
    else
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

static int fq_build_seam_pairs(const geomlib_trimesh *cut,
                               const uint32_t *orig_v,
                               const uint32_t *seam_edges,
                               size_t seam_count,
                               const int32_t *jumps,
                               fq_seam_pair **out_pairs,
                               size_t *out_n)
{
    /* Collect boundary directed half-edges of cut mesh. */
    size_t F = cut->triangle_count;
    size_t maxhe = 3 * F;
    uint32_t *ha = NULL, *hb = NULL;
    uint8_t *used = NULL;
    size_t nhe = 0, i, m, np = 0;
    fq_seam_pair *pairs = NULL;
    /* Build directed half-edge list from faces. */
    typedef struct { uint32_t a,b; uint32_t idx; } he;
    he *all = (he*)malloc((maxhe ? maxhe : 1) * sizeof(he));
    if (!all) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < F; ++i) {
        uint32_t v0 = cut->indices[3*i], v1 = cut->indices[3*i+1], v2 = cut->indices[3*i+2];
        all[3*i+0].a=v0; all[3*i+0].b=v1; all[3*i+0].idx=(uint32_t)(3*i+0);
        all[3*i+1].a=v1; all[3*i+1].b=v2; all[3*i+1].idx=(uint32_t)(3*i+1);
        all[3*i+2].a=v2; all[3*i+2].b=v0; all[3*i+2].idx=(uint32_t)(3*i+2);
    }
    /* mark boundary half-edges: those whose opposite does not exist */
    /* sort by (a,b) */
    /* build lookup by key */
    /* simpler: for each half-edge, see if opposite exists */
    /* use hash-like sort */
    /* create arrays for opposite search */
    {
        he *sorted = (he*)malloc((maxhe ? maxhe : 1) * sizeof(he));
        if (!sorted) { free(all); return GEOMLIB_MESH_ERROR_MEMORY; }
        memcpy(sorted, all, maxhe * sizeof(he));
        /* sort by (a,b) */
        /* insertion-like qsort via comparator */
        /* we'll just do O(n log n) with qsort */
        /* need comparator */
        /* but can't define nested function in C; use global-like approach not possible.
           Instead do a simple manual sort. */
        /* Use qsort with a static-less pattern: we'll use a trampoline via global is bad.
           Easier: just linear scan for boundary (meshes are small). */
        free(sorted);
    }
    /* Linear scan: find boundary half-edges (no opposite) */
    ha = (uint32_t*)malloc((maxhe?maxhe:1)*sizeof(uint32_t));
    hb = (uint32_t*)malloc((maxhe?maxhe:1)*sizeof(uint32_t));
    used = (uint8_t*)calloc(maxhe?maxhe:1, 1);
    if (!ha || !hb || !used) { free(all); free(ha); free(hb); free(used); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (i = 0; i < maxhe; ++i) {
        size_t j; int found = 0;
        for (j = 0; j < maxhe; ++j) {
            if (all[j].a == all[i].b && all[j].b == all[i].a) { found = 1; break; }
        }
        if (!found) { ha[nhe] = all[i].a; hb[nhe] = all[i].b; ++nhe; }
    }
    pairs = (fq_seam_pair*)malloc((seam_count ? seam_count : 1) * sizeof(fq_seam_pair));
    if (!pairs) { free(all); free(ha); free(hb); free(used); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (m = 0; m < seam_count; ++m) {
        uint32_t oa = seam_edges[2*m], ob = seam_edges[2*m+1];
        /* find boundary half-edge with orig (oa,ob) */
        size_t p1 = (size_t)-1, p2 = (size_t)-1;
        for (i = 0; i < nhe; ++i) {
            if (used[i]) continue;
            uint32_t ra = orig_v[ha[i]], rb = orig_v[hb[i]];
            if (ra == oa && rb == ob) { if (p1 == (size_t)-1) p1 = i; else p2 = i; }
        }
        if (p1 == (size_t)-1 || p2 == (size_t)-1) {
            /* try opposite direction */
            for (i = 0; i < nhe; ++i) {
                if (used[i]) continue;
                uint32_t ra = orig_v[ha[i]], rb = orig_v[hb[i]];
                if (ra == ob && rb == oa) { if (p1 == (size_t)-1) p1 = i; else if (p2 == (size_t)-1) p2 = i; }
            }
            if (p1 != (size_t)-1 && p2 != (size_t)-1) {
                pairs[np].a0 = ha[p1]; pairs[np].b0 = hb[p1];
                pairs[np].a1 = hb[p2]; pairs[np].b1 = ha[p2];
                pairs[np].orig_a = ob; pairs[np].orig_b = oa;
                pairs[np].k = jumps ? -jumps[m] : 0;
                used[p1]=used[p2]=1; ++np; continue;
            }
            continue;
        }
        pairs[np].a0 = ha[p1]; pairs[np].b0 = hb[p1];
        /* side 1 is the opposite direction */
        /* find opposite */
        p2 = (size_t)-1;
        for (i = 0; i < nhe; ++i) {
            if (used[i] || i == p1) continue;
            uint32_t ra = orig_v[ha[i]], rb = orig_v[hb[i]];
            if (ra == ob && rb == oa) { p2 = i; break; }
        }
        if (p2 == (size_t)-1) continue;
        pairs[np].a1 = hb[p2]; pairs[np].b1 = ha[p2]; /* corresponds to a0->b0 */
        pairs[np].orig_a = oa; pairs[np].orig_b = ob;
        pairs[np].k = jumps ? jumps[m] : 0;
        used[p1]=used[p2]=1;
        ++np;
    }
    free(all); free(ha); free(hb); free(used);
    *out_pairs = pairs; *out_n = np;
    return GEOMLIB_MESH_SUCCESS;
}

/* Recompute seam rotation k from the combed field lifts on the two cut
 * boundary faces: transport side0's lifted field direction across the seam
 * edge into side1's face frame and take the quarter-turn difference to
 * side1's combed field angle. Used on the gated hard-seam path so the seam
 * rotations agree with the combed field. */
static void fq_seam_k_from_beta(const geomlib_trimesh *cut,
                                const float *beta,
                                fq_seam_pair *pairs, size_t np)
{
    size_t pi;
    for (pi = 0; pi < np; ++pi) {
        fq_seam_pair *p = &pairs[pi];
        uint32_t a0 = p->a0, b0 = p->b0, a1 = p->a1, b1 = p->b1;
        size_t t0 = SIZE_MAX, t1 = SIZE_MAX, f;
        for (f = 0; f < cut->triangle_count; ++f) {
            uint32_t u0 = cut->indices[3*f], u1 = cut->indices[3*f+1], u2 = cut->indices[3*f+2];
            if ((u0==a0&&u1==b0)||(u1==a0&&u2==b0)||(u2==a0&&u0==b0)) t0=f;
            if ((u0==b1&&u1==a1)||(u1==b1&&u2==a1)||(u2==b1&&u0==a1)) t1=f;
        }
        if (t0==SIZE_MAX || t1==SIZE_MAX) continue;
        {
            uint32_t i0=cut->indices[3*t0], i1=cut->indices[3*t0+1], i2=cut->indices[3*t0+2];
            uint32_t j0=cut->indices[3*t1], j1=cut->indices[3*t1+1], j2=cut->indices[3*t1+2];
            geomlib_vec3 p00=cut->vertices[i0], p01=cut->vertices[i1], p02=cut->vertices[i2];
            geomlib_vec3 q00=cut->vertices[j0], q01=cut->vertices[j1], q02=cut->vertices[j2];
            geomlib_vec3 n0=geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(p01,p00),geomlib_vec3_sub(p02,p00)));
            geomlib_vec3 n1=geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(q01,q00),geomlib_vec3_sub(q02,q00)));
            geomlib_vec3 e1t=geomlib_vec3_normalize(geomlib_vec3_sub(p01,p00));
            geomlib_vec3 e2t=geomlib_vec3_cross(n0,e1t);
            geomlib_vec3 e1n=geomlib_vec3_normalize(geomlib_vec3_sub(q01,q00));
            geomlib_vec3 e2n=geomlib_vec3_cross(n1,e1n);
            geomlib_vec3 axis=geomlib_vec3_normalize(geomlib_vec3_sub(cut->vertices[b0],cut->vertices[a0]));
            geomlib_vec3 d=geomlib_vec3_add(geomlib_vec3_mul(e1t,cosf(beta[t0])),geomlib_vec3_mul(e2t,sinf(beta[t0])));
            float phi=atan2f(geomlib_vec3_dot(geomlib_vec3_cross(n0,n1),axis),geomlib_vec3_dot(n0,n1));
            float ca=cosf(phi), sa=sinf(phi);
            geomlib_vec3 kxv=geomlib_vec3_cross(axis,d);
            float kdv=geomlib_vec3_dot(axis,d);
            geomlib_vec3 dt=geomlib_vec3_add(geomlib_vec3_add(geomlib_vec3_mul(d,ca),geomlib_vec3_mul(kxv,sa)),geomlib_vec3_mul(axis,kdv*(1.0f-ca)));
            dt=geomlib_vec3_sub(dt,geomlib_vec3_mul(n1,geomlib_vec3_dot(dt,n1)));
            float a0a=atan2f(geomlib_vec3_dot(dt,e2n),geomlib_vec3_dot(dt,e1n));
            float q=0.5f*(float)M_PI;
            p->k=(int32_t)floorf((beta[t1]-a0a)/q+0.5f);
        }
    }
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
static size_t fq_pair_odd_holes(uint32_t **quads_p, size_t *nquads_p,
                                geomlib_vec3 **verts_p, size_t *nverts_p)
{
    size_t nverts = *nverts_p;
    size_t removed = 0;
    int round;
    for (round = 0; round < 8; ++round) {
        size_t nq = *nquads_p, q, k, i, j;
        uint32_t *quads = *quads_p;
        fq_map em;
        size_t *qoff = NULL, *qfill = NULL, *qlist = NULL;
        uint32_t *bqa = NULL, *bqb = NULL, *bqq = NULL;
        size_t nbe = 0;
        size_t *vdeg = NULL, *voff = NULL, *vfill = NULL, *vlist = NULL;
        size_t *vloop = NULL;
        uint8_t *vseen = NULL, *qdead = NULL;
        size_t nloops = 0, odd[2] = {SIZE_MAX, SIZE_MAX}, corr_len = 0;
        int stop = 0;

        if (nq == 0) break;
        memset(&em, 0, sizeof(em));
        if (fq_map_init(&em, 4 * nq + 1, 1) != GEOMLIB_MESH_SUCCESS) break;
        /* edge use: val = count, tri = first quad, score = second quad */
        for (q = 0; q < nq; ++q)
            for (k = 0; k < 4; ++k) {
                uint32_t a = quads[4 * q + k], b = quads[4 * q + (k + 1) % 4];
                uint64_t key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                int created = 0;
                size_t sl = fq_map_slot(&em, key, &created);
                if (sl == SIZE_MAX) continue;
                if (created) { em.val[sl] = 0; em.tri[sl] = (uint32_t)q; }
                else if (em.val[sl] == 1) em.score[sl] = (float)q;
                ++em.val[sl];
            }
        /* quad adjacency through edges used exactly twice */
        qoff = (size_t *)calloc(nq + 2, sizeof(size_t));
        if (!qoff) { fq_map_free(&em); break; }
        for (i = 0; i < em.cap; ++i)
            if (em.used[i] && em.val[i] == 2) {
                qoff[em.tri[i] + 1]++;
                qoff[(size_t)em.score[i] + 1]++;
            }
        for (q = 0; q < nq; ++q) qoff[q + 1] += qoff[q];
        qlist = (size_t *)malloc((qoff[nq] ? qoff[nq] : 1) * sizeof(size_t));
        qfill = (size_t *)calloc(nq ? nq : 1, sizeof(size_t));
        if (!qlist || !qfill) { free(qoff); qoff = NULL; fq_map_free(&em); break; }
        for (i = 0; i < em.cap; ++i)
            if (em.used[i] && em.val[i] == 2) {
                size_t a = em.tri[i], b = (size_t)em.score[i];
                qlist[qoff[a] + qfill[a]++] = b;
                qlist[qoff[b] + qfill[b]++] = a;
            }
        /* boundary edges with their owning quad */
        nbe = 0;
        for (i = 0; i < em.cap; ++i) if (em.used[i] && em.val[i] == 1) ++nbe;
        bqa = (uint32_t *)malloc((nbe ? nbe : 1) * sizeof(uint32_t));
        bqb = (uint32_t *)malloc((nbe ? nbe : 1) * sizeof(uint32_t));
        bqq = (uint32_t *)malloc((nbe ? nbe : 1) * sizeof(uint32_t));
        if (!bqa || !bqb || !bqq) { stop = 1; }
        if (!stop) {
            size_t be = 0;
            for (i = 0; i < em.cap; ++i)
                if (em.used[i] && em.val[i] == 1) {
                    bqa[be] = (uint32_t)(em.keys[i] >> 32);
                    bqb[be] = (uint32_t)em.keys[i];
                    bqq[be] = em.tri[i];
                    ++be;
                }
            /* boundary vertex graph -> loops */
            vdeg = (size_t *)calloc(nverts + 1, sizeof(size_t));
            if (!vdeg) stop = 1;
            if (!stop) {
                for (i = 0; i < nbe; ++i) { vdeg[bqa[i]]++; vdeg[bqb[i]]++; }
                voff = (size_t *)calloc(nverts + 2, sizeof(size_t));
                vfill = (size_t *)calloc(nverts ? nverts : 1, sizeof(size_t));
                if (!voff || !vfill) stop = 1;
            }
            if (!stop) {
                for (i = 0; i < nverts; ++i) voff[i + 1] = voff[i] + vdeg[i];
                vlist = (size_t *)malloc((voff[nverts] ? voff[nverts] : 1) * sizeof(size_t));
                if (!vlist) stop = 1;
            }
            if (!stop) {
                for (i = 0; i < nbe; ++i) {
                    vlist[voff[bqa[i]] + vfill[bqa[i]]++] = bqb[i];
                    vlist[voff[bqb[i]] + vfill[bqb[i]]++] = bqa[i];
                }
                vloop = (size_t *)malloc((nverts ? nverts : 1) * sizeof(size_t));
                vseen = (uint8_t *)calloc(nverts ? nverts : 1, 1);
                if (!vloop || !vseen) stop = 1;
            }
            if (!stop) {
                size_t v;
                for (v = 0; v < nverts; ++v) vloop[v] = SIZE_MAX;
                for (v = 0; v < nverts; ++v) {
                    size_t stack[4096], sp = 0, comp_edges = 0;
                    if (vloop[v] != SIZE_MAX || voff[v + 1] == voff[v]) continue;
                    stack[sp++] = v;
                    vloop[v] = nloops;
                    while (sp) {
                        size_t x = stack[--sp], j2;
                        comp_edges += voff[x + 1] - voff[x];
                        for (j2 = voff[x]; j2 < voff[x + 1]; ++j2)
                            if (vloop[vlist[j2]] == SIZE_MAX) {
                                vloop[vlist[j2]] = nloops;
                                if (sp < 4096) stack[sp++] = vlist[j2];
                            }
                    }
                    comp_edges /= 2;
                    if (comp_edges & 1) {
                        if (odd[0] == SIZE_MAX) odd[0] = nloops;
                        else if (odd[1] == SIZE_MAX) odd[1] = nloops;
                    }
                    ++nloops;
                }
            }
        }
        /* BFS corridor between the two odd loops */
        if (!stop && odd[0] != SIZE_MAX && odd[1] != SIZE_MAX) {
            int *qparent = (int *)malloc(nq * sizeof(int));
            int *qqueue = (int *)malloc(nq * sizeof(int));
            if (qparent && qqueue) {
                size_t qh = 0, qt = 0, target = SIZE_MAX;
                for (q = 0; q < nq; ++q) qparent[q] = -2;
                for (i = 0; i < nbe; ++i)
                    if (vloop[bqa[i]] == odd[0] && qparent[bqq[i]] == -2) {
                        qparent[bqq[i]] = -1;
                        qqueue[qt++] = (int)bqq[i];
                    }
                while (qh < qt) {
                    size_t cur = (size_t)qqueue[qh++];
                    int is_t = 0;
                    for (i = 0; i < nbe; ++i)
                        if (bqq[i] == cur && vloop[bqa[i]] == odd[1]) { is_t = 1; break; }
                    if (is_t) { target = cur; break; }
                    for (j = qoff[cur]; j < qoff[cur + 1]; ++j) {
                        size_t nx = qlist[j];
                        if (qparent[nx] == -2 && qt < nq) {
                            qparent[nx] = (int)cur;
                            qqueue[qt++] = (int)nx;
                        }
                    }
                }
                if (target != SIZE_MAX) {
                    qdead = (uint8_t *)calloc(nq, 1);
                    if (qdead) {
                        size_t cur = target;
                        while (cur != SIZE_MAX) {
                            qdead[cur] = 1;
                            ++corr_len;
                            cur = qparent[cur] < 0 ? SIZE_MAX : (size_t)qparent[cur];
                        }
                    }
                }
            }
            free(qparent);
            free(qqueue);
        }
        /* remove corridor quads and compact */
        if (qdead && corr_len > 0) {
            size_t w2 = 0;
            for (q = 0; q < nq; ++q) {
                if (qdead[q]) continue;
                memcpy(&quads[4 * w2], &quads[4 * q], 4 * sizeof(uint32_t));
                ++w2;
            }
            *nquads_p = w2;
            removed += corr_len;
            if (getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: odd-hole corridor %zu quads removed, %zu left\n",
                        corr_len, w2);
        }
        free(qdead);
        free(bqa); free(bqb); free(bqq);
        free(vdeg); free(voff); free(vfill); free(vlist);
        free(vloop); free(vseen);
        free(qoff); free(qfill); free(qlist);
        fq_map_free(&em);
        if (!qdead || corr_len == 0) break;
    }
    /* compact unused vertices (positions move with the ids) */
    if (removed > 0) {
        size_t nq = *nquads_p, q, k;
        uint32_t *quads = *quads_p;
        geomlib_vec3 *verts = *verts_p;
        uint8_t *used = (uint8_t *)calloc(nverts ? nverts : 1, 1);
        uint32_t *rmap = (uint32_t *)malloc((nverts ? nverts : 1) * sizeof(uint32_t));
        if (used && rmap) {
            size_t nv2 = 0;
            for (q = 0; q < 4 * nq; ++q) used[quads[q]] = 1;
            for (k = 0; k < nverts; ++k) {
                rmap[k] = (uint32_t)nv2;
                if (used[k]) verts[nv2++] = verts[k];
            }
            for (q = 0; q < 4 * nq; ++q) quads[q] = rmap[quads[q]];
            *nverts_p = nv2;
        }
        free(used);
        free(rmap);
    }
    return removed;
}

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
static int fq_ring_next(const geomlib_trimesh *m, const geomlib_vec3 *fn,
                        const geomlib_vec3 *fe1, const geomlib_vec3 *fe2,
                        const float *beta, const fq_map *edgemap,
                        const fq_map *dirmap, uint32_t f, int axis,
                        uint32_t *nf_out, int *naxis_out,
                        uint32_t *ea, uint32_t *eb,
                        uint32_t *pa, uint32_t *pb, int *turn)
{
    const uint32_t *idx = &m->indices[3 * f];
    geomlib_vec3 p0 = m->vertices[idx[0]], p1 = m->vertices[idx[1]], p2 = m->vertices[idx[2]];
    geomlib_vec3 n = fn[f], e1 = fe1[f], e2 = fe2[f];
    geomlib_vec3 h = geomlib_vec3_add(
        geomlib_vec3_mul(e1, cosf(beta[f] + (float)axis * 1.5707963267948966f)),
        geomlib_vec3_mul(e2, sinf(beta[f] + (float)axis * 1.5707963267948966f)));
    /* 2D in the face frame: centroid and heading, corners. */
    float c2x = (0.0f), c2y = (0.0f), h2x, h2y, best_t = 1e30f;
    float q[3][2];
    int k, best_k = -1;
    geomlib_vec3 c3 = geomlib_vec3_div(geomlib_vec3_add(geomlib_vec3_add(p0, p1), p2), 3.0f);
    (void)c2x; (void)c2y;
    h2x = geomlib_vec3_dot(h, e1);
    h2y = geomlib_vec3_dot(h, e2);
    {
        float ccx = geomlib_vec3_dot(c3, e1), ccy = geomlib_vec3_dot(c3, e2);
        for (k = 0; k < 3; ++k) {
            q[k][0] = geomlib_vec3_dot(m->vertices[idx[k]], e1);
            q[k][1] = geomlib_vec3_dot(m->vertices[idx[k]], e2);
        }
        for (k = 0; k < 3; ++k) {
            float ax = q[(k + 1) % 3][0], ay = q[(k + 1) % 3][1];
            float bx = q[(k + 2) % 3][0], by = q[(k + 2) % 3][1];
            float ex = bx - ax, ey = by - ay;
            float den = h2x * ey - h2y * ex;
            float t, s;
            if (fabsf(den) < 1e-12f) continue;
            t = ((ax - ccx) * ey - (ay - ccy) * ex) / den;
            if (t <= 1e-9f) continue;
            s = ((ax - ccx) * h2y - (ay - ccy) * h2x) / den;
            if (s < -1e-6f || s > 1.0f + 1e-6f) continue;
            if (t < best_t) { best_t = t; best_k = k; }
        }
    }
    if (best_k < 0) return 0;
    *ea = idx[(best_k + 1) % 3];
    *eb = idx[(best_k + 2) % 3];
    {
        uint64_t key = ((uint64_t)(*ea) << 32) | (*eb);
        uint64_t ukey = *ea < *eb ? ((uint64_t)(*ea) << 32) | (*eb)
                                 : ((uint64_t)(*eb) << 32) | (*ea);
        size_t es = fq_map_find(edgemap, ukey);
        uint32_t g0 = 0, g1 = 0;
        if (es == SIZE_MAX) return 0;
        g0 = edgemap->val[es];
        g1 = edgemap->tri[es];
        if (g1 != QM_INVALID) {
            *nf_out = g0 == f ? g1 : g0;
            *pa = *ea;
            *pb = *eb;
            *turn = 0;
        } else {
            size_t ds = fq_map_find(dirmap, key);
            size_t ds2;
            if (ds == SIZE_MAX) return 0;
            *nf_out = dirmap->val[ds];
            *pa = dirmap->tri[ds];
            *pb = dirmap->score ? (uint32_t)dirmap->score[ds] : 0;
            *turn = (int)dirmap->fold[ds];
            ds2 = ds;
            (void)ds2;
        }
        {
            const uint32_t *gidx = &m->indices[3 * (*nf_out)];
            geomlib_vec3 gp0 = m->vertices[gidx[0]], gp1 = m->vertices[gidx[1]], gp2 = m->vertices[gidx[2]];
            geomlib_vec3 gn = fn[*nf_out], ge1 = fe1[*nf_out], ge2 = fe2[*nf_out];
            geomlib_vec3 gp = geomlib_vec3_div(geomlib_vec3_add(geomlib_vec3_add(gp0, gp1), gp2), 3.0f);
            geomlib_vec3 hh = h;
            float ang;
            (void)gp;
            /* Carry h across the edge by the shared-edge frame. */
            {
                geomlib_vec3 mdir = geomlib_vec3_sub(m->vertices[*eb], m->vertices[*ea]);
                float ml = geomlib_vec3_length(mdir);
                if (ml > 1e-12f) {
                    mdir = geomlib_vec3_div(mdir, ml);
                    float a = geomlib_vec3_dot(hh, mdir);
                    geomlib_vec3 pf = geomlib_vec3_cross(n, mdir);
                    geomlib_vec3 pg = geomlib_vec3_cross(gn, mdir);
                    float b = geomlib_vec3_dot(hh, pf);
                    hh = geomlib_vec3_add(geomlib_vec3_mul(mdir, a), geomlib_vec3_mul(pg, b));
                    hh = geomlib_vec3_sub(hh, geomlib_vec3_mul(gn, geomlib_vec3_dot(hh, gn)));
                    if (geomlib_vec3_length(hh) < 1e-12f) return 0;
                    hh = geomlib_vec3_normalize(hh);
                }
            }
            ang = atan2f(geomlib_vec3_dot(hh, ge2), geomlib_vec3_dot(hh, ge1));
            {
                float rel = (ang - beta[*nf_out]) / 1.5707963267948966f;
                int na = (int)floorf(rel + 0.5f) & 3;
                *naxis_out = na;
            }
        }
    }
    return 1;
}

/* Discover rings and measure transverse/circumferential periods.
 * Returns via counts; prints details under FQ_DEBUG. */
static int fq_ring_measure(const geomlib_trimesh *cut, const float *beta,
                           const fq_seam_pair *pairs, size_t np,
                           const geomlib_vec2 *uv, size_t *rings_out,
                           double *max_period_out, double *max_circ_out)
{
    size_t T = cut->triangle_count, i, f;
    geomlib_vec3 *fn = NULL, *fe1 = NULL, *fe2 = NULL;
    uint8_t *seen = NULL;
    fq_map edgemap, dirmap;
    uint32_t *walk_f = NULL;
    int *walk_a = NULL;
    fq_ring_step *steps = NULL;
    size_t rings = 0, max_len = 64 * T + 64;
    double max_period = 0.0, max_circ = 0.0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    memset(&edgemap, 0, sizeof(edgemap));
    memset(&dirmap, 0, sizeof(dirmap));
    fn = (geomlib_vec3 *)malloc(T * sizeof(geomlib_vec3));
    fe1 = (geomlib_vec3 *)malloc(T * sizeof(geomlib_vec3));
    fe2 = (geomlib_vec3 *)malloc(T * sizeof(geomlib_vec3));
    seen = (uint8_t *)calloc(4 * T + 4, 1);
    walk_f = (uint32_t *)malloc(max_len * sizeof(uint32_t));
    walk_a = (int *)malloc(max_len * sizeof(int));
    steps = (fq_ring_step *)malloc(max_len * sizeof(fq_ring_step));
    if (!fn || !fe1 || !fe2 || !seen || !walk_f || !walk_a || !steps) goto done;

    for (f = 0; f < T; ++f) {
        const uint32_t *idx = &cut->indices[3 * f];
        geomlib_vec3 p0 = cut->vertices[idx[0]], p1 = cut->vertices[idx[1]], p2 = cut->vertices[idx[2]];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0));
        float nl = geomlib_vec3_length(n);
        if (nl < 1e-20f) { fn[f] = geomlib_vec3_create(0, 0, 1); fe1[f] = geomlib_vec3_create(1, 0, 0); }
        else {
            n = geomlib_vec3_div(n, nl);
            fn[f] = n;
            fe1[f] = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
        }
        fe2[f] = geomlib_vec3_cross(fn[f], fe1[f]);
    }
    if (fq_map_init(&edgemap, 3 * T + 1, 1) != GEOMLIB_MESH_SUCCESS) goto done;
    if (fq_map_init(&dirmap, 3 * T + 1, 1) != GEOMLIB_MESH_SUCCESS) goto done;
    /* Undirected edge -> two faces (val=f0, tri=f1). */
    for (f = 0; f < T; ++f) {
        int k;
        for (k = 0; k < 3; ++k) {
            uint32_t a = cut->indices[3 * f + k], b = cut->indices[3 * f + (k + 1) % 3];
            uint64_t ukey = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
            int created = 0;
            size_t s = fq_map_slot(&edgemap, ukey, &created);
            if (s == SIZE_MAX) goto done;
            if (created) { edgemap.val[s] = (uint32_t)f; edgemap.tri[s] = QM_INVALID; }
            else if (edgemap.val[s] != (uint32_t)f) edgemap.tri[s] = (uint32_t)f;
        }
    }
    /* Directed half-edge -> opposite face (for seam pairs), with the turn k. */
    for (i = 0; i < np; ++i) {
        const fq_seam_pair *p = &pairs[i];
        int sides[2][4];
        int s;
        sides[0][0] = (int)p->a0; sides[0][1] = (int)p->b0;
        sides[0][2] = (int)p->a1; sides[0][3] = (int)p->b1;
        sides[1][0] = (int)p->a1; sides[1][1] = (int)p->b1;
        sides[1][2] = (int)p->a0; sides[1][3] = (int)p->b0;
        for (s = 0; s < 2; ++s) {
            uint64_t key = ((uint64_t)(uint32_t)sides[s][0] << 32) | (uint32_t)sides[s][1];
            int created = 0;
            size_t sl = fq_map_slot(&dirmap, key, &created);
            uint32_t fa = 0, fb = 0;
            int kk;
            if (sl == SIZE_MAX) goto done;
            for (kk = 0; kk < 3; ++kk) {
                if (cut->indices[3 * (size_t)0 + kk] == (uint32_t)sides[s][0]) break;
            }
            /* find face owning directed half-edge */
            for (f = 0; f < T; ++f) {
                int k, found = 0;
                for (k = 0; k < 3; ++k)
                    if (cut->indices[3 * f + k] == (uint32_t)sides[s][0] &&
                        cut->indices[3 * f + (k + 1) % 3] == (uint32_t)sides[s][1]) { found = 1; break; }
                if (found) { fa = (uint32_t)f; break; }
            }
            for (f = 0; f < T; ++f) {
                int k, found = 0;
                for (k = 0; k < 3; ++k)
                    if (cut->indices[3 * f + k] == (uint32_t)sides[s][2] &&
                        cut->indices[3 * f + (k + 1) % 3] == (uint32_t)sides[s][3]) { found = 1; break; }
                if (found) { fb = (uint32_t)f; break; }
            }
            dirmap.val[sl] = fb;
            dirmap.tri[sl] = (uint32_t)sides[s][2];
            dirmap.score[sl] = (float)(uint32_t)sides[s][3];
            dirmap.fold[sl] = (uint8_t)((s == 0 ? p->k : -p->k) & 3);
            (void)fa;
        }
    }
    /* Walk every unvisited (face, axis<2) state; axis 2/3 duplicate the
     * same undirected ring. */
    for (f = 0; f < T; ++f) {
        int a;
        for (a = 0; a < 2; ++a) {
            size_t len = 0;
            uint32_t sf = f, sa = (uint32_t)a;
            int closed = 0;
            if (seen[4 * f + a]) continue;
            for (;;) {
                uint32_t nfa = 0, nax = 0, ea = 0, eb = 0, pa = 0, pb = 0;
                int turn = 0;
                size_t sid = 4 * (size_t)sf + (size_t)(sa & 3);
                if (seen[sid]) {
                    /* A cross field is unsigned: axis and axis+2 are the same
                     * field line, so a return with the opposite heading also
                     * closes the ring (reported, its period sign flips). */
                    closed = (sf == f && (((int)sa & 3) == a ||
                                          (((int)sa & 3) == ((a + 2) & 3))));
                    if (getenv("FQ_DEBUG"))
                        fprintf(stderr, "fq: ringwalk start=(%zu,%d) end=(%u,%u) len=%zu closed=%d\n",
                                f, a, sf, sa, len, closed);
                    break;
                }
                seen[sid] = 1;
                if (len >= max_len) break;
                if (!fq_ring_next(cut, fn, fe1, fe2, beta, &edgemap, &dirmap,
                                  sf, (int)sa, &nfa, (int *)&nax, &ea, &eb,
                                  &pa, &pb, &turn)) break;
                walk_f[len] = sf;
                walk_a[len] = (int)sa;
                steps[len].from_a = ea;
                steps[len].from_b = eb;
                steps[len].to_a = pa;
                steps[len].to_b = pb;
                steps[len].turn = turn;
                steps[len].dx = 0.5 * ((double)uv[pa].x + (double)uv[pb].x) -
                                0.5 * ((double)uv[ea].x + (double)uv[eb].x);
                steps[len].dy = 0.5 * ((double)uv[pa].y + (double)uv[pb].y) -
                                0.5 * ((double)uv[ea].y + (double)uv[eb].y);
                ++len;
                sf = nfa;
                sa = nax;
            }
            if (!closed || len < 3) continue;
            {
                /* Initial UV axis: field representative vs left = n x h. */
                uint32_t f0 = walk_f[0];
                int a0 = walk_a[0];
                geomlib_vec3 n = fn[f0];
                geomlib_vec3 u3 = geomlib_vec3_add(
                    geomlib_vec3_mul(fe1[f0], cosf(beta[f0])),
                    geomlib_vec3_mul(fe2[f0], sinf(beta[f0])));
                geomlib_vec3 v3 = geomlib_vec3_cross(n, u3);
                geomlib_vec3 h3 = geomlib_vec3_add(
                    geomlib_vec3_mul(fe1[f0], cosf(beta[f0] + (float)a0 * 1.5707963267948966f)),
                    geomlib_vec3_mul(fe2[f0], sinf(beta[f0] + (float)a0 * 1.5707963267948966f)));
                geomlib_vec3 left = geomlib_vec3_cross(n, h3);
                double du = (double)geomlib_vec3_dot(left, u3), dv = (double)geomlib_vec3_dot(left, v3);
                double ex, ey, period = 0.0, circ = 0.0;
                size_t s;
                if (fabs(du) >= fabs(dv)) { ex = du >= 0 ? 1.0 : -1.0; ey = 0.0; }
                else { ex = 0.0; ey = dv >= 0 ? 1.0 : -1.0; }
                for (s = 0; s < len; ++s) {
                    int t = ((steps[s].turn % 4) + 4) % 4;
                    int q;
                    period += ex * steps[s].dx + ey * steps[s].dy;
                    circ += -ey * steps[s].dx + ex * steps[s].dy;
                    for (q = 0; q < t; ++q) { double tx = ex; ex = -ey; ey = tx; }
                }
                ++rings;
                if (fabs(period) > max_period) max_period = fabs(period);
                if (fabs(circ) > max_circ) max_circ = fabs(circ);
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: ring %zu len=%zu faces=%u.. period=%.6g circ=%.6g\n",
                            rings - 1, len, walk_f[0], period, circ);
            }
        }
    }
    *rings_out = rings;
    *max_period_out = max_period;
    *max_circ_out = max_circ;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(fn); free(fe1); free(fe2); free(seen);
    free(walk_f); free(walk_a); free(steps);
    fq_map_free(&edgemap);
    fq_map_free(&dirmap);
    return rc;
}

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


typedef struct { uint64_t key; int assoc; uint32_t idx; } fq_weldent;

static int fq_weldent_cmp(const void *pa, const void *pb) {
    const fq_weldent *a = (const fq_weldent *)pa;
    const fq_weldent *b = (const fq_weldent *)pb;
    if (a->key != b->key) return a->key < b->key ? -1 : 1;
    {
        int aa = a->assoc >= 0 ? 1 : 0;
        int bb = b->assoc >= 0 ? 1 : 0;
        if (aa != bb) return aa < bb ? -1 : 1;
    }
    return 0;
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


typedef struct { uint64_t key; uint32_t quad; uint8_t corner; } fq_qhe;

static int fq_qhe_cmp(const void *pa, const void *pb) {
    const fq_qhe *a = (const fq_qhe *)pa;
    const fq_qhe *b = (const fq_qhe *)pb;
    if (a->key != b->key) return a->key < b->key ? -1 : 1;
    if (a->quad != b->quad) return a->quad < b->quad ? -1 : 1;
    return (int)a->corner - (int)b->corner;
}

static int fq_qedge_exists(const fq_qhe *he, size_t n, uint64_t key) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (he[mid].key == key) return 1;
        if (he[mid].key < key) lo = mid + 1; else hi = mid;
    }
    return 0;
}

static double fq_quad_area3(const geomlib_vec3 *vs, const uint32_t *id) {
    geomlib_vec3 d1 = geomlib_vec3_sub(vs[id[2]], vs[id[0]]);
    geomlib_vec3 d2 = geomlib_vec3_sub(vs[id[3]], vs[id[1]]);
    return 0.5 * (double)geomlib_vec3_length(geomlib_vec3_cross(d1, d2));
}

typedef struct { double x, y, z; double u, v; int frame; } fq_qnode;
typedef struct { int from, to; int tri; float du, dv; } fq_qhalf;

static int fq_qnode_push(fq_qnode **a, size_t *n, size_t *cap, fq_qnode nd) {
    if (*n >= *cap) {
        size_t nc = *cap ? *cap * 2 : 256;
        fq_qnode *na = (fq_qnode *)realloc(*a, nc * sizeof(fq_qnode));
        if (!na) return 0;
        *a = na; *cap = nc;
    }
    (*a)[(*n)++] = nd;
    return 1;
}

static int fq_qhalf_push(fq_qhalf **a, size_t *n, size_t *cap, fq_qhalf hd) {
    if (*n >= *cap) {
        size_t nc = *cap ? *cap * 2 : 512;
        fq_qhalf *na = (fq_qhalf *)realloc(*a, nc * sizeof(fq_qhalf));
        if (!na) return 0;
        *a = na; *cap = nc;
    }
    (*a)[(*n)++] = hd;
    return 1;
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

static double fq_bary_d(double px, double py, double x0, double y0, double x1, double y1,
                        double x2, double y2, double w[3]) {
    double det = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2);
    if (fabs(det) < 1e-30) { w[0] = w[1] = w[2] = 0.0; return det; }
    w[0] = ((y1 - y2) * (px - x2) + (x2 - x1) * (py - y2)) / det;
    w[1] = ((y2 - y0) * (px - x2) + (x0 - x2) * (py - y2)) / det;
    w[2] = 1.0 - w[0] - w[1];
    return det;
}

/* 0 if tri f touches side0 of pair e, 1 if side1, -1 if neither. */
static int fq_tri_seam_side(const geomlib_trimesh *cut, const fq_seam_pair *pairs, size_t np,
                            uint32_t f, size_t e) {
    const fq_seam_pair *p;
    int le;
    (void)np;
    if (e >= np) return -1;
    p = &pairs[e];
    for (le = 0; le < 3; ++le) {
        uint32_t ev0 = cut->indices[3 * f + (size_t)le];
        uint32_t ev1 = cut->indices[3 * f + (size_t)((le + 1) % 3)];
        if ((ev0 == p->a0 && ev1 == p->b0) || (ev0 == p->b0 && ev1 == p->a0)) return 0;
        if ((ev0 == p->a1 && ev1 == p->b1) || (ev0 == p->b1 && ev1 == p->a1)) return 1;
    }
    return -1;
}

static uint64_t fq_qpos_key(double x, double y, double z, double tol) {
    long ix = (long)floor(x / tol) + 1048576;
    long iy = (long)floor(y / tol) + 1048576;
    long iz = (long)floor(z / tol) + 1048576;
    if (ix < 0) ix = 0;
    if (ix > 2097151) ix = 2097151;
    if (iy < 0) iy = 0;
    if (iy > 2097151) iy = 2097151;
    if (iz < 0) iz = 0;
    if (iz > 2097151) iz = 2097151;
    return ((uint64_t)(uint32_t)ix << 42) | ((uint64_t)(uint32_t)iy << 21) | (uint64_t)(uint32_t)iz;
}

/* Corner flags for a traced face cycle (verts/steps are walk arrays). */
static int fq_qface_corners(const geomlib_trimesh *cut, const fq_seam_pair *pairsq, size_t npq,
                            const fq_qnode *nodes, const fq_qhalf *halfs,
                            const int *verts, const int *steps, int nw,
                            int *corners, int *cornerpos, int *iscorn, int *issx) {
    int ncorn = 0, ci9;
    for (ci9 = 0; ci9 < nw; ++ci9) { iscorn[ci9] = 0; if (issx) issx[ci9] = 0; }
    for (ci9 = 0; ci9 < nw; ++ci9) {
        int hin = steps[(ci9 + nw - 1) % nw];
        int hout = steps[ci9];
        double idx = (double)halfs[hin].du, idy = (double)halfs[hin].dv;
        double odx = (double)halfs[hout].du, ody = (double)halfs[hout].dv;
        double cross, dot;
        int fe9 = nodes[verts[ci9]].frame;
        if (fe9 >= 0 && (size_t)fe9 < npq) {
            int si3 = fq_tri_seam_side(cut, pairsq, npq, (uint32_t)halfs[hin].tri, (size_t)fe9);
            int sc3 = fq_tri_seam_side(cut, pairsq, npq, (uint32_t)halfs[hout].tri, (size_t)fe9);
            if (si3 >= 0 && sc3 >= 0 && sc3 != si3) {
                int kk = ((pairsq[fe9].k % 4) + 4) & 3;
                if (si3 == 0 && sc3 == 1) fq_rot_vec((4 - kk) & 3, &odx, &ody);
                else fq_rot_vec(kk, &odx, &ody);
                if (issx) issx[ci9] = 1;
            }
        } else {
            size_t pi9;
            for (pi9 = 0; pi9 < npq; ++pi9) {
                int si3 = fq_tri_seam_side(cut, pairsq, npq, (uint32_t)halfs[hin].tri, pi9);
                int sc3 = -1;
                if (si3 < 0) continue;
                sc3 = fq_tri_seam_side(cut, pairsq, npq, (uint32_t)halfs[hout].tri, pi9);
                if (sc3 >= 0 && sc3 != si3) {
                    int kk = ((pairsq[pi9].k % 4) + 4) & 3;
                    if (si3 == 0 && sc3 == 1) fq_rot_vec((4 - kk) & 3, &odx, &ody);
                    else fq_rot_vec(kk, &odx, &ody);
                    if (issx) issx[ci9] = 1;
                    break;
                }
            }
        }
        cross = idx * ody - idy * odx;
        dot = idx * odx + idy * ody;
        if (fabs(cross) < 1e-9 && dot > 0) continue;
        corners[ncorn] = verts[ci9];
        cornerpos[ncorn] = ci9;
        iscorn[ci9] = 1;
        ++ncorn;
    }
    return ncorn;
}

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
        for (ls = 0; ls < 60; ++ls) {
            double En, mn;
            size_t fn;
            for (i = 0; i < N; ++i) zn[i] = z[i] + step * gn[i];
            En = fq_p4_eval(c, zn, NULL, mu, C, scale, wdir, &mn, &fn);
            if (isfinite(En) && En <= E + 1e-4 * step * gd) { accepted = 1; break; }
            step *= 0.5;
        }
        if (!accepted) {
            if (verbose) fprintf(stderr, "fq: P4 line search failed it=%d E=%.6g gn=%.3g\n", it, E, gnorm);
            break;
        }
        {
            double En;
            double sy = 0.0;
            En = fq_p4_eval(c, zn, gn, mu, C, scale, wdir, &mind, &flips);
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
                (base_st.nflips > 0 && cut->triangle_count <= 512);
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
            /* Deterministic transition sampling budget. The small cube cases
             * are cheap; 16x8-torus-sized meshes get enough samples to find a
             * feasible candidate in the first few slots, while large meshes
             * use a smaller budget to bound the search cost. */
            size_t N = (cut->triangle_count <= 32) ? 200000
                     : (cut->triangle_count <= 512 ? 20000 : 4000);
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

static int fq_p4_init_candidate(const geomlib_trimesh *cut,
                                const geomlib_uv_coords *lscm,
                                const geomlib_trimesh *work,
                                const geomlib_orientation_field *field,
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
    {
        int32_t *cones = NULL;
        size_t ncone = 0;
        if (geomlib_orientation_field_cones(work, field, &cones, &ncone) == GEOMLIB_MESH_SUCCESS && cones) {
            size_t ci;
            for (s = 0; s < nsvert; ++s) {
                uint32_t ov = orig[sverts[s]];
                for (ci = 0; ci < ncone; ++ci) {
                    if ((uint32_t)cones[ci] == ov) {
                        int r = sroot[s];
                        if (!rpin[r]) {
                            repx[r] = floor(repx[r] + 0.5);
                            repy[r] = floor(repy[r] + 0.5);
                            rpin[r] = 1;
                            cone_rep[r] = 1;
                        }
                        break;
                    }
                }
            }
            free(cones);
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
                               double *repx, double *repy,
                               double *wx, double *wy)
{
    size_t V = cut->vertex_count, T = cut->triangle_count;
    size_t v, t, s;
    int *root_var = NULL, *vvar = NULL;
    int8_t *vm = NULL;
    double *vox = NULL, *voy = NULL, *fx = NULL, *fy = NULL;
    double *z = NULL, *uvx = NULL, *uvy = NULL;
    double *t00 = NULL, *t01 = NULL, *t10 = NULL, *t11 = NULL, *tarea = NULL;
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
        if (sidx[v] < 0) {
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
        if (nvar > 0) {
            double wdir = 1.0, mu = 1.0, margin = 0.05, scale = 1.0;
            int st, maxst = 40;
            fq_p4_lbfgs(&ctx, z, 0.0, 0.0, 1.0, wdir, 2000, 1e-10, verbose,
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
                if (C <= 0.0) C = fmax(C, 1e-4);
                fq_p4_lbfgs(&ctx, z, mu, C, scale, wdir, 600, 1e-9, verbose,
                            &E, &mind, &flips);
                if (verbose)
                    fprintf(stderr, "fq: P4 bar%d C=%.4g mu=%.3g flips=%zu mindet=%.4g E=%.6g\n",
                            st, C, mu, flips, mind, E);
                margin *= 0.5;
                if (margin < 1e-4) margin = 1e-4;
            }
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
        if (sidx[v] < 0) {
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
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;
}

int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work = {0}, cut = {0};
    geomlib_orientation_field field = geomlib_orientation_field_create(0);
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
    uint64_t *ckeys5 = NULL;
    float *triu = NULL, *triv = NULL;
    int *foldpair5 = NULL;
    int32_t *ptx5g = NULL, *pty5g = NULL;
    fq_seam_pair *pairs5g = NULL;
    size_t np5g = 0;
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
    uint32_t *otris = NULL;
    size_t otris_cap = 0, ntris = 0;
    size_t nverts = 0, nquads = 0;

    if (!input || !output || !input->vertices || !input->indices || input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    memset(output, 0, sizeof(*output));

    rc = qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    geomlib_remove_duplicate_faces(&work);
    geomlib_orient_consistently(&work);
    geomlib_remove_isolated_vertices(&work);
    if (work.triangle_count == 0) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }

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
    if (getenv("FQ_MIQ"))
        rc = geomlib_compute_orientation_field_miq(&work, &field);
    else
        rc = geomlib_compute_orientation_field(&work, &field);
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: field computed rc=%d\n", rc);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        qm_edgeset es0;
        int skip_cut = 0;
        long long chi0 = 0;
        size_t boundary_edges0 = 0;
        if (qm_build_edges(&work, &es0) == GEOMLIB_MESH_SUCCESS) {
            chi0 = (long long)work.vertex_count - (long long)es0.count +
                   (long long)work.triangle_count;
            boundary_edges0 = es0.boundary_edges;
            skip_cut = (chi0 == 1 && es0.boundary_edges > 0);
            qm_edgeset_free(&es0);
        }
        if (!skip_cut) {
            int32_t *cones = NULL;
            size_t ncone = 0;
            int cone_ok = (geomlib_orientation_field_cones(&work, &field, &cones, &ncone) == GEOMLIB_MESH_SUCCESS);
            /* Measured 2026-12-17: the tree-cotree cut (plus singularity
             * branch cuts) now gives better rows than the cone cut on both
             * sphere fixtures (16x8 MIQ irr 56 vs 64, min sj 1e-3 vs 0;
             * 64x32 MIQ closed chi=2 vs open chi=-2 irr 429 vs 576), so the
             * cone cut is opt-in via FQ_CONECUT. FQ_TREECUT still forces the
             * legacy path. */
            int use_cone_cut = !getenv("FQ_TREECUT") && getenv("FQ_CONECUT");
            /* Cone cut graph: shortest-path tree connecting the cone set.
             * Much smaller than tree-cotree + branch cuts (sphere-16x8: 11
             * edges vs 65). Proven for closed genus-0 surfaces; open meshes
             * and genus > 0 need composed generators (TODO P2b), so fall back
             * to the legacy path there for now. */
            if (cone_ok && ncone >= 2 && use_cone_cut && chi0 == 2 && boundary_edges0 == 0) {
                rc = geomlib_cut_graph_through_cones(&work, cones, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) { free(cones); goto done; }
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: cone cut graph cones=%zu seam edges=%zu\n", ncone, ns);
            } else {
                /* Fallback / forced legacy path: tree-cotree cut graph plus
                 * singularity branch cuts. */
                rc = geomlib_compute_cut_graph(&work, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) { free(cones); goto done; }
                rc = fq_branch_cuts(&work, &field, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) { free(cones); goto done; }
            }
            free(cones);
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
    if (!getenv("FQ_NO_UNPINCH")) {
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
        int hard_seam_applied = 0;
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
        {
            int lsrc = geomlib_parameterize_lscm_free(&cut, (uint32_t)pin0,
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
        if (getenv("FQ_HARD_SEAM") && seams && ns > 0 && orig) {
            int32_t *jumps = NULL;
            if (geomlib_orientation_field_seam_jumps(&work, &field, seams, ns, &jumps) == GEOMLIB_MESH_SUCCESS && jumps) {
                fq_seam_pair *pairs = NULL;
                size_t np = 0;
                if (fq_build_seam_pairs(&cut, orig, seams, ns, jumps, &pairs, &np) == GEOMLIB_MESH_SUCCESS && pairs) {
                    size_t pi;
                    fq_seam_k_from_beta(&cut, beta, pairs, np);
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
                            {
                                int32_t *cones2 = NULL;
                                size_t ncone2 = 0;
                                if (geomlib_orientation_field_cones(&work, &field, &cones2, &ncone2) == GEOMLIB_MESH_SUCCESS && cones2) {
                                    size_t ci;
                                    for (si2 = 0; si2 < V; ++si2) {
                                        uint32_t ov = orig[si2];
                                        for (ci = 0; ci < ncone2; ++ci)
                                            if ((uint32_t)cones2[ci] == ov) {
                                                lscm.uvs[si2].x = (float)floor((double)lscm.uvs[si2].x + 0.5);
                                                lscm.uvs[si2].y = (float)floor((double)lscm.uvs[si2].y + 0.5);
                                                break;
                                            }
                                    }
                                    free(cones2);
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
                                        int crc = fq_p4_choose_transitions(&cut, &lscm, pairs, np,
                                                                           sidx, sverts, nsvert, ptx, pty,
                                                                           &cand_tx, &cand_ty, &ncand);
                                        if (crc != GEOMLIB_MESH_SUCCESS) { rc = crc; goto done; }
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
                                        int want_p4 = (getenv("FQ_P4_EARLY") && !getenv("FQ_NO_P4"));
                                        size_t best_fl = SIZE_MAX, best_i = 0, done_i = 0;
                                        int have_best = 0;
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
                                            if (ncand > 0 && cand_tx && cand_ty) {
                                                memcpy(ptx, cand_tx + cand_i * np, np * sizeof(double));
                                                memcpy(pty, cand_ty + cand_i * np, np * sizeof(double));
                                            }
                                            irc = fq_p4_init_candidate(&cut, &lscm, &work, &field, orig,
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
                                                                          repx, repy, wx, wy);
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
                                                fprintf(stderr, "fq: P4 attempt %zu/%zu flips=%zu\n",
                                                        cand_i + 1, ntry, fl_now);
                                            if (!have_best || fl_now < best_fl) {
                                                have_best = 1; best_fl = fl_now; best_i = cand_i;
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
                                            if (!want_p4 || fl_now == 0) break;
                                        }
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
                                for (int round16 = 0; round16 < 10; ++round16) {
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
                                    if (nf60 > 0 && getenv("FQ_SLIMCONT")) {
                                        double *tpx60 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tpy60 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tqx60 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tqy60 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tinv0060 = (double *)malloc(cut.triangle_count * sizeof(double)), *tinv0160 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tinv1060 = (double *)malloc(cut.triangle_count * sizeof(double)), *tinv1160 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *tarea60 = (double *)malloc(cut.triangle_count * sizeof(double));
                                        double *gwx60 = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *gwy60 = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *grepx60 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *grepy60 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *svx60 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *svy60 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *srepx60 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy60 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        if (tpx60 && tpy60 && tqx60 && tqy60 && tinv0060 && tinv0160 && tinv1060 && tinv1160 && tarea60 &&
                                            gwx60 && gwy60 && grepx60 && grepy60 && svx60 && svy60 && srepx60 && srepy60) {
                                            size_t tf61;
                                            for (tf61 = 0; tf61 < cut.triangle_count; ++tf61) {
                                                uint32_t i0 = cut.indices[3 * tf61], i1 = cut.indices[3 * tf61 + 1], i2 = cut.indices[3 * tf61 + 2];
                                                geomlib_vec3 p0 = cut.vertices[i0], p1 = cut.vertices[i1], p2 = cut.vertices[i2];
                                                geomlib_vec3 e1v = geomlib_vec3_sub(p1, p0);
                                                geomlib_vec3 e2v = geomlib_vec3_sub(p2, p0);
                                                geomlib_vec3 nn60 = geomlib_vec3_cross(e1v, e2v);
                                                double nl60 = geomlib_vec3_length(nn60);
                                                double l1 = geomlib_vec3_length(e1v);
                                                double detp;
                                                if (nl60 < 1e-20 || l1 < 1e-20) { tarea60[tf61] = 0.0; continue; }
                                                nn60 = geomlib_vec3_mul(nn60, 1.0 / nl60);
                                                e1v = geomlib_vec3_mul(e1v, 1.0 / l1);
                                                {
                                                    geomlib_vec3 e2n = geomlib_vec3_cross(nn60, e1v);
                                                    tpx60[tf61] = l1;
                                                    tpy60[tf61] = 0.0;
                                                    tqx60[tf61] = geomlib_vec3_dot(e2v, e1v);
                                                    tqy60[tf61] = geomlib_vec3_dot(e2v, e2n);
                                                }
                                                detp = tpx60[tf61] * tqy60[tf61] - tqx60[tf61] * tpy60[tf61];
                                                if (fabs(detp) < 1e-20) { tarea60[tf61] = 0.0; continue; }
                                                tinv0060[tf61] = tqy60[tf61] / detp;
                                                tinv0160[tf61] = -tqx60[tf61] / detp;
                                                tinv1060[tf61] = -tpy60[tf61] / detp;
                                                tinv1160[tf61] = tpx60[tf61] / detp;
                                                tarea60[tf61] = 0.5 * fabs(detp);
                                            }
                                            {
                                                static const double lams60[4] = {0.02, 0.1, 0.4, 1.0};
                                                int stage60;
                                                for (stage60 = 0; stage60 < 4; ++stage60) {
                                                    double lam60 = lams60[stage60];
                                                    double eps60 = stage60 < 3 ? 0.01 : 0.0;
                                                    int iter60;
                                                    for (iter60 = 0; iter60 < 60; ++iter60) {
                                                        double energy60 = 0.0, maxgrad60 = 0.0, mindet60 = 1e300;
                                                        size_t vi60, tf62;
                                                        for (vi60 = 0; vi60 < V; ++vi60) { gwx60[vi60] = 0.0; gwy60[vi60] = 0.0; }
                                                        for (vi60 = 0; vi60 < nsvert; ++vi60) { grepx60[vi60] = 0.0; grepy60[vi60] = 0.0; }
                                                        for (tf62 = 0; tf62 < cut.triangle_count; ++tf62) {
                                                            uint32_t i0, i1, i2;
                                                            double d00, d01, d10, d11, j00, j01, j10, j11, detj, jf2, ar, denom60;
                                                            double gj00, gj01, gj10, gj11, gd00, gd01, gd10, gd11;
                                                            double gg60[3][2];
                                                            int kk60;
                                                            if (tarea60[tf62] <= 0.0) continue;
                                                            i0 = cut.indices[3 * tf62]; i1 = cut.indices[3 * tf62 + 1]; i2 = cut.indices[3 * tf62 + 2];
                                                            d00 = wx[i1] - wx[i0]; d01 = wx[i2] - wx[i0];
                                                            d10 = wy[i1] - wy[i0]; d11 = wy[i2] - wy[i0];
                                                            j00 = d00 * tinv0060[tf62] + d01 * tinv1060[tf62];
                                                            j01 = d00 * tinv0160[tf62] + d01 * tinv1160[tf62];
                                                            j10 = d10 * tinv0060[tf62] + d11 * tinv1060[tf62];
                                                            j11 = d10 * tinv0160[tf62] + d11 * tinv1160[tf62];
                                                            detj = j00 * j11 - j01 * j10;
                                                            if (detj < mindet60) mindet60 = detj;
                                                            jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
                                                            ar = tarea60[tf62];
                                                            denom60 = detj * detj + eps60;
                                                            energy60 += ar * jf2 * (1.0 + lam60 / denom60);
                                                            {
                                                                double c2_60 = 2.0 * (1.0 + lam60 / denom60);
                                                                double c3_60 = 2.0 * jf2 * lam60 * detj / (denom60 * denom60);
                                                                gj00 = c2_60 * j00 - c3_60 * j11;
                                                                gj01 = c2_60 * j01 - c3_60 * (-j10);
                                                                gj10 = c2_60 * j10 - c3_60 * (-j01);
                                                                gj11 = c2_60 * j11 - c3_60 * j00;
                                                            }
                                                            gd00 = gj00 * tinv0060[tf62] + gj01 * tinv0160[tf62];
                                                            gd01 = gj00 * tinv1060[tf62] + gj01 * tinv1160[tf62];
                                                            gd10 = gj10 * tinv0060[tf62] + gj11 * tinv0160[tf62];
                                                            gd11 = gj10 * tinv1060[tf62] + gj11 * tinv1160[tf62];
                                                            gg60[0][0] = -(gd00 + gd01) * ar; gg60[0][1] = -(gd10 + gd11) * ar;
                                                            gg60[1][0] = gd00 * ar; gg60[1][1] = gd10 * ar;
                                                            gg60[2][0] = gd01 * ar; gg60[2][1] = gd11 * ar;
                                                            for (kk60 = 0; kk60 < 3; ++kk60) {
                                                                uint32_t vv60 = cut.indices[3 * tf62 + (size_t)kk60];
                                                                int si60 = sidx[vv60];
                                                                double gx60 = gg60[kk60][0], gy60 = gg60[kk60][1];
                                                                if (fabs(gx60) > maxgrad60) maxgrad60 = fabs(gx60);
                                                                if (fabs(gy60) > maxgrad60) maxgrad60 = fabs(gy60);
                                                                if (si60 >= 0) {
                                                                    int rr60 = sroot[si60];
                                                                    int mm60 = storoot[si60].m;
                                                                    double tx60 = gx60, ty60 = gy60;
                                                                    fq_rot_vec((4 - mm60) & 3, &tx60, &ty60);
                                                                    if (!rpin[rr60] || (cone_rep && cone_rep[rr60]) || (pin_kind && pin_kind[rr60] == 1)) {
                                                                        grepx60[rr60] += tx60;
                                                                        grepy60[rr60] += ty60;
                                                                    }
                                                                } else if (!ispin[vv60]) {
                                                                    gwx60[vv60] += gx60;
                                                                    gwy60[vv60] += gy60;
                                                                }
                                                            }
                                                        }
                                                        {
                                                            double hh60 = maxgrad60 > 0.0 ? 0.5 / maxgrad60 : 0.0;
                                                            int accepted60 = 0, ls60;
                                                            for (vi60 = 0; vi60 < V; ++vi60) { svx60[vi60] = wx[vi60]; svy60[vi60] = wy[vi60]; }
                                                            for (vi60 = 0; vi60 < nsvert; ++vi60) { srepx60[vi60] = repx[vi60]; srepy60[vi60] = repy[vi60]; }
                                                            for (ls60 = 0; ls60 < 25 && !accepted60; ++ls60) {
                                                                double enew60 = 0.0, md60 = 1e300;
                                                                size_t tf63;
                                                                for (vi60 = 0; vi60 < V; ++vi60) {
                                                                    if (sidx[vi60] < 0 && !ispin[vi60]) {
                                                                        wx[vi60] = svx60[vi60] - hh60 * gwx60[vi60];
                                                                        wy[vi60] = svy60[vi60] - hh60 * gwy60[vi60];
                                                                    }
                                                                }
                                                                for (vi60 = 0; vi60 < nsvert; ++vi60)
                                                                    if (!rpin[vi60] || (cone_rep && cone_rep[vi60]) || (pin_kind && pin_kind[vi60] == 1)) {
                                                                        repx[vi60] = srepx60[vi60] - hh60 * grepx60[vi60];
                                                                        repy[vi60] = srepy60[vi60] - hh60 * grepy60[vi60];
                                                                    }
                                                                for (vi60 = 0; vi60 < nsvert; ++vi60)
                                                                    if (cone_rep && cone_rep[vi60]) {
                                                                        repx[vi60] = floor(repx[vi60] + 0.5);
                                                                        repy[vi60] = floor(repy[vi60] + 0.5);
                                                                    }
                                                                for (vi60 = 0; vi60 < nsvert; ++vi60) {
                                                                    double ox60, oy60;
                                                                    fq_xf_apply(storoot[vi60], repx[sroot[vi60]], repy[sroot[vi60]], &ox60, &oy60);
                                                                    wx[sverts[vi60]] = ox60;
                                                                    wy[sverts[vi60]] = oy60;
                                                                }
                                                                for (tf63 = 0; tf63 < cut.triangle_count; ++tf63) {
                                                                    uint32_t i0, i1, i2;
                                                                    double d00, d01, d10, d11, j00, j01, j10, j11, detj, jf2;
                                                                    if (tarea60[tf63] <= 0.0) continue;
                                                                    i0 = cut.indices[3 * tf63]; i1 = cut.indices[3 * tf63 + 1]; i2 = cut.indices[3 * tf63 + 2];
                                                                    d00 = wx[i1] - wx[i0]; d01 = wx[i2] - wx[i0];
                                                                    d10 = wy[i1] - wy[i0]; d11 = wy[i2] - wy[i0];
                                                                    j00 = d00 * tinv0060[tf63] + d01 * tinv1060[tf63];
                                                                    j01 = d00 * tinv0160[tf63] + d01 * tinv1160[tf63];
                                                                    j10 = d10 * tinv0060[tf63] + d11 * tinv1060[tf63];
                                                                    j11 = d10 * tinv0160[tf63] + d11 * tinv1160[tf63];
                                                                    detj = j00 * j11 - j01 * j10;
                                                                    if (detj < md60) md60 = detj;
                                                                    jf2 = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11;
                                                                    enew60 += tarea60[tf63] * jf2 * (1.0 + lam60 / (detj * detj + eps60));
                                                                }
                                                                if ((eps60 > 0.0 || md60 > 1e-9) && enew60 < energy60) accepted60 = 1;
                                                                else hh60 *= 0.5;
                                                            }
                                                            if (!accepted60) {
                                                                for (vi60 = 0; vi60 < V; ++vi60) { wx[vi60] = svx60[vi60]; wy[vi60] = svy60[vi60]; }
                                                                for (vi60 = 0; vi60 < nsvert; ++vi60) { repx[vi60] = srepx60[vi60]; repy[vi60] = srepy60[vi60]; }
                                                                break;
                                                            }
                                                        }
                                                        if (getenv("FQ_DEBUG") && iter60 % 20 == 0)
                                                            fprintf(stderr, "fq: SLIMcont stage=%d iter=%d energy=%.6g mindet=%.6g lam=%.3g\n",
                                                                    stage60, iter60, energy60, mindet60, lam60);
                                                    }
                                                }
                                            }
                                            if (getenv("FQ_DEBUG")) {
                                                size_t nf61 = 0, tf64;
                                                for (tf64 = 0; tf64 < cut.triangle_count; ++tf64) {
                                                    uint32_t a64 = cut.indices[3 * tf64], b64 = cut.indices[3 * tf64 + 1], c64 = cut.indices[3 * tf64 + 2];
                                                    if ((wx[b64] - wx[a64]) * (wy[c64] - wy[a64]) - (wx[c64] - wx[a64]) * (wy[b64] - wy[a64]) < 0.0) ++nf61;
                                                }
                                                fprintf(stderr, "fq: SLIM continuation flips=%zu\n", nf61);
                                            }
                                        }
                                        free(tpx60); free(tpy60); free(tqx60); free(tqy60);
                                        free(tinv0060); free(tinv0160); free(tinv1060); free(tinv1160); free(tarea60);
                                        free(gwx60); free(gwy60); free(grepx60); free(grepy60);
                                        free(svx60); free(svy60); free(srepx60); free(srepy60);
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
                                                    if (trials70++ > 100000) break;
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
                                    if (nf4 == 0 && cut.triangle_count > 0) {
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
                                if (cone_rep) {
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
                                if (!getenv("FQ_NO_P4") && !getenv("FQ_P4_EARLY")) {
                                    int p4rc = fq_p4_reduced_solve(&cut, nsvert, sidx, sverts,
                                                                   sroot, storoot, rpin, pin_kind,
                                                                   repx, repy, wx, wy);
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
                    if (getenv("FQ_RING")) {
                        size_t rr = 0; double mp = 0.0, mc = 0.0;
                        if (fq_ring_measure(&cut, beta, pairs, np, lscm.uvs,
                                            &rr, &mp, &mc) == GEOMLIB_MESH_SUCCESS)
                            fprintf(stderr, "fq: rings=%zu max|transverse period|=%.6g max|circ|=%.6g\n",
                                    rr, mp, mc);
                    }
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
                    if (!getenv("FQ_NO_SEAM_UNT")) {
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
                    free(pairs);
                }
                free(jumps);
            }
        }
        /* Interior-only reduced system with the boundary values fixed. */
        if (hard_seam_applied) {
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
         * toward the guaranteed-injective Tutte map as little as possible. */
        {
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
            after = getenv("FQ_NO_REPAIR") ? fq_count_flips(&cut, u, v)
                                           : fq_repair_flips(&cut, isb, u, v, 50);
            /* Never overwrite a hard-seam map with the Tutte map: Tutte does
             * not preserve the seam transitions u(side1) = R^k u(side0) + t,
             * so QEx can no longer identify the seam sides (measured on the
             * torus: seam unmatched and deg1 jump, the leftover seam loop is
             * then capped into a sphere). FQ_HARD_TUTTE restores the old
             * behaviour for A/B testing. */
            if ((!(auv2 > 1e-12) || after > 0) && !getenv("FQ_NO_TUTTE_FALLBACK") &&
                !(hard_seam_applied && !getenv("FQ_HARD_TUTTE"))) {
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
        if (abs_area > 1e-12 && target > 0.0 && !getenv("FQ_HARD_SEAM")) {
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
        if (getenv("FQ_SEAM_FOLD") && seams && ns > 0 && orig) {
            int32_t *jumps6 = NULL;
            if (geomlib_orientation_field_seam_jumps(&work, &field, seams, ns, &jumps6) == GEOMLIB_MESH_SUCCESS && jumps6) {
                fq_seam_pair *pairs6 = NULL;
                size_t np6 = 0;
                if (fq_build_seam_pairs(&cut, orig, seams, ns, jumps6, &pairs6, &np6) == GEOMLIB_MESH_SUCCESS && pairs6 && np6 > 0) {
                    int32_t *ptx6 = (int32_t *)malloc(np6 * sizeof(int32_t));
                    int32_t *pty6 = (int32_t *)malloc(np6 * sizeof(int32_t));
                    foldpair5 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                    if (ptx6 && pty6 && foldpair5) {
                        size_t pi6;
                        for (pi6 = 0; pi6 < np6; ++pi6) {
                            fq_seam_pair *p = &pairs6[pi6];
                            int k = ((p->k % 4) + 4) % 4;
                            double ax = u[p->a0], ay = v[p->a0];
                            double rax, ray;
                            switch (k) {
                                case 0: rax = ax; ray = ay; break;
                                case 1: rax = -ay; ray = ax; break;
                                case 2: rax = -ax; ray = -ay; break;
                                default: rax = ay; ray = -ax; break;
                            }
                            ptx6[pi6] = (int32_t)floor((u[p->a1] - rax) + 0.5);
                            pty6[pi6] = (int32_t)floor((v[p->a1] - ray) + 0.5);
                        }
                        {
                            size_t nfold = 0;
                        for (tf = 0; tf < cut.triangle_count; ++tf) {
                            int e5, fold_e = -1;
                            for (e5 = 0; e5 < 3 && fold_e < 0; ++e5) {
                                uint32_t ev0 = cut.indices[3 * tf + (size_t)e5];
                                uint32_t ev1 = cut.indices[3 * tf + (size_t)((e5 + 1) % 3)];
                                size_t pj;
                                for (pj = 0; pj < np6; ++pj) {
                                    fq_seam_pair *p = &pairs6[pj];
                                    if ((ev0 == p->a1 && ev1 == p->b1) || (ev0 == p->b1 && ev1 == p->a1)) {
                                        fold_e = (int)pj;
                                        break;
                                    }
                                }
                            }
                            if (fold_e >= 0) { ++nfold; foldpair5[tf] = fold_e; } else { foldpair5[tf] = -1; }
                        }
                        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: fold strip tris=%zu pairs=%zu\n", nfold, np6);
                        }
                    }
                    ptx5g = ptx6; pty5g = pty6; pairs5g = pairs6; np5g = np6; (void)np5g;
                }
            }
            free(jumps6);
        }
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
    /* P5: canonical seam welding. Corner grid points whose best covering
     * triangle touches a side1 seam edge are keyed by their inverse-transition
     * image; cells whose corners share one such transition are keyed likewise.
     * Emission then uses canonical cells/corners, so a quad straddling the
     * seam is emitted once with welded corners. Gated on FQ_HARD_SEAM (the
     * transitions are exact only then); falls back to raw keys on failure. */
    if (getenv("FQ_HARD_SEAM") && getenv("FQ_SEAM_FOLD") && seams && ns > 0 && orig && nverts > 0) {
        int32_t *jumps5 = NULL;
        if (geomlib_orientation_field_seam_jumps(&work, &field, seams, ns, &jumps5) == GEOMLIB_MESH_SUCCESS && jumps5) {
            fq_seam_pair *pairs5 = NULL;
            size_t np5 = 0;
            if (fq_build_seam_pairs(&cut, orig, seams, ns, jumps5, &pairs5, &np5) == GEOMLIB_MESH_SUCCESS && pairs5 && np5 > 0) {
                int32_t *ptx5 = (int32_t *)malloc(np5 * sizeof(int32_t));
                int32_t *pty5 = (int32_t *)malloc(np5 * sizeof(int32_t));
                int *cassoc = (int *)malloc((corners.cap ? corners.cap : 1) * sizeof(int));
                ckeys5 = (uint64_t *)malloc((corners.cap ? corners.cap : 1) * sizeof(uint64_t));
                fq_weldent *wents = (fq_weldent *)malloc((corners.count ? corners.count : 1) * sizeof(fq_weldent));
                geomlib_vec3 *newverts = (geomlib_vec3 *)malloc((nverts ? nverts : 1) * sizeof(geomlib_vec3));
                int weld_ok = 0;
                if (ptx5 && pty5 && cassoc && ckeys5 && wents && newverts &&
                    fq_map_init(&ccon, corners.count * 2 + 16, 1) == GEOMLIB_MESH_SUCCESS &&
                    fq_map_init(&ccells, cells.count * 2 + 16, 0) == GEOMLIB_MESH_SUCCESS) {
                    size_t pi5, slot5;
                    size_t nw = 0, ng = 0;
                    for (pi5 = 0; pi5 < np5; ++pi5) {
                        fq_seam_pair *p = &pairs5[pi5];
                        int k = ((p->k % 4) + 4) % 4;
                        double ax = u[p->a0], ay = v[p->a0];
                        double rax, ray;
                        switch (k) {
                            case 0: rax = ax; ray = ay; break;
                            case 1: rax = -ay; ray = ax; break;
                            case 2: rax = -ax; ray = -ay; break;
                            default: rax = ay; ray = -ax; break;
                        }
                        ptx5[pi5] = (int32_t)floor((u[p->a1] - rax) + 0.5);
                        pty5[pi5] = (int32_t)floor((v[p->a1] - ray) + 0.5);
                    }
                    /* BFS partition of cut triangles by nearest seam segment:
                     * side1 regions carry their pair index, side0 regions -1. */
                    int *trilabel = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                    int *tridist = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                    if (trilabel) {
                        size_t tf;
                        int *tqueue = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                        size_t *tdeg = (size_t *)calloc(cut.triangle_count + 1, sizeof(size_t));
                        int *tnbr = NULL;
                        size_t *tfill = NULL;
                        qm_edgeset bes5;
                        memset(&bes5, 0, sizeof(bes5));
                        for (tf = 0; tf < cut.triangle_count; ++tf) trilabel[tf] = -2;
                        for (tf = 0; tf < cut.triangle_count; ++tf) {
                            int e5;
                            for (e5 = 0; e5 < 3; ++e5) {
                                uint32_t ev0 = cut.indices[3 * tf + (size_t)e5];
                                uint32_t ev1 = cut.indices[3 * tf + (size_t)((e5 + 1) % 3)];
                                size_t pj;
                                for (pj = 0; pj < np5; ++pj) {
                                    fq_seam_pair *p = &pairs5[pj];
                                    if ((ev0 == p->a1 && ev1 == p->b1) || (ev0 == p->b1 && ev1 == p->a1)) {
                                        if (trilabel[tf] == -2) trilabel[tf] = (int)pj;
                                        break;
                                    }
                                    if ((ev0 == p->a0 && ev1 == p->b0) || (ev0 == p->b0 && ev1 == p->a0)) {
                                        if (trilabel[tf] == -2) trilabel[tf] = -1;
                                        break;
                                    }
                                }
                            }
                        }
                        if (qm_build_edges(&cut, &bes5) == GEOMLIB_MESH_SUCCESS) {
                            size_t ei;
                            for (ei = 0; ei < bes5.count; ++ei)
                                if (bes5.edges[ei].f1 != QM_INVALID) {
                                    tdeg[bes5.edges[ei].f0 + 1]++;
                                    tdeg[bes5.edges[ei].f1 + 1]++;
                                }
                            {
                                size_t t7;
                                for (t7 = 0; t7 < cut.triangle_count; ++t7) tdeg[t7 + 1] += tdeg[t7];
                            }
                            tnbr = (int *)malloc((tdeg[cut.triangle_count] ? tdeg[cut.triangle_count] : 1) * sizeof(int));
                            tfill = (size_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(size_t));
                            if (tnbr && tfill && tqueue) {
                                size_t t7, qh5 = 0, qt5 = 0;
                                for (t7 = 0; t7 < cut.triangle_count; ++t7) tfill[t7] = tdeg[t7];
                                for (ei = 0; ei < bes5.count; ++ei)
                                    if (bes5.edges[ei].f1 != QM_INVALID) {
                                        tnbr[tfill[bes5.edges[ei].f0]++] = (int)bes5.edges[ei].f1;
                                        tnbr[tfill[bes5.edges[ei].f1]++] = (int)bes5.edges[ei].f0;
                                    }
                                for (tf = 0; tf < cut.triangle_count; ++tf)
                                    if (trilabel[tf] != -2) tqueue[qt5++] = (int)tf;
                                while (qh5 < qt5) {
                                    int cur5 = tqueue[qh5++];
                                    size_t ee;
                                    for (ee = tdeg[cur5]; ee < tdeg[cur5 + 1]; ++ee) {
                                        int nb5 = tnbr[ee];
                                        if (trilabel[nb5] != -2) continue;
                                        trilabel[nb5] = trilabel[cur5];
                                        if (tridist) tridist[nb5] = tridist[cur5] + 1;
                                        tqueue[qt5++] = nb5;
                                    }
                                }
                                for (tf = 0; tf < cut.triangle_count; ++tf)
                                    if (trilabel[tf] == -2) trilabel[tf] = -1;
                            }
                        }
                        qm_edgeset_free(&bes5);
                        free(tnbr); free(tfill); free(tqueue);
                        free(tdeg);
                    }
                    for (slot5 = 0; slot5 < corners.cap; ++slot5) {
                        uint64_t rawkey;
                        int assoc = -1;
                        if (!corners.used[slot5] || corners.val[slot5] == UINT32_MAX) continue;
                        rawkey = corners.keys[slot5];
                        {
                            uint32_t t5 = corners.tri[slot5];
                            if (trilabel && t5 < cut.triangle_count) {
                                int lab = trilabel[t5];
                                int dst = tridist ? tridist[t5] : 99;
                                if (corners.fold && corners.fold[slot5]) assoc = -2;
                                else if (lab >= 0 && dst <= 2) assoc = lab;
                            }
                        }
                        cassoc[slot5] = assoc;
                        if (assoc >= 0) {
                            fq_seam_pair *p = &pairs5[assoc];
                            int k = ((p->k % 4) + 4) % 4;
                            int invk = (4 - k) & 3;
                            int32_t qx = fq_key_i(rawkey) - ptx5[assoc];
                            int32_t qy = fq_key_j(rawkey) - pty5[assoc];
                            int32_t cx, cy;
                            switch (invk) {
                                case 0: cx = qx; cy = qy; break;
                                case 1: cx = -qy; cy = qx; break;
                                case 2: cx = -qx; cy = -qy; break;
                                default: cx = qy; cy = -qx; break;
                            }
                            ckeys5[slot5] = fq_key(cx, cy);
                        } else {
                            ckeys5[slot5] = rawkey;
                        }
                        wents[nw].key = ckeys5[slot5];
                        wents[nw].assoc = assoc;
                        wents[nw].idx = corners.val[slot5];
                        ++nw;
                    }
                    free(trilabel); free(tridist);
                    qsort(wents, nw, sizeof(fq_weldent), fq_weldent_cmp);
                    {
                        size_t w5;
                        for (w5 = 0; w5 < nw;) {
                            size_t w6 = w5 + 1;
                            int created5 = 0;
                            size_t cslot;
                            while (w6 < nw && wents[w6].key == wents[w5].key) ++w6;
                            newverts[ng] = overts[wents[w5].idx];
                            cslot = fq_map_slot(&ccon, wents[w5].key, &created5);
                            if (cslot == SIZE_MAX) { weld_ok = 0; ng = nw + 1; break; }
                            ccon.val[cslot] = (uint32_t)ng;
                            ++ng;
                            w5 = w6;
                        }
                        if (ng <= nw) weld_ok = 1;
                    }
                    if (weld_ok) {
                        free(overts);
                        overts = newverts;
                        newverts = NULL;
                        nverts = ng;
                        seam_welded = 1;
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr, "fq: seam weld corners=%zu groups=%zu cells=%zu->%zu\n",
                                    nw, ng, cells.count, ccells.count);
                    } else {
                        fq_map_free(&ccon);
                        fq_map_free(&ccells);
                    }
                }
                free(ptx5); free(pty5); free(cassoc); free(wents); free(newverts);
                free(pairs5);
            }
            free(jumps5);
        }
    }

    /* P5 QEx-style tracing (gated by FQ_QEX): trace integer grid edges
     * through cut triangles on the original surface; seam-edge nodes are
     * merged across the seam by edge parameter (same original point), so
     * traced edges continue across seams via the (R^k,t) transition;
     * faces are walked as half-edge cycles with seam-frame rotation. */
    if (getenv("FQ_QEX") && seams && ns > 0 && orig) {
        int32_t *jumpsq = NULL;
        if (geomlib_orientation_field_seam_jumps(&work, &field, seams, ns, &jumpsq) == GEOMLIB_MESH_SUCCESS && jumpsq) {
            fq_seam_pair *pairsq = NULL;
            size_t npq = 0;
            if (fq_build_seam_pairs(&cut, orig, seams, ns, jumpsq, &pairsq, &npq) == GEOMLIB_MESH_SUCCESS && pairsq && npq > 0) {
                if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: QEx pairs npq=%zu ns=%zu\n", npq, ns);
                int32_t *ptxq = (int32_t *)malloc(npq * sizeof(int32_t));
                int32_t *ptyq = (int32_t *)malloc(npq * sizeof(int32_t));
                fq_qnode *nodes = NULL;
                fq_qhalf *halfs = NULL;
                int *nalias = NULL;
                size_t nnodes = 0, ncapq = 0, nhalf = 0, hcapq = 0, nacap = 0;
                int *vnode = NULL;
                qm_edgeset besq;
                fq_map emap = {0}, segmap = {0}, latmap = {0}, posmap = {0};
                int **enodes = NULL;
                double **ets = NULL;
                int *en_n = NULL;
                geomlib_vec3 *qverts = NULL;
                uint32_t *qoquads = NULL;
                int *out_id = NULL;
                size_t *outdeg = NULL, *outoff = NULL;
                double *qexn = NULL, *qexe = NULL, *qexey = NULL;
                int *outlist = NULL;
                uint8_t *hvisited = NULL;
                int qok = 0;
                memset(&besq, 0, sizeof(besq));
                if (ptxq && ptyq) {
                    size_t piq;
                    for (piq = 0; piq < npq; ++piq) {
                        fq_seam_pair *p = &pairsq[piq];
                        int k = ((p->k % 4) + 4) % 4;
                        double ax = u[p->a0], ay = v[p->a0];
                        double rax, ray;
                        switch (k) {
                            case 0: rax = ax; ray = ay; break;
                            case 1: rax = -ay; ray = ax; break;
                            case 2: rax = -ax; ray = -ay; break;
                            default: rax = ay; ray = -ax; break;
                        }
                        ptxq[piq] = (int32_t)floor((u[p->a1] - rax) + 0.5);
                        ptyq[piq] = (int32_t)floor((v[p->a1] - ray) + 0.5);
                        (void)ptxq; (void)ptyq;
                    }
                    if (qm_build_edges(&cut, &besq) == GEOMLIB_MESH_SUCCESS && besq.count > 0 &&
                        fq_map_init(&emap, besq.count * 2 + 16, 1) == GEOMLIB_MESH_SUCCESS &&
                        fq_map_init(&segmap, cut.triangle_count * 8 + 16, 1) == GEOMLIB_MESH_SUCCESS &&
                        fq_map_init(&latmap, cut.triangle_count * 2 + 16, 1) == GEOMLIB_MESH_SUCCESS) {
                        size_t ei;
                        enodes = (int **)calloc(besq.count, sizeof(int *));
                        ets = (double **)calloc(besq.count, sizeof(double *));
                        en_n = (int *)calloc(besq.count, sizeof(int));
                        vnode = (int *)malloc((work.vertex_count ? work.vertex_count : 1) * sizeof(int));
                        if (enodes && ets && en_n && vnode) {
                            size_t vi2;
                            for (vi2 = 0; vi2 < work.vertex_count; ++vi2) vnode[vi2] = -1;
                            for (ei = 0; ei < besq.count; ++ei) {
                                uint64_t ek = fq_key(besq.edges[ei].v0 < besq.edges[ei].v1 ? (int32_t)besq.edges[ei].v0 : (int32_t)besq.edges[ei].v1,
                                                     besq.edges[ei].v0 < besq.edges[ei].v1 ? (int32_t)besq.edges[ei].v1 : (int32_t)besq.edges[ei].v0);
                                int created5 = 0;
                                size_t eslot = fq_map_slot(&emap, ek, &created5);
                                if (eslot == SIZE_MAX) { qok = 0; break; }
                                emap.val[eslot] = (uint32_t)ei;
                            }
                            if (ei == besq.count) qok = 1;
                        }
                        if (qok) {
                            size_t ei;
                            for (ei = 0; ei < besq.count && qok; ++ei) {
                                uint32_t va = besq.edges[ei].v0, vb = besq.edges[ei].v1;
                                double ua = u[va], ub = u[vb], wa = v[va], wb = v[vb];
                                double *ts = NULL;
                                size_t nts = 0, tcap = 0;
                                int kk3;
                                double lo, hi;
                                lo = ua < ub ? ua : ub; hi = ua < ub ? ub : ua;
                                for (kk3 = (int)ceil(lo + 1e-9); kk3 <= (int)floor(hi - 1e-9); ++kk3) {
                                    if (fabs(ub - ua) < 1e-30) break;
                                    {
                                        double t = ((double)kk3 - ua) / (ub - ua);
                                        if (t > 1e-9 && t < 1.0 - 1e-9) {
                                            if (nts >= tcap) { size_t nc = tcap ? tcap * 2 : 8; double *na = (double *)realloc(ts, nc * sizeof(double)); if (!na) { qok = 0; break; } ts = na; tcap = nc; }
                                            ts[nts++] = t;
                                        }
                                    }
                                }
                                lo = wa < wb ? wa : wb; hi = wa < wb ? wb : wa;
                                for (kk3 = (int)ceil(lo + 1e-9); kk3 <= (int)floor(hi - 1e-9); ++kk3) {
                                    if (fabs(wb - wa) < 1e-30) break;
                                    {
                                        double t = ((double)kk3 - wa) / (wb - wa);
                                        if (t > 1e-9 && t < 1.0 - 1e-9) {
                                            if (nts >= tcap) { size_t nc = tcap ? tcap * 2 : 8; double *na = (double *)realloc(ts, nc * sizeof(double)); if (!na) { qok = 0; break; } ts = na; tcap = nc; }
                                            ts[nts++] = t;
                                        }
                                    }
                                }
                                if (!qok) { free(ts); break; }
                                /* sort + dedup ts */
                                {
                                    size_t a2, b2;
                                    for (a2 = 0; a2 < nts; ++a2)
                                        for (b2 = a2 + 1; b2 < nts; ++b2)
                                            if (ts[b2] < ts[a2]) { double tt = ts[a2]; ts[a2] = ts[b2]; ts[b2] = tt; }
                                    {
                                        size_t w2 = 0;
                                        for (a2 = 0; a2 < nts; ++a2) {
                                            if (w2 > 0 && fabs(ts[a2] - ts[w2 - 1]) < 1e-9) continue;
                                            ts[w2++] = ts[a2];
                                        }
                                        nts = w2;
                                    }
                                }
                                if (nts > 1024) { free(ts); ets[ei] = NULL; en_n[ei] = 0; qok = 0; break; }
                                ets[ei] = ts;
                                en_n[ei] = (int)nts;
                                if (nts > 0) {
                                    size_t a2;
                                    enodes[ei] = (int *)malloc(nts * sizeof(int));
                                    if (!enodes[ei]) { qok = 0; break; }
                                    for (a2 = 0; a2 < nts; ++a2) {
                                        fq_qnode nd;
                                        size_t nid = nnodes;
                                        nd.x = cut.vertices[va].x + (cut.vertices[vb].x - cut.vertices[va].x) * ts[a2];
                                        nd.y = cut.vertices[va].y + (cut.vertices[vb].y - cut.vertices[va].y) * ts[a2];
                                        nd.z = cut.vertices[va].z + (cut.vertices[vb].z - cut.vertices[va].z) * ts[a2];
                                        nd.u = ua + (ub - ua) * ts[a2];
                                        nd.v = wa + (wb - wa) * ts[a2];
                                        nd.frame = -1;
                                        {
                                            size_t pj4;
                                            for (pj4 = 0; pj4 < npq; ++pj4) {
                                                fq_seam_pair *pp = &pairsq[pj4];
                                                if ((va == pp->a0 && vb == pp->b0) || (va == pp->b0 && vb == pp->a0) ||
                                                    (va == pp->a1 && vb == pp->b1) || (va == pp->b1 && vb == pp->a1)) {
                                                    nd.frame = (int)pj4;
                                                    break;
                                                }
                                            }
                                        }
                                        if (!fq_qnode_push(&nodes, &nnodes, &ncapq, nd)) { qok = 0; break; }
                                        if (nnodes > nacap) {
                                            size_t nc = nacap ? nacap * 2 : 256;
                                            int *na = (int *)realloc(nalias, nc * sizeof(int));
                                            if (!na) { qok = 0; break; }
                                            nalias = na; nacap = nc;
                                        }
                                        nalias[nid] = (int)nid;
                                        enodes[ei][a2] = (int)nid;
                                    }
                                }
                            }
                        }
                        /* merge seam edge nodes by parameter along orig a->b */
                        if (qok) {
                            size_t piq;
                            size_t seam_unmatched = 0;
                            for (piq = 0; piq < npq; ++piq) {
                                fq_seam_pair *p = &pairsq[piq];
                                uint64_t k0 = fq_key(p->a0 < p->b0 ? (int32_t)p->a0 : (int32_t)p->b0,
                                                     p->a0 < p->b0 ? (int32_t)p->b0 : (int32_t)p->a0);
                                uint64_t k1 = fq_key(p->a1 < p->b1 ? (int32_t)p->a1 : (int32_t)p->b1,
                                                     p->a1 < p->b1 ? (int32_t)p->b1 : (int32_t)p->a1);
                                size_t s0 = fq_map_find(&emap, k0), s1 = fq_map_find(&emap, k1);
                                int e0, e1;
                                if (s0 == SIZE_MAX || s1 == SIZE_MAX) continue;
                                e0 = (int)emap.val[s0]; e1 = (int)emap.val[s1];
                                {
                                    /* sort (t_orig,node) lists ascending in orig a->b direction */
                                    double tbuf0[512], tbuf1[512];
                                    int idbuf0[512], idbuf1[512];
                                    int n0 = en_n[e0], n1 = en_n[e1], i0, i1, ja, jb;
                                    if (n0 > 512 || n1 > 512) { seam_unmatched += (size_t)(n0 > n1 ? n0 - n1 : n1 - n0); continue; }
                                    for (ja = 0; ja < n0; ++ja) {
                                        tbuf0[ja] = besq.edges[e0].v0 == p->a0 ? ets[e0][ja] : 1.0 - ets[e0][ja];
                                        idbuf0[ja] = enodes[e0][ja];
                                    }
                                    for (ja = 0; ja < n1; ++ja) {
                                        tbuf1[ja] = besq.edges[e1].v0 == p->a1 ? ets[e1][ja] : 1.0 - ets[e1][ja];
                                        idbuf1[ja] = enodes[e1][ja];
                                    }
                                    for (ja = 0; ja < n0; ++ja)
                                        for (jb = ja + 1; jb < n0; ++jb)
                                            if (tbuf0[jb] < tbuf0[ja]) { double td = tbuf0[ja]; tbuf0[ja] = tbuf0[jb]; tbuf0[jb] = td; int ti = idbuf0[ja]; idbuf0[ja] = idbuf0[jb]; idbuf0[jb] = ti; }
                                    for (ja = 0; ja < n1; ++ja)
                                        for (jb = ja + 1; jb < n1; ++jb)
                                            if (tbuf1[jb] < tbuf1[ja]) { double td = tbuf1[ja]; tbuf1[ja] = tbuf1[jb]; tbuf1[jb] = td; int ti = idbuf1[ja]; idbuf1[ja] = idbuf1[jb]; idbuf1[jb] = ti; }
                                    i0 = 0; i1 = 0;
                                    while (i0 < n0 && i1 < n1) {
                                        if (fabs(tbuf0[i0] - tbuf1[i1]) < 1e-6) {
                                            nalias[idbuf1[i1]] = idbuf0[i0];
                                            ++i0; ++i1;
                                        } else if (tbuf0[i0] < tbuf1[i1]) { ++seam_unmatched; ++i0; }
                                        else { ++seam_unmatched; ++i1; }
                                    }
                                    seam_unmatched += (size_t)((n0 - i0) + (n1 - i1));
                                    if (getenv("FQ_DEBUG") && seam_unmatched > 0 && piq == npq - 1)
                                        fprintf(stderr, "fq: QEx seam unmatched=%zu\n", seam_unmatched);
                                }
                            }
                        }
                    }
                }
                /* Slit-pair rank alias (P5): fq_unpinch splits seam-tip
                 * fans, creating pairs of cut-boundary edges over the same
                 * orig edge that are absent from the seams list (hence from
                 * pairsq). Their endpoint UVs are unconstrained by the
                 * hard-seam solve, so fam crossings sit at different orig
                 * parameters on the two copies and the 1e-6 param merge
                 * above never aliases them: segments terminate degree-1.
                 * Alias crossings of such slit pairs by rank (nearest-t
                 * greedy, |dt| <= 0.15 in orig parameter) so segments share
                 * canonical nodes. Measured: MIQ rows deg1 -> 0, dead walks
                 * -> 0, topology unchanged; gated to this FQ_QEX block
                 * (FQ_NO_SLIT_ALIAS=1 disables). */
                if (qok && !getenv("FQ_NO_SLIT_ALIAS")) {
                    size_t slit_alias = 0, slit_pairs = 0, ei_s;
                    for (ei_s = 0; ei_s < besq.count; ++ei_s) {
                        uint32_t oa_s, ob_s;
                        size_t ej_s, pj_s;
                        int is_seam_s = 0, mate_s = -1;
                        if (besq.edges[ei_s].f1 != QM_INVALID) continue;
                        oa_s = orig[besq.edges[ei_s].v0]; ob_s = orig[besq.edges[ei_s].v1];
                        for (pj_s = 0; pj_s < npq; ++pj_s) {
                            fq_seam_pair *pp = &pairsq[pj_s];
                            if ((pp->orig_a == oa_s && pp->orig_b == ob_s) ||
                                (pp->orig_a == ob_s && pp->orig_b == oa_s)) { is_seam_s = 1; break; }
                        }
                        if (is_seam_s) continue;
                        for (ej_s = ei_s + 1; ej_s < besq.count; ++ej_s) {
                            uint32_t pa_s, pb_s;
                            if (besq.edges[ej_s].f1 != QM_INVALID) continue;
                            pa_s = orig[besq.edges[ej_s].v0]; pb_s = orig[besq.edges[ej_s].v1];
                            if ((pa_s == oa_s && pb_s == ob_s) || (pa_s == ob_s && pb_s == oa_s)) { mate_s = (int)ej_s; break; }
                        }
                        if (mate_s < 0) continue;
                        ++slit_pairs;
                        {
                            double tb0[512], tb1[512];
                            int id0[512], id1[512];
                            int n0s = en_n[ei_s], n1s = en_n[mate_s], ja_s, jb_s;
                            if (n0s > 512 || n1s > 512) continue;
                            for (ja_s = 0; ja_s < n0s; ++ja_s) {
                                int nd_s = enodes[ei_s][ja_s];
                                while (nalias[nd_s] != nd_s) nd_s = nalias[nd_s];
                                tb0[ja_s] = orig[besq.edges[ei_s].v0] == oa_s ? ets[ei_s][ja_s] : 1.0 - ets[ei_s][ja_s];
                                id0[ja_s] = nd_s;
                            }
                            for (ja_s = 0; ja_s < n1s; ++ja_s) {
                                int nd_s = enodes[mate_s][ja_s];
                                while (nalias[nd_s] != nd_s) nd_s = nalias[nd_s];
                                tb1[ja_s] = orig[besq.edges[mate_s].v0] == oa_s ? ets[mate_s][ja_s] : 1.0 - ets[mate_s][ja_s];
                                id1[ja_s] = nd_s;
                            }
                            for (ja_s = 0; ja_s < n0s; ++ja_s)
                                for (jb_s = ja_s + 1; jb_s < n0s; ++jb_s)
                                    if (tb0[jb_s] < tb0[ja_s]) { double td = tb0[ja_s]; tb0[ja_s] = tb0[jb_s]; tb0[jb_s] = td; int ti = id0[ja_s]; id0[ja_s] = id0[jb_s]; id0[jb_s] = ti; }
                            for (ja_s = 0; ja_s < n1s; ++ja_s)
                                for (jb_s = ja_s + 1; jb_s < n1s; ++jb_s)
                                    if (tb1[jb_s] < tb1[ja_s]) { double td = tb1[ja_s]; tb1[ja_s] = tb1[jb_s]; tb1[jb_s] = td; int ti = id1[ja_s]; id1[ja_s] = id1[jb_s]; id1[jb_s] = ti; }
                            if (n0s == n1s) {
                                for (ja_s = 0; ja_s < n0s; ++ja_s) {
                                    double dd_s = tb0[ja_s] > tb1[ja_s] ? tb0[ja_s] - tb1[ja_s] : tb1[ja_s] - tb0[ja_s];
                                    if (dd_s <= 0.15 && id0[ja_s] != id1[ja_s]) { nalias[id1[ja_s]] = id0[ja_s]; ++slit_alias; }
                                }
                            } else {
                                uint8_t used1[512];
                                int ia_s;
                                memset(used1, 0, sizeof(used1));
                                for (ia_s = 0; ia_s < n0s; ++ia_s) {
                                    int best_s = -1; double bd_s = 0.15;
                                    for (jb_s = 0; jb_s < n1s; ++jb_s) {
                                        double dd_s;
                                        if (used1[jb_s]) continue;
                                        dd_s = tb0[ia_s] > tb1[jb_s] ? tb0[ia_s] - tb1[jb_s] : tb1[jb_s] - tb0[ia_s];
                                        if (dd_s <= bd_s) { bd_s = dd_s; best_s = jb_s; }
                                    }
                                    if (best_s >= 0) { used1[best_s] = 1; if (id0[ia_s] != id1[best_s]) { nalias[id1[best_s]] = id0[ia_s]; ++slit_alias; } }
                                }
                            }
                        }
                    }
                    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: QEx slit pairs=%zu alias=%zu\n", slit_pairs, slit_alias);
                }
                /* merge duplicate traced nodes by 3D position: seam-paired
                 * enodes whose parameter match failed, and enodes coinciding
                 * with original vertices, must share one canonical node or
                 * segments terminate at different ids for the same point. */
                if (qok) {
                    double ptol_ = 2e-6;
                    if (fq_map_init(&posmap, nnodes * 2 + 16, 1) != GEOMLIB_MESH_SUCCESS) { qok = 0; }
                    else {
                        size_t ni_;
                        for (ni_ = 0; ni_ < nnodes; ++ni_) {
                            double px_ = nodes[ni_].x, py_ = nodes[ni_].y, pz_ = nodes[ni_].z;
                            long ix_ = (long)floor(px_ / ptol_), iy_ = (long)floor(py_ / ptol_), iz_ = (long)floor(pz_ / ptol_);
                            int merged_ = 0, dx_, dy_, dz_;
                            for (dx_ = -1; dx_ <= 1 && !merged_; ++dx_)
                                for (dy_ = -1; dy_ <= 1 && !merged_; ++dy_)
                                    for (dz_ = -1; dz_ <= 1 && !merged_; ++dz_) {
                                        uint64_t kk_ = fq_qpos_key(((double)(ix_ + dx_) + 0.5) * ptol_, ((double)(iy_ + dy_) + 0.5) * ptol_, ((double)(iz_ + dz_) + 0.5) * ptol_, ptol_);
                                        size_t sl_ = fq_map_find(&posmap, kk_);
                                        if (sl_ != SIZE_MAX) {
                                            size_t pj_ = posmap.val[sl_];
                                            double ddx_ = nodes[pj_].x - px_, ddy_ = nodes[pj_].y - py_, ddz_ = nodes[pj_].z - pz_;
                                            if (ddx_ * ddx_ + ddy_ * ddy_ + ddz_ * ddz_ < ptol_ * ptol_) {
                                                int ri_ = (int)ni_, rj_ = (int)pj_;
                                                while (nalias[ri_] != ri_) ri_ = nalias[ri_];
                                                while (nalias[rj_] != rj_) rj_ = nalias[rj_];
                                                if (ri_ != rj_) nalias[rj_] = ri_;
                                                merged_ = 1;
                                            }
                                        }
                                    }
                            if (!merged_) {
                                int cr_ = 0;
                                uint64_t kk_ = fq_qpos_key(px_, py_, pz_, ptol_);
                                size_t sl_ = fq_map_slot(&posmap, kk_, &cr_);
                                if (sl_ != SIZE_MAX && cr_) posmap.val[sl_] = (uint32_t)ni_;
                            }
                        }
                        {
                            size_t ni2_;
                            for (ni2_ = 0; ni2_ < nnodes; ++ni2_) {
                                int r_ = (int)ni2_;
                                while (nalias[r_] != r_) r_ = nalias[r_];
                                nalias[ni2_] = r_;
                            }
                        }
                        /* prefill vnode from existing nodes at original vertices */
                        {
                            size_t cv_;
                            for (cv_ = 0; cv_ < cut.vertex_count; ++cv_) {
                                int ov_ = (int)orig[cv_];
                                double px_, py_, pz_;
                                long ix_, iy_, iz_;
                                int dx_, dy_, dz_, done_ = 0;
                                if (ov_ < 0 || ov_ >= (int)work.vertex_count) continue;
                                if (vnode[ov_] >= 0) continue;
                                px_ = cut.vertices[cv_].x; py_ = cut.vertices[cv_].y; pz_ = cut.vertices[cv_].z;
                                ix_ = (long)floor(px_ / ptol_); iy_ = (long)floor(py_ / ptol_); iz_ = (long)floor(pz_ / ptol_);
                                for (dx_ = -1; dx_ <= 1 && !done_; ++dx_)
                                    for (dy_ = -1; dy_ <= 1 && !done_; ++dy_)
                                        for (dz_ = -1; dz_ <= 1 && !done_; ++dz_) {
                                            uint64_t kk_ = fq_qpos_key(((double)(ix_ + dx_) + 0.5) * ptol_, ((double)(iy_ + dy_) + 0.5) * ptol_, ((double)(iz_ + dz_) + 0.5) * ptol_, ptol_);
                                            size_t sl_ = fq_map_find(&posmap, kk_);
                                            if (sl_ != SIZE_MAX) {
                                                size_t pj_ = posmap.val[sl_];
                                                double ddx_ = nodes[pj_].x - px_, ddy_ = nodes[pj_].y - py_, ddz_ = nodes[pj_].z - pz_;
                                                if (ddx_ * ddx_ + ddy_ * ddy_ + ddz_ * ddz_ < ptol_ * ptol_) {
                                                    vnode[ov_] = nalias[pj_];
                                                    done_ = 1;
                                                }
                                            }
                                        }
                            }
                        }
                    }
                }
                /* segment construction per triangle */
                if (qok) {
                    size_t tf;
                    for (tf = 0; tf < cut.triangle_count && qok; ++tf) {
                        uint32_t fv[3];
                        double U[3], Vv[3];
                        int kk2, fam;
                        for (kk2 = 0; kk2 < 3; ++kk2) {
                            fv[kk2] = cut.indices[3 * tf + (size_t)kk2];
                            U[kk2] = u[fv[kk2]];
                            Vv[kk2] = v[fv[kk2]];
                        }
                        for (fam = 0; fam < 2; ++fam) {
                            double mn = fam == 0 ? (U[0] < U[1] ? (U[0] < U[2] ? U[0] : U[2]) : (U[1] < U[2] ? U[1] : U[2]))
                                                 : (Vv[0] < Vv[1] ? (Vv[0] < Vv[2] ? Vv[0] : Vv[2]) : (Vv[1] < Vv[2] ? Vv[1] : Vv[2]));
                            double mx = fam == 0 ? (U[0] > U[1] ? (U[0] > U[2] ? U[0] : U[2]) : (U[1] > U[2] ? U[1] : U[2]))
                                                 : (Vv[0] > Vv[1] ? (Vv[0] > Vv[2] ? Vv[0] : Vv[2]) : (Vv[1] > Vv[2] ? Vv[1] : Vv[2]));
                            int line0 = (int)ceil(mn - 1e-9), line1 = (int)floor(mx + 1e-9);
                            int ln;
                            for (ln = line0; ln <= line1 && qok; ++ln) {
                                int stops_nid[64];
                                double stops_s[64];
                                int nstop = 0, le;
                                int collinear = -1;
                                double smin = 0, smax = 0;
                                for (le = 0; le < 3; ++le) {
                                    uint32_t va = fv[le], vb = fv[(le + 1) % 3];
                                    double ca = fam == 0 ? U[le] : Vv[le];
                                    double cb = fam == 0 ? U[(le + 1) % 3] : Vv[(le + 1) % 3];
                                    double sa = fam == 0 ? Vv[le] : U[le];
                                    double sb = fam == 0 ? Vv[(le + 1) % 3] : U[(le + 1) % 3];
                                    if (fabs(ca - (double)ln) < 1e-12 && fabs(cb - (double)ln) < 1e-12) {
                                        collinear = le;
                                        continue;
                                    }
                                    if (!((ca - (double)ln) * (cb - (double)ln) < 0 ||
                                          fabs(ca - (double)ln) < 1e-12 || fabs(cb - (double)ln) < 1e-12))
                                        continue;
                                    {
                                        double t = fabs(cb - ca) < 1e-30 ? 0.0 : ((double)ln - ca) / (cb - ca);
                                        int nid = -1;
                                        if (t < 1e-9) {
                                            int ov = (int)orig[va];
                                            if (ov < 0 || ov >= (int)work.vertex_count) { qok = 0; break; }
                                            nid = vnode[ov];
                                            if (nid < 0) {
                                                fq_qnode nd;
                                                size_t nnid = nnodes;
                                                nd.x = cut.vertices[va].x; nd.y = cut.vertices[va].y; nd.z = cut.vertices[va].z;
                                                nd.u = u[va]; nd.v = v[va]; nd.frame = -1;
                                                if (!fq_qnode_push(&nodes, &nnodes, &ncapq, nd)) { qok = 0; break; }
                                                if (nnodes > nacap) {
                                                    size_t nc = nacap ? nacap * 2 : 256;
                                                    int *na = (int *)realloc(nalias, nc * sizeof(int));
                                                    if (!na) { qok = 0; break; }
                                                    nalias = na; nacap = nc;
                                                }
                                                nalias[nnid] = (int)nnid;
                                                vnode[ov] = (int)nnid;
                                                nid = (int)nnid;
                                            } else nid = nalias[nid];
                                        } else if (t > 1.0 - 1e-9) {
                                            int ov = (int)orig[vb];
                                            if (ov < 0 || ov >= (int)work.vertex_count) { qok = 0; break; }
                                            nid = vnode[ov];
                                            if (nid < 0) {
                                                fq_qnode nd;
                                                size_t nnid = nnodes;
                                                nd.x = cut.vertices[vb].x; nd.y = cut.vertices[vb].y; nd.z = cut.vertices[vb].z;
                                                nd.u = u[vb]; nd.v = v[vb]; nd.frame = -1;
                                                if (!fq_qnode_push(&nodes, &nnodes, &ncapq, nd)) { qok = 0; break; }
                                                if (nnodes > nacap) {
                                                    size_t nc = nacap ? nacap * 2 : 256;
                                                    int *na = (int *)realloc(nalias, nc * sizeof(int));
                                                    if (!na) { qok = 0; break; }
                                                    nalias = na; nacap = nc;
                                                }
                                                nalias[nnid] = (int)nnid;
                                                vnode[ov] = (int)nnid;
                                                nid = (int)nnid;
                                            } else nid = nalias[nid];
                                        } else {
                                            uint64_t ek = fq_key(va < vb ? (int32_t)va : (int32_t)vb,
                                                                 va < vb ? (int32_t)vb : (int32_t)va);
                                            size_t eslot = fq_map_find(&emap, ek);
                                            int ei2, besti = -1;
                                            double bestd = 1e100, tb;
                                            if (eslot == SIZE_MAX) { qok = 0; break; }
                                            ei2 = (int)emap.val[eslot];
                                            tb = besq.edges[ei2].v0 == va ? t : 1.0 - t;
                                            {
                                                int ti3;
                                                for (ti3 = 0; ti3 < en_n[ei2]; ++ti3) {
                                                    double dd = fabs(ets[ei2][ti3] - tb);
                                                    if (dd < bestd) { bestd = dd; besti = ti3; }
                                                }
                                            }
                                            if (besti < 0) { qok = 0; break; }
                                            nid = nalias[enodes[ei2][besti]];
                                        }
                                        {
                                            int dup = 0, si3;
                                            for (si3 = 0; si3 < nstop; ++si3) if (stops_nid[si3] == nid) dup = 1;
                                            if (!dup && nstop < 64) {
                                                stops_nid[nstop] = nid;
                                                stops_s[nstop] = sa + (sb - sa) * t;
                                                ++nstop;
                                            }
                                        }
                                    }
                                }
                                if (!qok) break;
                                if (collinear >= 0) {
                                    uint32_t va = fv[collinear], vb = fv[(collinear + 1) % 3];
                                    int need = 0, si3;
                                    need = 1;
                                    (void)need;
                                    for (si3 = 0; si3 < nstop; ++si3) {
                                        smin = si3 == 0 ? stops_s[si3] : (stops_s[si3] < smin ? stops_s[si3] : smin);
                                        smax = si3 == 0 ? stops_s[si3] : (stops_s[si3] > smax ? stops_s[si3] : smax);
                                    }
                                    (void)va; (void)vb;
                                    if (nstop == 0) continue;
                                    /* split the coincident segment at every edge-crossing
                                     * node along this mesh edge (else cells merge across it) */
                                    {
                                        uint64_t ek9 = fq_key(va < vb ? (int32_t)va : (int32_t)vb,
                                                              va < vb ? (int32_t)vb : (int32_t)va);
                                        size_t es9 = fq_map_find(&emap, ek9);
                                        if (es9 != SIZE_MAX) {
                                            int ei9 = (int)emap.val[es9];
                                            double sa9 = fam == 0 ? Vv[collinear] : U[collinear];
                                            double sb9 = fam == 0 ? Vv[(collinear + 1) % 3] : U[(collinear + 1) % 3];
                                            int ti9;
                                            for (ti9 = 0; ti9 < en_n[ei9]; ++ti9) {
                                                double tt9 = besq.edges[ei9].v0 == va ? ets[ei9][ti9] : 1.0 - ets[ei9][ti9];
                                                int nid9 = nalias[enodes[ei9][ti9]];
                                                int dup9 = 0, sj9;
                                                for (sj9 = 0; sj9 < nstop; ++sj9) if (stops_nid[sj9] == nid9) dup9 = 1;
                                                if (!dup9 && nstop < 64) {
                                                    stops_nid[nstop] = nid9;
                                                    stops_s[nstop] = sa9 + (sb9 - sa9) * tt9;
                                                    ++nstop;
                                                }
                                            }
                                        }
                                    }
                                } else {
                                    if (nstop < 2) continue;
                                    smin = stops_s[0]; smax = stops_s[0];
                                    {
                                        int si3;
                                        for (si3 = 1; si3 < nstop; ++si3) {
                                            if (stops_s[si3] < smin) smin = stops_s[si3];
                                            if (stops_s[si3] > smax) smax = stops_s[si3];
                                        }
                                    }
                                }
                                /* interior lattice points on this line inside tri */
                                {
                                    int mm, si3;
                                    int lmin = (int)ceil(smin - 1e-9), lmax = (int)floor(smax + 1e-9);
                                    for (mm = lmin; mm <= lmax; ++mm) {
                                        double px = fam == 0 ? (double)ln : (double)mm;
                                        double py = fam == 0 ? (double)mm : (double)ln;
                                        double w[3];
                                        fq_bary_d(px, py, U[0], Vv[0], U[1], Vv[1], U[2], Vv[2], w);
                                        if (w[0] <= 1e-9 || w[1] <= 1e-9 || w[2] <= 1e-9) continue;
                                        {
                                            uint64_t lk = ((uint64_t)(uint32_t)tf << 42) |
                                                          ((uint64_t)(uint32_t)(fam == 0 ? ln + 1048576 : mm + 1048576) << 21) |
                                                          (uint32_t)(fam == 0 ? mm + 1048576 : ln + 1048576);
                                            size_t lslot = fq_map_find(&latmap, lk);
                                            int nid;
                                            if (lslot != SIZE_MAX) {
                                                nid = latmap.val[lslot];
                                            } else {
                                                fq_qnode nd;
                                                size_t nnid = nnodes;
                                                int created5 = 0;
                                                nd.x = w[0] * cut.vertices[fv[0]].x + w[1] * cut.vertices[fv[1]].x + w[2] * cut.vertices[fv[2]].x;
                                                nd.y = w[0] * cut.vertices[fv[0]].y + w[1] * cut.vertices[fv[1]].y + w[2] * cut.vertices[fv[2]].y;
                                                nd.z = w[0] * cut.vertices[fv[0]].z + w[1] * cut.vertices[fv[1]].z + w[2] * cut.vertices[fv[2]].z;
                                                nd.u = px; nd.v = py; nd.frame = -1;
                                                if (!fq_qnode_push(&nodes, &nnodes, &ncapq, nd)) { qok = 0; break; }
                                                if (nnodes > nacap) {
                                                    size_t nc = nacap ? nacap * 2 : 256;
                                                    int *na = (int *)realloc(nalias, nc * sizeof(int));
                                                    if (!na) { qok = 0; break; }
                                                    nalias = na; nacap = nc;
                                                }
                                                nalias[nnid] = (int)nnid;
                                                lslot = fq_map_slot(&latmap, lk, &created5);
                                                if (lslot == SIZE_MAX) { qok = 0; break; }
                                                latmap.val[lslot] = (uint32_t)nnid;
                                                nid = (int)nnid;
                                            }
                                            if (!qok) break;
                                            {
                                                int dup = 0;
                                                for (si3 = 0; si3 < nstop; ++si3) if (stops_nid[si3] == nid) dup = 1;
                                                if (!dup && nstop < 64) {
                                                    stops_nid[nstop] = nid;
                                                    stops_s[nstop] = (double)mm;
                                                    ++nstop;
                                                }
                                            }
                                        }
                                    }
                                    if (!qok) break;
                                }
                                if (nstop < 2) continue;
                                /* sort stops by s */
                                {
                                    int si3, sj3;
                                    for (si3 = 0; si3 < nstop; ++si3)
                                        for (sj3 = si3 + 1; sj3 < nstop; ++sj3)
                                            if (stops_s[sj3] < stops_s[si3]) {
                                                double td = stops_s[si3]; stops_s[si3] = stops_s[sj3]; stops_s[sj3] = td;
                                                int tn = stops_nid[si3]; stops_nid[si3] = stops_nid[sj3]; stops_nid[sj3] = tn;
                                            }
                                }
                                {
                                    int si3;
                                    for (si3 = 0; si3 + 1 < nstop; ++si3) {
                                        int a3 = stops_nid[si3], b3 = stops_nid[si3 + 1];
                                        uint64_t sk;
                                        size_t sslot;
                                        int created5 = 0;
                                        fq_qhalf h1, h2;
                                        if (a3 == b3) continue;
                                        sk = a3 < b3 ? (((uint64_t)(uint32_t)a3 << 32) | (uint32_t)b3)
                                                     : (((uint64_t)(uint32_t)b3 << 32) | (uint32_t)a3);
                                        sslot = fq_map_slot(&segmap, sk, &created5);
                                        if (sslot == SIZE_MAX) { qok = 0; break; }
                                        /* NOTE: segments sharing both endpoints in adjacent
                                         * triangles are distinct traced edges (digon) and
                                         * must both be kept; dedup would create valence-1 nodes. */
                                        (void)created5;
                                        segmap.val[sslot] = 1;
                                        h1.from = a3; h1.to = b3; h1.tri = (int)tf;
                                        h1.du = fam == 0 ? 0.0f : 1.0f; h1.dv = fam == 0 ? 1.0f : 0.0f;
                                        h2.from = b3; h2.to = a3; h2.tri = (int)tf;
                                        h2.du = -h1.du; h2.dv = -h1.dv;
                                        if (!fq_qhalf_push(&halfs, &nhalf, &hcapq, h1) ||
                                            !fq_qhalf_push(&halfs, &nhalf, &hcapq, h2)) { qok = 0; break; }
                                    }
                                    if (!qok) break;
                                }
                            }
                            if (!qok) break;
                        }
                        if (!qok) break;
                    }
                }
                fq_map_free(&posmap);
                /* merge parallel duplicate segments (digons) when endpoint
                 * degrees allow it, so digon faces do not leave boundary */
                if (!getenv("FQ_NODIGON") && qok && nhalf > 0 && nnodes > 0) {
                    fq_map segmap2 = {0};
                    size_t *sdeg = (size_t *)calloc(nnodes ? nnodes : 1, sizeof(size_t));
                    uint8_t *segdead2 = (uint8_t *)calloc(nhalf / 2 + 1, 1);
                    if (sdeg && segdead2 &&
                        fq_map_init(&segmap2, nhalf + 16, 1) == GEOMLIB_MESH_SUCCESS) {
                        size_t si6, ndead2 = 0;
                        for (si6 = 0; si6 + 1 < nhalf; si6 += 2) {
                            sdeg[halfs[si6].from]++;
                            sdeg[halfs[si6].to]++;
                        }
                        for (si6 = 0; si6 + 1 < nhalf; si6 += 2) {
                            int a3 = halfs[si6].from, b3 = halfs[si6].to;
                            uint64_t sk = a3 < b3 ? (((uint64_t)(uint32_t)a3 << 32) | (uint32_t)b3)
                                                 : (((uint64_t)(uint32_t)b3 << 32) | (uint32_t)a3);
                            size_t sslot = fq_map_find(&segmap2, sk);
                            if (sslot == SIZE_MAX) {
                                int created6 = 0;
                                sslot = fq_map_slot(&segmap2, sk, &created6);
                                if (sslot == SIZE_MAX) { qok = 0; break; }
                                segmap2.val[sslot] = (uint32_t)(si6 / 2);
                            } else if (sdeg[a3] > 2 && sdeg[b3] > 2) {
                                segdead2[si6 / 2] = 1;
                                sdeg[a3]--;
                                sdeg[b3]--;
                                ++ndead2;
                            }
                        }
                        if (qok && ndead2 > 0) {
                            size_t r6 = 0, w6 = 0;
                            while (r6 + 1 < nhalf) {
                                if (!segdead2[r6 / 2]) {
                                    halfs[w6] = halfs[r6];
                                    halfs[w6 + 1] = halfs[r6 + 1];
                                    w6 += 2;
                                }
                                r6 += 2;
                            }
                            nhalf = w6;
                        }
                        if (getenv("FQ_DEBUG") && qok)
                            fprintf(stderr, "fq: QEx digon merges=%zu\n", ndead2);
                    }
                    fq_map_free(&segmap2);
                    free(sdeg); free(segdead2);
                }
                if (getenv("FQ_DEBUG") && qok && nhalf > 0 && nnodes > 0) {
                    size_t *degA_ = (size_t *)calloc(nnodes, sizeof(size_t));
                    size_t histA_[16];
                    size_t hiA_, niA_, shown1_ = 0, shown3_ = 0;
                    int sh_;
                    for (sh_ = 0; sh_ < 16; ++sh_) histA_[sh_] = 0;
                    if (degA_) {
                        for (hiA_ = 0; hiA_ + 1 < nhalf; hiA_ += 2) {
                            degA_[halfs[hiA_].from]++;
                            degA_[halfs[hiA_].to]++;
                        }
                        for (niA_ = 0; niA_ < nnodes; ++niA_) {
                            size_t dg_ = degA_[niA_] < 15 ? degA_[niA_] : 15;
                            histA_[dg_]++;
                        }
                        fprintf(stderr, "fq: AUDIT deg hist:");
                        for (sh_ = 0; sh_ < 16; ++sh_) if (histA_[sh_]) fprintf(stderr, " d%d=%zu", sh_, histA_[sh_]);
                        fprintf(stderr, " nodes=%zu halfs=%zu\n", nnodes, nhalf);
                        for (niA_ = 0; niA_ < nnodes; ++niA_) {
                            if (degA_[niA_] == 1 && shown1_ < 10) {
                                size_t hhA_;
                                fprintf(stderr, "fq: AUDIT deg1 node=%zu uv=(%.4f,%.4f) frame=%d xyz=(%.4f,%.4f,%.4f)\n",
                                        niA_, nodes[niA_].u, nodes[niA_].v, nodes[niA_].frame, nodes[niA_].x, nodes[niA_].y, nodes[niA_].z);
                                for (hhA_ = 0; hhA_ < nhalf; ++hhA_) {
                                    if (halfs[hhA_].from == (int)niA_ || halfs[hhA_].to == (int)niA_) {
                                        fprintf(stderr, "fq: AUDIT   seg half=%zu tri=%d from=%d to=%d d=(%.0f,%.0f) tou=%.3f tov=%.3f\n",
                                                hhA_, halfs[hhA_].tri, halfs[hhA_].from, halfs[hhA_].to,
                                                (double)halfs[hhA_].du, (double)halfs[hhA_].dv,
                                                nodes[halfs[hhA_].to].u, nodes[halfs[hhA_].to].v);
                                    }
                                }
                                {
                                    size_t eiA_;
                                    for (eiA_ = 0; eiA_ < besq.count; ++eiA_) {
                                        int tiA_;
                                        for (tiA_ = 0; tiA_ < en_n[eiA_]; ++tiA_) {
                                            if (nalias[enodes[eiA_][tiA_]] == (int)niA_) {
                                                size_t tfA_;
                                                fprintf(stderr, "fq: AUDIT   enode edge=%zu v0=%u v1=%u t=%.4f uv0=(%.3f,%.3f) uv1=(%.3f,%.3f)\n",
                                                        eiA_, besq.edges[eiA_].v0, besq.edges[eiA_].v1, ets[eiA_][tiA_],
                                                        u[besq.edges[eiA_].v0], v[besq.edges[eiA_].v0], u[besq.edges[eiA_].v1], v[besq.edges[eiA_].v1]);
                                                for (tfA_ = 0; tfA_ < cut.triangle_count; ++tfA_) {
                                                    int leA_;
                                                    for (leA_ = 0; leA_ < 3; ++leA_) {
                                                        uint32_t ev0_ = cut.indices[3 * tfA_ + (size_t)leA_];
                                                        uint32_t ev1_ = cut.indices[3 * tfA_ + (size_t)((leA_ + 1) % 3)];
                                                        if ((ev0_ == besq.edges[eiA_].v0 && ev1_ == besq.edges[eiA_].v1) ||
                                                            (ev0_ == besq.edges[eiA_].v1 && ev1_ == besq.edges[eiA_].v0))
                                                            fprintf(stderr, "fq: AUDIT   edge in tri=%zu uv=(%.3f,%.3f)(%.3f,%.3f)(%.3f,%.3f)\n",
                                                                    tfA_, u[cut.indices[3*tfA_]], v[cut.indices[3*tfA_]],
                                                                    u[cut.indices[3*tfA_+1]], v[cut.indices[3*tfA_+1]],
                                                                    u[cut.indices[3*tfA_+2]], v[cut.indices[3*tfA_+2]]);
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                                ++shown1_;
                            } else if (degA_[niA_] == 3 && shown3_ < 10) {
                                fprintf(stderr, "fq: AUDIT deg3 node=%zu uv=(%.4f,%.4f) frame=%d xyz=(%.4f,%.4f,%.4f)\n",
                                        niA_, nodes[niA_].u, nodes[niA_].v, nodes[niA_].frame, nodes[niA_].x, nodes[niA_].y, nodes[niA_].z);
                                ++shown3_;
                            }
                            if (shown1_ >= 10 && shown3_ >= 10) break;
                        }
                        free(degA_);
                    }
                }
                /* prune dangling traced segments (valence-1 endpoints) iteratively */
                if (getenv("FQ_PRUNE") && qok && nhalf > 0 && nnodes > 0) {
                    uint8_t *segdead = (uint8_t *)calloc(nhalf / 2 + 1, 1);
                    size_t *degq = (size_t *)malloc((nnodes ? nnodes : 1) * sizeof(size_t));
                    if (segdead && degq) {
                        int changed2 = 1;
                        while (changed2) {
                            size_t hi3, ni3;
                            changed2 = 0;
                            for (ni3 = 0; ni3 < nnodes; ++ni3) degq[ni3] = 0;
                            for (hi3 = 0; hi3 + 1 < nhalf; hi3 += 2) {
                                if (segdead[hi3 / 2]) continue;
                                degq[halfs[hi3].from]++;
                                degq[halfs[hi3].to]++;
                            }
                            for (hi3 = 0; hi3 + 1 < nhalf; hi3 += 2) {
                                if (segdead[hi3 / 2]) continue;
                                if (degq[halfs[hi3].from] == 1 || degq[halfs[hi3].to] == 1) {
                                    segdead[hi3 / 2] = 1;
                                    changed2 = 1;
                                }
                            }
                        }
                        {
                            size_t r2 = 0, w2 = 0;
                            while (r2 + 1 < nhalf) {
                                if (!segdead[r2 / 2]) {
                                    halfs[w2] = halfs[r2];
                                    halfs[w2 + 1] = halfs[r2 + 1];
                                    w2 += 2;
                                }
                                r2 += 2;
                            }
                            nhalf = w2;
                        }
                    }
                    free(segdead); free(degq);
                }
                /* face walking */
                if (qok && nhalf > 0 && nnodes > 0) {
                    size_t nq = 0, qcapq = 0;
                    size_t nfail = 0, nskip = 0, nemit = 0, ndead = 0, nrepeat = 0, nlong = 0, fan_skip = 0;
                    size_t skiph[20] = {0};
                    uint32_t *splitx = (uint32_t *)malloc(1024 * sizeof(uint32_t));
                    uint32_t *splity = (uint32_t *)malloc(1024 * sizeof(uint32_t));
                    uint32_t *splitma = (uint32_t *)malloc(1024 * sizeof(uint32_t));
                    uint32_t *splitmb = (uint32_t *)malloc(1024 * sizeof(uint32_t));
                    size_t nsplit = 0;
                    const double PIQ = 3.141592653589793;
                    qexn = (double *)calloc(3 * (nnodes ? nnodes : 1), sizeof(double));
                    qexe = (double *)calloc(3 * (nnodes ? nnodes : 1), sizeof(double));
                    qexey = (double *)calloc(3 * (nnodes ? nnodes : 1), sizeof(double));
                    if (qexn && qexe && qexey) {
                        int *lasttri = (int *)malloc((nnodes ? nnodes : 1) * sizeof(int));
                        size_t hi8, ni8;
                        if (lasttri) {
                            for (ni8 = 0; ni8 < nnodes; ++ni8) lasttri[ni8] = -1;
                            for (hi8 = 0; hi8 < nhalf; ++hi8) {
                                uint32_t f8 = (uint32_t)halfs[hi8].tri;
                                geomlib_vec3 p0 = cut.vertices[cut.indices[3 * (size_t)f8]];
                                geomlib_vec3 p1 = cut.vertices[cut.indices[3 * (size_t)f8 + 1]];
                                geomlib_vec3 p2 = cut.vertices[cut.indices[3 * (size_t)f8 + 2]];
                                geomlib_vec3 nn8 = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0));
                                int ends8[2];
                                int e8;
                                ends8[0] = halfs[hi8].from;
                                ends8[1] = halfs[hi8].to;
                                for (e8 = 0; e8 < 2; ++e8) {
                                    int nd8 = ends8[e8];
                                    if (lasttri[nd8] != (int)f8) {
                                        lasttri[nd8] = (int)f8;
                                        qexn[3 * (size_t)nd8] += nn8.x;
                                        qexn[3 * (size_t)nd8 + 1] += nn8.y;
                                        qexn[3 * (size_t)nd8 + 2] += nn8.z;
                                    }
                                }
                            }
                            free(lasttri);
                        }
                        for (ni8 = 0; ni8 < nnodes; ++ni8) {
                            double nx = qexn[3 * ni8], ny = qexn[3 * ni8 + 1], nz = qexn[3 * ni8 + 2];
                            double nl = sqrt(nx * nx + ny * ny + nz * nz);
                            double ax2, ay2, az2, exx, exy, exz, el;
                            if (nl < 1e-20) { nx = 0.0; ny = 0.0; nz = 1.0; nl = 1.0; }
                            nx /= nl; ny /= nl; nz /= nl;
                            qexn[3 * ni8] = nx; qexn[3 * ni8 + 1] = ny; qexn[3 * ni8 + 2] = nz;
                            if (fabs(nx) < 0.9) { ax2 = 1.0; ay2 = 0.0; az2 = 0.0; }
                            else { ax2 = 0.0; ay2 = 1.0; az2 = 0.0; }
                            exx = ay2 * nz - az2 * ny;
                            exy = az2 * nx - ax2 * nz;
                            exz = ax2 * ny - ay2 * nx;
                            el = sqrt(exx * exx + exy * exy + exz * exz);
                            if (el < 1e-20) { exx = 1.0; exy = 0.0; exz = 0.0; el = 1.0; }
                            exx /= el; exy /= el; exz /= el;
                            qexe[3 * ni8] = exx; qexe[3 * ni8 + 1] = exy; qexe[3 * ni8 + 2] = exz;
                            qexey[3 * ni8] = ny * exz - nz * exy;
                            qexey[3 * ni8 + 1] = nz * exx - nx * exz;
                            qexey[3 * ni8 + 2] = nx * exy - ny * exx;
                        }
                    }
                    outdeg = (size_t *)calloc(nnodes ? nnodes : 1, sizeof(size_t));
                    out_id = (int *)malloc((nnodes ? nnodes : 1) * sizeof(int));
                    size_t qvcapq = nnodes ? nnodes : 1;
                    qverts = (geomlib_vec3 *)malloc((nnodes ? nnodes : 1) * sizeof(geomlib_vec3));
                    qoquads = (uint32_t *)malloc(4096 * sizeof(uint32_t));
                    hvisited = (uint8_t *)calloc(nhalf ? nhalf : 1, 1);
                    if (outdeg && out_id && qverts && qoquads && hvisited && qexn && qexe && qexey) {
                        size_t hi2;
                        for (hi2 = 0; hi2 < nhalf; ++hi2) outdeg[halfs[hi2].from]++;
                        outoff = (size_t *)malloc((nnodes + 1) * sizeof(size_t));
                        outlist = (int *)malloc((nhalf ? nhalf : 1) * sizeof(int));
                        if (outoff && outlist) {
                            size_t ni2;
                            size_t *fillq = (size_t *)malloc((nnodes ? nnodes : 1) * sizeof(size_t));
                            outoff[0] = 0;
                            for (ni2 = 0; ni2 < nnodes; ++ni2) outoff[ni2 + 1] = outoff[ni2] + outdeg[ni2];
                            if (fillq) {
                                for (ni2 = 0; ni2 < nnodes; ++ni2) fillq[ni2] = outoff[ni2];
                                for (hi2 = 0; hi2 < nhalf; ++hi2) outlist[fillq[halfs[hi2].from]++] = (int)hi2;
                                free(fillq);
                                qcapq = 1024;
                                for (ni2 = 0; ni2 < nnodes; ++ni2) out_id[ni2] = -1;
                                {
                                    size_t nvq = 0;
                                    int **defv_ = NULL, **defs_ = NULL;
                                    int *defnw_ = NULL;
                                    size_t ndef_ = 0, defcap_ = 0;
                                    size_t h0;
                                    for (h0 = 0; h0 < nhalf; ++h0) {
                                        int verts[256];
                                        int steps[256];
                                        int nw = 0, closed = 0, cur;
                                        size_t guard = 0;
                                        if (hvisited[h0]) continue;
                                        cur = (int)h0;
                                        while (guard++ < 512) {
                                            int bnode;
                                            double ain, bestrel = -1e100;
                                            int best = -1;
                                            size_t ee;
                                            hvisited[cur] = 1;
                                            if (nw >= 256) { ++nlong; break; }
                                            verts[nw] = halfs[cur].from;
                                            steps[nw] = cur;
                                            ++nw;
                                            bnode = halfs[cur].to;
                                            {
                                                double dinx9 = nodes[halfs[cur].to].x - nodes[halfs[cur].from].x;
                                                double diny9 = nodes[halfs[cur].to].y - nodes[halfs[cur].from].y;
                                                double dinz9 = nodes[halfs[cur].to].z - nodes[halfs[cur].from].z;
                                                ain = atan2(dinx9 * qexey[3 * (size_t)bnode] + diny9 * qexey[3 * (size_t)bnode + 1] + dinz9 * qexey[3 * (size_t)bnode + 2],
                                                          dinx9 * qexe[3 * (size_t)bnode] + diny9 * qexe[3 * (size_t)bnode + 1] + dinz9 * qexe[3 * (size_t)bnode + 2]);
                                            }
                                            for (ee = outoff[bnode]; ee < outoff[bnode + 1]; ++ee) {
                                                int cand = outlist[ee];
                                                double cdx = nodes[halfs[cand].to].x - nodes[bnode].x;
                                                double cdy = nodes[halfs[cand].to].y - nodes[bnode].y;
                                                double cdz = nodes[halfs[cand].to].z - nodes[bnode].z;
                                                double rel;
                                                rel = atan2(cdx * qexey[3 * (size_t)bnode] + cdy * qexey[3 * (size_t)bnode + 1] + cdz * qexey[3 * (size_t)bnode + 2],
                                                          cdx * qexe[3 * (size_t)bnode] + cdy * qexe[3 * (size_t)bnode + 1] + cdz * qexe[3 * (size_t)bnode + 2]) - ain;
                                                while (rel <= -PIQ) rel += 2.0 * PIQ;
                                                while (rel > PIQ) rel -= 2.0 * PIQ;
                                                if (rel < PIQ - 1e-9 && rel > bestrel) {
                                                    bestrel = rel;
                                                    best = cand;
                                                }
                                            }
                                            if (best < 0) {
                                                ++ndead;
                                                break;
                                            }
                                            if (best == (int)h0) { closed = 1; break; }
                                            if (hvisited[best]) { ++nrepeat; break; }
                                            cur = best;
                                        }
                                        if (!closed || nw < 3) {
                                            int ui9;
                                            for (ui9 = 0; ui9 < nw; ++ui9) hvisited[steps[ui9]] = 0;
                                            ++nfail;
                                            continue;
                                        }
                                        {
                                            int corners[256];
                                            int iscorn_[256];
                                            int ncorn = 0, ci9;
                                            for (ci9 = 0; ci9 < nw; ++ci9) iscorn_[ci9] = 0;
                                            for (ci9 = 0; ci9 < nw; ++ci9) {
                                                int hin = steps[(ci9 + nw - 1) % nw];
                                                int hout = steps[ci9];
                                                double idx = (double)halfs[hin].du, idy = (double)halfs[hin].dv;
                                                double odx = (double)halfs[hout].du, ody = (double)halfs[hout].dv;
                                                double cross, dot;
                                                int fe9 = nodes[verts[ci9]].frame;
                                                if (fe9 >= 0 && (size_t)fe9 < npq) {
                                                    int si3 = fq_tri_seam_side(&cut, pairsq, npq, (uint32_t)halfs[hin].tri, (size_t)fe9);
                                                    int sc3 = fq_tri_seam_side(&cut, pairsq, npq, (uint32_t)halfs[hout].tri, (size_t)fe9);
                                                    if (si3 >= 0 && sc3 >= 0 && sc3 != si3) {
                                                        int kk = ((pairsq[fe9].k % 4) + 4) % 4;
                                                        if (si3 == 0 && sc3 == 1) fq_rot_vec((4 - kk) & 3, &odx, &ody);
                                                        else fq_rot_vec(kk, &odx, &ody);
                                                    }
                                                }
                                                cross = idx * ody - idy * odx;
                                                dot = idx * odx + idy * ody;
                                                if (fabs(cross) < 1e-9 && dot > 0) continue;
                                                corners[ncorn] = verts[ci9];
                                                iscorn_[ci9] = 1;
                                                ++ncorn;
                                            }
                                            if (ncorn != 4) {
                                                ++nskip;
                                                skiph[ncorn < 20 ? ncorn : 19]++;
                                                if (getenv("FQ_DEBUG") && (ncorn <= 3 || ncorn >= 6)) {
                                                    size_t totbad_ = 0; int sh_ = 0;
                                                    for (sh_ = 0; sh_ < 20; ++sh_) totbad_ += skiph[sh_];
                                                    if (totbad_ <= 12) {
                                                        int bi_;
                                                        fprintf(stderr, "fq: BADFACE ncorn=%d nw=%d\n", ncorn, nw);
                                                        for (bi_ = 0; bi_ < nw; ++bi_) {
                                                            int hin_ = steps[(bi_ + nw - 1) % nw];
                                                            int hout_ = steps[bi_];
                                                            double odx_ = (double)halfs[hout_].du, ody_ = (double)halfs[hout_].dv;
                                                            double idx_ = (double)halfs[hin_].du, idy_ = (double)halfs[hin_].dv;
                                                            int fe_ = nodes[verts[bi_]].frame;
                                                            int si_ = -9, sc_ = -9, kk_ = -9;
                                                            if (fe_ >= 0 && (size_t)fe_ < npq) {
                                                                si_ = fq_tri_seam_side(&cut, pairsq, npq, (uint32_t)halfs[hin_].tri, (size_t)fe_);
                                                                sc_ = fq_tri_seam_side(&cut, pairsq, npq, (uint32_t)halfs[hout_].tri, (size_t)fe_);
                                                                kk_ = ((pairsq[fe_].k % 4) + 4) & 3;
                                                                if (si_ >= 0 && sc_ >= 0 && sc_ != si_) {
                                                                    if (si_ == 0 && sc_ == 1) fq_rot_vec((4 - kk_) & 3, &odx_, &ody_);
                                                                    else fq_rot_vec(kk_, &odx_, &ody_);
                                                                }
                                                            }
                                                            fprintf(stderr, "  v=%d uv=(%.4f,%.4f) frame=%d(k=%d si=%d sc=%d) in tri=%d d=(%.0f,%.0f) out tri=%d d=(%.0f,%.0f) odT=(%.0f,%.0f) cross=%.0f dot=%.0f\n",
                                                                    verts[bi_], nodes[verts[bi_]].u, nodes[verts[bi_]].v, nodes[verts[bi_]].frame, kk_, si_, sc_,
                                                                    halfs[hin_].tri, (double)halfs[hin_].du, (double)halfs[hin_].dv,
                                                                    halfs[hout_].tri, (double)halfs[hout_].du, (double)halfs[hout_].dv,
                                                                    odx_, ody_, idx_ * ody_ - idy_ * odx_, idx_ * odx_ + idy_ * ody_);
                                                        }
                                                    }
                                                }
                                                {
                                                    int split_done_ = 0;
                                                    if (ncorn > 4) {
                                                        int pref_[513];
                                                        int pp_, qq_;
                                                        pref_[0] = 0;
                                                        for (pp_ = 0; pp_ < 2 * nw; ++pp_) pref_[pp_ + 1] = pref_[pp_] + iscorn_[pp_ % nw];
                                                        for (pp_ = 0; pp_ < nw && !split_done_; ++pp_) {
                                                            if (iscorn_[pp_]) continue;
                                                            for (qq_ = pp_ + 1; qq_ < pp_ + nw && !split_done_; ++qq_) {
                                                                int qpos_ = qq_ % nw;
                                                                int cb_, co_;
                                                                if (iscorn_[qpos_]) continue;
                                                                if (qq_ - pp_ >= nw) break;
                                                                cb_ = pref_[qq_] - pref_[pp_ + 1];
                                                                co_ = ncorn - cb_;
                                                                if (cb_ == 4 && co_ == 4) {
                                                                    int qnodes_[2][4];
                                                                    int qcnt_[2];
                                                                    int tt_, rr_;
                                                                    qcnt_[0] = 0; qcnt_[1] = 0;
                                                                    for (tt_ = pp_ + 1; tt_ < qq_; ++tt_)
                                                                        if (iscorn_[tt_ % nw] && qcnt_[0] < 4) qnodes_[0][qcnt_[0]++] = verts[tt_ % nw];
                                                                    for (tt_ = qq_ + 1; tt_ < pp_ + nw; ++tt_)
                                                                        if (iscorn_[tt_ % nw] && qcnt_[1] < 4) qnodes_[1][qcnt_[1]++] = verts[tt_ % nw];
                                                                    if (qcnt_[0] == 4 && qcnt_[1] == 4) {
                                                                        for (rr_ = 0; rr_ < 2; ++rr_) {
                                                                            uint32_t qv_[4];
                                                                            int dup_ = 0, uu_;
                                                                            for (uu_ = 0; uu_ < 4; ++uu_) {
                                                                                int nd_ = qnodes_[rr_][uu_];
                                                                                int vv_;
                                                                                if (out_id[nd_] < 0) {
                                                                                    if ((size_t)nvq >= qvcapq) {
                                                                                        size_t nc3_ = qvcapq * 2;
                                                                                        geomlib_vec3 *na3_ = (geomlib_vec3 *)realloc(qverts, nc3_ * sizeof(geomlib_vec3));
                                                                                        if (!na3_) { qok = 0; break; }
                                                                                        qverts = na3_; qvcapq = nc3_;
                                                                                    }
                                                                                    out_id[nd_] = (int)nvq;
                                                                                    qverts[nvq].x = nodes[nd_].x;
                                                                                    qverts[nvq].y = nodes[nd_].y;
                                                                                    qverts[nvq].z = nodes[nd_].z;
                                                                                    ++nvq;
                                                                                }
                                                                                qv_[uu_] = (uint32_t)out_id[nd_];
                                                                                for (vv_ = 0; vv_ < uu_; ++vv_) if (qv_[vv_] == qv_[uu_]) dup_ = 1;
                                                                            }
                                                                            if (dup_) continue;
                                                                            if (nq >= qcapq) {
                                                                                size_t nc2_ = qcapq * 2;
                                                                                uint32_t *na_ = (uint32_t *)realloc(qoquads, nc2_ * 4 * sizeof(uint32_t));
                                                                                if (!na_) { qok = 0; break; }
                                                                                qoquads = na_; qcapq = nc2_;
                                                                            }
                                                                            memcpy(&qoquads[4 * nq], qv_, sizeof(qv_));
                                                                            ++nq; ++nemit;
                                                                        }
                                                                        if (qok) split_done_ = 1;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                    if (split_done_) continue;
                                                }
                                                if (ncorn == 1 || ncorn == 3) {
                                                    if (ndef_ >= defcap_) {
                                                        size_t nc_ = defcap_ ? defcap_ * 2 : 16;
                                                        int **na_ = (int **)realloc(defv_, nc_ * sizeof(int *));
                                                        int **nb_ = (int **)realloc(defs_, nc_ * sizeof(int *));
                                                        int *nc2_ = (int *)realloc(defnw_, nc_ * sizeof(int));
                                                        if (!na_ || !nb_ || !nc2_) { qok = 0; }
                                                        else { defv_ = na_; defs_ = nb_; defnw_ = nc2_; defcap_ = nc_; }
                                                    }
                                                    if (qok) {
                                                        int *vv_ = (int *)malloc((size_t)(nw > 0 ? nw : 1) * sizeof(int));
                                                        int *ss_ = (int *)malloc((size_t)(nw > 0 ? nw : 1) * sizeof(int));
                                                        if (!vv_ || !ss_) { free(vv_); free(ss_); qok = 0; }
                                                        else {
                                                            int kk_;
                                                            for (kk_ = 0; kk_ < nw; ++kk_) { vv_[kk_] = verts[kk_]; ss_[kk_] = steps[kk_]; }
                                                            defv_[ndef_] = vv_; defs_[ndef_] = ss_; defnw_[ndef_] = nw; ++ndef_;
                                                        }
                                                    }
                                                    continue;
                                                }
                                                if (ncorn == 2) {
                                                    int i0_13 = -1, i1_13 = -1, ci13;
                                                    for (ci13 = 0; ci13 < nw; ++ci13) {
                                                        if (verts[ci13] == corners[0]) i0_13 = ci13;
                                                        if (verts[ci13] == corners[1]) i1_13 = ci13;
                                                    }
                                                    if (i0_13 >= 0 && i1_13 >= 0 && i0_13 != i1_13 && splitx && nsplit < 1024) {
                                                        int cntA13 = i1_13 > i0_13 ? i1_13 - i0_13 : i1_13 - i0_13 + nw;
                                                        int cntB13 = nw - cntA13;
                                                        uint32_t eids13[2];
                                                        uint32_t ma13 = 0, mb13 = 0;
                                                        int ok13 = 1;
                                                        for (ci13 = 0; ci13 < 2; ++ci13) {
                                                            int nd13 = corners[ci13];
                                                            if (out_id[nd13] < 0) {
                                                                out_id[nd13] = (int)nvq;
                                                                qverts[nvq].x = nodes[nd13].x;
                                                                qverts[nvq].y = nodes[nd13].y;
                                                                qverts[nvq].z = nodes[nd13].z;
                                                                ++nvq;
                                                            }
                                                            eids13[ci13] = (uint32_t)out_id[nd13];
                                                        }
                                                        if (cntA13 >= 2) {
                                                            int midx13 = (i0_13 + cntA13 / 2) % nw;
                                                            int nd13 = verts[midx13];
                                                            if (out_id[nd13] < 0) {
                                                                out_id[nd13] = (int)nvq;
                                                                qverts[nvq].x = nodes[nd13].x;
                                                                qverts[nvq].y = nodes[nd13].y;
                                                                qverts[nvq].z = nodes[nd13].z;
                                                                ++nvq;
                                                            }
                                                            ma13 = (uint32_t)out_id[nd13];
                                                        } else {
                                                            if (nvq >= qvcapq) {
                                                                size_t nc3 = qvcapq * 2;
                                                                geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(qverts, nc3 * sizeof(geomlib_vec3));
                                                                if (!na3) { qok = 0; ok13 = 0; }
                                                                else { qverts = na3; qvcapq = nc3; }
                                                            }
                                                            if (ok13) {
                                                                ma13 = (uint32_t)nvq;
                                                                qverts[nvq].x = 0.5f * (nodes[corners[0]].x + nodes[corners[1]].x);
                                                                qverts[nvq].y = 0.5f * (nodes[corners[0]].y + nodes[corners[1]].y);
                                                                qverts[nvq].z = 0.5f * (nodes[corners[0]].z + nodes[corners[1]].z);
                                                                ++nvq;
                                                            }
                                                        }
                                                        if (ok13) {
                                                            if (cntB13 >= 2) {
                                                                int midx13 = (i1_13 + cntB13 / 2) % nw;
                                                                int nd13 = verts[midx13];
                                                                if (out_id[nd13] < 0) {
                                                                    out_id[nd13] = (int)nvq;
                                                                    qverts[nvq].x = nodes[nd13].x;
                                                                    qverts[nvq].y = nodes[nd13].y;
                                                                    qverts[nvq].z = nodes[nd13].z;
                                                                    ++nvq;
                                                                }
                                                                mb13 = (uint32_t)out_id[nd13];
                                                            } else {
                                                                if (nvq >= qvcapq) {
                                                                    size_t nc3 = qvcapq * 2;
                                                                    geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(qverts, nc3 * sizeof(geomlib_vec3));
                                                                    if (!na3) { qok = 0; ok13 = 0; }
                                                                    else { qverts = na3; qvcapq = nc3; }
                                                                }
                                                                if (ok13) {
                                                                    mb13 = (uint32_t)nvq;
                                                                    qverts[nvq].x = 0.5f * (nodes[corners[0]].x + nodes[corners[1]].x);
                                                                    qverts[nvq].y = 0.5f * (nodes[corners[0]].y + nodes[corners[1]].y);
                                                                    qverts[nvq].z = 0.5f * (nodes[corners[0]].z + nodes[corners[1]].z);
                                                                    ++nvq;
                                                                }
                                                            }
                                                        }
                                                        if (ok13 && ma13 != mb13 && ma13 != eids13[0] && ma13 != eids13[1] &&
                                                            mb13 != eids13[0] && mb13 != eids13[1] && eids13[0] != eids13[1]) {
                                                            uint32_t qq13[4];
                                                            qq13[0] = eids13[0];
                                                            qq13[1] = ma13;
                                                            qq13[2] = eids13[1];
                                                            qq13[3] = mb13;
                                                            if (nq >= qcapq) {
                                                                size_t nc2 = qcapq * 2;
                                                                uint32_t *na13 = (uint32_t *)realloc(qoquads, nc2 * 4 * sizeof(uint32_t));
                                                                if (!na13) { qok = 0; }
                                                                else { qoquads = na13; qcapq = nc2; }
                                                            }
                                                            if (qok) {
                                                                memcpy(&qoquads[4 * nq], qq13, sizeof(qq13));
                                                                ++nq;
                                                                ++nemit;
                                                                splitx[nsplit] = eids13[0];
                                                                splity[nsplit] = eids13[1];
                                                                splitma[nsplit] = ma13;
                                                                splitmb[nsplit] = mb13;
                                                                ++nsplit;
                                                            }
                                                        }
                                                    }
                                                }
                                                if (ncorn >= 3) {
                                                    /* Prototype: even polygons (ncorn 6,8,...) are decomposed
                                                     * into ncorn/2-1 quads by a p0-anchored diagonal chain
                                                     * (q0 = p0p1p2p3, q_i = p0 p_{2i+1} p_{2i+2} p_{2i+3})
                                                     * instead of a fan center. Guarded: every quad must be
                                                     * convex in UV with the polygon's orientation. */
                                                    if ((ncorn % 2) == 0 && ncorn >= 6 && ncorn <= 16 &&
                                                        nw == ncorn && !getenv("FQ_NO_EVENFAN")) {
                                                        double area2_ = 0.0, pu_[32], pv_[32];
                                                        int ii_, psign_, okq_ = 1;
                                                        for (ii_ = 0; ii_ < ncorn; ++ii_) {
                                                            pu_[ii_] = nodes[corners[ii_]].u;
                                                            pv_[ii_] = nodes[corners[ii_]].v;
                                                        }
                                                        for (ii_ = 0; ii_ < ncorn; ++ii_) {
                                                            int jj_ = (ii_ + 1) % ncorn;
                                                            area2_ += pu_[ii_] * pv_[jj_] - pu_[jj_] * pv_[ii_];
                                                        }
                                                        psign_ = area2_ >= 0.0 ? 1 : -1;
                                                        if (fabs(area2_) < 1e-12) psign_ = 0; /* strip: collinear walk */
                                                        for (ii_ = 0; ii_ < ncorn / 2 - 1 && okq_; ++ii_) {
                                                            int qi_[4], ee_;
                                                            double qx_[4], qy_[4];
                                                            if (ii_ == 0) { qi_[0] = 0; qi_[1] = 1; qi_[2] = 2; qi_[3] = 3; }
                                                            else { qi_[0] = 0; qi_[1] = 2 * ii_ + 1; qi_[2] = 2 * ii_ + 2; qi_[3] = 2 * ii_ + 3; }
                                                            for (ee_ = 0; ee_ < 4; ++ee_) {
                                                                int vv2_;
                                                                qx_[ee_] = pu_[qi_[ee_]]; qy_[ee_] = pv_[qi_[ee_]];
                                                                for (vv2_ = 0; vv2_ < ee_; ++vv2_)
                                                                    if (corners[qi_[ee_]] == corners[qi_[vv2_]]) okq_ = 0;
                                                            }
                                                            if (psign_ != 0) {
                                                                /* simple + non-inverted: quad area sign matches,
                                                                 * and non-adjacent edges do not cross. */
                                                                double qa2_ = 0.0;
                                                                int a2_, b2_;
                                                                for (a2_ = 0; a2_ < 4; ++a2_) {
                                                                    b2_ = (a2_ + 1) & 3;
                                                                    qa2_ += qx_[a2_] * qy_[b2_] - qx_[b2_] * qy_[a2_];
                                                                }
                                                                if (qa2_ * (double)psign_ <= 1e-12) okq_ = 0;
                                                                for (a2_ = 0; a2_ < 2 && okq_; ++a2_) {
                                                                    int b3_ = (a2_ + 1) & 3, c3_ = (a2_ + 2) & 3, d3_ = (a2_ + 3) & 3;
                                                                    double rx_ = qx_[b3_] - qx_[a2_], ry_ = qy_[b3_] - qy_[a2_];
                                                                    double sx_ = qx_[d3_] - qx_[c3_], sy_ = qy_[d3_] - qy_[c3_];
                                                                    double den_ = rx_ * sy_ - ry_ * sx_;
                                                                    if (fabs(den_) > 1e-12) {
                                                                        double qpx_ = qx_[c3_] - qx_[a2_], qpy_ = qy_[c3_] - qy_[a2_];
                                                                        double tt_ = (qpx_ * sy_ - qpy_ * sx_) / den_;
                                                                        double uu_ = (qpx_ * ry_ - qpy_ * rx_) / den_;
                                                                        if (tt_ > 1e-9 && tt_ < 1.0 - 1e-9 && uu_ > 1e-9 && uu_ < 1.0 - 1e-9) okq_ = 0;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                        if (getenv("FQ_DEBUG"))
                                                            fprintf(stderr, "fq: EVENFAN ncorn=%d nw=%d area2=%g ok=%d\n", ncorn, nw, area2_, okq_);
                                                        if (okq_) {
                                                            uint32_t qids_[32];
                                                            for (ii_ = 0; ii_ < ncorn; ++ii_) {
                                                                int nd11_ = corners[ii_];
                                                                if (out_id[nd11_] < 0) {
                                                                    if ((size_t)nvq >= qvcapq) {
                                                                        size_t nc3_ = qvcapq * 2;
                                                                        geomlib_vec3 *na3_ = (geomlib_vec3 *)realloc(qverts, nc3_ * sizeof(geomlib_vec3));
                                                                        if (!na3_) { qok = 0; break; }
                                                                        qverts = na3_; qvcapq = nc3_;
                                                                    }
                                                                    out_id[nd11_] = (int)nvq;
                                                                    qverts[nvq].x = nodes[nd11_].x;
                                                                    qverts[nvq].y = nodes[nd11_].y;
                                                                    qverts[nvq].z = nodes[nd11_].z;
                                                                    ++nvq;
                                                                }
                                                                qids_[ii_] = (uint32_t)out_id[nd11_];
                                                            }
                                                            if (qok) {
                                                                for (ii_ = 0; ii_ < ncorn / 2 - 1; ++ii_) {
                                                                    uint32_t qq_[4];
                                                                    if (ii_ == 0) { qq_[0] = qids_[0]; qq_[1] = qids_[1]; qq_[2] = qids_[2]; qq_[3] = qids_[3]; }
                                                                    else { qq_[0] = qids_[0]; qq_[1] = qids_[2 * ii_ + 1]; qq_[2] = qids_[2 * ii_ + 2]; qq_[3] = qids_[2 * ii_ + 3]; }
                                                                    if (nq >= qcapq) {
                                                                        size_t nc2_ = qcapq * 2;
                                                                        uint32_t *na_ = (uint32_t *)realloc(qoquads, nc2_ * 4 * sizeof(uint32_t));
                                                                        if (!na_) { qok = 0; break; }
                                                                        qoquads = na_; qcapq = nc2_;
                                                                    }
                                                                    memcpy(&qoquads[4 * nq], qq_, sizeof(qq_));
                                                                    ++nq; ++nemit;
                                                                }
                                                            }
                                                            if (qok) continue;
                                                        }
                                                    }
                                                    uint32_t pvid[280];
                                                    int npoly = ncorn;
                                                    int ci11;
                                                    double cenx = 0.0, ceny = 0.0, cenz = 0.0;
                                                    uint32_t center_id;
                                                    for (ci11 = 0; ci11 < ncorn; ++ci11) {
                                                        int nd11 = corners[ci11];
                                                        if (out_id[nd11] < 0) {
                                                            out_id[nd11] = (int)nvq;
                                                            qverts[nvq].x = nodes[nd11].x;
                                                            qverts[nvq].y = nodes[nd11].y;
                                                            qverts[nvq].z = nodes[nd11].z;
                                                            ++nvq;
                                                        }
                                                        pvid[ci11] = (uint32_t)out_id[nd11];
                                                        cenx += nodes[nd11].x;
                                                        ceny += nodes[nd11].y;
                                                        cenz += nodes[nd11].z;
                                                    }
                                                    cenx /= (double)ncorn; ceny /= (double)ncorn; cenz /= (double)ncorn;
                                                    if ((npoly & 1) && npoly < 279) {
                                                        int beste = 0, ei11;
                                                        double bestd = -1.0;
                                                        uint32_t mid_id;
                                                        for (ei11 = 0; ei11 < ncorn; ++ei11) {
                                                            int na11 = corners[ei11], nb11 = corners[(ei11 + 1) % ncorn];
                                                            double dx11 = nodes[na11].x - nodes[nb11].x;
                                                            double dy11 = nodes[na11].y - nodes[nb11].y;
                                                            double dz11 = nodes[na11].z - nodes[nb11].z;
                                                            double d11 = dx11 * dx11 + dy11 * dy11 + dz11 * dz11;
                                                            if (d11 > bestd) { bestd = d11; beste = ei11; }
                                                        }
                                                        if (nvq >= qvcapq) {
                                                            size_t nc3 = qvcapq * 2;
                                                            geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(qverts, nc3 * sizeof(geomlib_vec3));
                                                            if (!na3) { qok = 0; continue; }
                                                            qverts = na3; qvcapq = nc3;
                                                        }
                                                        mid_id = (uint32_t)nvq;
                                                        qverts[nvq].x = 0.5 * (nodes[corners[beste]].x + nodes[corners[(beste + 1) % ncorn]].x);
                                                        qverts[nvq].y = 0.5 * (nodes[corners[beste]].y + nodes[corners[(beste + 1) % ncorn]].y);
                                                        qverts[nvq].z = 0.5 * (nodes[corners[beste]].z + nodes[corners[(beste + 1) % ncorn]].z);
                                                        ++nvq;
                                                        memmove(&pvid[beste + 2], &pvid[beste + 1],
                                                                (size_t)(npoly - beste - 1) * sizeof(uint32_t));
                                                        pvid[beste + 1] = mid_id;
                                                        ++npoly;
                                                    }
                                                    if (nvq >= qvcapq) {
                                                        size_t nc3 = qvcapq * 2;
                                                        geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(qverts, nc3 * sizeof(geomlib_vec3));
                                                        if (!na3) { qok = 0; continue; }
                                                        qverts = na3; qvcapq = nc3;
                                                    }
                                                    center_id = (uint32_t)nvq;
                                                    qverts[nvq].x = (float)cenx;
                                                    qverts[nvq].y = (float)ceny;
                                                    qverts[nvq].z = (float)cenz;
                                                    ++nvq;
                                                    if (nq + (size_t)(npoly / 2) > qcapq) {
                                                        size_t nc2 = qcapq;
                                                        uint32_t *na11 = NULL;
                                                        while (nq + (size_t)(npoly / 2) > nc2) nc2 *= 2;
                                                        na11 = (uint32_t *)realloc(qoquads, nc2 * 4 * sizeof(uint32_t));
                                                        if (!na11) { qok = 0; }
                                                        else { qoquads = na11; qcapq = nc2; }
                                                    }
                                                    if (qok) {
                                                        int fi11;
                                                        for (fi11 = 0; fi11 < npoly; fi11 += 2) {
                                                            uint32_t qq[4];
                                                            qq[0] = center_id;
                                                            qq[1] = pvid[fi11];
                                                            qq[2] = pvid[fi11 + 1];
                                                            qq[3] = pvid[(fi11 + 2) % npoly];
                                                            if (qq[1] == qq[2] || qq[2] == qq[3] || qq[3] == qq[0] || qq[0] == qq[1]) { ++fan_skip; continue; }
                                                            memcpy(&qoquads[4 * nq], qq, sizeof(qq));
                                                            ++nq;
                                                            ++nemit;
                                                        }
                                                    }
                                                }
                                                continue;
                                            }
                                            {
                                                uint32_t qv[4];
                                                int ci10, dup = 0;
                                                for (ci10 = 0; ci10 < 4; ++ci10) {
                                                    int nd = corners[ci10];
                                                    int cj10;
                                                    if (out_id[nd] < 0) {
                                                        out_id[nd] = (int)nvq;
                                                        qverts[nvq].x = nodes[nd].x;
                                                        qverts[nvq].y = nodes[nd].y;
                                                        qverts[nvq].z = nodes[nd].z;
                                                        ++nvq;
                                                    }
                                                    qv[ci10] = (uint32_t)out_id[nd];
                                                    for (cj10 = 0; cj10 < ci10; ++cj10)
                                                        if (qv[cj10] == qv[ci10]) dup = 1;
                                                }
                                                if (dup) { ++nskip; continue; }
                                                if (nq >= qcapq) {
                                                    size_t nc2 = qcapq * 2;
                                                    uint32_t *na = (uint32_t *)realloc(qoquads, nc2 * 4 * sizeof(uint32_t));
                                                    if (!na) { qok = 0; break; }
                                                    qoquads = na;
                                                    qcapq = nc2;
                                                }
                                                memcpy(&qoquads[4 * nq], qv, sizeof(qv));
                                                ++nq;
                                                ++nemit;
                                            }
                                        }
                                    }
                                    if (qok && nsplit > 0) {
                                        size_t spi;
                                        for (spi = 0; spi < nsplit; ++spi) {
                                            uint32_t sx = splitx[spi], sy = splity[spi];
                                            uint32_t sma = splitma[spi], smb = splitmb[spi];
                                            size_t qq13i;
                                            for (qq13i = 0; qq13i < nq; ++qq13i) {
                                                uint32_t *qq = &qoquads[4 * qq13i];
                                                int fe13 = -1, e13;
                                                for (e13 = 0; e13 < 4; ++e13) {
                                                    if ((qq[e13] == sx && qq[(e13 + 1) & 3] == sy) ||
                                                        (qq[e13] == sy && qq[(e13 + 1) & 3] == sx)) { fe13 = e13; break; }
                                                }
                                                if (fe13 < 0) continue;
                                                {
                                                    double cenx2 = 0.0, ceny2 = 0.0, cenz2 = 0.0;
                                                    double da2, db2, dx2, dy2, dz2;
                                                    uint32_t mid13, prev13, a13v, b13v, nxt13;
                                                    int vi13;
                                                    for (vi13 = 0; vi13 < 4; ++vi13) {
                                                        cenx2 += qverts[qq[vi13]].x;
                                                        ceny2 += qverts[qq[vi13]].y;
                                                        cenz2 += qverts[qq[vi13]].z;
                                                    }
                                                    cenx2 *= 0.25; ceny2 *= 0.25; cenz2 *= 0.25;
                                                    dx2 = cenx2 - qverts[sma].x; dy2 = ceny2 - qverts[sma].y; dz2 = cenz2 - qverts[sma].z;
                                                    da2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
                                                    dx2 = cenx2 - qverts[smb].x; dy2 = ceny2 - qverts[smb].y; dz2 = cenz2 - qverts[smb].z;
                                                    db2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
                                                    mid13 = da2 < db2 ? sma : smb;
                                                    prev13 = qq[(fe13 + 3) & 3];
                                                    a13v = qq[fe13];
                                                    b13v = qq[(fe13 + 1) & 3];
                                                    nxt13 = qq[(fe13 + 2) & 3];
                                                    if (mid13 == a13v || mid13 == b13v || mid13 == prev13 || mid13 == nxt13) continue;
                                                    if (nq >= qcapq) {
                                                        size_t nc2 = qcapq * 2;
                                                        uint32_t *na13 = (uint32_t *)realloc(qoquads, nc2 * 4 * sizeof(uint32_t));
                                                        if (!na13) { qok = 0; break; }
                                                        qoquads = na13; qcapq = nc2;
                                                        qq = &qoquads[4 * qq13i];
                                                    }
                                                    qq[0] = prev13; qq[1] = a13v; qq[2] = mid13; qq[3] = nxt13;
                                                    qoquads[4 * nq + 0] = prev13;
                                                    qoquads[4 * nq + 1] = mid13;
                                                    qoquads[4 * nq + 2] = b13v;
                                                    qoquads[4 * nq + 3] = nxt13;
                                                    ++nq;
                                                }
                                            }
                                            if (!qok) break;
                                        }
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: QEx digon splits=%zu quads=%zu\n", nsplit, nq);
                                    }
                                    free(splitx); free(splity); free(splitma); free(splitmb);
                                    /* deferred bad faces (ncorn 1/3): merge adjacent pairs */
                                    if (qok && ndef_ > 0) {
                                        uint8_t *defused_ = (uint8_t *)calloc(ndef_, 1);
                                        size_t di_;
                                        if (defused_) {
                                            for (di_ = 0; di_ < ndef_; ++di_) {
                                                int mv_[512], ms_[512];
                                                int mnw_ = 0, partner_ = -1, pei_ = -1, pej_ = -1;
                                                int mcorn_[256], mpos_[256], misc_[256];
                                                int mnc_ = 0;
                                                size_t dj_;
                                                if (defused_[di_]) continue;
                                                for (dj_ = di_ + 1; dj_ < ndef_ && partner_ < 0; ++dj_) {
                                                    int ei2_, ej2_, nwi_ = defnw_[di_], nwj_ = defnw_[dj_];
                                                    if (defused_[dj_]) continue;
                                                    for (ei2_ = 0; ei2_ < nwi_ && partner_ < 0; ++ei2_) {
                                                        int a_ = defv_[di_][ei2_], b_ = defv_[di_][(ei2_ + 1) % nwi_];
                                                        for (ej2_ = 0; ej2_ < nwj_; ++ej2_) {
                                                            if (defv_[dj_][ej2_] == b_ && defv_[dj_][(ej2_ + 1) % nwj_] == a_) {
                                                                partner_ = (int)dj_; pei_ = ei2_; pej_ = ej2_; break;
                                                            }
                                                        }
                                                    }
                                                }
                                                if (partner_ >= 0) {
                                                    int nwi_ = defnw_[di_], nwj_ = defnw_[partner_];
                                                    int ef_[512], et_[512], es_[512];
                                                    uint8_t ecancel_[512];
                                                    int ne_ = 0, ei3_, ej3_;
                                                    for (ei3_ = 0; ei3_ < nwi_; ++ei3_) {
                                                        ef_[ne_] = defv_[di_][ei3_]; et_[ne_] = defv_[di_][(ei3_ + 1) % nwi_]; es_[ne_] = defs_[di_][ei3_]; ecancel_[ne_] = 0; ++ne_;
                                                    }
                                                    for (ej3_ = 0; ej3_ < nwj_; ++ej3_) {
                                                        ef_[ne_] = defv_[partner_][ej3_]; et_[ne_] = defv_[partner_][(ej3_ + 1) % nwj_]; es_[ne_] = defs_[partner_][ej3_]; ecancel_[ne_] = 0; ++ne_;
                                                    }
                                                    for (ei3_ = 0; ei3_ < ne_; ++ei3_) {
                                                        if (ecancel_[ei3_]) continue;
                                                        for (ej3_ = ei3_ + 1; ej3_ < ne_; ++ej3_) {
                                                            if (ecancel_[ej3_]) continue;
                                                            if (ef_[ei3_] == et_[ej3_] && et_[ei3_] == ef_[ej3_]) {
                                                                ecancel_[ei3_] = 1; ecancel_[ej3_] = 1; break;
                                                            }
                                                        }
                                                    }
                                                    {
                                                        int nrem_ = 0, first_ = -1, cur_;
                                                        for (ei3_ = 0; ei3_ < ne_; ++ei3_) if (!ecancel_[ei3_]) { if (first_ < 0) first_ = ei3_; ++nrem_; }
                                                        if (first_ >= 0 && nrem_ >= 3) {
                                                            int startv_ = ef_[first_];
                                                            cur_ = first_;
                                                            while (cur_ >= 0 && mnw_ < 512) {
                                                                int nxt_ = -1;
                                                                mv_[mnw_] = ef_[cur_]; ms_[mnw_] = es_[cur_]; ++mnw_;
                                                                if (et_[cur_] == startv_) { cur_ = -1; break; }
                                                                for (ej3_ = 0; ej3_ < ne_; ++ej3_) {
                                                                    if (!ecancel_[ej3_] && ef_[ej3_] == et_[cur_]) { nxt_ = ej3_; break; }
                                                                }
                                                                cur_ = nxt_;
                                                            }
                                                            if (mnw_ != nrem_) mnw_ = 0;
                                                        }
                                                    }
                                                    (void)pei_; (void)pej_;
                                                } else {
                                                    int nwi_ = defnw_[di_], kk_;
                                                    for (kk_ = 0; kk_ < nwi_ && kk_ < 512; ++kk_) { mv_[kk_] = defv_[di_][kk_]; ms_[kk_] = defs_[di_][kk_]; }
                                                    mnw_ = nwi_ < 512 ? nwi_ : 512;
                                                }
                                                if (mnw_ >= 3) {
                                                    int emitted_ = 0;
                                                    int msx_[512];
                                                    mnc_ = fq_qface_corners(&cut, pairsq, npq, nodes, halfs, mv_, ms_, mnw_, mcorn_, mpos_, misc_, msx_);
                                                    if (getenv("FQ_DEBUG")) {
                                                        int dbg_i_;
                                                        fprintf(stderr, "fq: DEF merge di=%zu partner=%d mnw=%d mnc=%d mv=", di_, partner_, mnw_, mnc_);
                                                        for (dbg_i_ = 0; dbg_i_ < mnw_; ++dbg_i_) fprintf(stderr, "%d,", mv_[dbg_i_]);
                                                        fprintf(stderr, " mcorn=");
                                                        for (dbg_i_ = 0; dbg_i_ < mnc_; ++dbg_i_) fprintf(stderr, "%d,", mcorn_[dbg_i_]);
                                                        fprintf(stderr, "\n");
                                                    }
                                                    if (0 && mnc_ < 4 && mnw_ >= 3) {
                                                        int cand_[512], ncand_ = 0;
                                                        int pp2_, need_ = 4 - mnc_;
                                                        int taken_sx_ = 0;
                                                        for (pp2_ = 0; pp2_ < mnw_; ++pp2_) {
                                                            if (misc_[pp2_]) cand_[ncand_++] = mv_[pp2_];
                                                            else if (msx_[pp2_] && taken_sx_ < need_) {
                                                                /* only take sx nodes if total candidates would reach 4;
                                                                   count first */
                                                                cand_[ncand_++] = mv_[pp2_];
                                                                ++taken_sx_;
                                                            }
                                                        }
                                                        if (ncand_ == 4) {
                                                            int qq2_;
                                                            for (qq2_ = 0; qq2_ < 4; ++qq2_) mcorn_[qq2_] = cand_[qq2_];
                                                            mnc_ = 4;
                                                        }
                                                    }
                                                    if (mnc_ != 4 && mnw_ >= 4) {
                                                        int latq_[4], nlat_ = 0, li_;
                                                        for (li_ = 0; li_ < mnw_; ++li_) {
                                                            int nd_ = mv_[li_];
                                                            double uu_ = nodes[nd_].u, vv_ = nodes[nd_].v;
                                                            if (fabs(uu_ - floor(uu_ + 0.5)) < 1e-6 && fabs(vv_ - floor(vv_ + 0.5)) < 1e-6) {
                                                                if (nlat_ < 4) latq_[nlat_] = nd_;
                                                                ++nlat_;
                                                            }
                                                        }
                                                        if (nlat_ == 4) {
                                                            int qq2_;
                                                            for (qq2_ = 0; qq2_ < 4; ++qq2_) mcorn_[qq2_] = latq_[qq2_];
                                                            mnc_ = 4;
                                                        }
                                                    }
                                                    if (mnc_ == 4) {
                                                        uint32_t qv_[4];
                                                        int dup_ = 0, uu_, vv_;
                                                        for (uu_ = 0; uu_ < 4; ++uu_) {
                                                            int nd_ = mcorn_[uu_];
                                                            if (out_id[nd_] < 0) {
                                                                if ((size_t)nvq >= qvcapq) {
                                                                    size_t nc3_ = qvcapq * 2;
                                                                    geomlib_vec3 *na3_ = (geomlib_vec3 *)realloc(qverts, nc3_ * sizeof(geomlib_vec3));
                                                                    if (!na3_) { qok = 0; break; }
                                                                    qverts = na3_; qvcapq = nc3_;
                                                                }
                                                                out_id[nd_] = (int)nvq;
                                                                qverts[nvq].x = nodes[nd_].x; qverts[nvq].y = nodes[nd_].y; qverts[nvq].z = nodes[nd_].z;
                                                                ++nvq;
                                                            }
                                                            qv_[uu_] = (uint32_t)out_id[nd_];
                                                            for (vv_ = 0; vv_ < uu_; ++vv_) if (qv_[vv_] == qv_[uu_]) dup_ = 1;
                                                        }
                                                        if (qok && !dup_) {
                                                            if (nq >= qcapq) {
                                                                size_t nc2_ = qcapq * 2;
                                                                uint32_t *na_ = (uint32_t *)realloc(qoquads, nc2_ * 4 * sizeof(uint32_t));
                                                                if (!na_) qok = 0; else { qoquads = na_; qcapq = nc2_; }
                                                            }
                                                            if (qok) { memcpy(&qoquads[4 * nq], qv_, sizeof(qv_)); ++nq; ++nemit; emitted_ = 1; }
                                                        }
                                                    } else if (mnc_ > 4) {
                                                        int pref_[513];
                                                        int pp_, qq_;
                                                        pref_[0] = 0;
                                                        for (pp_ = 0; pp_ < 2 * mnw_; ++pp_) pref_[pp_ + 1] = pref_[pp_] + misc_[pp_ % mnw_];
                                                        for (pp_ = 0; pp_ < mnw_ && !emitted_ && qok; ++pp_) {
                                                            if (misc_[pp_]) continue;
                                                            for (qq_ = pp_ + 1; qq_ < pp_ + mnw_ && !emitted_ && qok; ++qq_) {
                                                                int qpos_ = qq_ % mnw_;
                                                                int cb_, co_;
                                                                if (misc_[qpos_]) continue;
                                                                cb_ = pref_[qq_] - pref_[pp_ + 1];
                                                                co_ = mnc_ - cb_;
                                                                if (cb_ == 4 && co_ == 4) {
                                                                    int qnodes_[2][4];
                                                                    int qcnt_[2];
                                                                    int tt_, rr_;
                                                                    qcnt_[0] = 0; qcnt_[1] = 0;
                                                                    for (tt_ = pp_ + 1; tt_ < qq_; ++tt_)
                                                                        if (misc_[tt_ % mnw_] && qcnt_[0] < 4) qnodes_[0][qcnt_[0]++] = mv_[tt_ % mnw_];
                                                                    for (tt_ = qq_ + 1; tt_ < pp_ + mnw_; ++tt_)
                                                                        if (misc_[tt_ % mnw_] && qcnt_[1] < 4) qnodes_[1][qcnt_[1]++] = mv_[tt_ % mnw_];
                                                                    if (qcnt_[0] == 4 && qcnt_[1] == 4) {
                                                                        for (rr_ = 0; rr_ < 2; ++rr_) {
                                                                            uint32_t qv_[4];
                                                                            int dup_ = 0, uu_;
                                                                            for (uu_ = 0; uu_ < 4; ++uu_) {
                                                                                int nd_ = qnodes_[rr_][uu_];
                                                                                int vv_;
                                                                                if (out_id[nd_] < 0) {
                                                                                    if ((size_t)nvq >= qvcapq) {
                                                                                        size_t nc3_ = qvcapq * 2;
                                                                                        geomlib_vec3 *na3_ = (geomlib_vec3 *)realloc(qverts, nc3_ * sizeof(geomlib_vec3));
                                                                                        if (!na3_) { qok = 0; break; }
                                                                                        qverts = na3_; qvcapq = nc3_;
                                                                                    }
                                                                                    out_id[nd_] = (int)nvq;
                                                                                    qverts[nvq].x = nodes[nd_].x; qverts[nvq].y = nodes[nd_].y; qverts[nvq].z = nodes[nd_].z;
                                                                                    ++nvq;
                                                                                }
                                                                                qv_[uu_] = (uint32_t)out_id[nd_];
                                                                                for (vv_ = 0; vv_ < uu_; ++vv_) if (qv_[vv_] == qv_[uu_]) dup_ = 1;
                                                                            }
                                                                            if (dup_) continue;
                                                                            if (nq >= qcapq) {
                                                                                size_t nc2_ = qcapq * 2;
                                                                                uint32_t *na_ = (uint32_t *)realloc(qoquads, nc2_ * 4 * sizeof(uint32_t));
                                                                                if (!na_) { qok = 0; break; }
                                                                                qoquads = na_; qcapq = nc2_;
                                                                            }
                                                                            memcpy(&qoquads[4 * nq], qv_, sizeof(qv_));
                                                                            ++nq; ++nemit;
                                                                        }
                                                                        if (qok) emitted_ = 1;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                    (void)emitted_;
                                                }
                                                defused_[di_] = 1;
                                                if (partner_ >= 0) defused_[partner_] = 1;
                                            }
                                            free(defused_);
                                        }
                                    }
                                    {
                                        size_t di2_;
                                        for (di2_ = 0; di2_ < ndef_; ++di2_) { free(defv_[di2_]); free(defs_[di2_]); }
                                    }
                                    free(defv_); free(defs_); free(defnw_);
                                    if (getenv("FQ_DEBUG") && ndef_ > 0)
                                        fprintf(stderr, "fq: QEx deferred bad faces=%zu merged-emitted=%zu\n", ndef_, nemit);
                                    if (qok && nq > 0) {
                                        free(overts);
                                        overts = qverts;
                                        qverts = NULL;
                                        free(oquads);
                                        oquads = qoquads;
                                        qoquads = NULL;
                                        nverts = nvq;
                                        nquads = nq;
                                        qex_done = 1;
                                    }
                                    {
                                        size_t deg1 = 0, dgi;
                                        for (dgi = 0; dgi < nnodes; ++dgi) if (outdeg[dgi] == 1) ++deg1;
                                        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: QEx deg1=%zu\n", deg1);
                                        if (getenv("FQ_DEBUG")) {
                                            int shi;
                                            for (shi = 0; shi < 20; ++shi)
                                                if (skiph[shi]) fprintf(stderr, "fq: QEx skip ncorn=%d count=%zu\n", shi, skiph[shi]);
                                        }
                                        if (getenv("FQ_DEBUG")) {
                                            size_t shown = 0;
                                            for (dgi = 0; dgi < nnodes && shown < 6; ++dgi) {
                                                if (outdeg[dgi] != 1) continue;
                                                {
                                                    int hh = outlist[outoff[dgi]];
                                                    fprintf(stderr, "fq: QEx deg1 node=%zu uv=(%.3f,%.3f) frame=%d half tri=%d from=%d to=%d\n",
                                                            dgi, nodes[dgi].u, nodes[dgi].v, nodes[dgi].frame,
                                                            halfs[hh].tri, halfs[hh].from, halfs[hh].to);
                                                    ++shown;
                                                }
                                            }
                                        }
                                    }
                                    if (getenv("FQ_DEBUG"))
                                        fprintf(stderr, "fq: QEx nodes=%zu halfs=%zu faces=%zu emitted=%zu skipped=%zu failed=%zu (dead=%zu repeat=%zu long=%zu fan_skip=%zu)\n",
                                                nnodes, nhalf, nemit + nskip, nemit, nskip, nfail, ndead, nrepeat, nlong, fan_skip);
                                }
                            }
                        }
                    }
                }
                free(outdeg); free(outoff); free(outlist); free(out_id); free(hvisited);
                free(qexn); free(qexe); free(qexey);
                free(qverts); free(qoquads);
                if (!enodes) { /* nothing */ }
                {
                    size_t ei3;
                    if (enodes) for (ei3 = 0; ei3 < besq.count; ++ei3) free(enodes[ei3]);
                    if (ets) for (ei3 = 0; ei3 < besq.count; ++ei3) free(ets[ei3]);
                }
                free(enodes); free(ets); free(en_n); free(vnode);
                free(nodes); free(halfs); free(nalias);
                fq_map_free(&emap); fq_map_free(&segmap); fq_map_free(&latmap);
                qm_edgeset_free(&besq);
                free(ptxq); free(ptyq);
                free(pairsq);
            }
            free(jumpsq);
        }
    }

    /* Emit one quad per covered cell whose four corners exist. */
    if (!qex_done) {
        size_t slot, drop_empty = 0, drop_big = 0;
        float big_factor = 5.0f;
        {
            const char *bf = getenv("FQ_BIG_EDGE_FACTOR");
            if (bf) {
                float v = (float)atof(bf);
                if (v > 1.0f) big_factor = v;
            }
        }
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
    if (nquads > 1 && nverts > 0) {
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
                            if (!qex_done && ((qbound && qbound[zq]) || getenv("FQ_DROP_BOWTIE")) &&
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
    {
        int outer;
        for (outer = 0; outer < 3; ++outer) {
    /* P5: doublet removal (gated QEx). A valence-2 interior vertex between
     * exactly two quads q1=(v,x,o1,y), q2=(v,y,o2,x) is merged into
     * (x,o1,y,o2): the two quads become one, v disappears, and x,y each lose
     * the v edge. Applied only when it strictly lowers the irregular count.
     * FQ_NO_DOUBLET disables. */
    if (qex_done && nquads > 0 && !getenv("FQ_NO_DOUBLET")) {
        int pass;
        for (pass = 0; pass < 128; ++pass) {
            int32_t *val = (int32_t *)calloc(nverts ? nverts : 1, sizeof(int32_t));
            size_t *qoff = (size_t *)calloc(nverts + 1, sizeof(size_t));
            size_t *qfill = NULL, *qlist = NULL;
            fq_map em;
            size_t q, k, v, act_q1 = SIZE_MAX, act_q2 = 0, nq2 = 0;
            uint32_t act_merged[4] = {0, 0, 0, 0};
            int em_ok = 0;
            memset(&em, 0, sizeof(em));
            if (!val || !qoff) { free(val); free(qoff); break; }
            em_ok = fq_map_init(&em, 2 * nquads + 1, 1) == GEOMLIB_MESH_SUCCESS;
            if (!em_ok) { free(val); free(qoff); break; }
            for (q = 0; q < nquads; ++q)
                for (k = 0; k < 4; ++k) {
                    uint32_t a = oquads[4 * q + k], b = oquads[4 * q + (k + 1) % 4];
                    uint64_t key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                    int created = 0;
                    size_t sl = fq_map_slot(&em, key, &created);
                    if (sl == SIZE_MAX) { em_ok = 0; break; }
                    if (created) { em.val[sl] = 0; ++val[a]; ++val[b]; }
                    ++em.val[sl];
                    ++qoff[a + 1];
                }
            if (!em_ok) { fq_map_free(&em); free(val); free(qoff); break; }
            for (v = 0; v < nverts; ++v) qoff[v + 1] += qoff[v];
            qfill = (size_t *)calloc(nverts ? nverts : 1, sizeof(size_t));
            qlist = (size_t *)malloc((qoff[nverts] ? qoff[nverts] : 1) * sizeof(size_t));
            if (!qfill || !qlist) { fq_map_free(&em); free(val); free(qoff); free(qfill); free(qlist); break; }
            for (q = 0; q < nquads; ++q)
                for (k = 0; k < 4; ++k) {
                    v = oquads[4 * q + k];
                    qlist[qoff[v] + qfill[v]++] = q;
                }
            for (v = 0; v < nverts; ++v) {
                size_t q1, q2 = SIZE_MAX, p1, p2, x, y, o1, o2;
                int32_t nx, ny;
                int gain, dup = 0;
                if (val[v] != 2 || qoff[v + 1] - qoff[v] < 2) continue;
                q1 = qlist[qoff[v]];
                for (k = qoff[v] + 1; k < qoff[v + 1]; ++k) {
                    if (qlist[k] == q1) { ++dup; continue; }
                    q2 = qlist[k];
                }
                if (q2 == SIZE_MAX || dup != 0) continue; /* exactly 2 distinct quads */
                for (p1 = 0; p1 < 4; ++p1) if (oquads[4 * q1 + p1] == v) break;
                for (p2 = 0; p2 < 4; ++p2) if (oquads[4 * q2 + p2] == v) break;
                if (p1 == 4 || p2 == 4) continue;
                {
                    int r1 = 0, r2 = 0, kk;
                    for (kk = 0; kk < 4; ++kk) {
                        r1 += oquads[4 * q1 + kk] == v;
                        r2 += oquads[4 * q2 + kk] == v;
                    }
                    if (r1 != 1 || r2 != 1) continue;
                }
                x = oquads[4 * q1 + (p1 + 1) % 4];
                o1 = oquads[4 * q1 + (p1 + 2) % 4];
                y = oquads[4 * q1 + (p1 + 3) % 4];
                if (!((oquads[4 * q2 + (p2 + 1) % 4] == y && oquads[4 * q2 + (p2 + 3) % 4] == x) ||
                      (oquads[4 * q2 + (p2 + 1) % 4] == x && oquads[4 * q2 + (p2 + 3) % 4] == y)))
                    continue;
                o2 = oquads[4 * q2 + (p2 + 2) % 4];
                if (x == o1 || o1 == y || y == o2 || o2 == x || x == y || o1 == o2) continue;
                {
                    int ok = 1;
                    uint32_t mq[4];
                    int t;
                    mq[0] = (uint32_t)x; mq[1] = (uint32_t)o1; mq[2] = (uint32_t)y; mq[3] = (uint32_t)o2;
                    for (t = 0; t < 4; ++t) {
                        uint32_t a = mq[t], b = mq[(t + 1) % 4];
                        uint64_t key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                        size_t sl = fq_map_find(&em, key);
                        /* q1 is replaced by the merged quad, so each outer
                         * edge must already have exactly its 2 faces. */
                        if (sl == SIZE_MAX || em.val[sl] != 2) { ok = 0; break; }
                    }
                    if (ok) {
                        uint64_t k1 = v < x ? ((uint64_t)v << 32) | x : ((uint64_t)x << 32) | v;
                        uint64_t k2 = v < y ? ((uint64_t)v << 32) | y : ((uint64_t)y << 32) | v;
                        size_t s1 = fq_map_find(&em, k1), s2 = fq_map_find(&em, k2);
                        if (s1 == SIZE_MAX || s2 == SIZE_MAX || em.val[s1] != 2 || em.val[s2] != 2) ok = 0;
                    }
                    if (!ok) continue;
                }
                nx = val[x] - 1;
                ny = val[y] - 1;
                if (nx < 1 || ny < 1) continue;
                gain = (1 + ((val[x] != 4) ? 1 : 0) + ((val[y] != 4) ? 1 : 0)) -
                       (((nx != 4) ? 1 : 0) + ((ny != 4) ? 1 : 0));
                if (gain <= 0) continue;
                act_q1 = q1;
                act_q2 = q2;
                act_merged[0] = (uint32_t)x;
                act_merged[1] = (uint32_t)o1;
                act_merged[2] = (uint32_t)y;
                act_merged[3] = (uint32_t)o2;
                break;
            }
            fq_map_free(&em);
            free(val); free(qoff); free(qfill); free(qlist);
            if (act_q1 == SIZE_MAX) break;
            memcpy(&oquads[4 * act_q1], act_merged, sizeof(act_merged));
            for (q = 0; q < nquads; ++q) {
                if (q == act_q2) continue;
                memcpy(&oquads[4 * nq2], &oquads[4 * q], 4 * sizeof(uint32_t));
                ++nq2;
            }
            nquads = nq2;
            if (getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: doublet removed quads=%zu\n", nquads);
        }
        {
            uint8_t *used = (uint8_t *)calloc(nverts ? nverts : 1, 1);
            uint32_t *rmap = (uint32_t *)malloc((nverts ? nverts : 1) * sizeof(uint32_t));
            size_t zv = 0, q2, k2;
            if (used && rmap) {
                for (q2 = 0; q2 < nquads; ++q2)
                    for (k2 = 0; k2 < 4; ++k2) used[oquads[4 * q2 + k2]] = 1;
                for (k2 = 0; k2 < nverts; ++k2) {
                    rmap[k2] = (uint32_t)zv;
                    if (used[k2]) overts[zv++] = overts[k2];
                }
                for (q2 = 0; q2 < 4 * nquads; ++q2) oquads[q2] = rmap[oquads[q2]];
                nverts = zv;
            }
            free(used);
            free(rmap);
        }
    }
    /* P5: quad edge flips (gated QEx, FQ_NO_QFLIP disables). For an edge
     * shared by exactly two quads, re-split the union hexagon along the other
     * diagonal when the new diagonal is new, both new quads are valid, and
     * the irregular count over the four affected vertices strictly drops.
     * Edge flips preserve manifoldness and Euler characteristic. Passes are
     * capped (512) because a runaway map can accept flips indefinitely. */
    if (qex_done && nquads > 0 && !getenv("FQ_NO_QFLIP")) {
        int pass;
        size_t nflips = 0;
        for (pass = 0; pass < 512; ++pass) {
            size_t nhe = 4 * nquads, i, j;
            fq_qhe *he = (fq_qhe *)malloc((nhe ? nhe : 1) * sizeof(fq_qhe));
            int32_t *val = (int32_t *)calloc(nverts ? nverts : 1, sizeof(int32_t));
            int did = 0;
            if (!he || !val) { free(he); free(val); break; }
            for (i = 0; i < nquads; ++i)
                for (j = 0; j < 4; ++j) {
                    uint32_t a = oquads[4 * i + j], b = oquads[4 * i + (j + 1) % 4];
                    he[4 * i + j].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                    he[4 * i + j].quad = (uint32_t)i;
                    he[4 * i + j].corner = (uint8_t)j;
                }
            qsort(he, nhe, sizeof(fq_qhe), fq_qhe_cmp);
            for (i = 0; i < nhe;) {
                j = i + 1;
                while (j < nhe && he[j].key == he[i].key) ++j;
                ++val[(uint32_t)(he[i].key >> 32)];
                ++val[(uint32_t)(he[i].key & 0xffffffffu)];
                i = j;
            }
            for (i = 0; i + 1 < nhe;) {
                j = i + 1;
                while (j < nhe && he[j].key == he[i].key) ++j;
                if (j - i == 2) {
                    uint32_t q1 = he[i].quad, q2 = he[i + 1].quad;
                    uint32_t c1 = he[i].corner, c2 = he[i + 1].corner;
                    uint32_t s0 = oquads[4 * q1 + c1], s1 = oquads[4 * q1 + (c1 + 1) % 4];
                    uint32_t h[6];
                    int alt;
                    if (oquads[4 * q2 + c2] == s1 && oquads[4 * q2 + (c2 + 1) % 4] == s0) {
                        h[0] = s0;
                        h[1] = oquads[4 * q2 + (c2 + 2) % 4];
                        h[2] = oquads[4 * q2 + (c2 + 3) % 4];
                        h[3] = s1;
                        h[4] = oquads[4 * q1 + (c1 + 2) % 4];
                        h[5] = oquads[4 * q1 + (c1 + 3) % 4];
                    } else { i = j; continue; }
                    for (alt = 0; alt < 2 && !did; ++alt) {
                        uint32_t nq1[4], nq2[4];
                        uint32_t du, dv;
                        int t, ok = 1, before = 0, after = 0;
                        if (alt == 0) {
                            nq1[0] = h[1]; nq1[1] = h[2]; nq1[2] = h[3]; nq1[3] = h[4];
                            nq2[0] = h[4]; nq2[1] = h[5]; nq2[2] = h[0]; nq2[3] = h[1];
                            du = h[1]; dv = h[4];
                        } else {
                            nq1[0] = h[2]; nq1[1] = h[3]; nq1[2] = h[4]; nq1[3] = h[5];
                            nq2[0] = h[5]; nq2[1] = h[0]; nq2[2] = h[1]; nq2[3] = h[2];
                            du = h[2]; dv = h[5];
                        }
                        {
                            uint64_t dk = du < dv ? ((uint64_t)du << 32) | dv : ((uint64_t)dv << 32) | du;
                            if (fq_qedge_exists(he, nhe, dk)) ok = 0;
                        }
                        for (t = 0; t < 4 && ok; ++t) {
                            int t2;
                            for (t2 = t + 1; t2 < 4; ++t2)
                                if (nq1[t] == nq1[t2] || nq2[t] == nq2[t2]) ok = 0;
                        }
                        if (!ok) continue;
                        if (fq_quad_area3(overts, nq1) <= 1e-12 || fq_quad_area3(overts, nq2) <= 1e-12) continue;
                        before = (val[h[0]] != 4) + (val[h[3]] != 4) + (val[h[1]] != 4) + (val[h[4]] != 4);
                        after = (val[h[0]] - 1 != 4) + (val[h[3]] - 1 != 4) +
                                (val[h[1]] + 1 != 4) + (val[h[4]] + 1 != 4);
                        if (after >= before) continue;
                        memcpy(&oquads[4 * q1], nq1, sizeof(nq1));
                        memcpy(&oquads[4 * q2], nq2, sizeof(nq2));
                        ++nflips;
                        did = 1;
                    }
                }
                i = j;
            }
            free(he); free(val);
            if (!did) break;
        }
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: qflip count=%zu passes=%d\n", nflips, pass);
    }
        /* Pair odd holes inside the cleanup loop, so the next round's
         * doublet/flip passes act on the merged mesh. */
    /* P5: pair odd boundary holes first (a corridor between two odd holes
         * makes one even hole the quad filler can close), so the triangle caps
         * are not needed for them. FQ_NO_ODDPAIR disables. */
        if (qex_done && nquads > 0 && nverts > 0 && !getenv("FQ_NO_ODDPAIR")) {
            size_t merged = fq_pair_odd_holes(&oquads, &nquads, &overts, &nverts);
            if (getenv("FQ_DEBUG") && merged)
                fprintf(stderr, "fq: odd-hole pairing removed %zu quads (quads=%zu verts=%zu)\n",
                        merged, nquads, nverts);
        }
        }
    }
    /* Diagnostic: dump the QEx output before hole filling (FQ_DUMP_QUADS=path). */
    if (qex_done && getenv("FQ_DUMP_QUADS")) {
        FILE *dfp = fopen(getenv("FQ_DUMP_QUADS"), "w");
        if (dfp) {
            size_t zq2, zk2;
            for (zq2 = 0; zq2 < nverts; ++zq2)
                fprintf(dfp, "v %.9g %.9g %.9g\n", (double)overts[zq2].x,
                        (double)overts[zq2].y, (double)overts[zq2].z);
            for (zq2 = 0; zq2 < nquads; ++zq2) {
                fprintf(dfp, "f");
                for (zk2 = 0; zk2 < 4; ++zk2)
                    fprintf(dfp, " %u", oquads[4 * zq2 + zk2] + 1);
                fprintf(dfp, "\n");
            }
            fclose(dfp);
        }
    }
    /* P5: fill remaining boundary loops of the QEx output with fan quads. */
    if (qex_done && nquads > 0 && nverts > 0) {
        uint64_t *dkeys = (uint64_t *)malloc(4 * nquads * sizeof(uint64_t));
        uint32_t *dba = (uint32_t *)malloc(4 * nquads * sizeof(uint32_t));
        uint32_t *dbb = (uint32_t *)malloc(4 * nquads * sizeof(uint32_t));
        uint8_t *dused = NULL;
        double *vnorm = NULL;
        size_t *bout_off = NULL, *bout_list = NULL;
        size_t ndb = 0, capv_hf = nverts, capq_hf = nquads;
        if (dkeys && dba && dbb) {
            size_t zq3, zi3, di3;
            for (zq3 = 0; zq3 < nquads; ++zq3)
                for (zi3 = 0; zi3 < 4; ++zi3) {
                    uint32_t va3 = oquads[4 * zq3 + zi3], vb3 = oquads[4 * zq3 + ((zi3 + 1) & 3)];
                    dkeys[4 * zq3 + zi3] = ((uint64_t)va3 << 32) | vb3;
                }
            {
                /* sort dkeys copy via fq_qkey-like approach: reuse qsort on keys array directly */
                int cmp_u64b(const void *pa, const void *pb);
                (void)cmp_u64b;
            }
            /* sort copy of directed keys for reverse lookup */
            {
                uint64_t *sk = (uint64_t *)malloc(4 * nquads * sizeof(uint64_t));
                if (sk) {
                    memcpy(sk, dkeys, 4 * nquads * sizeof(uint64_t));
                    /* insertion sort is O(n^2); use qsort with stdlib comparator via fq_qkey_cmp on temp structs */
                    {
                        fq_qkey *qk2 = (fq_qkey *)malloc(4 * nquads * sizeof(fq_qkey));
                        if (qk2) {
                            size_t t3;
                            for (t3 = 0; t3 < 4 * nquads; ++t3) { qk2[t3].key = sk[t3]; qk2[t3].quad = 0; }
                            qsort(qk2, 4 * nquads, sizeof(fq_qkey), fq_qkey_cmp);
                            for (t3 = 0; t3 < 4 * nquads; ++t3) sk[t3] = qk2[t3].key;
                            free(qk2);
                        }
                    }
                    for (zq3 = 0; zq3 < nquads; ++zq3) {
                        for (zi3 = 0; zi3 < 4; ++zi3) {
                            uint32_t va3 = oquads[4 * zq3 + zi3], vb3 = oquads[4 * zq3 + ((zi3 + 1) & 3)];
                            uint64_t rkey = ((uint64_t)vb3 << 32) | va3;
                            size_t lo3 = 0, hi3 = 4 * nquads;
                            int found3 = 0;
                            while (lo3 < hi3) {
                                size_t mid3 = (lo3 + hi3) / 2;
                                if (sk[mid3] == rkey) { found3 = 1; break; }
                                if (sk[mid3] < rkey) lo3 = mid3 + 1; else hi3 = mid3;
                            }
                            if (!found3) {
                                if (getenv("FQ_DEBUG") && ndb < 3) {
                                    size_t lin3 = 0, lt3;
                                    for (lt3 = 0; lt3 < 4 * nquads; ++lt3) if (sk[lt3] == rkey) ++lin3;
                                    fprintf(stderr, "fq: holefill miss edge %u->%u rkey=%llx linear=%zu sk[3]=%llx\n", va3, vb3,
                                            (unsigned long long)rkey, lin3, (unsigned long long)sk[3]);
                                }
                                dba[ndb] = va3;
                                dbb[ndb] = vb3;
                                ++ndb;
                            }
                        }
                    }
                    if (getenv("FQ_DEBUG")) {
                        size_t evitando = 0, t3;
                        for (t3 = 1; t3 < 4 * nquads; ++t3) if (sk[t3] < sk[t3 - 1]) ++evitando;
                        fprintf(stderr, "fq: holefill sorted violations=%zu sk0=%llx sk1=%llx\n", evitando,
                                (unsigned long long)(4 * nquads > 0 ? sk[0] : 0),
                                (unsigned long long)(4 * nquads > 1 ? sk[1] : 0));
                    }
                    free(sk);
                }
            }
            dused = (uint8_t *)calloc(ndb ? ndb : 1, 1);
            if (dused && ndb > 0) {
                size_t nfilled = 0;
                vnorm = (double *)calloc(3 * (nverts ? nverts : 1), sizeof(double));
                bout_off = (size_t *)calloc(nverts + 1, sizeof(size_t));
                bout_list = (size_t *)malloc((ndb ? ndb : 1) * sizeof(size_t));
                if (vnorm && bout_off && bout_list) {
                    size_t vhq, vhk, vej;
                    size_t *bout_fill = (size_t *)malloc((nverts ? nverts : 1) * sizeof(size_t));
                    for (vhq = 0; vhq < nquads; ++vhq) {
                        geomlib_vec3 pp0 = overts[oquads[4 * vhq + 0]];
                        geomlib_vec3 pp1 = overts[oquads[4 * vhq + 1]];
                        geomlib_vec3 pp2 = overts[oquads[4 * vhq + 2]];
                        geomlib_vec3 nnq = geomlib_vec3_cross(geomlib_vec3_sub(pp1, pp0), geomlib_vec3_sub(pp2, pp0));
                        for (vhk = 0; vhk < 4; ++vhk) {
                            uint32_t vvq = oquads[4 * vhq + vhk];
                            vnorm[3 * (size_t)vvq] += nnq.x;
                            vnorm[3 * (size_t)vvq + 1] += nnq.y;
                            vnorm[3 * (size_t)vvq + 2] += nnq.z;
                        }
                    }
                    for (vhq = 0; vhq < nverts; ++vhq) {
                        double nlq = sqrt(vnorm[3 * vhq] * vnorm[3 * vhq] + vnorm[3 * vhq + 1] * vnorm[3 * vhq + 1] + vnorm[3 * vhq + 2] * vnorm[3 * vhq + 2]);
                        if (nlq < 1e-20) { vnorm[3 * vhq] = 0.0; vnorm[3 * vhq + 1] = 0.0; vnorm[3 * vhq + 2] = 1.0; }
                        else { vnorm[3 * vhq] /= nlq; vnorm[3 * vhq + 1] /= nlq; vnorm[3 * vhq + 2] /= nlq; }
                    }
                    for (vej = 0; vej < ndb; ++vej) bout_off[dba[vej] + 1]++;
                    for (vhq = 0; vhq < nverts; ++vhq) bout_off[vhq + 1] += bout_off[vhq];
                    if (bout_fill) {
                        for (vhq = 0; vhq < nverts; ++vhq) bout_fill[vhq] = bout_off[vhq];
                        for (vej = 0; vej < ndb; ++vej) bout_list[bout_fill[dba[vej]]++] = vej;
                        free(bout_fill);
                    } else {
                        free(bout_off); bout_off = NULL;
                        free(bout_list); bout_list = NULL;
                    }
                } else {
                    free(vnorm); vnorm = NULL;
                    free(bout_off); bout_off = NULL;
                    free(bout_list); bout_list = NULL;
                }
                for (di3 = 0; di3 < ndb; ++di3) {
                    uint32_t loopv[1024];
                    size_t eidx[1024];
                    int nlv = 0, closed3 = 0;
                    uint32_t startv, curv;
                    size_t cur_e;
                    if (dused[di3]) continue;
                    startv = dba[di3];
                    curv = startv;
                    cur_e = di3;
                    while (nlv < 1024) {
                        uint32_t nxtv;
                        size_t best_e = (size_t)-1;
                        double bestscore = -1e100;
                        (void)0;
                        dused[cur_e] = 1;
                        eidx[nlv] = cur_e;
                        loopv[nlv] = curv;
                        ++nlv;
                        nxtv = dbb[cur_e];
                        if (nxtv == startv) { closed3 = 1; break; }
                        {
                            double inx = overts[nxtv].x - overts[curv].x;
                            double iny = overts[nxtv].y - overts[curv].y;
                            double inz = overts[nxtv].z - overts[curv].z;
                            double nnx = vnorm ? vnorm[3 * (size_t)nxtv] : 0.0;
                            double nny = vnorm ? vnorm[3 * (size_t)nxtv + 1] : 0.0;
                            double nnz = vnorm ? vnorm[3 * (size_t)nxtv + 2] : 1.0;
                            {
                                double ax3 = fabs(nnx) < 0.9 ? 1.0 : 0.0;
                                double ay3 = fabs(nnx) < 0.9 ? 0.0 : 1.0;
                                double exx3 = ay3 * nnz - 0.0 * nny;
                                double exy3 = 0.0 * nnx - ax3 * nnz;
                                double exz3 = ax3 * nny - ay3 * nnx;
                                double el3 = sqrt(exx3 * exx3 + exy3 * exy3 + exz3 * exz3);
                                double eyx3, eyy3, eyz3, ain3;
                                if (el3 < 1e-20) { exx3 = 1.0; exy3 = 0.0; exz3 = 0.0; el3 = 1.0; }
                                exx3 /= el3; exy3 /= el3; exz3 /= el3;
                                eyx3 = nny * exz3 - nnz * exy3;
                                eyy3 = nnz * exx3 - nnx * exz3;
                                eyz3 = nnx * exy3 - nny * exx3;
                                ain3 = atan2(inx * eyx3 + iny * eyy3 + inz * eyz3,
                                             inx * exx3 + iny * exy3 + inz * exz3);
                                {
                                    size_t ejb;
                                    for (ejb = bout_off ? bout_off[nxtv] : 0; bout_off && ejb < bout_off[nxtv + 1]; ++ejb) {
                                    size_t ej = bout_list[ejb];
                                    double odx3, ody3, odz3, rel3;
                                    if (dused[ej]) continue;
                                    odx3 = overts[dbb[ej]].x - overts[nxtv].x;
                                    ody3 = overts[dbb[ej]].y - overts[nxtv].y;
                                    odz3 = overts[dbb[ej]].z - overts[nxtv].z;
                                    rel3 = atan2(odx3 * eyx3 + ody3 * eyy3 + odz3 * eyz3,
                                                 odx3 * exx3 + ody3 * exy3 + odz3 * exz3) - ain3;
                                    while (rel3 <= -3.141592653589793) rel3 += 2.0 * 3.141592653589793;
                                    while (rel3 > 3.141592653589793) rel3 -= 2.0 * 3.141592653589793;
                                    if (rel3 < 3.141592653589793 - 1e-9 && rel3 > bestscore) {
                                        bestscore = rel3;
                                        best_e = ej;
                                    }
                                    }
                                }
                            }
                        }
                        if (best_e == (size_t)-1) break;
                        curv = nxtv;
                        cur_e = best_e;
                    }
                    if (!closed3 || nlv < 3) {
                        int dfs_ok = 0;
                        int ui13;
                        for (ui13 = 0; ui13 < nlv; ++ui13) dused[eidx[ui13]] = 0;
                        {
                            size_t dfs_cand[1030][16];
                            int dfs_nc[1030];
                            int dfs_ci[1030];
                            uint32_t dfs_v[1030];
                            size_t dfs_e[1030];
                            size_t budget = getenv("FQ_HOLEBUDGET") ? (size_t)atol(getenv("FQ_HOLEBUDGET")) : 200000;
                            int dsz = 0;
                            dfs_v[0] = dbb[di3];
                            dfs_e[0] = di3;
                            dfs_nc[0] = 0; dfs_ci[0] = 0;
                            {
                                size_t ej13;
                                if (bout_off && bout_list)
                                    for (ej13 = bout_off[dfs_v[0]]; ej13 < bout_off[dfs_v[0] + 1]; ++ej13) {
                                        size_t be13 = bout_list[ej13];
                                        if (!dused[be13] && dfs_nc[0] < 16)
                                            dfs_cand[0][dfs_nc[0]++] = be13;
                                    }
                            }
                            while (dsz >= 0 && budget-- > 0) {
                                if (dfs_v[dsz] == startv && dsz >= 1) { dfs_ok = 1; break; }
                                if (dfs_ci[dsz] < dfs_nc[dsz]) {
                                    size_t ce13 = dfs_cand[dsz][dfs_ci[dsz]++];
                                    int inpath13 = 0, kk13;
                                    size_t ej13;
                                    for (kk13 = 0; kk13 <= dsz; ++kk13) if (dfs_e[kk13] == ce13) inpath13 = 1;
                                    if (inpath13 || dused[ce13]) continue;
                                    if (dsz + 1 >= 1024) break;
                                    ++dsz;
                                    dfs_v[dsz] = dbb[ce13];
                                    dfs_e[dsz] = ce13;
                                    dfs_nc[dsz] = 0; dfs_ci[dsz] = 0;
                                    if (bout_off && bout_list)
                                        for (ej13 = bout_off[dfs_v[dsz]]; ej13 < bout_off[dfs_v[dsz] + 1]; ++ej13) {
                                            size_t be13 = bout_list[ej13];
                                            if (!dused[be13] && dfs_nc[dsz] < 16)
                                                dfs_cand[dsz][dfs_nc[dsz]++] = be13;
                                        }
                                } else {
                                    --dsz;
                                }
                            }
                            if (dfs_ok) {
                                int vi13;
                                loopv[0] = startv;
                                for (vi13 = 0; vi13 < dsz; ++vi13) loopv[vi13 + 1] = dfs_v[vi13];
                                nlv = dsz + 1;
                                for (vi13 = 0; vi13 <= dsz; ++vi13) dused[dfs_e[vi13]] = 1;
                                closed3 = 1;
                            }
                        }
                        if (!dfs_ok) {
                            dused[di3] = 1;
                            continue;
                        }
                    }
                    {
                        uint32_t poly3[1030];
                        int npoly3 = nlv, ci13;
                        double cenx3 = 0.0, ceny3 = 0.0, cenz3 = 0.0;
                        uint32_t center3;
                        for (ci13 = 0; ci13 < nlv; ++ci13) {
                            poly3[ci13] = loopv[ci13];
                            cenx3 += overts[loopv[ci13]].x;
                            ceny3 += overts[loopv[ci13]].y;
                            cenz3 += overts[loopv[ci13]].z;
                        }
                        cenx3 /= (double)nlv; ceny3 /= (double)nlv; cenz3 /= (double)nlv;
                        /* Odd hole: no quad-only conforming cap exists (a
                         * midpoint on a boundary edge is a T-junction: the
                         * outside quad keeps the unsplit edge). Close it with
                         * triangles instead: the n-gon itself for n=3, else a
                         * centre plus n triangles. Measured: the four
                         * triangular holes of the torus keep it open at
                         * bnd=12, chi=-4; a quad cap cannot close them. */
                        if ((npoly3 & 1) && npoly3 < 1029 && !getenv("FQ_NO_TRICAP")) {
                            int ei13;
                            if (npoly3 == 3) {
                                if (poly3[0] != poly3[1] && poly3[1] != poly3[2] &&
                                    poly3[2] != poly3[0]) {
                                    if (ntris + 1 > otris_cap) {
                                        size_t nc3 = otris_cap ? otris_cap * 2 : 64;
                                        uint32_t *na3 = (uint32_t *)realloc(otris, nc3 * 3 * sizeof(uint32_t));
                                        if (!na3) continue;
                                        otris = na3; otris_cap = nc3;
                                    }
                                    otris[3 * ntris] = poly3[0];
                                    otris[3 * ntris + 1] = poly3[1];
                                    otris[3 * ntris + 2] = poly3[2];
                                    ++ntris;
                                    ++nfilled;
                                    continue;
                                }
                            }
                            if (nverts < capv_hf) { /* grow through realloc below */ }
                            if (nverts >= capv_hf) {
                                size_t nc3 = capv_hf * 2;
                                geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(overts, nc3 * sizeof(geomlib_vec3));
                                if (!na3) continue;
                                overts = na3; capv_hf = nc3;
                            }
                            {
                                uint32_t center3 = (uint32_t)nverts;
                                overts[nverts].x = (float)cenx3;
                                overts[nverts].y = (float)ceny3;
                                overts[nverts].z = (float)cenz3;
                                ++nverts;
                                if (ntris + (size_t)npoly3 > otris_cap) {
                                    size_t nc3 = otris_cap ? otris_cap : 64;
                                    uint32_t *na3;
                                    while (ntris + (size_t)npoly3 > nc3) nc3 *= 2;
                                    na3 = (uint32_t *)realloc(otris, nc3 * 3 * sizeof(uint32_t));
                                    if (!na3) continue;
                                    otris = na3; otris_cap = nc3;
                                }
                                for (ei13 = 0; ei13 < npoly3; ++ei13) {
                                    uint32_t a3 = poly3[ei13], b3 = poly3[(ei13 + 1) % npoly3];
                                    if (a3 == b3 || a3 == center3 || b3 == center3) continue;
                                    otris[3 * ntris] = center3;
                                    otris[3 * ntris + 1] = a3;
                                    otris[3 * ntris + 2] = b3;
                                    ++ntris;
                                }
                                ++nfilled;
                                continue;
                            }
                        }
                        if ((npoly3 & 1) && npoly3 < 1029) {
                            int beste3 = 0, ei13;
                            double bestd3 = -1.0;
                            uint32_t mid3;
                            for (ei13 = 0; ei13 < npoly3; ++ei13) {
                                double dx3 = overts[poly3[ei13]].x - overts[poly3[(ei13 + 1) % npoly3]].x;
                                double dy3 = overts[poly3[ei13]].y - overts[poly3[(ei13 + 1) % npoly3]].y;
                                double dz3 = overts[poly3[ei13]].z - overts[poly3[(ei13 + 1) % npoly3]].z;
                                double d3 = dx3 * dx3 + dy3 * dy3 + dz3 * dz3;
                                if (d3 > bestd3) { bestd3 = d3; beste3 = ei13; }
                            }
                            if (nverts >= capv_hf) {
                                size_t nc3 = capv_hf * 2;
                                geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(overts, nc3 * sizeof(geomlib_vec3));
                                if (!na3) continue;
                                overts = na3; capv_hf = nc3;
                            }
                            mid3 = (uint32_t)nverts;
                            overts[nverts].x = 0.5f * (overts[poly3[beste3]].x + overts[poly3[(beste3 + 1) % npoly3]].x);
                            overts[nverts].y = 0.5f * (overts[poly3[beste3]].y + overts[poly3[(beste3 + 1) % npoly3]].y);
                            overts[nverts].z = 0.5f * (overts[poly3[beste3]].z + overts[poly3[(beste3 + 1) % npoly3]].z);
                            ++nverts;
                            memmove(&poly3[beste3 + 2], &poly3[beste3 + 1],
                                    (size_t)(npoly3 - beste3 - 1) * sizeof(uint32_t));
                            poly3[beste3 + 1] = mid3;
                            ++npoly3;
                        }
                        if (nverts >= capv_hf) {
                            size_t nc3 = capv_hf * 2;
                            geomlib_vec3 *na3 = (geomlib_vec3 *)realloc(overts, nc3 * sizeof(geomlib_vec3));
                            if (!na3) continue;
                            overts = na3; capv_hf = nc3;
                        }
                        center3 = (uint32_t)nverts;
                        overts[nverts].x = (float)cenx3;
                        overts[nverts].y = (float)ceny3;
                        overts[nverts].z = (float)cenz3;
                        ++nverts;
                        if (nquads + (size_t)(npoly3 / 2) > capq_hf) {
                            size_t nc3 = capq_hf;
                            uint32_t *na3;
                            while (nquads + (size_t)(npoly3 / 2) > nc3) nc3 *= 2;
                            na3 = (uint32_t *)realloc(oquads, nc3 * 4 * sizeof(uint32_t));
                            if (!na3) { nverts--; continue; }
                            oquads = na3; capq_hf = nc3;
                        }
                        {
                            int fi13;
                            for (fi13 = 0; fi13 < npoly3; fi13 += 2) {
                                uint32_t qq3[4];
                                qq3[0] = center3;
                                qq3[1] = poly3[fi13];
                                qq3[2] = poly3[fi13 + 1];
                                qq3[3] = poly3[(fi13 + 2) % npoly3];
                                if (qq3[1] == qq3[2] || qq3[2] == qq3[3] || qq3[3] == qq3[0] || qq3[0] == qq3[1]) continue;
                                /* Never create a non-manifold edge: an edge
                                 * already used by two output quads (a repeated
                                 * hole vertex) is left open instead. */
                                {
                                    int kk13, skipq13 = 0;
                                    for (kk13 = 0; kk13 < 4 && !skipq13; ++kk13) {
                                        uint32_t a13 = qq3[kk13], b13 = qq3[(kk13 + 1) % 4];
                                        size_t zq13;
                                        int cnt13 = 0;
                                        for (zq13 = 0; zq13 < nquads; ++zq13) {
                                            int zk13;
                                            for (zk13 = 0; zk13 < 4; ++zk13) {
                                                uint32_t c13 = oquads[4 * zq13 + zk13];
                                                uint32_t d13 = oquads[4 * zq13 + (zk13 + 1) % 4];
                                                if ((c13 == a13 && d13 == b13) || (c13 == b13 && d13 == a13)) {
                                                    ++cnt13;
                                                    break;
                                                }
                                            }
                                        }
                                        if (cnt13 >= 2) skipq13 = 1;
                                    }
                                    if (skipq13) continue;
                                }
                                memcpy(&oquads[4 * nquads], qq3, sizeof(qq3));
                                ++nquads;
                            }
                        }
                        ++nfilled;
                    }
                }
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: hole fill loops=%zu boundary_edges=%zu quads=%zu verts=%zu\n",
                            nfilled, ndb, nquads, nverts);
            }
        }
        free(dkeys); free(dba); free(dbb); free(dused); free(vnorm); free(bout_off); free(bout_list);
    }

    output->vertices = overts;
    output->vertex_count = nverts;
    output->quads = oquads;
    output->quad_count = nquads;
    output->triangles = otris;
    output->triangle_count = ntris;
    overts = NULL;
    oquads = NULL;
    otris = NULL;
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
        if (acc) {
            for (i = 0; i < nverts; ++i) qm_project_vertex(&output->vertices[i], acc);
            if (locked) qm_relax(output, locked, p->smoothing_iterations, p->planarize_iterations, acc);
            geomlib_accel_free(acc);
        }
        free(locked);
        free(cs);
    }

done:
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
    free(overts);
    free(oquads);
    free(seams);
    free(orig);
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
