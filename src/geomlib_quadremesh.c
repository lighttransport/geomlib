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
    }
    if (!m->keys || !m->used || (wide && (!m->val || !m->tri || !m->score))) {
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
    if (!keys || !used || (m->val && !val) || (m->tri && !tri) || (m->score && !score)) {
        free(keys); free(used); free(val); free(tri); free(score);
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
    }
    free(m->keys); free(m->used); free(m->val); free(m->tri); free(m->score);
    m->keys = keys; m->used = used; m->val = val; m->tri = tri; m->score = score;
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

    rc = fq_singular_vertices(m, field, &quart);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < nv; ++i) { sum_q += quart[i]; nsing += quart[i] != 0; }
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: singular vertices=%d quarter index sum=%d (4*chi)\n", nsing, sum_q);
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

/* Tutte fallback for a degenerate LSCM (e.g. a flat disk): map the boundary
 * loop to a circle by arc length and relax the interior to the average of its
 * neighbours. With a convex (circular) boundary and positive weights this is
 * injective for a disk. */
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
        uint32_t *bnext = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
        size_t nbound = 0;
        if (!bnext) { free(cnt); free(off); free(nbr); return GEOMLIB_MESH_ERROR_MEMORY; }
        for (i = 0; i < V; ++i) bnext[i] = UINT32_MAX;
        for (f = 0; f < F; ++f)
            for (k = 0; k < 3; ++k) {
                uint32_t a = m->indices[3 * f + k], b = m->indices[3 * f + (k + 1) % 3];
                size_t ff, kk, c2 = 0;
                for (ff = 0; ff < F; ++ff)
                    for (kk = 0; kk < 3; ++kk)
                        if (m->indices[3 * ff + kk] == a &&
                            m->indices[3 * ff + (kk + 1) % 3] == b)
                            ++c2;
                if (c2 == 1) bnext[a] = b;
            }
        {
            uint32_t start = UINT32_MAX, cur;
            for (i = 0; i < V; ++i)
                if (isb[i] && bnext[i] != UINT32_MAX) { start = (uint32_t)i; break; }
            if (start != UINT32_MAX) {
                cur = start;
                do { ++nbound; cur = bnext[cur]; } while (cur != start && cur != UINT32_MAX && nbound < V);
                cur = start;
                for (size_t t = 0; t < nbound; ++t) {
                    double ang = 2.0 * M_PI * (double)t / (double)nbound;
                    u[cur] = cos(ang);
                    v[cur] = sin(ang);
                    cur = bnext[cur];
                    if (cur == UINT32_MAX) break;
                }
            }
        }
        free(bnext);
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
    fq_map cells = {0}, corners = {0};
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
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

    rc = geomlib_compute_cut_graph(&work, &seams, &ns);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* Field on the original surface: the cut seam is not a real boundary and
     * must not pull the field. Cut copies inherit their source vertex field. */
    if (getenv("FQ_MIQ"))
        rc = geomlib_compute_orientation_field_miq(&work, &field);
    else
        rc = geomlib_compute_orientation_field(&work, &field);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* Branch cuts through singular vertices so the field is trivial on the cut. */
    rc = fq_branch_cuts(&work, &field, &seams, &ns);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = geomlib_cut_mesh(&work, seams, ns, &cut, &orig);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* Open seam tips so the UV domain is a genuine disk. */
    rc = fq_unpinch(&cut, seams, ns, &orig);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    V = cut.vertex_count;

    rc = geomlib_cotmatrix(&cut, &L);
    if (rc != GEOMLIB_SPARSE_SUCCESS) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    bu = (double *)calloc(V, sizeof(double));
    bv = (double *)calloc(V, sizeof(double));
    u = (double *)calloc(V, sizeof(double));
    v = (double *)calloc(V, sizeof(double));
    if (!bu || !bv || !u || !v) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }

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
        float sc, th;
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
        if (geomlib_parameterize_lscm_free(&cut, (uint32_t)pin0, (uint32_t)pin1, &lscm) !=
            GEOMLIB_MESH_SUCCESS) {
            free(isb); geomlib_uv_coords_free(&lscm);
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto done;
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
        /* Interior-only reduced system with the boundary values fixed. */
        {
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
        /* Local injectivity pass on the interior: no triangle may flip. */
        {
            size_t before = 0, after = 0, f;
            for (f = 0; f < cut.triangle_count; ++f) {
                uint32_t a = cut.indices[3 * f], b = cut.indices[3 * f + 1], c = cut.indices[3 * f + 2];
                double ar = (u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]);
                if (ar < 0.0) ++before;
            }
            fq_untangle(&cut, isb, u, v, 50);
            for (f = 0; f < cut.triangle_count; ++f) {
                uint32_t a = cut.indices[3 * f], b = cut.indices[3 * f + 1], c = cut.indices[3 * f + 2];
                double ar = (u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]);
                if (ar < 0.0) ++after;
            }
            if (getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: untangle flips %zu -> %zu\n", before, after);
        }
        {
            double auv2 = 0.0;
            size_t ff;
            for (ff = 0; ff < cut.triangle_count; ++ff) {
                uint32_t a = cut.indices[3 * ff], b = cut.indices[3 * ff + 1], cc2 = cut.indices[3 * ff + 2];
                auv2 += fabs((u[b] - u[a]) * (v[cc2] - v[a]) - (u[cc2] - u[a]) * (v[b] - v[a]));
            }
            if (!(auv2 > 1e-12)) fq_tutte(&cut, isb, u, v);
        }
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: boundary nb=%zu interior=%zu scale=%.4f rot=%.3f\n", nb, nint, sc, th);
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
        if (abs_area > 1e-12 && target > 0.0) {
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
    {
        size_t max_cells = (size_t)(4.0 * (double)cut.triangle_count + 1000000.0);
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            float ux[3], uy[3], lo0, lo1, hi0, hi1;
            int32_t ci, cj;
            ux[0] = (float)u[i0]; uy[0] = (float)v[i0];
            ux[1] = (float)u[i1]; uy[1] = (float)v[i1];
            ux[2] = (float)u[i2]; uy[2] = (float)v[i2];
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
            fq_bary((float)fq_key_i(corners.keys[slot]), (float)fq_key_j(corners.keys[slot]),
                    (float)u[fv[0]], (float)v[fv[0]], (float)u[fv[1]], (float)v[fv[1]],
                    (float)u[fv[2]], (float)v[fv[2]], gw);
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
    /* Emit one quad per covered cell whose four corners exist. */
    {
        size_t slot;
        for (slot = 0; slot < cells.cap; ++slot) {
            int32_t i0, j0;
            size_t cs[4];
            int k, ok = 1;
            if (!cells.used[slot]) continue;
            i0 = fq_key_i(cells.keys[slot]);
            j0 = fq_key_j(cells.keys[slot]);
            for (k = 0; k < 4; ++k) {
                int32_t gi = i0 + (k == 1 || k == 2), gj = j0 + (k >= 2);
                cs[k] = fq_map_find(&corners, fq_key(gi, gj));
                if (cs[k] == SIZE_MAX || corners.val[cs[k]] == UINT32_MAX) { ok = 0; break; }
            }
            if (!ok) continue;
            {
                /* Reject quads spanning different UV sheets: a valid cell has
                 * all four 3D edges near the target size. */
                int kk, big = 0;
                for (kk = 0; kk < 4; ++kk) {
                    geomlib_vec3 a = overts[corners.val[cs[kk]]];
                    geomlib_vec3 b = overts[corners.val[cs[(kk + 1) & 3]]];
                    if (geomlib_vec3_length(geomlib_vec3_sub(a, b)) > 3.0f * quad) big = 1;
                }
                if (big) continue;
            }
            for (k = 0; k < 4; ++k) oquads[nquads * 4 + k] = corners.val[cs[k]];
            ++nquads;
        }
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
            if (used && rmap) {
                for (zq = 0; zq < nquads; ++zq)
                    for (zi = 0; zi < 4; ++zi) {
                        uint32_t a = oquads[4 * zq + zi], b = oquads[4 * zq + (zi + 1) % 4];
                        qk[nk].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                        qk[nk].quad = (uint32_t)zq;
                        ++nk;
                    }
                qsort(qk, nk, sizeof(fq_qkey), fq_qkey_cmp);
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
                            if ((size_t)sz[r] * 4 < zlargest) continue;
                            c0 = overts[oquads[4 * zq + 0]];
                            c1 = overts[oquads[4 * zq + 1]];
                            c2 = overts[oquads[4 * zq + 2]];
                            c3 = overts[oquads[4 * zq + 3]];
                            n1 = geomlib_vec3_cross(geomlib_vec3_sub(c1, c0), geomlib_vec3_sub(c2, c0));
                            n2 = geomlib_vec3_cross(geomlib_vec3_sub(c2, c0), geomlib_vec3_sub(c3, c0));
                            navg = geomlib_vec3_add(n1, n2);
                            if (geomlib_vec3_dot(n1, navg) <= 0.0 ||
                                geomlib_vec3_dot(n2, navg) <= 0.0 ||
                                geomlib_vec3_length(navg) < 1e-6 * (double)quad * (double)quad)
                                continue;
                            for (zi = 0; zi < 4; ++zi) oquads[4 * zqq + zi] = oquads[4 * zq + zi];
                            ++zqq;
                        }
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
        }
        free(qk);
        free(qf);
    }
    output->vertices = overts;
    output->vertex_count = nverts;
    output->quads = oquads;
    output->quad_count = nquads;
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
