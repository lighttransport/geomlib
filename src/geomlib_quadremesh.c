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

#include "geomlib_closest_internal.h"
#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_premesh.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

int geomlib_qm_copy_trimesh(const geomlib_trimesh *in, geomlib_trimesh *out)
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

QM_SORT(qm_sort_corner_array, qm_corner, qm_cmp_corner)

void geomlib_qm_sort_corners(qm_corner *c, size_t n)
{
    qm_sort_corner_array(c, n);
}

void geomlib_qm_edgeset_free(qm_edgeset *set)
{
    if (!set) return;
    free(set->edges);
    memset(set, 0, sizeof(*set));
}

int geomlib_qm_build_edges(const geomlib_trimesh *m, qm_edgeset *out)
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
    geomlib_qm_sort_corners(corners, nc);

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

void geomlib_qm_project_vertex(geomlib_vec3 *v, const geomlib_accel *acc)
{
    geomlib_vec3 closest;
    float dist;
    if (!acc) return;
    if (geomlib_accel_closest_point(acc, *v, &closest, &dist, NULL) &&
        qm_finite_vec(closest)) {
        *v = closest;
    }
}

typedef struct {
    geomlib_quadmesh *qm;
    const uint8_t *locked;
    const geomlib_accel *acc;
    size_t *hints;
} qm_projection;

static void qm_project_range(size_t begin, size_t end, unsigned thread_id, void *user)
{
    const qm_projection *batch = (const qm_projection *)user;
    geomlib_vec3 *vertices = batch->qm->vertices;
    (void)thread_id;
    for (size_t i = begin; i < end; ++i) {
        uint32_t hint;
        geomlib_vec3 pt;
        if (batch->locked && batch->locked[i]) continue;
        hint = (uint32_t)batch->hints[i];
        if (geomlib_accel_project_hint(batch->acc, vertices[i], &pt, &hint) && qm_finite_vec(pt))
            vertices[i] = pt;
        batch->hints[i] = hint;
    }
}

static void qm_project_step(geomlib_quadmesh *qm, const uint8_t *locked,
                            const geomlib_accel *acc, size_t *hints)
{
    qm_projection batch = {qm, locked, acc, hints};
    if (qm->vertex_count >= 65536)
        geomlib_parallel_for(qm->vertex_count, 1024, 8, qm_project_range, &batch);
    else
        qm_project_range(0, qm->vertex_count, 0, &batch);
}

void geomlib_qm_relax(geomlib_quadmesh *qm, const uint8_t *locked,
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
            geomlib_qm_sort_corners(cs, n);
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

    /* Reuse the ring cursors for the previous projection per vertex. */
    if (acc) memset(fill, 0xff, V * sizeof(*fill));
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
            if (acc) qm_project_step(qm, locked, acc, fill);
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
            if (acc) qm_project_step(qm, locked, acc, fill);
        }
    }

    free(tmp);
    free(off); free(ring); free(fill);
}
/* ============================================================================
 * Remeshing entry point
 * ============================================================================ */

/* Default for max_matching_triangles. */
#define QM_DEFAULT_MATCHING_TRIANGLES 200000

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

int geomlib_qm_pair(const geomlib_trimesh *input, const geomlib_quadremesh_params *params,
                    float rim_cos, const geomlib_accel *source, geomlib_quadmesh *output)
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
    geomlib_accel *owned = NULL;
    const geomlib_accel *acc = NULL;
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

    rc = geomlib_qm_copy_trimesh(input, &work);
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
        /* A field trial can simplify nearly straight runs before
         * pairing while still locking the new rim during relaxation. */
        pm.preserve_boundary = rim_cos > 0.0f ? 0 : p->preserve_boundaries;
        pm.straight_cos = rim_cos > 0.0f ? rim_cos : 0.866f;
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

    rc = geomlib_qm_build_edges(&work, &es);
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
    geomlib_qm_edgeset_free(&es);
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
        if (!source) owned = geomlib_accel_create(input, GEOMLIB_ACCEL_BUILTIN);
        acc = source ? source : owned;
    }

    geomlib_qm_relax(&mixed, locked, p->smoothing_iterations,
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
                geomlib_qm_project_vertex(&sub.vertices[i], acc);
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
    if (owned) geomlib_accel_free(owned);
    free(locked);
    free(mt.match);
    free(mt.match_cand);
    qm_graph_free(&graph);
    free(cands);
    geomlib_qm_edgeset_free(&es);
    geomlib_trimesh_free(&work);
    return rc;
}

int geomlib_remesh_to_quads(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output)
{
    return geomlib_qm_pair(input, params, 0.0f, NULL, output);
}
