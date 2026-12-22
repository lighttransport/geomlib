/*
 * geomlib - Internal split / collapse / flip sweeps (see geomlib_premesh.h)
 *
 * Clean-room implementation of the split / collapse / flip loop described in
 * Botsch and Kobbelt, "A Remeshing Approach to Multiresolution Modeling",
 * SGP 2004, with creases and boundaries kept in place. There is no tangential
 * smoothing here; the quad pipeline relaxes its own output.
 *
 * Each sweep rebuilds the edge table once and applies operations that do not
 * touch each other, so a sweep costs O(T log T) and the number of sweeps grows
 * with log(input edge / target). C11, no dependencies, wasm32 safe.
 */

#include "geomlib_premesh.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define PM_NONE UINT32_MAX
#define PM_MAX_SWEEPS 64
#define PM_FLIP_SWEEPS 12

/* One record per undirected edge; its incident faces are
 * corner_tri[first .. first + count). */
typedef struct pm_edge {
    uint32_t a, b;
    uint32_t first, count;
    float len;
    uint8_t crease;
} pm_edge;

typedef struct pm_corner {
    uint32_t a, b, tri;
} pm_corner;

typedef struct pm_topo {
    pm_edge *edges;
    size_t edge_count;
    uint32_t *corner_tri;
    uint32_t *off;   /* V + 1 offsets into ring */
    uint32_t *ring;  /* triangles around each vertex */
} pm_topo;

static int pm_cmp_corner(const void *pa, const void *pb)
{
    const pm_corner *x = (const pm_corner *)pa, *y = (const pm_corner *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    if (x->tri != y->tri) return x->tri < y->tri ? -1 : 1;
    return 0;
}

static int pm_cmp_ends(const pm_edge *x, const pm_edge *y)
{
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return 0;
}

static int pm_cmp_longest(const void *pa, const void *pb)
{
    const pm_edge *x = (const pm_edge *)pa, *y = (const pm_edge *)pb;
    if (x->len != y->len) return x->len > y->len ? -1 : 1;
    return pm_cmp_ends(x, y);
}

static int pm_cmp_shortest(const void *pa, const void *pb)
{
    const pm_edge *x = (const pm_edge *)pa, *y = (const pm_edge *)pb;
    if (x->len != y->len) return x->len < y->len ? -1 : 1;
    return pm_cmp_ends(x, y);
}

static geomlib_vec3 pm_area_normal(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    return geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a));
}

static geomlib_vec3 pm_tri_normal(const geomlib_trimesh *m, uint32_t t)
{
    const uint32_t *f = &m->indices[3 * (size_t)t];
    return pm_area_normal(m->vertices[f[0]], m->vertices[f[1]], m->vertices[f[2]]);
}

/* Edge length, or 0 when it is not finite so that it is never split. */
static float pm_len(const geomlib_trimesh *m, uint32_t a, uint32_t b)
{
    float l = geomlib_vec3_length(geomlib_vec3_sub(m->vertices[a], m->vertices[b]));
    return isfinite(l) ? l : 0.0f;
}

static uint32_t pm_opposite(const uint32_t *f, uint32_t a, uint32_t b)
{
    int k;
    for (k = 0; k < 3; ++k)
        if (f[k] != a && f[k] != b) return f[k];
    return PM_NONE;
}

static void pm_topo_free(pm_topo *tp)
{
    free(tp->edges);
    free(tp->corner_tri);
    free(tp->off);
    free(tp->ring);
    memset(tp, 0, sizeof(*tp));
}

/* Edge table, crease flags and vertex rings of the current mesh. */
static int pm_topo_build(pm_topo *tp, const geomlib_trimesh *m, float crease_cos)
{
    size_t T = m->triangle_count, V = m->vertex_count, nc = 3 * T, i, n = 0;
    pm_corner *cs = (pm_corner *)malloc(nc * sizeof(pm_corner));
    uint32_t *start = (uint32_t *)calloc(V + 1, sizeof(uint32_t));
    memset(tp, 0, sizeof(*tp));
    tp->edges = (pm_edge *)malloc(nc * sizeof(pm_edge));
    tp->corner_tri = (uint32_t *)malloc(nc * sizeof(uint32_t));
    tp->off = (uint32_t *)calloc(V + 2, sizeof(uint32_t));
    tp->ring = (uint32_t *)malloc(nc * sizeof(uint32_t));
    if (!cs || !start || !tp->edges || !tp->corner_tri || !tp->off || !tp->ring) {
        free(cs);
        free(start);
        pm_topo_free(tp);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    /* Bucket the corners by their smaller vertex, then sort each small bucket;
     * the order is that of pm_cmp_corner over the whole array. */
    for (i = 0; i < nc; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i / 3 * 3 + (i % 3 + 1) % 3];
        ++start[(a < b ? a : b) + 1];
        ++tp->off[a + 2];
    }
    for (i = 0; i < V; ++i) start[i + 1] += start[i];
    for (i = 0; i < nc; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i / 3 * 3 + (i % 3 + 1) % 3];
        pm_corner *c = &cs[start[a < b ? a : b]++];
        c->a = a < b ? a : b;
        c->b = a < b ? b : a;
        c->tri = (uint32_t)(i / 3);
    }
    /* start[v] is now the end of bucket v. */
    for (i = 0; i < V; ++i) {
        size_t lo = i ? start[i - 1] : 0, hi = start[i], x, y;
        if (hi - lo > 32) {
            qsort(cs + lo, hi - lo, sizeof(pm_corner), pm_cmp_corner);
            continue;
        }
        for (x = lo + 1; x < hi; ++x) {
            pm_corner c = cs[x];
            for (y = x; y > lo && pm_cmp_corner(&c, &cs[y - 1]) < 0; --y) cs[y] = cs[y - 1];
            cs[y] = c;
        }
    }
    free(start);
    for (i = 2; i < V + 2; ++i) tp->off[i] += tp->off[i - 1];
    for (i = 0; i < nc; ++i) tp->ring[tp->off[m->indices[i] + 1]++] = (uint32_t)(i / 3);

    for (i = 0; i < nc;) {
        size_t j = i;
        pm_edge *e = &tp->edges[n++];
        while (j < nc && cs[j].a == cs[i].a && cs[j].b == cs[i].b) {
            tp->corner_tri[j] = cs[j].tri;
            ++j;
        }
        e->a = cs[i].a;
        e->b = cs[i].b;
        e->first = (uint32_t)i;
        e->count = (uint32_t)(j - i);
        e->len = pm_len(m, e->a, e->b);
        e->crease = e->count != 2;
        if (e->count == 2 && crease_cos > -1.0f) {
            geomlib_vec3 n0 = pm_tri_normal(m, cs[i].tri);
            geomlib_vec3 n1 = pm_tri_normal(m, cs[i + 1].tri);
            float l = geomlib_vec3_length(n0) * geomlib_vec3_length(n1);
            if (l > 0.0f && geomlib_vec3_dot(n0, n1) < crease_cos * l) e->crease = 1;
        }
        i = j;
    }
    tp->edge_count = n;
    free(cs);
    return GEOMLIB_MESH_SUCCESS;
}

/* Split every edge longer than max_len at its midpoint, longest first and at
 * most one per triangle and sweep. */
int geomlib_premesh_split(geomlib_trimesh *m, float max_len, size_t max_tris)
{
    int sweep;
    for (sweep = 0; sweep < PM_MAX_SWEEPS; ++sweep) {
        pm_topo tp;
        uint8_t *used;
        size_t T = m->triangle_count, V = m->vertex_count, i, n = 0, nv = 0, nt = 0, w;
        int rc = pm_topo_build(&tp, m, -2.0f);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        for (i = 0; i < tp.edge_count; ++i)
            if (tp.edges[i].len > max_len) tp.edges[n++] = tp.edges[i];
        if (n == 0) {
            pm_topo_free(&tp);
            break;
        }
        qsort(tp.edges, n, sizeof(pm_edge), pm_cmp_longest);
        used = (uint8_t *)calloc(T, 1);
        if (!used) {
            pm_topo_free(&tp);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0, w = 0; i < n; ++i) {
            const pm_edge e = tp.edges[i];
            uint32_t j;
            for (j = 0; j < e.count; ++j)
                if (used[tp.corner_tri[e.first + j]]) break;
            if (j < e.count) continue;
            for (j = 0; j < e.count; ++j) used[tp.corner_tri[e.first + j]] = 1;
            tp.edges[w++] = e;
            ++nv;
            nt += e.count;
        }
        free(used);
        if (T + nt > max_tris || V + nv >= PM_NONE) {
            pm_topo_free(&tp);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        {
            geomlib_vec3 *vv = (geomlib_vec3 *)realloc(m->vertices, (V + nv) * sizeof(*vv));
            uint32_t *ii;
            if (vv) {
                m->vertices = vv;
                m->vertex_capacity = V + nv;
            }
            ii = (uint32_t *)realloc(m->indices, 3 * (T + nt) * sizeof(*ii));
            if (ii) {
                m->indices = ii;
                m->triangle_capacity = T + nt;
            }
            if (!vv || !ii) {
                pm_topo_free(&tp);
                return GEOMLIB_MESH_ERROR_MEMORY;
            }
        }
        for (i = 0; i < w; ++i) {
            const pm_edge *e = &tp.edges[i];
            uint32_t mid = (uint32_t)m->vertex_count++, j;
            m->vertices[mid] = geomlib_vec3_mul(
                geomlib_vec3_add(m->vertices[e->a], m->vertices[e->b]), 0.5f);
            for (j = 0; j < e->count; ++j) {
                uint32_t *f = &m->indices[3 * (size_t)tp.corner_tri[e->first + j]];
                uint32_t *g = &m->indices[3 * m->triangle_count++];
                int k;
                /* f keeps the a half and g takes the b half, both wound as f. */
                for (k = 0; k < 3; ++k) {
                    g[k] = f[k] == e->a ? mid : f[k];
                    if (f[k] == e->b) f[k] = mid;
                }
            }
        }
        pm_topo_free(&tp);
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* How far a vertex may move: anywhere, along its crease, or not at all. */
enum { PM_FREE = 0, PM_CREASE = 1, PM_FIXED = 2 };

static uint8_t *pm_vertex_class(const geomlib_trimesh *m, const pm_topo *tp,
                                int preserve_boundary)
{
    size_t V = m->vertex_count, i;
    uint8_t *cls = (uint8_t *)calloc(V, 1);
    uint8_t *deg = (uint8_t *)calloc(V, 1);
    uint32_t *nb = (uint32_t *)malloc(2 * V * sizeof(uint32_t));
    if (!cls || !deg || !nb) {
        free(cls);
        free(deg);
        free(nb);
        return NULL;
    }
    for (i = 0; i < tp->edge_count; ++i) {
        const pm_edge *e = &tp->edges[i];
        int k;
        if (!e->crease) continue;
        for (k = 0; k < 2; ++k) {
            uint32_t v = k ? e->b : e->a, o = k ? e->a : e->b;
            if (deg[v] < 2) nb[2 * (size_t)v + deg[v]] = o;
            if (deg[v] < 3) ++deg[v];
            if (e->count > 2 || (e->count == 1 && preserve_boundary)) cls[v] = PM_FIXED;
        }
    }
    for (i = 0; i < V; ++i) {
        if (cls[i] == PM_FIXED || deg[i] == 0) continue;
        cls[i] = PM_FIXED;
        if (deg[i] == 2) {
            geomlib_vec3 u = geomlib_vec3_sub(m->vertices[i], m->vertices[nb[2 * i]]);
            geomlib_vec3 v = geomlib_vec3_sub(m->vertices[nb[2 * i + 1]], m->vertices[i]);
            /* Turns above 30 degrees are corners. */
            if (geomlib_vec3_dot(u, v) >
                0.866f * geomlib_vec3_length(u) * geomlib_vec3_length(v))
                cls[i] = PM_CREASE;
        }
    }
    free(deg);
    free(nb);
    return cls;
}

/* Would moving v to p keep every triangle around v valid? Triangles that also
 * contain `other` disappear with the collapse and are skipped. */
static int pm_move_ok(const geomlib_trimesh *m, const pm_topo *tp, uint32_t v,
                      uint32_t other, geomlib_vec3 p, float max_len)
{
    uint32_t j;
    for (j = tp->off[v]; j < tp->off[v + 1]; ++j) {
        const uint32_t *f = &m->indices[3 * (size_t)tp->ring[j]];
        geomlib_vec3 q[3], n0, n1;
        float l0, l1;
        int k;
        if (f[0] == other || f[1] == other || f[2] == other) continue;
        for (k = 0; k < 3; ++k) {
            q[k] = f[k] == v ? p : m->vertices[f[k]];
            if (f[k] != v &&
                !(geomlib_vec3_length(geomlib_vec3_sub(p, q[k])) <= max_len))
                return 0;
        }
        n0 = pm_tri_normal(m, tp->ring[j]);
        n1 = pm_area_normal(q[0], q[1], q[2]);
        l0 = geomlib_vec3_length(n0);
        l1 = geomlib_vec3_length(n1);
        if (!(l1 > 1e-5f * max_len * max_len)) return 0;
        if (l0 > 0.0f && !(geomlib_vec3_dot(n0, n1) > 0.7f * l0 * l1)) return 0;
    }
    return 1;
}

/* Link condition for merging b into a: the ends share only the edge's opposite
 * vertices, none of which may drop below valence three. stamp is scratch that
 * never holds `mark` on entry. */
static int pm_link_ok(const geomlib_trimesh *m, const pm_topo *tp, const pm_edge *e,
                      uint32_t a, uint32_t b, const uint8_t *cls,
                      const uint8_t *touched, uint32_t *stamp, uint32_t mark)
{
    uint32_t j, common = 0;
    int k;
    for (j = 0; j < e->count; ++j) {
        uint32_t c = pm_opposite(&m->indices[3 * (size_t)tp->corner_tri[e->first + j]], a, b);
        if (c == PM_NONE || touched[c] ||
            tp->off[c + 1] - tp->off[c] <= (cls[c] == PM_FREE ? 3u : 1u))
            return 0;
    }
    for (j = tp->off[a]; j < tp->off[a + 1]; ++j)
        for (k = 0; k < 3; ++k) stamp[m->indices[3 * (size_t)tp->ring[j] + (size_t)k]] = mark;
    stamp[a] = stamp[b] = 0;
    for (j = tp->off[b]; j < tp->off[b + 1]; ++j)
        for (k = 0; k < 3; ++k) {
            uint32_t v = m->indices[3 * (size_t)tp->ring[j] + (size_t)k];
            if (stamp[v] == mark) {
                stamp[v] = 0;
                ++common;
            }
        }
    return common == e->count;
}

/* Replace b by a and mark everything around either as used in this sweep. */
static void pm_merge(geomlib_trimesh *m, const pm_topo *tp, uint32_t a, uint32_t b,
                     uint8_t *touched)
{
    uint32_t j;
    int k;
    for (k = 0; k < 2; ++k) {
        uint32_t v = k ? b : a;
        for (j = tp->off[v]; j < tp->off[v + 1]; ++j) {
            const uint32_t *f = &m->indices[3 * (size_t)tp->ring[j]];
            touched[f[0]] = touched[f[1]] = touched[f[2]] = 1;
        }
    }
    for (j = tp->off[b]; j < tp->off[b + 1]; ++j) {
        uint32_t *f = &m->indices[3 * (size_t)tp->ring[j]];
        for (k = 0; k < 3; ++k)
            if (f[k] == b) f[k] = a;
    }
}

/* Collapsed faces repeat a vertex. */
static void pm_drop_degenerate(geomlib_trimesh *m)
{
    size_t i, w = 0;
    for (i = 0; i < m->triangle_count; ++i) {
        const uint32_t *f = &m->indices[3 * i];
        if (f[0] == f[1] || f[1] == f[2] || f[2] == f[0]) continue;
        if (w != i) memcpy(&m->indices[3 * w], f, 3 * sizeof(uint32_t));
        ++w;
    }
    m->triangle_count = w;
}

/* Collapse edges shorter than min_len, shortest first, where the link
 * condition holds, no face turns over and no edge grows past max_len. */
static int pm_collapse(geomlib_trimesh *m, float min_len, float max_len,
                       float crease_cos, int preserve_boundary)
{
    int sweep;
    for (sweep = 0; sweep < PM_MAX_SWEEPS; ++sweep) {
        pm_topo tp;
        uint8_t *cls = NULL, *touched = NULL;
        uint32_t *stamp = NULL;
        size_t i, n = 0, done = 0;
        int rc = pm_topo_build(&tp, m, crease_cos);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        cls = pm_vertex_class(m, &tp, preserve_boundary);
        touched = (uint8_t *)calloc(m->vertex_count, 1);
        stamp = (uint32_t *)calloc(m->vertex_count, sizeof(uint32_t));
        if (!cls || !touched || !stamp) {
            free(cls);
            free(touched);
            free(stamp);
            pm_topo_free(&tp);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0; i < tp.edge_count; ++i)
            if (tp.edges[i].len < min_len && tp.edges[i].count <= 2)
                tp.edges[n++] = tp.edges[i];
        qsort(tp.edges, n, sizeof(pm_edge), pm_cmp_shortest);

        for (i = 0; i < n; ++i) {
            const pm_edge *e = &tp.edges[i];
            uint32_t a = e->a, b = e->b;
            geomlib_vec3 p;
            if (touched[a] || touched[b]) continue;
            /* a survives, so it must be the more constrained end. */
            if (cls[a] < cls[b]) {
                uint32_t s = a;
                a = b;
                b = s;
            }
            if (cls[b] == PM_FIXED) continue;
            if (cls[b] == PM_CREASE && !e->crease) continue;
            p = cls[a] == PM_FREE
                    ? geomlib_vec3_mul(geomlib_vec3_add(m->vertices[a], m->vertices[b]), 0.5f)
                    : m->vertices[a];

            if (!pm_link_ok(m, &tp, e, a, b, cls, touched, stamp, (uint32_t)i + 1)) continue;
            if (!pm_move_ok(m, &tp, a, b, p, max_len) ||
                !pm_move_ok(m, &tp, b, a, p, max_len))
                continue;

            m->vertices[a] = p;
            pm_merge(m, &tp, a, b, touched);
            ++done;
        }
        free(cls);
        free(touched);
        free(stamp);
        pm_topo_free(&tp);
        if (!done) break;
        pm_drop_degenerate(m);
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_premesh_contract(geomlib_trimesh *m, const uint32_t *label, uint32_t *root)
{
    size_t V = m->vertex_count, i;
    int rc = GEOMLIB_MESH_SUCCESS;
    uint8_t *cls = (uint8_t *)malloc(V ? V : 1);
    uint8_t *touched = (uint8_t *)malloc(V ? V : 1);
    uint32_t *stamp = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
    if (!cls || !touched || !stamp) {
        free(cls);
        free(touched);
        free(stamp);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) root[i] = (uint32_t)i;
    for (;;) {
        pm_topo tp;
        size_t n = 0, done = 0;
        rc = pm_topo_build(&tp, m, -2.0f);
        if (rc != GEOMLIB_MESH_SUCCESS) break;
        memset(cls, PM_FREE, V);
        memset(touched, 0, V);
        memset(stamp, 0, V * sizeof(uint32_t));
        for (i = 0; i < tp.edge_count; ++i) {
            const pm_edge *e = &tp.edges[i];
            uint8_t c = e->count == 2 ? PM_FREE : e->count == 1 ? PM_CREASE : PM_FIXED;
            if (cls[e->a] < c) cls[e->a] = c;
            if (cls[e->b] < c) cls[e->b] = c;
        }
        for (i = 0; i < tp.edge_count; ++i)
            if (label[tp.edges[i].a] == label[tp.edges[i].b] && tp.edges[i].count <= 2)
                tp.edges[n++] = tp.edges[i];
        qsort(tp.edges, n, sizeof(pm_edge), pm_cmp_shortest);
        for (i = 0; i < n; ++i) {
            const pm_edge *e = &tp.edges[i];
            uint32_t a = e->a, b = e->b;
            if (touched[a] || touched[b]) continue;
            if (cls[a] < cls[b]) {
                uint32_t s = a;
                a = b;
                b = s;
            }
            /* An interior edge between boundary vertices would pinch. */
            if (cls[b] == PM_FIXED || (cls[b] == PM_CREASE && e->count != 1)) continue;
            if (!pm_link_ok(m, &tp, e, a, b, cls, touched, stamp, (uint32_t)i + 1)) continue;
            pm_merge(m, &tp, a, b, touched);
            root[b] = a;
            ++done;
        }
        pm_topo_free(&tp);
        if (!done) break;
        pm_drop_degenerate(m);
    }
    for (i = 0; i < V; ++i) {
        uint32_t r = (uint32_t)i;
        while (root[r] != r) r = root[r];
        root[i] = r;
    }
    free(cls);
    free(touched);
    free(stamp);
    return rc;
}

/* Cosine of the smallest corner angle; larger is worse. */
static float pm_worst_cos(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
{
    geomlib_vec3 p[3];
    float worst = -1.0f;
    int k;
    p[0] = a; p[1] = b; p[2] = c;
    for (k = 0; k < 3; ++k) {
        geomlib_vec3 u = geomlib_vec3_sub(p[(k + 1) % 3], p[k]);
        geomlib_vec3 v = geomlib_vec3_sub(p[(k + 2) % 3], p[k]);
        float l = geomlib_vec3_length(u) * geomlib_vec3_length(v);
        float d = l > 0.0f ? geomlib_vec3_dot(u, v) / l : 1.0f;
        if (d > worst) worst = d;
    }
    return worst;
}

/* Flip smooth interior edges when that increases the smallest angle. */
static int pm_flip(geomlib_trimesh *m, float crease_cos)
{
    int sweep;
    for (sweep = 0; sweep < PM_FLIP_SWEEPS; ++sweep) {
        pm_topo tp;
        uint8_t *touched;
        size_t i, done = 0;
        int rc = pm_topo_build(&tp, m, crease_cos);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        touched = (uint8_t *)calloc(m->vertex_count, 1);
        if (!touched) {
            pm_topo_free(&tp);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0; i < tp.edge_count; ++i) {
            const pm_edge *e = &tp.edges[i];
            uint32_t t0, t1, a, b, c, d, j, *f, *g;
            geomlib_vec3 pa, pb, pc, pd, n0, n1, m0, m1, avg;
            float before, after, x, la;
            int k;
            if (e->crease || e->count != 2) continue;
            t0 = tp.corner_tri[e->first];
            t1 = tp.corner_tri[e->first + 1];
            f = &m->indices[3 * (size_t)t0];
            g = &m->indices[3 * (size_t)t1];
            a = e->a;
            b = e->b;
            if (touched[a] || touched[b]) continue;
            c = pm_opposite(f, a, b);
            d = pm_opposite(g, a, b);
            if (c == PM_NONE || d == PM_NONE || c == d || touched[c] || touched[d]) continue;
            /* Orient so that t0 runs a -> b -> c; t1 must then run b -> a. */
            for (k = 0; k < 3; ++k)
                if (f[k] == b && f[(k + 1) % 3] == a) {
                    uint32_t s = a;
                    a = b;
                    b = s;
                    break;
                }
            for (k = 0; k < 3; ++k)
                if (g[k] == b && g[(k + 1) % 3] == a) break;
            if (k == 3) continue;
            for (j = tp.off[c]; j < tp.off[c + 1]; ++j) {
                const uint32_t *h = &m->indices[3 * (size_t)tp.ring[j]];
                if (h[0] == d || h[1] == d || h[2] == d) break;
            }
            if (j < tp.off[c + 1]) continue;

            pa = m->vertices[a];
            pb = m->vertices[b];
            pc = m->vertices[c];
            pd = m->vertices[d];
            before = pm_worst_cos(pa, pb, pc);
            x = pm_worst_cos(pb, pa, pd);
            if (x > before) before = x;
            after = pm_worst_cos(pa, pd, pc);
            x = pm_worst_cos(pd, pb, pc);
            if (x > after) after = x;
            if (!(after < before - 1e-3f)) continue;
            n0 = pm_area_normal(pa, pb, pc);
            n1 = pm_area_normal(pb, pa, pd);
            avg = geomlib_vec3_add(n0, n1);
            la = geomlib_vec3_length(avg);
            m0 = pm_area_normal(pa, pd, pc);
            m1 = pm_area_normal(pd, pb, pc);
            if (!(geomlib_vec3_dot(m0, avg) > 0.7f * la * geomlib_vec3_length(m0)) ||
                !(geomlib_vec3_dot(m1, avg) > 0.7f * la * geomlib_vec3_length(m1)))
                continue;
            f[0] = a; f[1] = d; f[2] = c;
            g[0] = d; g[1] = b; g[2] = c;
            touched[a] = touched[b] = touched[c] = touched[d] = 1;
            ++done;
        }
        free(touched);
        pm_topo_free(&tp);
        if (!done) break;
    }
    return GEOMLIB_MESH_SUCCESS;
}

static float pm_crease_cos(float feature_angle)
{
    return feature_angle > 0.0f && feature_angle < 180.0f
               ? cosf(feature_angle * (float)(M_PI / 180.0)) : -2.0f;
}

int geomlib_premesh_flip(geomlib_trimesh *mesh, float feature_angle)
{
    return pm_flip(mesh, pm_crease_cos(feature_angle));
}

int geomlib_premesh_isotropic(geomlib_trimesh *mesh,
                              const geomlib_premesh_params *params)
{
    float lo, hi, crease_cos;
    double area = 0.0, limit;
    size_t max_tris, i, w;
    int it, rc;

    if (!mesh || !params || !mesh->vertices || !mesh->indices ||
        !mesh->triangle_count || !(params->target_edge_length > 0.0f) ||
        !isfinite(params->target_edge_length))
        return GEOMLIB_MESH_ERROR_INVALID;
    lo = params->target_edge_length * (4.0f / 5.0f);
    hi = params->target_edge_length * (4.0f / 3.0f);
    crease_cos = pm_crease_cos(params->feature_angle);
    max_tris = params->max_triangles;
    if (max_tris > UINT32_MAX / 4) max_tris = UINT32_MAX / 4;
    if (mesh->triangle_count > max_tris) return GEOMLIB_MESH_ERROR_MEMORY;

    free(mesh->normals);
    free(mesh->texcoords);
    mesh->normals = NULL;
    mesh->texcoords = NULL;

    /* Drop degenerate faces: the sweeps assume three distinct corners. */
    for (i = 0, w = 0; i < mesh->triangle_count; ++i) {
        const uint32_t *f = &mesh->indices[3 * i];
        double s;
        if (f[0] >= mesh->vertex_count || f[1] >= mesh->vertex_count ||
            f[2] >= mesh->vertex_count)
            return GEOMLIB_MESH_ERROR_INVALID;
        if (f[0] == f[1] || f[1] == f[2] || f[2] == f[0]) continue;
        if (w != i) memcpy(&mesh->indices[3 * w], f, 3 * sizeof(uint32_t));
        s = 0.5 * (double)geomlib_vec3_length(pm_tri_normal(mesh, (uint32_t)w));
        if (isfinite(s)) area += s;
        ++w;
    }
    mesh->triangle_count = w;
    if (w == 0) return GEOMLIB_MESH_ERROR_INVALID;

    /* No triangle with edges <= hi is larger than the equilateral one, so this
     * rejects hopeless targets before any splitting. */
    limit = 0.4330127 * (double)hi * (double)hi * (double)max_tris;
    if (area > limit) return GEOMLIB_MESH_ERROR_MEMORY;

    for (it = 0; it < (params->iterations > 0 ? params->iterations : 1); ++it) {
        rc = geomlib_premesh_split(mesh, hi, max_tris);
        if (rc == GEOMLIB_MESH_SUCCESS)
            rc = pm_collapse(mesh, lo, hi, crease_cos, params->preserve_boundary);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = pm_flip(mesh, crease_cos);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }
    return GEOMLIB_MESH_SUCCESS;
}
