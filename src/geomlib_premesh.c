/*
 * geomlib - Internal split / collapse / flip sweeps (see geomlib_premesh.h)
 *
 * Clean-room implementation of the split / collapse / flip loop described in
 * Botsch and Kobbelt, "A Remeshing Approach to Multiresolution Modeling",
 * SGP 2004, with creases and boundaries kept in place. Only the variant that
 * measures in a metric also smooths; the quad pipeline relaxes its own output.
 *
 * Each sweep rebuilds the edge table once and applies operations that do not
 * touch each other, so a sweep costs O(T log T) and the number of sweeps grows
 * with log(input edge / target). C11, no dependencies, wasm32 safe.
 */

#include "geomlib_premesh.h"
#include "geomlib/geomlib_topology.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define PM_NONE UINT32_MAX
#define PM_MAX_SWEEPS 64
#define PM_FLIP_SWEEPS 12
#define PM_MIN_AREA 1e-5   /* least 2 * metric area of a face */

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

typedef geomlib_premesh_site pm_site;

static double pm_dot_metric(const geomlib_metric3 *g, geomlib_vec3 u, geomlib_vec3 v)
{
    double x = v.x, y = v.y, z = v.z;
    return u.x * (g->m[0][0] * x + g->m[0][1] * y + g->m[0][2] * z) +
           u.y * (g->m[1][0] * x + g->m[1][1] * y + g->m[1][2] * z) +
           u.z * (g->m[2][0] * x + g->m[2][1] * y + g->m[2][2] * z);
}

/* Length of d: the mean over the metrics of its two ends, or 0 when it is not
 * finite, as in pm_len(). */
static float pm_metric_len(const pm_site *r, const pm_site *s, geomlib_vec3 d)
{
    float l = (float)(0.5 * (sqrt(fmax(0.0, pm_dot_metric(&r->metric, d, d))) +
                             sqrt(fmax(0.0, pm_dot_metric(&s->metric, d, d)))));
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

/* The corner of f that starts the edge between a and b, in either direction. */
static int pm_edge_corner(const uint32_t *f, uint32_t a, uint32_t b)
{
    int k;
    for (k = 0; k < 2; ++k) {
        uint32_t u = f[k], v = f[k + 1];
        if ((u == a && v == b) || (u == b && v == a)) return k;
    }
    return 2;
}

/* Edge table, crease flags and vertex rings of the current mesh. With a field,
 * lengths are metric and creases are the edges marked sharp. */
static int pm_topo_build(pm_topo *tp, const geomlib_trimesh *m, float crease_cos,
                         geomlib_premesh_field *fd)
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
        if (fd) {
            /* Rounded, so that edges of equal length stay equal in a turned mesh. */
            float l = pm_metric_len(&fd->site[e->a], &fd->site[e->b],
                                    geomlib_vec3_sub(m->vertices[e->a], m->vertices[e->b]));
            e->len = l < 1024.0f ? floorf(l * 4096.0f + 0.5f) / 4096.0f : l;
        } else {
            e->len = pm_len(m, e->a, e->b);
        }
        e->crease = e->count != 2;
        if (fd) {
            size_t c;
            uint8_t sharp = 0;
            for (c = i; c < j; ++c)
                sharp |= fd->sharp[3 * (size_t)cs[c].tri + (size_t)pm_edge_corner(
                             &m->indices[3 * (size_t)cs[c].tri], e->a, e->b)];
            /* A collapse can lay a sharp edge on a smooth one: mark both sides. */
            for (c = i; sharp && c < j; ++c)
                fd->sharp[3 * (size_t)cs[c].tri + (size_t)pm_edge_corner(
                              &m->indices[3 * (size_t)cs[c].tri], e->a, e->b)] = 1;
            e->crease |= sharp;
        } else if (e->count == 2 && crease_cos > -1.0f) {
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

static int pm_field_grow(geomlib_premesh_field *fd, size_t vertices, size_t triangles)
{
    pm_site *site;
    uint8_t *sharp;
    if (vertices > SIZE_MAX / sizeof(*site) || triangles > SIZE_MAX / 3) return 0;
    site = (pm_site *)realloc(fd->site, vertices * sizeof(*site));
    if (site) fd->site = site;
    sharp = (uint8_t *)realloc(fd->sharp, 3 * triangles);
    if (sharp) fd->sharp = sharp;
    return site && sharp;
}

/* May a face with the normal `after` take the place of one with `before`? It
 * must turn by less than 45 degrees and face the way of the input surface at its
 * corners a, b, c, unless that improves on the old face. */
static int pm_turn_ok(geomlib_vec3 before, geomlib_vec3 after, const pm_site *a,
                      const pm_site *b, const pm_site *c)
{
    const pm_site *at[3];
    float l0 = geomlib_vec3_length(before), l1 = geomlib_vec3_length(after);
    int k;
    if (l0 > 0.0f && !(geomlib_vec3_dot(before, after) > 0.7f * l0 * l1)) return 0;
    at[0] = a; at[1] = b; at[2] = c;
    for (k = 0; k < 3; ++k) {
        geomlib_vec3 n = at[k]->normal;
        float d0 = geomlib_vec3_dot(before, n), d1 = geomlib_vec3_dot(after, n);
        if (d1 < 0.2f * l1 * geomlib_vec3_length(n) && !(d1 * l0 > d0 * l1)) return 0;
    }
    return 1;
}

/* Twice the area of the triangle with sides u and v in the metric g. */
static double pm_metric_area(const geomlib_metric3 *g, geomlib_vec3 u, geomlib_vec3 v)
{
    double uv = pm_dot_metric(g, u, v);
    return sqrt(fmax(0.0, pm_dot_metric(g, u, u) * pm_dot_metric(g, v, v) - uv * uv));
}

/* Does the triangle with the corners f stay valid when its corner v goes to p,
 * described by `at`? */
static int pm_replace_ok(const geomlib_trimesh *m, const geomlib_premesh_field *fd,
                         const uint32_t *f, uint32_t v, geomlib_vec3 p, const pm_site *at)
{
    const pm_site *s[3];
    geomlib_vec3 q[3];
    int k;
    for (k = 0; k < 3; ++k) {
        q[k] = f[k] == v ? p : m->vertices[f[k]];
        s[k] = f[k] == v ? at : &fd->site[f[k]];
    }
    return pm_metric_area(&at->metric, geomlib_vec3_sub(q[1], q[0]),
                          geomlib_vec3_sub(q[2], q[0])) > PM_MIN_AREA &&
           pm_turn_ok(pm_area_normal(m->vertices[f[0]], m->vertices[f[1]], m->vertices[f[2]]),
                      pm_area_normal(q[0], q[1], q[2]), s[0], s[1], s[2]);
}

/* A vertex to come, and the input surface there. */
typedef struct pm_mid {
    geomlib_vec3 p;
    pm_site site;
} pm_mid;

/* The midpoint of e: on the edge itself if that is sharp or a boundary, else on
 * the input surface. Returns 0 if a triangle that it divides would turn over. */
static int pm_split_point(const geomlib_trimesh *m, const pm_topo *tp, const pm_edge *e,
                          const geomlib_premesh_field *fd, pm_mid *mid)
{
    geomlib_vec3 a = m->vertices[e->a], b = m->vertices[e->b], p;
    uint32_t j;
    mid->p = p = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f);
    fd->project(fd->ctx, &p, &mid->site);
    if (e->crease) {
        if (e->count != 1) mid->site.normal = geomlib_vec3_create(0, 0, 0);
        return 1;
    }
    mid->p = p;
    for (j = 0; j < e->count; ++j) {
        const uint32_t *f = &m->indices[3 * (size_t)tp->corner_tri[e->first + j]];
        if (!pm_replace_ok(m, fd, f, e->a, p, &mid->site) ||
            !pm_replace_ok(m, fd, f, e->b, p, &mid->site))
            return 0;
    }
    return 1;
}

/* Clear the mark of the edge between mid and c, which divides a triangle. */
static void pm_unmark(uint8_t *sharp, const uint32_t *f, uint32_t mid, uint32_t c)
{
    sharp[pm_edge_corner(f, mid, c)] = 0;
}

/* Split every edge longer than max_len at its midpoint, longest first and at
 * most one per triangle and sweep. */
static int pm_split(geomlib_trimesh *m, float max_len, size_t max_tris,
                    geomlib_premesh_field *fd)
{
    int sweep;
    for (sweep = 0; sweep < PM_MAX_SWEEPS; ++sweep) {
        pm_topo tp;
        uint8_t *used;
        pm_mid *mids = NULL;
        size_t T = m->triangle_count, V = m->vertex_count, i, n = 0, nv = 0, nt = 0, w;
        int rc = pm_topo_build(&tp, m, -2.0f, fd);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        for (i = 0; i < tp.edge_count; ++i)
            if (tp.edges[i].len > max_len) tp.edges[n++] = tp.edges[i];
        if (n == 0) {
            pm_topo_free(&tp);
            break;
        }
        qsort(tp.edges, n, sizeof(pm_edge), pm_cmp_longest);
        used = (uint8_t *)calloc(T, 1);
        if (fd) mids = (pm_mid *)malloc((n < T ? n : T) * sizeof(pm_mid));
        if (!used || (fd && !mids)) {
            free(used);
            free(mids);
            pm_topo_free(&tp);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0, w = 0; i < n; ++i) {
            const pm_edge e = tp.edges[i];
            uint32_t j;
            for (j = 0; j < e.count; ++j)
                if (used[tp.corner_tri[e.first + j]]) break;
            if (j < e.count) continue;
            if (fd && !pm_split_point(m, &tp, &e, fd, &mids[w])) continue;
            for (j = 0; j < e.count; ++j) used[tp.corner_tri[e.first + j]] = 1;
            tp.edges[w++] = e;
            ++nv;
            nt += e.count;
        }
        free(used);
        if (!w || T + nt > max_tris || V + nv >= PM_NONE) {
            free(mids);
            pm_topo_free(&tp);
            if (!w) break;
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
            if (!vv || !ii || (fd && !pm_field_grow(fd, V + nv, T + nt))) {
                free(mids);
                pm_topo_free(&tp);
                return GEOMLIB_MESH_ERROR_MEMORY;
            }
        }
        for (i = 0; i < w; ++i) {
            const pm_edge *e = &tp.edges[i];
            uint32_t mid = (uint32_t)m->vertex_count++, j;
            m->vertices[mid] = geomlib_vec3_mul(
                geomlib_vec3_add(m->vertices[e->a], m->vertices[e->b]), 0.5f);
            if (fd) {
                m->vertices[mid] = mids[i].p;
                fd->site[mid] = mids[i].site;
            }
            for (j = 0; j < e->count; ++j) {
                uint32_t *f = &m->indices[3 * (size_t)tp.corner_tri[e->first + j]];
                uint32_t *g = &m->indices[3 * m->triangle_count++];
                uint32_t c = pm_opposite(f, e->a, e->b);
                int k;
                /* f keeps the a half and g takes the b half, both wound as f. */
                for (k = 0; k < 3; ++k) {
                    g[k] = f[k] == e->a ? mid : f[k];
                    if (f[k] == e->b) f[k] = mid;
                }
                if (fd) {
                    uint8_t *sf = &fd->sharp[f - m->indices], *sg = &fd->sharp[g - m->indices];
                    memcpy(sg, sf, 3);
                    pm_unmark(sf, f, mid, c);
                    pm_unmark(sg, g, mid, c);
                }
            }
        }
        free(mids);
        pm_topo_free(&tp);
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_premesh_split(geomlib_trimesh *m, float max_len, size_t max_tris)
{
    return pm_split(m, max_len, max_tris, NULL);
}

/* How far a vertex may move: anywhere, along its crease, or not at all. */
enum { PM_FREE = 0, PM_CREASE = 1, PM_FIXED = 2 };

/* Can the vertex q between p and r be dropped or moved along the line without
 * changing its shape? Allows a turn of 1/10000 and the rounding of positions. */
static int pm_straight(geomlib_vec3 p, geomlib_vec3 q, geomlib_vec3 r)
{
    geomlib_vec3 u = geomlib_vec3_sub(q, p), v = geomlib_vec3_sub(r, q);
    float lu = geomlib_vec3_length(u), lv = geomlib_vec3_length(v);
    float size = fmaxf(fabsf(q.x), fmaxf(fabsf(q.y), fabsf(q.z)));
    return geomlib_vec3_dot(u, v) > 0.0f &&
           geomlib_vec3_length(geomlib_vec3_cross(u, v)) <=
               1e-4f * lu * lv + 2.0f * FLT_EPSILON * size * (lu + lv);
}

/* With `line`, only straight parts of creases and boundaries may change, and
 * line[2 * v] and line[2 * v + 1] receive the neighbors of a PM_CREASE vertex. */
static uint8_t *pm_vertex_class(const geomlib_trimesh *m, const pm_topo *tp,
                                int preserve_boundary, float straight_cos, uint32_t *line)
{
    size_t V = m->vertex_count, i;
    uint8_t *cls = (uint8_t *)calloc(V, 1);
    uint8_t *deg = (uint8_t *)calloc(V, 1);
    uint32_t *nb = line ? line : (uint32_t *)malloc(2 * V * sizeof(uint32_t));
    if (!cls || !deg || !nb) {
        free(cls);
        free(deg);
        if (!line) free(nb);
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
        if (line) {
            if (deg[i] == 2 && pm_straight(m->vertices[nb[2 * i]], m->vertices[i],
                                           m->vertices[nb[2 * i + 1]]))
                cls[i] = PM_CREASE;
        } else if (deg[i] == 2) {
            geomlib_vec3 u = geomlib_vec3_sub(m->vertices[i], m->vertices[nb[2 * i]]);
            geomlib_vec3 v = geomlib_vec3_sub(m->vertices[nb[2 * i + 1]], m->vertices[i]);
            /* The ordinary pairing path keeps turns above 30 degrees. */
            if (geomlib_vec3_dot(u, v) >
                straight_cos * geomlib_vec3_length(u) * geomlib_vec3_length(v))
                cls[i] = PM_CREASE;
        }
    }
    free(deg);
    if (!line) free(nb);
    return cls;
}

/* Would moving v to p keep every triangle around v valid? Triangles that also
 * contain `other` disappear with the collapse and are skipped. With a field,
 * `at` describes p. */
static int pm_move_ok(const geomlib_trimesh *m, const pm_topo *tp, uint32_t v,
                      uint32_t other, geomlib_vec3 p, float max_len,
                      const geomlib_premesh_field *fd, const pm_site *at)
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
                !((fd ? pm_metric_len(at, &fd->site[f[k]], geomlib_vec3_sub(p, q[k]))
                      : geomlib_vec3_length(geomlib_vec3_sub(p, q[k]))) <= max_len))
                return 0;
        }
        n0 = pm_tri_normal(m, tp->ring[j]);
        n1 = pm_area_normal(q[0], q[1], q[2]);
        l0 = geomlib_vec3_length(n0);
        l1 = geomlib_vec3_length(n1);
        if (fd) {
            if (!pm_replace_ok(m, fd, f, v, p, at)) return 0;
            continue;
        }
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
static void pm_drop_degenerate(geomlib_trimesh *m, geomlib_premesh_field *fd)
{
    size_t i, w = 0;
    for (i = 0; i < m->triangle_count; ++i) {
        const uint32_t *f = &m->indices[3 * i];
        if (f[0] == f[1] || f[1] == f[2] || f[2] == f[0]) continue;
        if (w != i) memcpy(&m->indices[3 * w], f, 3 * sizeof(uint32_t));
        if (w != i && fd) memcpy(&fd->sharp[3 * w], &fd->sharp[3 * i], 3);
        ++w;
    }
    m->triangle_count = w;
}

/* Collapse edges shorter than min_len, shortest first, where the link
 * condition holds, no face turns over and no edge grows past max_len. */
static int pm_collapse(geomlib_trimesh *m, float min_len, float max_len,
                       float crease_cos, int preserve_boundary, float straight_cos,
                       geomlib_premesh_field *fd)
{
    int sweep;
    for (sweep = 0; sweep < PM_MAX_SWEEPS; ++sweep) {
        pm_topo tp;
        uint8_t *cls = NULL, *touched = NULL;
        uint32_t *stamp = NULL, *line = NULL;
        size_t i, n = 0, done = 0;
        int rc = pm_topo_build(&tp, m, crease_cos, fd);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
        if (fd) line = (uint32_t *)malloc(2 * m->vertex_count * sizeof(uint32_t));
        if (line || !fd) cls = pm_vertex_class(m, &tp, preserve_boundary, straight_cos, line);
        free(line);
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
            pm_site at;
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
            if (fd) {
                if (cls[a] == PM_FREE) fd->project(fd->ctx, &p, &at);
                else at = fd->site[a];
            }
            if (!pm_move_ok(m, &tp, a, b, p, max_len, fd, &at) ||
                !pm_move_ok(m, &tp, b, a, p, max_len, fd, &at))
                continue;

            m->vertices[a] = p;
            if (fd) fd->site[a] = at;
            pm_merge(m, &tp, a, b, touched);
            ++done;
        }
        free(cls);
        free(touched);
        free(stamp);
        pm_topo_free(&tp);
        if (!done) break;
        pm_drop_degenerate(m, fd);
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
        rc = pm_topo_build(&tp, m, -2.0f, NULL);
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
        pm_drop_degenerate(m, NULL);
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

/* pm_worst_cos() with angles measured in the metric g. */
static float pm_metric_worst_cos(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c,
                                 const geomlib_metric3 *g)
{
    geomlib_vec3 p[3];
    double worst = -1.0;
    int k;
    p[0] = a; p[1] = b; p[2] = c;
    for (k = 0; k < 3; ++k) {
        geomlib_vec3 u = geomlib_vec3_sub(p[(k + 1) % 3], p[k]);
        geomlib_vec3 v = geomlib_vec3_sub(p[(k + 2) % 3], p[k]);
        double l = sqrt(pm_dot_metric(g, u, u) * pm_dot_metric(g, v, v));
        double d = l > 0.0 ? pm_dot_metric(g, u, v) / l : 1.0;
        if (d > worst) worst = d;
    }
    return (float)worst;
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

/* Flip smooth interior edges when that increases the smallest angle. With a
 * field, the new edge must not be longer than both max_len and the old one. */
static int pm_flip(geomlib_trimesh *m, float crease_cos, float max_len,
                   geomlib_premesh_field *fd)
{
    int sweep;
    for (sweep = 0; sweep < PM_FLIP_SWEEPS; ++sweep) {
        pm_topo tp;
        uint8_t *touched;
        size_t i, done = 0;
        int rc = pm_topo_build(&tp, m, crease_cos, fd);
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
            if (fd) {
                const pm_site *sa = &fd->site[a], *sb = &fd->site[b];
                const pm_site *sc = &fd->site[c], *sd = &fd->site[d];
                geomlib_metric3 mean;
                float len = pm_metric_len(sc, sd, geomlib_vec3_sub(pd, pc));
                if (len > max_len && len > e->len) continue;
                for (k = 0; k < 9; ++k)
                    mean.m[k / 3][k % 3] =
                        0.25 * (sa->metric.m[k / 3][k % 3] + sb->metric.m[k / 3][k % 3] +
                                sc->metric.m[k / 3][k % 3] + sd->metric.m[k / 3][k % 3]);
                before = pm_metric_worst_cos(pa, pb, pc, &mean);
                x = pm_metric_worst_cos(pb, pa, pd, &mean);
                if (x > before) before = x;
                after = pm_metric_worst_cos(pa, pd, pc, &mean);
                x = pm_metric_worst_cos(pd, pb, pc, &mean);
            } else {
                before = pm_worst_cos(pa, pb, pc);
                x = pm_worst_cos(pb, pa, pd);
                if (x > before) before = x;
                after = pm_worst_cos(pa, pd, pc);
                x = pm_worst_cos(pd, pb, pc);
            }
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
            if (fd && (!pm_turn_ok(avg, m0, &fd->site[a], &fd->site[d], &fd->site[c]) ||
                       !pm_turn_ok(avg, m1, &fd->site[d], &fd->site[b], &fd->site[c])))
                continue;
            if (fd) {
                uint8_t *sf = &fd->sharp[f - m->indices], *sg = &fd->sharp[g - m->indices];
                uint8_t bc = sf[pm_edge_corner(f, b, c)], ca = sf[pm_edge_corner(f, c, a)];
                uint8_t ad = sg[pm_edge_corner(g, a, d)], db = sg[pm_edge_corner(g, d, b)];
                sf[0] = ad; sf[1] = 0; sf[2] = ca;
                sg[0] = db; sg[1] = bc; sg[2] = 0;
            }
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

/* ---- Smoothing in the metric ---- */

/* Do the triangles around v stay valid when v moves to p, described by `at`? */
static int pm_smooth_ok(const geomlib_trimesh *m, const pm_topo *tp, uint32_t v,
                        geomlib_vec3 p, const pm_site *at, const geomlib_premesh_field *fd)
{
    uint32_t j;
    for (j = tp->off[v]; j < tp->off[v + 1]; ++j)
        if (!pm_replace_ok(m, fd, &m->indices[3 * (size_t)tp->ring[j]], v, p, at)) return 0;
    return 1;
}

/* How far the edges at v are from length 1 when v is at p. */
static double pm_smooth_cost(const geomlib_trimesh *m, const pm_topo *tp, uint32_t v,
                             geomlib_vec3 p, const pm_site *at, const geomlib_premesh_field *fd)
{
    double sum = 0.0;
    uint32_t j;
    int k;
    for (j = tp->off[v]; j < tp->off[v + 1]; ++j)
        for (k = 0; k < 3; ++k) {
            uint32_t w = m->indices[3 * (size_t)tp->ring[j] + (size_t)k];
            double l;
            if (w == v) continue;
            l = pm_metric_len(at, &fd->site[w], geomlib_vec3_sub(p, m->vertices[w]));
            l = l > 0.0 ? l - 1.0 / l : 1e30;
            sum += l * l;
        }
    return sum;
}

/* Where v is pulled within the surface when its edges are springs of length 1. */
static geomlib_vec3 pm_smooth_pull(const geomlib_trimesh *m, const pm_topo *tp, uint32_t v,
                                   const geomlib_premesh_field *fd)
{
    geomlib_vec3 n = {0, 0, 0}, sum = {0, 0, 0};
    uint32_t j, count = 0;
    int k;
    float l;
    for (j = tp->off[v]; j < tp->off[v + 1]; ++j) {
        const uint32_t *f = &m->indices[3 * (size_t)tp->ring[j]];
        n = geomlib_vec3_add(n, pm_tri_normal(m, tp->ring[j]));
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 d;
            if (f[k] == v) continue;
            d = geomlib_vec3_sub(m->vertices[v], m->vertices[f[k]]);
            l = pm_metric_len(&fd->site[v], &fd->site[f[k]], d);
            if (l > 0.0f) sum = geomlib_vec3_add(sum, geomlib_vec3_mul(d, 1.0f / l - 1.0f));
            ++count;
        }
    }
    l = geomlib_vec3_length(n);
    if (!count || !(l > 0.0f)) return geomlib_vec3_create(0, 0, 0);
    n = geomlib_vec3_mul(n, 1.0f / l);
    sum = geomlib_vec3_mul(sum, 1.0f / (float)count);
    return geomlib_vec3_sub(sum, geomlib_vec3_mul(n, geomlib_vec3_dot(sum, n)));
}

/* From v to the point between its neighbors a and b on a straight line where
 * both edges have the same length, if the metric stays as it is at v. */
static geomlib_vec3 pm_smooth_line(const geomlib_trimesh *m, uint32_t v, uint32_t a, uint32_t b,
                                   const geomlib_premesh_field *fd)
{
    geomlib_vec3 p = m->vertices[v], pa = m->vertices[a], pb = m->vertices[b];
    geomlib_vec3 u = geomlib_vec3_sub(p, pa), w = geomlib_vec3_sub(p, pb), to;
    float da = geomlib_vec3_length(u), db = geomlib_vec3_length(w);
    float ab = pm_metric_len(&fd->site[v], &fd->site[a], u) * db;
    float ba = pm_metric_len(&fd->site[v], &fd->site[b], w) * da;
    if (!(ab > 0.0f) || !(ba > 0.0f)) return geomlib_vec3_create(0, 0, 0);
    to = geomlib_vec3_add(pa, geomlib_vec3_mul(geomlib_vec3_sub(pb, pa), ba / (ab + ba)));
    return geomlib_vec3_sub(to, p);
}

/* Move each vertex within the surface to where its edges are closer to length
 * 1, if no triangle turns over. Vertices on straight creases and boundaries stay
 * on them, all others there do not move. */
static int pm_smooth(geomlib_trimesh *m, geomlib_premesh_field *fd)
{
    pm_topo tp;
    uint8_t *cls = NULL;
    uint32_t *line, v;
    int rc = pm_topo_build(&tp, m, -2.0f, fd);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    line = (uint32_t *)malloc(2 * m->vertex_count * sizeof(uint32_t));
    if (line) cls = pm_vertex_class(m, &tp, 0, 0.0f, line);
    if (!cls) {
        free(line);
        pm_topo_free(&tp);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (v = 0; v < m->vertex_count; ++v) {
        geomlib_vec3 from = m->vertices[v], pull;
        double cost;
        float step;
        if (cls[v] == PM_FIXED || tp.off[v] == tp.off[v + 1]) continue;
        pull = cls[v] == PM_FREE ? pm_smooth_pull(m, &tp, v, fd)
                                 : pm_smooth_line(m, v, line[2 * (size_t)v],
                                                  line[2 * (size_t)v + 1], fd);
        cost = pm_smooth_cost(m, &tp, v, from, &fd->site[v], fd);
        for (step = 1.0f; step > 0.2f; step *= 0.5f) {
            geomlib_vec3 p = geomlib_vec3_add(from, geomlib_vec3_mul(pull, step)), on = p;
            pm_site at;
            fd->project(fd->ctx, &on, &at);
            if (cls[v] == PM_FREE) p = on;
            else if (!(geomlib_vec3_length(fd->site[v].normal) > 0.0f)) at.normal = fd->site[v].normal;
            if (pm_smooth_cost(m, &tp, v, p, &at, fd) < cost &&
                pm_smooth_ok(m, &tp, v, p, &at, fd)) {
                m->vertices[v] = p;
                fd->site[v] = at;
                break;
            }
        }
    }
    free(cls);
    free(line);
    pm_topo_free(&tp);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_premesh_metric(geomlib_trimesh *mesh, geomlib_premesh_field *field,
                           int iterations, size_t max_triangles)
{
    const float lo = 0.8f, hi = 1.33f;
    int it, k, rc = GEOMLIB_MESH_SUCCESS;
    for (it = 0; it < iterations && rc == GEOMLIB_MESH_SUCCESS; ++it) {
        /* Even spacing just below lo gets stuck when no collapse may exceed hi;
         * later rounds mend what a looser limit leaves too long. */
        float limit = it + 1 < iterations ? 1.5f : hi;
        rc = pm_split(mesh, hi, max_triangles, field);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = pm_collapse(mesh, lo, limit, -2.0f, 0, 0.0f, field);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = pm_flip(mesh, -2.0f, hi, field);
        for (k = 0; k < 2 && rc == GEOMLIB_MESH_SUCCESS; ++k) rc = pm_smooth(mesh, field);
    }
    return rc;
}

static float pm_crease_cos(float feature_angle)
{
    return feature_angle > 0.0f && feature_angle < 180.0f
               ? cosf(feature_angle * (float)(M_PI / 180.0)) : -2.0f;
}

static void pm_proxy_rings(const geomlib_trimesh *m, pm_topo *tp)
{
    size_t n = m->vertex_count;
    memset(tp->off, 0, (n + 2) * sizeof(uint32_t));
    for (size_t i = 0; i < 3 * m->triangle_count; ++i) ++tp->off[m->indices[i] + 2];
    for (size_t i = 2; i < n + 2; ++i) tp->off[i] += tp->off[i - 1];
    for (size_t i = 0; i < 3 * m->triangle_count; ++i)
        tp->ring[tp->off[m->indices[i] + 1]++] = (uint32_t)(i / 3);
}

/* Check the link of every vertex. Each directed edge occurs once and
 * the incident triangles form one cycle. Pin both ends of sharp edges. */
static int pm_closed_links(const geomlib_trimesh *m, const pm_topo *tp, uint32_t *next,
                           uint8_t *fixed, float crease, uint8_t *sharp, geomlib_proxy_filter *filter)
{
    double variation = 0;
    memset(next, 0xff, m->vertex_count * sizeof(uint32_t));
    for (uint32_t v = 0; v < m->vertex_count; ++v) {
        uint32_t start = PM_NONE, a, lo = tp->off[v], hi = tp->off[v + 1];
        if (hi - lo < 3) return 0;
        for (uint32_t j = lo; j < hi; ++j) {
            uint32_t t = tp->ring[j];
            const uint32_t *f = m->indices + 3 * (size_t)t;
            int k = f[0] == v ? 0 : f[1] == v ? 1 : 2;
            start = f[(k + 1) % 3];
            if (next[start] != PM_NONE) return 0;
            next[start] = t;
        }
        a = start;
        for (uint32_t j = lo; j < hi; ++j) {
            uint32_t t = next[a];
            if (t == PM_NONE) return 0;
            const uint32_t *f = m->indices + 3 * (size_t)t;
            uint32_t b = f[0] == v ? f[2] : f[1] == v ? f[0] : f[1];
            if (next[b] == PM_NONE) return 0;
            if (fixed && v < b && (crease > -1.0f || filter)) {
                geomlib_vec3 x = pm_tri_normal(m, t), y = pm_tri_normal(m, next[b]);
                float norm = geomlib_vec3_length(x) * geomlib_vec3_length(y);
                if (!(norm > 0.0f) || !isfinite(norm)) return 0;
                if (geomlib_vec3_dot(x, y) < crease * norm) fixed[v] = fixed[b] = PM_FIXED;
                geomlib_vec3 nx = geomlib_vec3_normalize(x), ny = geomlib_vec3_normalize(y);
                if (filter) {
                    geomlib_vec3 delta = geomlib_vec3_sub(nx, ny);
                    variation += geomlib_vec3_dot(delta, delta);
                }
                if (sharp && geomlib_vec3_dot(nx, ny) <= crease) {
                    int corner = f[0] == b ? 0 : f[1] == b ? 1 : 2;
                    sharp[t] |= (uint8_t)(1u << corner);
                }
            }
            /* Keep the first face available for the wraparound edge. */
            if (a != start) next[a] = PM_NONE;
            a = b;
            if (a == start && j + 1 < hi) return 0;
        }
        if (a != start) return 0;
        next[start] = PM_NONE;
    }
    /* v < b visits each of the 3F/2 edges exactly once. */
    if (filter) {
        filter->mean = variation / (1.5 * m->triangle_count);
        if (!(filter->mean <= filter->limit)) return 0;
    }
    return 1;
}

/* The proxy route precedes the ordinary component splitter. Disconnected
 * shells, even if their total Euler characteristic is two, stay on it. */
static int pm_connected(const geomlib_trimesh *m, const pm_topo *tp, uint32_t *queue, uint8_t *seen)
{
    size_t count = 1;
    memset(seen, 0, m->vertex_count);
    seen[0] = 1;
    queue[0] = 0;
    for (size_t i = 0; i < count; ++i) {
        uint32_t v = queue[i];
        for (uint32_t j = tp->off[v]; j < tp->off[v + 1]; ++j) {
            const uint32_t *f = m->indices + 3 * (size_t)tp->ring[j];
            uint32_t w = f[0] == v ? f[1] : f[1] == v ? f[2] : f[0];
            if (!seen[w]) { seen[w] = 1; queue[count++] = w; }
        }
    }
    return count == m->vertex_count;
}

/* Only the incidence lists change between batches. Keep them compact and
 * visit vertices in index order, picking their shortest available edge.
 * The two incident faces are enough for the usual link and movement tests. */
static size_t pm_proxy_batch(geomlib_trimesh *m, pm_topo *tp, const uint8_t *fixed,
                             uint8_t *touched, uint32_t *stamp, size_t limit, float len)
{
    size_t done = 0, n = m->vertex_count;
    uint32_t pair[2];
    pm_topo local = *tp;
    local.corner_tri = pair;
    memset(touched, 0, n);
    memset(stamp, 0, n * sizeof(uint32_t));
    for (uint32_t v = 0; v < n && done < limit; ++v) {
        pm_edge edge = {0};
        uint32_t a = PM_NONE;
        float best = len * len;
        if (touched[v] || fixed[v]) continue;
        for (uint32_t j = tp->off[v]; j < tp->off[v + 1]; ++j) {
            const uint32_t *f = m->indices + 3 * (size_t)tp->ring[j];
            uint32_t w = f[0] == v ? f[1] : f[1] == v ? f[2] : f[0];
            geomlib_vec3 d;
            float d2;
            if (touched[w]) continue;
            d = geomlib_vec3_sub(m->vertices[v], m->vertices[w]);
            d2 = geomlib_vec3_dot(d, d);
            if (d2 < best) { a = w; best = d2; }
        }
        if (a == PM_NONE) continue;
        for (uint32_t j = tp->off[v]; j < tp->off[v + 1]; ++j) {
            const uint32_t *f = m->indices + 3 * (size_t)tp->ring[j];
            if (f[0] == a || f[1] == a || f[2] == a) {
                if (edge.count == 2) { ++edge.count; break; }
                pair[edge.count++] = tp->ring[j];
            }
        }
        if (edge.count != 2 || !pm_link_ok(m, &local, &edge, a, v, fixed, touched, stamp, v + 1)) continue;
        geomlib_vec3 p = fixed[a] ? m->vertices[a] :
            geomlib_vec3_mul(geomlib_vec3_add(m->vertices[a], m->vertices[v]), 0.5f);
        if (!pm_move_ok(m, tp, a, v, p, 3 * len, NULL, NULL) ||
            !pm_move_ok(m, tp, v, a, p, 3 * len, NULL, NULL)) continue;
        m->vertices[a] = p;
        pm_merge(m, tp, a, v, touched);
        ++done;
    }
    if (done) pm_drop_degenerate(m, NULL);
    return done;
}

int geomlib_premesh_proxy(geomlib_trimesh *m, size_t target, float len, float feature_angle,
                           uint8_t *sharp, geomlib_proxy_filter *filter)
{
    pm_topo tp = {0};
    size_t n = m->vertex_count;
    uint8_t *fixed = NULL, *touched = NULL;
    uint32_t *stamp = NULL;
    float crease = pm_crease_cos(feature_angle);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (n < 4 || target < 4 || (target & 1) || target > m->triangle_count ||
        !(len > 0) || !isfinite(len)) return GEOMLIB_MESH_ERROR_INVALID;
    if (n > SIZE_MAX / sizeof(uint32_t) - 2 || n > UINT32_MAX - 2 || m->triangle_count > UINT32_MAX / 3 ||
        m->triangle_count > SIZE_MAX / (3 * sizeof(pm_edge))) return rc;
    stamp = (uint32_t *)malloc(n * sizeof(uint32_t));
    fixed = (uint8_t *)calloc(n, 1);
    touched = (uint8_t *)malloc(n);
    tp.off = (uint32_t *)malloc((n + 2) * sizeof(uint32_t));
    tp.ring = (uint32_t *)malloc(3 * m->triangle_count * sizeof(uint32_t));
    if (!stamp || !fixed || !touched || !tp.off || !tp.ring) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    pm_proxy_rings(m, &tp);
    if (sharp) memset(sharp, 0, m->triangle_count);
    if (!pm_closed_links(m, &tp, stamp, fixed, crease, sharp, filter) ||
        !pm_connected(m, &tp, stamp, touched)) goto done;
    for (int pass = 0; pass < PM_MAX_SWEEPS && m->triangle_count > target; ++pass) {
        size_t remaining = (m->triangle_count - target + 1) / 2;
        if (pass) pm_proxy_rings(m, &tp);
        if (!pm_proxy_batch(m, &tp, fixed, touched, stamp, remaining, len)) break;
    }
    if (m->triangle_count > target || !m->triangle_count) goto done;
    uint32_t *indices = realloc(m->indices, 3 * m->triangle_count * sizeof(uint32_t));
    if (indices) {
        m->indices = indices;
        m->triangle_capacity = m->triangle_count;
    }
    rc = geomlib_remove_isolated_vertices(m);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = pm_flip(m, crease, 0.0f, NULL);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    pm_proxy_rings(m, &tp);
    if (m->vertex_count != m->triangle_count / 2 + 2 || !pm_closed_links(m, &tp, stamp, NULL, crease, NULL, NULL) ||
        !pm_connected(m, &tp, stamp, touched))
        rc = GEOMLIB_MESH_ERROR_INVALID;
done:
    free(fixed); free(touched); free(stamp);
    pm_topo_free(&tp);
    return rc;
}

int geomlib_premesh_flip(geomlib_trimesh *mesh, float feature_angle)
{
    return pm_flip(mesh, pm_crease_cos(feature_angle), 0.0f, NULL);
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
            rc = pm_collapse(mesh, lo, hi, crease_cos, params->preserve_boundary, params->straight_cos, NULL);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = pm_flip(mesh, crease_cos, hi, NULL);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }
    return GEOMLIB_MESH_SUCCESS;
}
