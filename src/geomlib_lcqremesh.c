/*
 * geomlib - LCQRemesh building blocks (see geomlib_lcqremesh.h)
 *
 * Clean-room implementation: per-face direction fields derived from a
 * per-vertex orientation field, closed-loop tracing on quad meshes by
 * straight-through (opposite-edge) pairing at valence-4 vertices, and
 * loop families by limited strip reach across quad faces.
 *
 * C11, no dependencies beyond geomlib_mesh / geomlib_quadremesh /
 * geomlib_cross_field, wasm32 safe.
 */

#include "geomlib/geomlib_lcqremesh.h"
#include "geomlib/geomlib_geodesic.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_sparse.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define LCQ_EPS 1e-6f

/* -------------------------------------------------------------------------
 * Per-face direction field
 * ------------------------------------------------------------------------- */

geomlib_face_field geomlib_face_field_create(size_t face_count)
{
    geomlib_face_field f;
    f.directions = (geomlib_vec3 *)calloc(face_count ? face_count : 1,
                                           sizeof(geomlib_vec3));
    f.confidence = (float *)calloc(face_count ? face_count : 1, sizeof(float));
    f.face_count = face_count;
    if (!f.directions || !f.confidence) {
        free(f.directions);
        free(f.confidence);
        f.directions = NULL;
        f.confidence = NULL;
        f.face_count = 0;
    }
    return f;
}

void geomlib_face_field_free(geomlib_face_field *f)
{
    if (!f) return;
    free(f->directions);
    free(f->confidence);
    f->directions = NULL;
    f->confidence = NULL;
    f->face_count = 0;
}

/* Arbitrary unit tangent for a unit normal (last-resort direction). */
static geomlib_vec3 lcq_any_tangent(geomlib_vec3 n)
{
    geomlib_vec3 ref = geomlib_vec3_create(1.0f, 0.0f, 0.0f);
    geomlib_vec3 t;
    if (fabsf(n.x) > 0.9f) ref = geomlib_vec3_create(0.0f, 1.0f, 0.0f);
    t = geomlib_vec3_sub(ref, geomlib_vec3_mul(n, geomlib_vec3_dot(ref, n)));
    if (geomlib_vec3_length(t) < LCQ_EPS)
        t = geomlib_vec3_create(1.0f, 0.0f, 0.0f);
    return geomlib_vec3_normalize(t);
}

/* Newell normal of a face; returns 0 when the face is degenerate. */
static int lcq_face_normal(const geomlib_vec3 *pos, const uint32_t *idx,
                           size_t n, geomlib_vec3 *normal_out)
{
    geomlib_vec3 acc = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    size_t i;
    float len;
    for (i = 0; i < n; ++i) {
        geomlib_vec3 p = pos[idx[i]];
        geomlib_vec3 q = pos[idx[(i + 1) % n]];
        acc = geomlib_vec3_add(acc, geomlib_vec3_cross(p, q));
    }
    len = geomlib_vec3_length(acc);
    if (len < LCQ_EPS) return 0;
    *normal_out = geomlib_vec3_div(acc, len);
    return 1;
}

/*
 * Average the (up to 4) corner directions of one face: sign-align to the
 * first usable corner, sum, project into the face plane, normalize.
 * `pos` may be NULL (then no projection).
 * Confidence is the coherence |sum| / usable corners before projection.
 */
static void lcq_average_face_dir(const geomlib_orientation_field *field,
                                 const uint32_t *idx, size_t n,
                                 const geomlib_vec3 *pos,
                                 geomlib_vec3 *dir_out, float *conf_out)
{
    geomlib_vec3 sum = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    geomlib_vec3 ref = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    geomlib_vec3 normal;
    geomlib_vec3 d;
    size_t usable = 0;
    size_t i;
    float len, conf;

    *dir_out = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    *conf_out = 0.0f;

    for (i = 0; i < n; ++i) {
        geomlib_vec3 v = field->directions[idx[i]];
        float l = geomlib_vec3_length(v);
        if (l < LCQ_EPS) continue;
        v = geomlib_vec3_div(v, l);
        if (usable == 0) {
            ref = v;
        } else if (geomlib_vec3_dot(v, ref) < 0.0f) {
            v = geomlib_vec3_negate(v);
        }
        sum = geomlib_vec3_add(sum, v);
        ++usable;
    }
    if (usable == 0) return;

    conf = geomlib_vec3_length(sum) / (float)usable;
    if (conf > 1.0f) conf = 1.0f;

    d = sum;
    if (pos && lcq_face_normal(pos, idx, n, &normal)) {
        geomlib_vec3 proj = geomlib_vec3_sub(
            d, geomlib_vec3_mul(normal, geomlib_vec3_dot(d, normal)));
        if (geomlib_vec3_length_squared(proj) > LCQ_EPS * LCQ_EPS) {
            d = proj;
        } else {
            proj = geomlib_vec3_sub(
                ref, geomlib_vec3_mul(normal, geomlib_vec3_dot(ref, normal)));
            if (geomlib_vec3_length_squared(proj) > LCQ_EPS * LCQ_EPS) {
                d = proj;
            } else {
                d = lcq_any_tangent(normal);
                /* Direction came from the fallback, not the data. */
                *dir_out = geomlib_vec3_normalize(d);
                *conf_out = 0.0f;
                return;
            }
        }
    }

    len = geomlib_vec3_length(d);
    if (len < LCQ_EPS) return; /* cancelling directions: no usable data */
    *dir_out = geomlib_vec3_div(d, len);
    *conf_out = conf;
}

int geomlib_face_field_from_vertex_field(
    const geomlib_trimesh *mesh, const geomlib_orientation_field *field,
    geomlib_face_field *out)
{
    size_t t;
    if (!mesh || !field || !out) return GEOMLIB_MESH_ERROR_INVALID;
    if (!field->directions || field->count < mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (mesh->triangle_count > 0 && !mesh->indices)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (t = 0; t < mesh->triangle_count * 3; ++t)
        if (mesh->indices[t] >= mesh->vertex_count)
            return GEOMLIB_MESH_ERROR_INVALID;

    geomlib_face_field_free(out);
    *out = geomlib_face_field_create(mesh->triangle_count);
    if (!out->directions) return GEOMLIB_MESH_ERROR_MEMORY;

    for (t = 0; t < mesh->triangle_count; ++t)
        lcq_average_face_dir(field, &mesh->indices[3 * t], 3, mesh->vertices,
                             &out->directions[t], &out->confidence[t]);
    return GEOMLIB_MESH_SUCCESS;
}

/* -------------------------------------------------------------------------
 * Quad-mesh face and edge helpers (shared by tracing and families)
 * ------------------------------------------------------------------------- */

static size_t lcq_quad_face_count(const geomlib_quadmesh *m)
{
    return m->quad_count + m->triangle_count;
}

static void lcq_quad_face(const geomlib_quadmesh *m, size_t fi,
                          const uint32_t **ptr, size_t *n)
{
    if (fi < m->quad_count) {
        *ptr = &m->quads[4 * fi];
        *n = 4;
    } else {
        *ptr = &m->triangles[3 * (fi - m->quad_count)];
        *n = 3;
    }
}

/* A face is degenerate when a vertex repeats inside it. */
static int lcq_face_degenerate(const uint32_t *idx, size_t n)
{
    size_t i, j;
    for (i = 0; i < n; ++i)
        for (j = i + 1; j < n; ++j)
            if (idx[i] == idx[j]) return 1;
    return 0;
}

static int lcq_validate_quadmesh(const geomlib_quadmesh *m)
{
    size_t f, nf;
    if (!m) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->quad_count > 0 && !m->quads) return GEOMLIB_MESH_ERROR_INVALID;
    if (m->triangle_count > 0 && !m->triangles)
        return GEOMLIB_MESH_ERROR_INVALID;
    nf = lcq_quad_face_count(m);
    for (f = 0; f < nf; ++f) {
        const uint32_t *ptr;
        size_t n, i;
        lcq_quad_face(m, f, &ptr, &n);
        for (i = 0; i < n; ++i)
            if (ptr[i] >= m->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_face_field_from_vertex_field_quadmesh(
    const geomlib_quadmesh *mesh, const geomlib_orientation_field *field,
    geomlib_face_field *out)
{
    size_t f, nf;
    int rc;
    if (!mesh || !field || !out) return GEOMLIB_MESH_ERROR_INVALID;
    if (!field->directions || field->count < mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = lcq_validate_quadmesh(mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    nf = lcq_quad_face_count(mesh);
    geomlib_face_field_free(out);
    *out = geomlib_face_field_create(nf);
    if (!out->directions) return GEOMLIB_MESH_ERROR_MEMORY;

    for (f = 0; f < nf; ++f) {
        const uint32_t *ptr;
        size_t n;
        lcq_quad_face(mesh, f, &ptr, &n);
        lcq_average_face_dir(field, ptr, n, mesh->vertices,
                             &out->directions[f], &out->confidence[f]);
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Sorted distinct undirected edges of all non-degenerate faces. */
typedef struct {
    uint32_t *a;
    uint32_t *b;
    size_t *face_count; /* incident-face multiplicity per edge */
    size_t count;
} lcq_edge_list;

static int lcq_cmp_u64(const void *pa, const void *pb)
{
    uint64_t x = *(const uint64_t *)pa;
    uint64_t y = *(const uint64_t *)pb;
    if (x < y) return -1;
    if (x > y) return 1;
    return 0;
}

static void lcq_edge_list_free(lcq_edge_list *e)
{
    free(e->a);
    free(e->b);
    free(e->face_count);
    e->a = NULL;
    e->b = NULL;
    e->face_count = NULL;
    e->count = 0;
}

static int lcq_build_edges(const geomlib_quadmesh *m, lcq_edge_list *e)
{
    size_t nf, total, k, u, w;
    uint64_t *keys;

    e->a = NULL;
    e->b = NULL;
    e->face_count = NULL;
    e->count = 0;

    nf = lcq_quad_face_count(m);
    if (nf == 0) return GEOMLIB_MESH_SUCCESS;
    if (nf > ((size_t)-1) / (4 * sizeof(uint64_t)))
        return GEOMLIB_MESH_ERROR_MEMORY;
    total = 4 * m->quad_count + 3 * m->triangle_count;

    keys = (uint64_t *)malloc((total ? total : 1) * sizeof(uint64_t));
    if (!keys) return GEOMLIB_MESH_ERROR_MEMORY;

    k = 0;
    for (u = 0; u < nf; ++u) {
        const uint32_t *ptr;
        size_t n, i;
        lcq_quad_face(m, u, &ptr, &n);
        if (lcq_face_degenerate(ptr, n)) continue;
        for (i = 0; i < n; ++i) {
            uint32_t x = ptr[i];
            uint32_t y = ptr[(i + 1) % n];
            uint32_t lo, hi;
            if (x == y) continue;
            lo = x < y ? x : y;
            hi = x < y ? y : x;
            keys[k++] = (((uint64_t)lo) << 32) | (uint64_t)hi;
        }
    }
    total = k;
    if (total == 0) {
        free(keys);
        return GEOMLIB_MESH_SUCCESS;
    }
    qsort(keys, total, sizeof(uint64_t), lcq_cmp_u64);

    e->a = (uint32_t *)malloc(total * sizeof(uint32_t));
    e->b = (uint32_t *)malloc(total * sizeof(uint32_t));
    e->face_count = (size_t *)malloc(total * sizeof(size_t));
    if (!e->a || !e->b || !e->face_count) {
        free(keys);
        lcq_edge_list_free(e);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    u = 0;
    for (w = 0; w < total;) {
        size_t run = w + 1;
        while (run < total && keys[run] == keys[w]) ++run;
        e->a[u] = (uint32_t)(keys[w] >> 32);
        e->b[u] = (uint32_t)(keys[w] & 0xffffffffu);
        e->face_count[u] = run - w;
        ++u;
        w = run;
    }
    e->count = u;
    free(keys);
    return GEOMLIB_MESH_SUCCESS;
}

/* Index of edge (x,y) in the sorted list, or -1. */
static int64_t lcq_find_edge(const lcq_edge_list *e, uint32_t x, uint32_t y)
{
    uint32_t lo = x < y ? x : y;
    uint32_t hi = x < y ? y : x;
    size_t lo_i = 0, hi_i = e->count;
    while (lo_i < hi_i) {
        size_t mid = lo_i + (hi_i - lo_i) / 2;
        if (e->a[mid] < lo || (e->a[mid] == lo && e->b[mid] < hi)) {
            lo_i = mid + 1;
        } else if (e->a[mid] > lo || (e->a[mid] == lo && e->b[mid] > hi)) {
            hi_i = mid;
        } else {
            return (int64_t)mid;
        }
    }
    return -1;
}

/* Vertex -> incident faces CSR over non-degenerate faces. */
typedef struct {
    size_t *offsets; /* [vertex_count + 1] */
    uint32_t *faces; /* incident face indices */
} lcq_vface;

static int lcq_build_vface(const geomlib_quadmesh *m, lcq_vface *vf)
{
    size_t f, nf, V, total;
    vf->offsets = NULL;
    vf->faces = NULL;
    V = m->vertex_count;
    nf = lcq_quad_face_count(m);
    vf->offsets = (size_t *)calloc(V + 1, sizeof(size_t));
    if (!vf->offsets) return GEOMLIB_MESH_ERROR_MEMORY;
    total = 0;
    for (f = 0; f < nf; ++f) {
        const uint32_t *ptr;
        size_t n, i;
        lcq_quad_face(m, f, &ptr, &n);
        if (lcq_face_degenerate(ptr, n)) continue;
        for (i = 0; i < n; ++i) vf->offsets[ptr[i] + 1]++;
        total += n;
    }
    for (f = 0; f < V; ++f) vf->offsets[f + 1] += vf->offsets[f];
    vf->faces = (uint32_t *)malloc((total ? total : 1) * sizeof(uint32_t));
    if (!vf->faces) {
        free(vf->offsets);
        vf->offsets = NULL;
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    /* Reuse offsets as fill cursors via a scratch copy in `cur` positions:
     * recompute by walking faces again with per-vertex write cursors kept
     * in a small heap array. */
    {
        size_t *cursor = (size_t *)malloc((V ? V : 1) * sizeof(size_t));
        if (!cursor) {
            free(vf->faces);
            free(vf->offsets);
            vf->faces = NULL;
            vf->offsets = NULL;
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (f = 0; f < V; ++f) cursor[f] = vf->offsets[f];
        for (f = 0; f < nf; ++f) {
            const uint32_t *ptr;
            size_t n, i;
            lcq_quad_face(m, f, &ptr, &n);
            if (lcq_face_degenerate(ptr, n)) continue;
            for (i = 0; i < n; ++i)
                vf->faces[cursor[ptr[i]]++] = (uint32_t)f;
        }
        free(cursor);
    }
    return GEOMLIB_MESH_SUCCESS;
}

static void lcq_vface_free(lcq_vface *vf)
{
    free(vf->offsets);
    free(vf->faces);
    vf->offsets = NULL;
    vf->faces = NULL;
}

/* -------------------------------------------------------------------------
 * Closed-loop tracing
 * ------------------------------------------------------------------------- */

void geomlib_quad_loops_free(geomlib_quad_loops *loops)
{
    if (!loops) return;
    free(loops->vertices);
    free(loops->offsets);
    loops->vertices = NULL;
    loops->offsets = NULL;
    loops->vertex_count = 0;
    loops->loop_count = 0;
    loops->edge_count = 0;
    loops->straight_edge_count = 0;
    loops->loop_edge_fraction = 0.0f;
}

/* Cyclic order of the 4 neighbours of `v` around v, from incident faces.
 * Returns 1 on success (order filled with neighbour vertex ids). */
static int lcq_cycle_order(const geomlib_quadmesh *m, const lcq_vface *vf,
                           uint32_t v, const uint32_t nb[4],
                           uint32_t order_out[4])
{
    int adj_idx[4][2];
    int adj_deg[4];
    int order_i[4];
    int i, step, prev, cur, nxt;
    size_t fi;

    for (i = 0; i < 4; ++i) {
        adj_idx[i][0] = -1;
        adj_idx[i][1] = -1;
        adj_deg[i] = 0;
    }
    for (fi = vf->offsets[v]; fi < vf->offsets[v + 1]; ++fi) {
        const uint32_t *ptr;
        size_t n, pos, u, w;
        int iu = -1, iw = -1;
        lcq_quad_face(m, vf->faces[fi], &ptr, &n);
        pos = n;
        for (i = 0; (size_t)i < n; ++i)
            if (ptr[i] == v) pos = (size_t)i;
        if (pos == n) return 0;
        u = ptr[(pos + 1) % n];
        w = ptr[(pos + n - 1) % n];
        if (u == w) return 0;
        for (i = 0; i < 4; ++i) {
            if (nb[i] == u) iu = i;
            if (nb[i] == w) iw = i;
        }
        if (iu < 0 || iw < 0) return 0;
        if (adj_deg[iu] >= 2 || adj_deg[iw] >= 2) return 0;
        adj_idx[iu][adj_deg[iu]++] = iw;
        adj_idx[iw][adj_deg[iw]++] = iu;
    }
    for (i = 0; i < 4; ++i)
        if (adj_deg[i] != 2) return 0;

    order_i[0] = 0;
    prev = -1;
    cur = 0;
    for (step = 1; step < 4; ++step) {
        nxt = adj_idx[cur][0] == prev ? adj_idx[cur][1] : adj_idx[cur][0];
        if (nxt < 0 || nxt == prev) return 0;
        order_i[step] = nxt;
        prev = cur;
        cur = nxt;
    }
    if (adj_idx[cur][0] != 0 && adj_idx[cur][1] != 0) return 0;
    for (i = 1; i < 4; ++i)
        if (order_i[i] == order_i[0]) return 0;
    for (i = 0; i < 4; ++i) order_out[i] = nb[order_i[i]];
    return 1;
}

/* Directed edge id for (from -> to); edge list stores a < b. */
static int64_t lcq_directed(const lcq_edge_list *e, uint32_t from, uint32_t to)
{
    int64_t id = lcq_find_edge(e, from, to);
    if (id < 0) return -1;
    return e->a[id] == from ? 2 * id : 2 * id + 1;
}

static uint32_t lcq_dir_from(const lcq_edge_list *e, int64_t dir)
{
    return (dir % 2 == 0) ? e->a[dir / 2] : e->b[dir / 2];
}

int geomlib_quadmesh_trace_closed_loops(const geomlib_quadmesh *mesh,
                                        geomlib_quad_loops *out)
{
    lcq_edge_list edges;
    lcq_vface vf;
    size_t *vedge_off = NULL;
    uint32_t *vedge = NULL;
    int32_t *next_dir = NULL;
    uint8_t *visited = NULL;
    uint8_t *straight = NULL;
    int32_t *chain = NULL;
    uint32_t *loop_verts = NULL;
    size_t *loop_off = NULL;
    size_t loop_cap = 0, off_cap = 0;
    size_t E, V, v, ei;
    int rc;

    if (!mesh || !out) return GEOMLIB_MESH_ERROR_INVALID;
    rc = lcq_validate_quadmesh(mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    geomlib_quad_loops_free(out);
    E = 0;
    V = mesh->vertex_count;

    rc = lcq_build_edges(mesh, &edges);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    E = edges.count;
    out->edge_count = E;

    if (E == 0) {
        out->offsets = (size_t *)malloc(sizeof(size_t));
        if (!out->offsets) {
            lcq_edge_list_free(&edges);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        out->offsets[0] = 0;
        lcq_edge_list_free(&edges);
        return GEOMLIB_MESH_SUCCESS;
    }

    rc = lcq_build_vface(mesh, &vf);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        lcq_edge_list_free(&edges);
        return rc;
    }

    /* Vertex -> incident edge CSR (edge ids, 2 per edge). */
    vedge_off = (size_t *)calloc(V + 1, sizeof(size_t));
    vedge = (uint32_t *)malloc(2 * E * sizeof(uint32_t));
    if (!vedge_off || !vedge) rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (rc == GEOMLIB_MESH_SUCCESS) {
        size_t *cursor = (size_t *)malloc((V ? V : 1) * sizeof(size_t));
        if (!cursor) rc = GEOMLIB_MESH_ERROR_MEMORY;
        if (rc == GEOMLIB_MESH_SUCCESS) {
            for (ei = 0; ei < E; ++ei) {
                vedge_off[edges.a[ei] + 1]++;
                vedge_off[edges.b[ei] + 1]++;
            }
            for (v = 0; v < V; ++v) vedge_off[v + 1] += vedge_off[v];
            for (v = 0; v < V; ++v) cursor[v] = vedge_off[v];
            for (ei = 0; ei < E; ++ei) {
                vedge[cursor[edges.a[ei]]++] = (uint32_t)ei;
                vedge[cursor[edges.b[ei]]++] = (uint32_t)ei;
            }
            free(cursor);
        }
    }
    if (rc != GEOMLIB_MESH_SUCCESS) goto fail;

    next_dir = (int32_t *)malloc(2 * E * sizeof(int32_t));
    visited = (uint8_t *)calloc(E, sizeof(uint8_t));
    straight = (uint8_t *)calloc(E, sizeof(uint8_t));
    chain = (int32_t *)malloc((E + 2) * sizeof(int32_t));
    if (!next_dir || !visited || !straight || !chain) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto fail;
    }
    for (ei = 0; ei < 2 * E; ++ei) next_dir[ei] = -1;

    /* Straight-through pairing at eligible vertices. */
    for (v = 0; v < V; ++v) {
        uint32_t nb[4], order[4];
        size_t deg = vedge_off[v + 1] - vedge_off[v];
        size_t k;
        int ok = 1;
        if (deg != 4) continue;
        for (k = 0; k < 4; ++k) {
            uint32_t eid = vedge[vedge_off[v] + k];
            if (edges.face_count[eid] != 2) { ok = 0; break; }
            nb[k] = edges.a[eid] == v ? edges.b[eid] : edges.a[eid];
        }
        if (!ok) continue;
        if (!lcq_cycle_order(mesh, &vf, (uint32_t)v, nb, order)) continue;
        for (k = 0; k < 4; ++k) {
            uint32_t from_nb = order[k];
            uint32_t to_nb = order[(k + 2) % 4];
            int64_t din = lcq_directed(&edges, from_nb, (uint32_t)v);
            int64_t dout = lcq_directed(&edges, (uint32_t)v, to_nb);
            if (din < 0 || dout < 0) continue;
            next_dir[din] = (int32_t)dout;
            straight[din / 2] = 1;
            straight[dout / 2] = 1;
        }
    }

    for (ei = 0; ei < E; ++ei)
        if (straight[ei]) out->straight_edge_count++;

    /* Initial offsets: one entry (0). Grown per recorded loop. */
    off_cap = 64;
    loop_off = (size_t *)malloc(off_cap * sizeof(size_t));
    if (!loop_off) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
    loop_off[0] = 0;

    /* Walk every chain once; record the closed ones. */
    for (ei = 0; ei < E; ++ei) {
        int64_t d0, d;
        size_t nd = 0;
        int closed = 0, overflow = 0;
        if (visited[ei]) continue;
        d0 = (int64_t)(2 * ei);
        d = d0;
        while (d >= 0) {
            int64_t nxt;
            if (nd > E + 1) { overflow = 1; break; }
            chain[nd++] = (int32_t)d;
            visited[d / 2] = 1;
            nxt = next_dir[d];
            if (nxt == d0) { closed = 1; break; }
            if (nxt < 0) break;
            d = nxt;
        }
        if (overflow) continue;
        if (!closed) {
            /* Extend backwards over the reverse directed chain so the
             * whole open chain is marked visited exactly once. */
            d = d0 ^ 1;
            while (d >= 0) {
                int64_t nxt = next_dir[d];
                visited[d / 2] = 1;
                if (nxt < 0 || nd > E + 1) break;
                d = nxt;
            }
            continue;
        }
        if (nd < 3) continue;
        /* Record loop vertices (start vertex of each directed edge). */
        if (out->vertex_count + nd > loop_cap) {
            size_t ncap = loop_cap ? loop_cap : 64;
            while (ncap < out->vertex_count + nd) ncap *= 2;
            {
                uint32_t *nv = (uint32_t *)realloc(
                    loop_verts, ncap * sizeof(uint32_t));
                if (!nv) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
                loop_verts = nv;
                loop_cap = ncap;
            }
        }
        if (out->loop_count + 2 > off_cap) {
            size_t ncap = off_cap * 2;
            size_t *noff = (size_t *)realloc(loop_off,
                                              ncap * sizeof(size_t));
            if (!noff) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
            loop_off = noff;
            off_cap = ncap;
        }
        {
            size_t k;
            for (k = 0; k < nd; ++k)
                loop_verts[out->vertex_count + k] =
                    lcq_dir_from(&edges, chain[k]);
            out->vertex_count += nd;
            out->loop_count += 1;
            loop_off[out->loop_count] = out->vertex_count;
        }
    }

    out->vertices = loop_verts;
    out->offsets = loop_off;
    if (E > 0)
        out->loop_edge_fraction =
            (float)out->vertex_count / (float)E;

    free(vedge_off);
    free(vedge);
    free(next_dir);
    free(visited);
    free(straight);
    free(chain);
    lcq_vface_free(&vf);
    lcq_edge_list_free(&edges);
    return GEOMLIB_MESH_SUCCESS;

fail:
    free(vedge_off);
    free(vedge);
    free(next_dir);
    free(visited);
    free(straight);
    free(chain);
    free(loop_verts);
    free(loop_off);
    lcq_vface_free(&vf);
    lcq_edge_list_free(&edges);
    geomlib_quad_loops_free(out);
    return rc;
}

/* -------------------------------------------------------------------------
 * Loop families and variety
 * ------------------------------------------------------------------------- */

void geomlib_quad_loop_families_free(geomlib_quad_loop_families_result *families)
{
    if (!families) return;
    free(families->loop_family);
    free(families->family_sizes);
    families->loop_family = NULL;
    families->family_sizes = NULL;
    families->family_count = 0;
    families->loop_count = 0;
}

static int64_t lcq_uf_find(int32_t *parent, int64_t x)
{
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static void lcq_uf_union(int32_t *parent, int64_t a, int64_t b)
{
    int64_t ra = lcq_uf_find(parent, a);
    int64_t rb = lcq_uf_find(parent, b);
    if (ra != rb) parent[ra] = rb;
}

int geomlib_quad_loop_families(const geomlib_quadmesh *mesh,
                               const geomlib_quad_loops *loops,
                               size_t reach_edges,
                               geomlib_quad_loop_families_result *out)
{
    lcq_edge_list edges;
    int32_t *edge_loop = NULL;
    size_t *face_off = NULL;
    int64_t *face_edges = NULL;
    size_t *adj_off = NULL;
    int64_t *adj = NULL;
    int32_t *parent = NULL;
    int32_t *stamp = NULL;
    int32_t *depth = NULL;
    int64_t *queue = NULL;
    size_t E, f, nf, i;
    int rc;

    if (!mesh || !loops || !out) return GEOMLIB_MESH_ERROR_INVALID;
    rc = lcq_validate_quadmesh(mesh);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    geomlib_quad_loop_families_free(out);
    out->loop_count = loops->loop_count;

    if (loops->loop_count == 0) return GEOMLIB_MESH_SUCCESS;
    if (!loops->vertices || !loops->offsets)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (loops->offsets[loops->loop_count] != loops->vertex_count) {
        out->loop_count = 0;
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    for (i = 0; i < loops->vertex_count; ++i)
        if (loops->vertices[i] >= mesh->vertex_count) {
            out->loop_count = 0;
            return GEOMLIB_MESH_ERROR_INVALID;
        }
    for (i = 1; i <= loops->loop_count; ++i)
        if (loops->offsets[i] < loops->offsets[i - 1] ||
            loops->offsets[i] - loops->offsets[i - 1] < 3) {
            out->loop_count = 0;
            return GEOMLIB_MESH_ERROR_INVALID;
        }

    rc = lcq_build_edges(mesh, &edges);
    if (rc != GEOMLIB_MESH_SUCCESS) { out->loop_count = 0; return rc; }
    E = edges.count;
    nf = lcq_quad_face_count(mesh);

    edge_loop = (int32_t *)malloc((E ? E : 1) * sizeof(int32_t));
    face_off = (size_t *)calloc(nf + 1, sizeof(size_t));
    if (!edge_loop || !face_off) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
    for (i = 0; i < E; ++i) edge_loop[i] = -1;

    /* Map each loop's edges to loop ids. */
    {
        size_t li;
        for (li = 0; li < loops->loop_count; ++li) {
            size_t s = loops->offsets[li];
            size_t t = loops->offsets[li + 1];
            size_t k;
            for (k = s; k < t; ++k) {
                uint32_t x = loops->vertices[k];
                uint32_t y = loops->vertices[k == t - 1 ? s : k + 1];
                int64_t eid = lcq_find_edge(&edges, x, y);
                if (eid < 0) { rc = GEOMLIB_MESH_ERROR_INVALID; goto fail; }
                edge_loop[eid] = (int32_t)li;
            }
        }
    }

    /* Per-face edge ids (corner-edge i of a face joins corner i to i+1). */
    for (f = 0; f < nf; ++f) {
        const uint32_t *ptr;
        size_t n;
        lcq_quad_face(mesh, f, &ptr, &n);
        face_off[f + 1] = face_off[f] + n;
    }
    face_edges = (int64_t *)malloc(
        (face_off[nf] ? face_off[nf] : 1) * sizeof(int64_t));
    adj_off = (size_t *)calloc(E + 1, sizeof(size_t));
    if (!face_edges || !adj_off) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
    for (f = 0; f < nf; ++f) {
        const uint32_t *ptr;
        size_t n, j;
        lcq_quad_face(mesh, f, &ptr, &n);
        if (lcq_face_degenerate(ptr, n)) {
            for (j = 0; j < n; ++j)
                face_edges[face_off[f] + j] = -1;
            continue;
        }
        for (j = 0; j < n; ++j)
            face_edges[face_off[f] + j] =
                lcq_find_edge(&edges, ptr[j], ptr[(j + 1) % n]);
    }

    /* Opposite-edge adjacency across quad faces. */
    for (f = 0; f < nf; ++f) {
        int64_t e0, e1, e2, e3;
        if (face_off[f + 1] - face_off[f] != 4) continue;
        e0 = face_edges[face_off[f] + 0];
        e1 = face_edges[face_off[f] + 1];
        e2 = face_edges[face_off[f] + 2];
        e3 = face_edges[face_off[f] + 3];
        if (e0 >= 0 && e2 >= 0) { adj_off[e0 + 1]++; adj_off[e2 + 1]++; }
        if (e1 >= 0 && e3 >= 0) { adj_off[e1 + 1]++; adj_off[e3 + 1]++; }
    }
    for (i = 0; i < E; ++i) adj_off[i + 1] += adj_off[i];
    adj = (int64_t *)malloc((adj_off[E] ? adj_off[E] : 1) * sizeof(int64_t));
    parent = (int32_t *)malloc(loops->loop_count * sizeof(int32_t));
    stamp = (int32_t *)calloc(E ? E : 1, sizeof(int32_t));
    depth = (int32_t *)malloc((E ? E : 1) * sizeof(int32_t));
    queue = (int64_t *)malloc((E ? E : 1) * sizeof(int64_t));
    if (!adj || !parent || !stamp || !depth || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto fail;
    }
    {
        size_t *cursor = (size_t *)malloc((E ? E : 1) * sizeof(size_t));
        size_t li;
        int32_t bfs_stamp = 0;
        if (!cursor) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
        for (i = 0; i < E; ++i) cursor[i] = adj_off[i];
        for (f = 0; f < nf; ++f) {
            int64_t e0, e1, e2, e3;
            if (face_off[f + 1] - face_off[f] != 4) continue;
            e0 = face_edges[face_off[f] + 0];
            e1 = face_edges[face_off[f] + 1];
            e2 = face_edges[face_off[f] + 2];
            e3 = face_edges[face_off[f] + 3];
            if (e0 >= 0 && e2 >= 0) {
                adj[cursor[e0]++] = e2;
                adj[cursor[e2]++] = e0;
            }
            if (e1 >= 0 && e3 >= 0) {
                adj[cursor[e1]++] = e3;
                adj[cursor[e3]++] = e1;
            }
        }
        free(cursor);

        for (li = 0; li < loops->loop_count; ++li) parent[li] = (int32_t)li;

        /* Limited BFS from each loop's edges over opposite-edge moves;
         * union every loop reached within `reach_edges` crossings. */
        for (li = 0; li < loops->loop_count; ++li) {
            size_t s = loops->offsets[li];
            size_t t = loops->offsets[li + 1];
            size_t k, qh = 0, qt = 0;
            ++bfs_stamp;
            if (bfs_stamp == 2147483647) {
                memset(stamp, 0, (E ? E : 1) * sizeof(int32_t));
                bfs_stamp = 1;
            }
            for (k = s; k < t; ++k) {
                uint32_t x = loops->vertices[k];
                uint32_t y = loops->vertices[k == t - 1 ? s : k + 1];
                int64_t eid = lcq_find_edge(&edges, x, y);
                if (eid >= 0 && stamp[eid] != bfs_stamp) {
                    stamp[eid] = bfs_stamp;
                    depth[eid] = 0;
                    queue[qt++] = eid;
                }
            }
            while (qh < qt) {
                int64_t e = queue[qh++];
                size_t ai;
                if (edge_loop[e] >= 0)
                    lcq_uf_union(parent, (int32_t)li, edge_loop[e]);
                if ((size_t)depth[e] >= reach_edges) continue;
                for (ai = adj_off[e]; ai < adj_off[e + 1]; ++ai) {
                    int64_t nb = adj[ai];
                    if (stamp[nb] != bfs_stamp) {
                        stamp[nb] = bfs_stamp;
                        depth[nb] = depth[e] + 1;
                        queue[qt++] = nb;
                    }
                }
            }
        }
    }

    /* Dense family ids in first-appearance order, plus sizes. */
    {
        int32_t *root_to_fam = (int32_t *)malloc(
            loops->loop_count * sizeof(int32_t));
        size_t li;
        if (!root_to_fam) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
        for (i = 0; i < loops->loop_count; ++i) root_to_fam[i] = -1;
        out->loop_family = (int32_t *)calloc(loops->loop_count,
                                              sizeof(int32_t));
        if (!out->loop_family) {
            free(root_to_fam);
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto fail;
        }
        for (li = 0; li < loops->loop_count; ++li) {
            int64_t r = lcq_uf_find(parent, (int32_t)li);
            if (root_to_fam[r] < 0)
                root_to_fam[r] = (int32_t)out->family_count++;
            out->loop_family[li] = root_to_fam[r];
        }
        free(root_to_fam);
        out->family_sizes = (size_t *)calloc(
            out->family_count ? out->family_count : 1, sizeof(size_t));
        if (!out->family_sizes) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto fail; }
        for (li = 0; li < loops->loop_count; ++li)
            out->family_sizes[out->loop_family[li]]++;
    }

    free(edge_loop);
    free(face_off);
    free(face_edges);
    free(adj_off);
    free(adj);
    free(parent);
    free(stamp);
    free(depth);
    free(queue);
    lcq_edge_list_free(&edges);
    return GEOMLIB_MESH_SUCCESS;

fail:
    free(edge_loop);
    free(face_off);
    free(face_edges);
    free(adj_off);
    free(adj);
    free(parent);
    free(stamp);
    free(depth);
    free(queue);
    lcq_edge_list_free(&edges);
    geomlib_quad_loop_families_free(out);
    return rc;
}

double geomlib_quad_family_variety_term(size_t size)
{
    double s = (double)size;
    if (size <= 5) return s;
    return 5.0 + 0.1 * (s - 5.0);
}

double geomlib_quad_loop_families_variety(
    const geomlib_quad_loop_families_result *families)
{
    double total = 0.0;
    size_t i;
    if (!families || !families->family_sizes) return 0.0;
    for (i = 0; i < families->family_count; ++i)
        total += geomlib_quad_family_variety_term(families->family_sizes[i]);
    return total;
}

/* -------------------------------------------------------------------------
 * .rosy interchange (face count, symmetry 4, one direction per face)
 * ------------------------------------------------------------------------- */

int geomlib_face_field_read_rosy(const char *path, size_t expected_faces,
                                 geomlib_face_field *out)
{
    FILE *fp;
    geomlib_face_field tmp;
    size_t count = 0;
    size_t i;
    long symmetry = 0;
    int rc = GEOMLIB_MESH_ERROR_INVALID;

    if (!path || !out) return GEOMLIB_MESH_ERROR_INVALID;
    fp = fopen(path, "r");
    if (!fp) return GEOMLIB_MESH_ERROR_INVALID;
    if (fscanf(fp, "%zu %ld", &count, &symmetry) != 2) goto done;
    if (symmetry != 4) goto done;
    if (expected_faces != 0 && count != expected_faces) goto done;
    tmp = geomlib_face_field_create(count);
    if (count != 0 && !tmp.directions) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < count; ++i) {
        double x, y, z;
        double len;
        if (fscanf(fp, "%lf %lf %lf", &x, &y, &z) != 3) {
            geomlib_face_field_free(&tmp);
            goto done;
        }
        if (!isfinite(x) || !isfinite(y) || !isfinite(z)) {
            geomlib_face_field_free(&tmp);
            goto done;
        }
        len = sqrt(x * x + y * y + z * z);
        if (len > (double)LCQ_EPS) {
            tmp.directions[i] =
                geomlib_vec3_create((float)(x / len), (float)(y / len),
                                    (float)(z / len));
            if (tmp.confidence) tmp.confidence[i] = 1.0f;
        } else {
            tmp.directions[i] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
            if (tmp.confidence) tmp.confidence[i] = 0.0f;
        }
    }
    geomlib_face_field_free(out);
    *out = tmp;
    rc = 0;
done:
    fclose(fp);
    return rc;
}

int geomlib_face_field_write_rosy(const char *path,
                                  const geomlib_face_field *field)
{
    FILE *fp;
    size_t i;
    if (!path || !field) return GEOMLIB_MESH_ERROR_INVALID;
    if (field->face_count != 0 && !field->directions)
        return GEOMLIB_MESH_ERROR_INVALID;
    fp = fopen(path, "w");
    if (!fp) return GEOMLIB_MESH_ERROR_INVALID;
    if (fprintf(fp, "%zu\n4\n", field->face_count) < 0) {
        fclose(fp);
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    for (i = 0; i < field->face_count; ++i) {
        geomlib_vec3 d = field->directions[i];
        if (!isfinite(d.x) || !isfinite(d.y) || !isfinite(d.z) ||
            fprintf(fp, "%.9g %.9g %.9g\n", (double)d.x, (double)d.y,
                    (double)d.z) < 0) {
            fclose(fp);
            return GEOMLIB_MESH_ERROR_INVALID;
        }
    }
    if (fclose(fp) != 0) return GEOMLIB_MESH_ERROR_INVALID;
    return 0;
}

/* -------------------------------------------------------------------------
 * Per-face field smoothing (edge-neighbour transport averaging)
 * ------------------------------------------------------------------------- */

typedef struct {
    uint64_t key;
    uint32_t face;
} lcq_face_edge_entry;

static int lcq_cmp_face_edge(const void *pa, const void *pb)
{
    const lcq_face_edge_entry *a = (const lcq_face_edge_entry *)pa;
    const lcq_face_edge_entry *b = (const lcq_face_edge_entry *)pb;
    if (a->key < b->key) return -1;
    if (a->key > b->key) return 1;
    if (a->face < b->face) return -1;
    if (a->face > b->face) return 1;
    return 0;
}

static float lcq_conf_weight(const geomlib_face_field *field, size_t face)
{
    float c;
    if (!field->confidence) return 1.0f;
    c = field->confidence[face];
    if (!(c >= 0.0f)) c = 0.0f;
    if (c > 1.0f) c = 1.0f;
    return 0.1f + 0.9f * c;
}

/* Project v into the plane with unit normal n; result length is the
 * foreshortened length (caller normalizes). */
static geomlib_vec3 lcq_project_tangent(geomlib_vec3 v, geomlib_vec3 n)
{
    return geomlib_vec3_sub(v, geomlib_vec3_mul(n, geomlib_vec3_dot(v, n)));
}

int geomlib_face_field_smooth(const geomlib_trimesh *mesh,
                              geomlib_face_field *field, int iterations)
{
    size_t nf, i;
    size_t n_pairs = 0;
    int rc = GEOMLIB_MESH_ERROR_INVALID;
    int iter;
    lcq_face_edge_entry *entries = NULL;
    uint32_t *pair_a = NULL, *pair_b = NULL;
    geomlib_vec3 *normals = NULL, *acc = NULL, *dir_ref = NULL;
    float *wsum = NULL;
    unsigned char *valid = NULL;

    if (!mesh || !field || !field->directions || iterations < 1)
        return GEOMLIB_MESH_ERROR_INVALID;
    nf = mesh->triangle_count;
    if (field->face_count != nf) return GEOMLIB_MESH_ERROR_INVALID;
    if (nf == 0) return GEOMLIB_MESH_SUCCESS;
    if (!mesh->vertices || !mesh->indices)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < 3 * nf; ++i)
        if ((size_t)mesh->indices[i] >= mesh->vertex_count)
            return GEOMLIB_MESH_ERROR_INVALID;

    entries = (lcq_face_edge_entry *)malloc(3 * nf * sizeof(*entries));
    pair_a = (uint32_t *)malloc(3 * nf * sizeof(uint32_t));
    pair_b = (uint32_t *)malloc(3 * nf * sizeof(uint32_t));
    normals = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    acc = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    dir_ref = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    wsum = (float *)malloc(nf * sizeof(float));
    valid = (unsigned char *)malloc(nf * sizeof(unsigned char));
    if (!entries || !pair_a || !pair_b || !normals || !acc || !dir_ref ||
        !wsum || !valid) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }

    /* Face normals, then sorted edge->face entries -> neighbour pairs. */
    for (i = 0; i < nf; ++i)
        valid[i] = (unsigned char)lcq_face_normal(
            mesh->vertices, &mesh->indices[3 * i], 3, &normals[i]);
    for (i = 0; i < nf; ++i) {
        uint32_t v0 = mesh->indices[3 * i];
        uint32_t v1 = mesh->indices[3 * i + 1];
        uint32_t v2 = mesh->indices[3 * i + 2];
        uint32_t e[3][2];
        size_t k;
        e[0][0] = v0; e[0][1] = v1;
        e[1][0] = v1; e[1][1] = v2;
        e[2][0] = v2; e[2][1] = v0;
        for (k = 0; k < 3; ++k) {
            uint32_t lo = e[k][0] < e[k][1] ? e[k][0] : e[k][1];
            uint32_t hi = e[k][0] < e[k][1] ? e[k][1] : e[k][0];
            entries[3 * i + k].key =
                ((uint64_t)lo << 32) | (uint64_t)hi;
            entries[3 * i + k].face = (uint32_t)i;
        }
    }
    qsort(entries, 3 * nf, sizeof(*entries), lcq_cmp_face_edge);
    for (i = 0; i < 3 * nf;) {
        size_t j = i + 1;
        while (j < 3 * nf && entries[j].key == entries[i].key) ++j;
        if (j - i >= 2 && entries[i].face != entries[i + 1].face) {
            pair_a[n_pairs] = entries[i].face;
            pair_b[n_pairs] = entries[i + 1].face;
            ++n_pairs;
        }
        i = j;
    }

    for (iter = 0; iter < iterations; ++iter) {
        size_t p;
        for (i = 0; i < nf; ++i) {
            acc[i] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
            wsum[i] = 0.0f;
            /* Reference direction for sign alignment: own projected dir. */
            dir_ref[i] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
            if (valid[i]) {
                geomlib_vec3 own = lcq_project_tangent(field->directions[i],
                                                       normals[i]);
                float own_w = lcq_conf_weight(field, i);
                dir_ref[i] = own;
                acc[i] = geomlib_vec3_mul(own, own_w);
                wsum[i] = own_w;
            }
        }
        for (p = 0; p < n_pairs; ++p) {
            uint32_t ends[2];
            int e;
            ends[0] = pair_a[p];
            ends[1] = pair_b[p];
            for (e = 0; e < 2; ++e) {
                size_t dst = ends[e];
                size_t src = ends[1 - e];
                geomlib_vec3 t;
                float w;
                if (!valid[dst] || !valid[src]) continue;
                t = lcq_project_tangent(field->directions[src],
                                        normals[dst]);
                if (geomlib_vec3_length(t) < LCQ_EPS) continue;
                if (geomlib_vec3_length(dir_ref[dst]) < LCQ_EPS) {
                    /* Adopt this neighbour's representative as the sign
                     * reference (own direction was zero). */
                    dir_ref[dst] = t;
                } else if (geomlib_vec3_dot(t, dir_ref[dst]) < 0.0f) {
                    t = geomlib_vec3_mul(t, -1.0f);
                }
                w = lcq_conf_weight(field, src);
                acc[dst] = geomlib_vec3_add(acc[dst],
                                            geomlib_vec3_mul(t, w));
                wsum[dst] += w;
            }
        }
        for (i = 0; i < nf; ++i) {
            float len;
            if (!valid[i] || wsum[i] <= 0.0f) continue;
            len = geomlib_vec3_length(acc[i]);
            if (len < LCQ_EPS) continue;
            field->directions[i] = geomlib_vec3_div(acc[i], len);
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(entries);
    free(pair_a);
    free(pair_b);
    free(normals);
    free(acc);
    free(dir_ref);
    free(wsum);
    free(valid);
    return rc;
}

/* -------------------------------------------------------------------------
 * LCQ field repair: shared power-solve infrastructure
 *
 * Per-face frames (e1 tangent of the first edge, e2 = n x e1), a half-edge
 * table with opposite entries and canonical interior edges, connection
 * angles kappa (neighbour frame carried by shortest-arc rotation), and a
 * real 2F SPD assembly of  sum_edges |z_f - R(4k) z_g|^2 + sum_f w_f |z_f -
 * target_f|^2  solved with the sparse Jacobi PCG.
 * ------------------------------------------------------------------------- */

typedef struct {
    uint64_t key;
    uint32_t face;
    uint32_t corner;
} lcq_he_entry;

static int lcq_cmp_he(const void *pa, const void *pb)
{
    const lcq_he_entry *a = (const lcq_he_entry *)pa;
    const lcq_he_entry *b = (const lcq_he_entry *)pb;
    if (a->key < b->key) return -1;
    if (a->key > b->key) return 1;
    if (a->face < b->face) return -1;
    if (a->face > b->face) return 1;
    if (a->corner < b->corner) return -1;
    if (a->corner > b->corner) return 1;
    return 0;
}

typedef struct {
    size_t nf;
    size_t ne;                 /* canonical interior edges */
    int32_t *opp;              /* [3*nf] twin entry index (face*3+corner), -1 = boundary */
    uint32_t *ea, *eb;         /* [ne] faces */
    uint32_t *etail, *ehead;   /* [ne] shared edge endpoints (a's tail->head) */
    double *kappa;             /* [ne] angle carrying eb's frame into ea's frame */
    geomlib_vec3 *nrm, *e1, *e2;
    unsigned char *valid;
} lcq_halfedges;

static void lcq_halfedges_free(lcq_halfedges *he)
{
    free(he->opp);
    free(he->ea);
    free(he->eb);
    free(he->etail);
    free(he->ehead);
    free(he->kappa);
    free(he->nrm);
    free(he->e1);
    free(he->e2);
    free(he->valid);
    memset(he, 0, sizeof(*he));
}

/* Shortest-arc rotation of v carrying unit normal `from` onto `to`. */
static geomlib_vec3 lcq_carry(geomlib_vec3 v, geomlib_vec3 from, geomlib_vec3 to)
{
    geomlib_vec3 axis = geomlib_vec3_cross(from, to);
    float sl = geomlib_vec3_length(axis);
    float c = geomlib_vec3_dot(from, to);
    geomlib_vec3 k;
    float theta, sn;
    if (c < -1.0f) c = -1.0f;
    if (c > 1.0f) c = 1.0f;
    if (sl < 1e-9f) {
        /* Same normal, or antipodal (v is tangent, so rotating pi about v
         * itself carries `from` to -from and fixes v). */
        return v;
    }
    k = geomlib_vec3_div(axis, sl);
    theta = acosf(c);
    sn = sinf(theta);
    return geomlib_vec3_add(
        geomlib_vec3_add(geomlib_vec3_mul(v, cosf(theta)),
                         geomlib_vec3_mul(geomlib_vec3_cross(k, v), sn)),
        geomlib_vec3_mul(k, geomlib_vec3_dot(k, v) * (1.0f - cosf(theta))));
}

/* Build frames + half-edge table. Indices must already be validated. */
static int lcq_halfedges_build(const geomlib_trimesh *mesh, lcq_halfedges *he)
{
    size_t nf = mesh->triangle_count;
    size_t i, k;
    lcq_he_entry *entries = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    memset(he, 0, sizeof(*he));
    he->nf = nf;
    he->opp = (int32_t *)malloc(3 * nf * sizeof(int32_t));
    he->ea = (uint32_t *)malloc(3 * nf * sizeof(uint32_t));
    he->eb = (uint32_t *)malloc(3 * nf * sizeof(uint32_t));
    he->etail = (uint32_t *)malloc(3 * nf * sizeof(uint32_t));
    he->ehead = (uint32_t *)malloc(3 * nf * sizeof(uint32_t));
    he->kappa = (double *)malloc(3 * nf * sizeof(double));
    he->nrm = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    he->e1 = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    he->e2 = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    he->valid = (unsigned char *)malloc(nf * sizeof(unsigned char));
    entries = (lcq_he_entry *)malloc(3 * nf * sizeof(lcq_he_entry));
    if (!he->opp || !he->ea || !he->eb || !he->etail || !he->ehead ||
        !he->kappa || !he->nrm || !he->e1 || !he->e2 || !he->valid ||
        !entries)
        goto done;
    for (i = 0; i < 3 * nf; ++i) he->opp[i] = -1;

    for (i = 0; i < nf; ++i) {
        const uint32_t *idx = &mesh->indices[3 * i];
        geomlib_vec3 t;
        float len;
        he->valid[i] = 0;
        if (!lcq_face_normal(mesh->vertices, idx, 3, &he->nrm[i])) continue;
        t = geomlib_vec3_sub(mesh->vertices[idx[1]], mesh->vertices[idx[0]]);
        t = lcq_project_tangent(t, he->nrm[i]);
        len = geomlib_vec3_length(t);
        if (len < LCQ_EPS) {
            t = geomlib_vec3_sub(mesh->vertices[idx[2]],
                                 mesh->vertices[idx[0]]);
            t = lcq_project_tangent(t, he->nrm[i]);
            len = geomlib_vec3_length(t);
        }
        if (len < LCQ_EPS) continue;
        he->e1[i] = geomlib_vec3_div(t, len);
        he->e2[i] = geomlib_vec3_cross(he->nrm[i], he->e1[i]);
        he->valid[i] = 1;
    }

    for (i = 0; i < nf; ++i) {
        for (k = 0; k < 3; ++k) {
            uint32_t tail = mesh->indices[3 * i + k];
            uint32_t head = mesh->indices[3 * i + (k + 1) % 3];
            uint32_t lo = tail < head ? tail : head;
            uint32_t hi = tail < head ? head : tail;
            entries[3 * i + k].key = ((uint64_t)lo << 32) | (uint64_t)hi;
            entries[3 * i + k].face = (uint32_t)i;
            entries[3 * i + k].corner = (uint32_t)k;
        }
    }
    qsort(entries, 3 * nf, sizeof(*entries), lcq_cmp_he);
    for (i = 0; i < 3 * nf;) {
        size_t j = i + 1;
        while (j < 3 * nf && entries[j].key == entries[i].key) ++j;
        if (j - i >= 2 && entries[i].face != entries[i + 1].face) {
            uint32_t fa = entries[i].face, fb = entries[i + 1].face;
            uint32_t ca = entries[i].corner, cb = entries[i + 1].corner;
            size_t e = he->ne++;
            he->opp[3 * (size_t)fa + ca] = (int32_t)(3 * (size_t)fb + cb);
            he->opp[3 * (size_t)fb + cb] = (int32_t)(3 * (size_t)fa + ca);
            he->ea[e] = fa;
            he->eb[e] = fb;
            he->etail[e] = mesh->indices[3 * (size_t)fa + ca];
            he->ehead[e] = mesh->indices[3 * (size_t)fa + (ca + 1) % 3];
        }
        i = j;
    }
    for (k = 0; k < he->ne; ++k) {
        geomlib_vec3 carried;
        he->kappa[k] = 0.0;
        if (!he->valid[he->ea[k]] || !he->valid[he->eb[k]]) continue;
        carried = lcq_carry(he->e1[he->eb[k]], he->nrm[he->eb[k]],
                            he->nrm[he->ea[k]]);
        he->kappa[k] = atan2((double)geomlib_vec3_dot(carried, he->e2[he->ea[k]]),
                             (double)geomlib_vec3_dot(carried, he->e1[he->ea[k]]));
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(entries);
    if (rc != GEOMLIB_MESH_SUCCESS) lcq_halfedges_free(he);
    return rc;
}

/*
 * Power-solve core. weights/targets are per face; target_re/target_im are
 * unit complex targets (only phases matter). z_re/z_im carry the initial
 * guess in and the solution out. iterations > 1 re-solves with the target
 * replaced by the renormalized previous solution (curvature semantics).
 * Faces with weight <= 0 get a floor weight so the system stays SPD.
 */
static int lcq_power_solve(const lcq_halfedges *he, const double *weights,
                           const double *target_re, const double *target_im,
                           int iterations, double *z_re, double *z_im)
{
    size_t nf = he->nf, ne = he->ne, i, e, ntr = 0;
    uint32_t *rows = NULL, *cols = NULL;
    double *vals = NULL;
    geomlib_spmat mat;
    double *tre = NULL, *tim = NULL, *x = NULL, *b = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    int it;

    if (nf > (size_t)UINT32_MAX / 4) return GEOMLIB_MESH_ERROR_MEMORY;
    rows = (uint32_t *)malloc((12 * ne + 2 * nf) * sizeof(uint32_t));
    cols = (uint32_t *)malloc((12 * ne + 2 * nf) * sizeof(uint32_t));
    vals = (double *)malloc((12 * ne + 2 * nf) * sizeof(double));
    tre = (double *)malloc(nf * sizeof(double));
    tim = (double *)malloc(nf * sizeof(double));
    x = (double *)malloc(2 * nf * sizeof(double));
    b = (double *)malloc(2 * nf * sizeof(double));
    if (!rows || !cols || !vals || !tre || !tim || !x || !b) goto done;
    memcpy(tre, target_re, nf * sizeof(double));
    memcpy(tim, target_im, nf * sizeof(double));

    for (e = 0; e < ne; ++e) {
        uint32_t f = he->ea[e], g = he->eb[e];
        double ang4 = 4.0 * he->kappa[e];
        double c = cos(ang4), s = sin(ang4);
        uint32_t f2 = 2 * f, g2 = 2 * g;
        /* f block: I ; g block: I */
        rows[ntr] = f2; cols[ntr] = f2; vals[ntr++] = 1.0;
        rows[ntr] = f2 + 1; cols[ntr] = f2 + 1; vals[ntr++] = 1.0;
        rows[ntr] = g2; cols[ntr] = g2; vals[ntr++] = 1.0;
        rows[ntr] = g2 + 1; cols[ntr] = g2 + 1; vals[ntr++] = 1.0;
        /* -R at (f,g) */
        rows[ntr] = f2; cols[ntr] = g2; vals[ntr++] = -c;
        rows[ntr] = f2; cols[ntr] = g2 + 1; vals[ntr++] = s;
        rows[ntr] = f2 + 1; cols[ntr] = g2; vals[ntr++] = -s;
        rows[ntr] = f2 + 1; cols[ntr] = g2 + 1; vals[ntr++] = -c;
        /* -R^T at (g,f) */
        rows[ntr] = g2; cols[ntr] = f2; vals[ntr++] = -c;
        rows[ntr] = g2; cols[ntr] = f2 + 1; vals[ntr++] = -s;
        rows[ntr] = g2 + 1; cols[ntr] = f2; vals[ntr++] = s;
        rows[ntr] = g2 + 1; cols[ntr] = f2 + 1; vals[ntr++] = -c;
    }
    for (i = 0; i < nf; ++i) {
        double w = weights[i] > 0.0 ? weights[i] : 1e-12;
        rows[ntr] = (uint32_t)(2 * i); cols[ntr] = (uint32_t)(2 * i);
        vals[ntr++] = w;
        rows[ntr] = (uint32_t)(2 * i + 1); cols[ntr] = (uint32_t)(2 * i + 1);
        vals[ntr++] = w;
    }
    {
        geomlib_spmat empty;
        memset(&empty, 0, sizeof(empty));
        mat = empty;
    }
    if (geomlib_spmat_from_triplets(rows, cols, vals, ntr, 2 * nf, 2 * nf,
                                    &mat) != GEOMLIB_SPARSE_SUCCESS) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    free(rows); rows = NULL;
    free(cols); cols = NULL;
    free(vals); vals = NULL;

    for (i = 0; i < nf; ++i) {
        x[2 * i] = z_re[i];
        x[2 * i + 1] = z_im[i];
    }
    {
        geomlib_sparse_solve_params params = geomlib_sparse_solve_params_default();
        /* 1e-8 (not 1e-10): the normal-equation form squares the graph
         * Laplacian conditioning; 1e-10 stalls PCG on closed meshes. */
        params.tolerance = 1e-8;
        params.max_iterations = (int)(200 + 20 * (2 * nf > 100000 ? 100000 : 2 * nf));
        params.use_jacobi = true;
        for (it = 0; it < iterations; ++it) {
            int src;
            for (i = 0; i < nf; ++i) {
                double w = weights[i] > 0.0 ? weights[i] : 1e-12;
                b[2 * i] = w * tre[i];
                b[2 * i + 1] = w * tim[i];
            }
            src = geomlib_solve_cg_sparse(&mat, b, x, &params);
            if (src == GEOMLIB_SPARSE_ERROR_MEMORY) {
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto done;
            }
            if (src != GEOMLIB_SPARSE_SUCCESS) {
                rc = GEOMLIB_MESH_ERROR_INVALID;
                goto done;
            }
            for (i = 0; i < nf; ++i) {
                z_re[i] = x[2 * i];
                z_im[i] = x[2 * i + 1];
            }
            if (it + 1 < iterations) {
                for (i = 0; i < nf; ++i) {
                    double len = hypot(z_re[i], z_im[i]);
                    if (len > 1e-12) {
                        tre[i] = z_re[i] / len;
                        tim[i] = z_im[i] / len;
                    }
                }
            }
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(rows);
    free(cols);
    free(vals);
    free(tre);
    free(tim);
    free(x);
    free(b);
    if (mat.rowptr) geomlib_spmat_free(&mat);
    return rc;
}

/* theta of a direction in face f's frame; 0 when unusable. */
static double lcq_dir_angle(const lcq_halfedges *he, size_t f,
                            geomlib_vec3 dir, int *ok)
{
    geomlib_vec3 p = lcq_project_tangent(dir, he->nrm[f]);
    *ok = geomlib_vec3_length(p) >= LCQ_EPS;
    if (!*ok) return 0.0;
    return atan2((double)geomlib_vec3_dot(p, he->e2[f]),
                 (double)geomlib_vec3_dot(p, he->e1[f]));
}

/*
 * Write back directions from z. z encodes a 4-fold (cross) direction, so
 * theta = angle(z)/4 is only defined modulo pi/2; geomlib face fields are
 * line representatives (mod pi), so the branch
 * theta + k*pi/2 closest to reference[f] is chosen (reference NULL or
 * degenerate -> k = 0). Faces with invalid frames or |z|~0 keep
 * reference[f] when given.
 */
static void lcq_dirs_from_z(const lcq_halfedges *he, const double *z_re,
                            const double *z_im,
                            const geomlib_vec3 *reference,
                            geomlib_vec3 *out)
{
    size_t i;
    const double pi = acos(-1.0);
    for (i = 0; i < he->nf; ++i) {
        double len = hypot(z_re[i], z_im[i]);
        double theta;
        if (!he->valid[i] || len < 1e-12) {
            if (reference) out[i] = reference[i];
            continue;
        }
        theta = atan2(z_im[i], z_re[i]) / 4.0;
        if (reference) {
            int ok = 0;
            double ref_ang = lcq_dir_angle(he, i, reference[i], &ok);
            if (ok) {
                double k = floor((ref_ang - theta) / (pi / 2.0) + 0.5);
                theta += k * (pi / 2.0);
            }
        }
        out[i] = geomlib_vec3_add(
            geomlib_vec3_mul(he->e1[i], (float)cos(theta)),
            geomlib_vec3_mul(he->e2[i], (float)sin(theta)));
    }
}

/* Per-face rim flag + rim complex target sums (exp(4i*angle) sums).
 * rim_vec (optional) receives the sign-aligned sum of rim edge unit
 * directions per rim face (zero when none/cancelling). */
static int lcq_rim_targets(const geomlib_trimesh *mesh,
                           const lcq_halfedges *he, unsigned char *is_rim,
                           double *rim_re, double *rim_im,
                           geomlib_vec3 *centroid, geomlib_vec3 *rim_vec)
{
    size_t nf = he->nf, i, k;
    for (i = 0; i < nf; ++i) {
        const uint32_t *idx = &mesh->indices[3 * i];
        geomlib_vec3 acc = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
        is_rim[i] = 0;
        rim_re[i] = 0.0;
        rim_im[i] = 0.0;
        centroid[i] = geomlib_vec3_div(
            geomlib_vec3_add(geomlib_vec3_add(mesh->vertices[idx[0]],
                                              mesh->vertices[idx[1]]),
                             mesh->vertices[idx[2]]),
            3.0f);
        if (!he->valid[i]) continue;
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 dir;
            double a;
            int ok;
            if (he->opp[3 * i + k] >= 0) continue;
            is_rim[i] = 1;
            dir = geomlib_vec3_sub(mesh->vertices[idx[(k + 1) % 3]],
                                   mesh->vertices[idx[k]]);
            a = lcq_dir_angle(he, i, dir, &ok);
            if (ok) {
                float dl = geomlib_vec3_length(dir);
                geomlib_vec3 u;
                rim_re[i] += cos(4.0 * a);
                rim_im[i] += sin(4.0 * a);
                if (dl >= LCQ_EPS) {
                    u = geomlib_vec3_div(dir, dl);
                    if (geomlib_vec3_dot(u, acc) < 0.0f)
                        u = geomlib_vec3_mul(u, -1.0f);
                    acc = geomlib_vec3_add(acc, u);
                }
            }
        }
        if (rim_vec) {
            float al = geomlib_vec3_length(acc);
            rim_vec[i] = al >= LCQ_EPS ? geomlib_vec3_div(acc, al)
                                       : geomlib_vec3_create(0.0f, 0.0f, 0.0f);
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

static int lcq_validate_face_field_mesh(const geomlib_trimesh *mesh,
                                        const geomlib_face_field *field)
{
    size_t i;
    if (!mesh || !field || !field->directions) return GEOMLIB_MESH_ERROR_INVALID;
    if (field->face_count != mesh->triangle_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (mesh->triangle_count == 0) return GEOMLIB_MESH_SUCCESS;
    if (!mesh->vertices || !mesh->indices) return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < 3 * mesh->triangle_count; ++i)
        if ((size_t)mesh->indices[i] >= mesh->vertex_count)
            return GEOMLIB_MESH_ERROR_INVALID;
    return GEOMLIB_MESH_SUCCESS;
}

double geomlib_lcq_target_edge_length(const geomlib_trimesh *mesh,
                                      size_t target_quads)
{
    size_t i;
    double area = 0.0;
    if (!mesh || !mesh->vertices || !mesh->indices || target_quads == 0)
        return 0.0;
    for (i = 0; i < mesh->triangle_count; ++i) {
        geomlib_vec3 a = mesh->vertices[mesh->indices[3 * i]];
        geomlib_vec3 b = mesh->vertices[mesh->indices[3 * i + 1]];
        geomlib_vec3 c = mesh->vertices[mesh->indices[3 * i + 2]];
        area += 0.5 * (double)geomlib_vec3_length(
            geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
    }
    if (!(area > 0.0) || !isfinite(area)) return 0.0;
    return sqrt(area / (double)target_quads);
}

static int lcq_align_impl(const geomlib_trimesh *mesh,
                          geomlib_face_field *field,
                          const geomlib_lcq_boundary_options *opts,
                          const geomlib_lcq_collar *collar,
                          double collar_weight)
{
    geomlib_lcq_boundary_options o;
    lcq_halfedges he;
    unsigned char *is_rim = NULL;
    double *rim_re = NULL, *rim_im = NULL, *weights = NULL;
    double *theta0 = NULL, *tre = NULL, *tim = NULL, *zre = NULL, *zim = NULL;
    geomlib_vec3 *centroid = NULL, *new_dirs = NULL;
    geomlib_vec3 *rim_vec = NULL, *ref_dirs = NULL;
    size_t nf, i;
    size_t n_rim = 0;
    int rc;
    geomlib_kdtree *tree = NULL;
    geomlib_vec3 *rim_pts = NULL;

    if (!opts) return GEOMLIB_MESH_ERROR_INVALID;
    o = *opts;
    if (!(o.h > 0.0) || !(o.near_steps >= 0.0) || !(o.far_weight >= 0.0) ||
        !(o.near_weight >= 0.0) || !(o.rim_weight >= 0.0) ||
        !(collar_weight >= 0.0))
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = lcq_validate_face_field_mesh(mesh, field);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    nf = mesh->triangle_count;
    if (nf == 0) return GEOMLIB_MESH_SUCCESS;

    memset(&he, 0, sizeof(he));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    is_rim = (unsigned char *)calloc(nf, sizeof(unsigned char));
    rim_re = (double *)calloc(nf, sizeof(double));
    rim_im = (double *)calloc(nf, sizeof(double));
    weights = (double *)malloc(nf * sizeof(double));
    theta0 = (double *)malloc(nf * sizeof(double));
    tre = (double *)malloc(nf * sizeof(double));
    tim = (double *)malloc(nf * sizeof(double));
    zre = (double *)malloc(nf * sizeof(double));
    zim = (double *)malloc(nf * sizeof(double));
    centroid = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    new_dirs = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    rim_vec = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    ref_dirs = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    if (!is_rim || !rim_re || !rim_im || !weights || !theta0 || !tre ||
        !tim || !zre || !zim || !centroid || !new_dirs || !rim_vec ||
        !ref_dirs) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    lcq_rim_targets(mesh, &he, is_rim, rim_re, rim_im, centroid, rim_vec);
    for (i = 0; i < nf; ++i) {
        int ok = 0;
        theta0[i] = he.valid[i] ? lcq_dir_angle(&he, i, field->directions[i], &ok)
                                : 0.0;
        if (is_rim[i]) ++n_rim;
    }
    if (n_rim == 0) {
        rc = GEOMLIB_MESH_SUCCESS;
        goto done;
    }
    /* Near band: Euclidean distance to nearest rim centroid < near_steps*h. */
    rim_pts = (geomlib_vec3 *)malloc(n_rim * sizeof(geomlib_vec3));
    if (!rim_pts) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    {
        size_t w = 0;
        for (i = 0; i < nf; ++i)
            if (is_rim[i]) rim_pts[w++] = centroid[i];
    }
    tree = geomlib_kdtree_build(rim_pts, n_rim);
    if (!tree) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < nf; ++i) {
        double w = o.far_weight;
        double target = theta0[i];
        if (is_rim[i]) {
            w = o.rim_weight;
            if (hypot(rim_re[i], rim_im[i]) > 1e-12)
                target = atan2(rim_im[i], rim_re[i]) / 4.0;
        } else if (o.near_steps > 0.0) {
            uint32_t hit_idx = 0;
            float dist = 0.0f;
            size_t got = geomlib_kdtree_knn(tree, centroid[i], 1, &hit_idx,
                                            &dist);
            if (got == 1 && (double)dist < o.near_steps * o.h)
                w = o.near_weight;
        }
        if (collar && collar->band_count > 0 && !is_rim[i]) {
            if (collar->band[i]) {
                w = collar_weight;
                target = collar->direction[i];
            } else if (collar->margin[i]) {
                w = o.near_weight;
            }
        }
        weights[i] = he.valid[i] ? w : 0.0;
        tre[i] = cos(4.0 * target);
        tim[i] = sin(4.0 * target);
        zre[i] = tre[i];
        zim[i] = tim[i];
    }
    rc = lcq_power_solve(&he, weights, tre, tim, 1, zre, zim);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    memcpy(new_dirs, field->directions, nf * sizeof(geomlib_vec3));
    /* Branch reference: rim faces -> rim direction, collar band faces ->
     * ring direction, others -> current. */
    memcpy(ref_dirs, field->directions, nf * sizeof(geomlib_vec3));
    for (i = 0; i < nf; ++i) {
        if (is_rim[i] && geomlib_vec3_length(rim_vec[i]) >= LCQ_EPS)
            ref_dirs[i] = rim_vec[i];
        else if (collar && collar->band_count > 0 && collar->band[i] &&
                 he.valid[i])
            ref_dirs[i] = geomlib_vec3_add(
                geomlib_vec3_mul(he.e1[i], (float)cos(collar->direction[i])),
                geomlib_vec3_mul(he.e2[i], (float)sin(collar->direction[i])));
    }
    lcq_dirs_from_z(&he, zre, zim, ref_dirs, new_dirs);
    memcpy(field->directions, new_dirs, nf * sizeof(geomlib_vec3));
    rc = GEOMLIB_MESH_SUCCESS;
done:
    if (tree) geomlib_kdtree_free(tree);
    free(rim_pts);
    free(is_rim);
    free(rim_re);
    free(rim_im);
    free(weights);
    free(theta0);
    free(tre);
    free(tim);
    free(zre);
    free(zim);
    free(centroid);
    free(new_dirs);
    free(rim_vec);
    free(ref_dirs);
    lcq_halfedges_free(&he);
    return rc;
}

void geomlib_lcq_matching_free(geomlib_lcq_matching *m)
{
    if (!m) return;
    free(m->matching);
    free(m->index);
    memset(m, 0, sizeof(*m));
}

static int lcq_index_core(const geomlib_trimesh *mesh, const lcq_halfedges *he,
                          const double *theta, const int32_t *matching,
                          int32_t *index);

int geomlib_lcq_field_index(const geomlib_trimesh *mesh,
                            const geomlib_face_field *field,
                            const int32_t *matching, int32_t **index_out)
{
    lcq_halfedges he;
    double *theta = NULL;
    int32_t *index = NULL;
    size_t nf, i;
    int rc;

    if (!index_out) return GEOMLIB_MESH_ERROR_INVALID;
    *index_out = NULL;
    rc = lcq_validate_face_field_mesh(mesh, field);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (!matching) return GEOMLIB_MESH_ERROR_INVALID;
    nf = mesh->triangle_count;
    if (nf == 0) return GEOMLIB_MESH_SUCCESS;
    for (i = 0; i < 3 * nf; ++i)
        if (matching[i] > 1000000 || matching[i] < -1000000)
            return GEOMLIB_MESH_ERROR_INVALID;
    memset(&he, 0, sizeof(he));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    theta = (double *)malloc(nf * sizeof(double));
    index = (int32_t *)calloc(mesh->vertex_count, sizeof(int32_t));
    if (!theta || !index) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < nf; ++i) {
        int ok = 0;
        theta[i] = he.valid[i] ? lcq_dir_angle(&he, i, field->directions[i], &ok)
                               : 0.0;
    }
    rc = lcq_index_core(mesh, &he, theta, matching, index);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        *index_out = index;
        index = NULL;
    }
done:
    free(theta);
    free(index);
    lcq_halfedges_free(&he);
    return rc;
}

typedef struct {
    int32_t *parent;
} lcq_ufi;

static int32_t lcq_ufi_find(int32_t *p, int32_t x)
{
    while (p[x] != x) {
        p[x] = p[p[x]];
        x = p[x];
    }
    return x;
}

int geomlib_lcq_move_index(const geomlib_trimesh *mesh, int32_t *matching,
                           int32_t *delta, geomlib_lcq_index_move **moves_out,
                           size_t *move_count_out)
{
    lcq_halfedges he;
    size_t nv, i, e;
    int64_t dsum = 0;
    size_t *deg = NULL, *off = NULL, *fill = NULL;
    uint32_t *adj = NULL;
    int32_t *adjh = NULL;
    int32_t *uf = NULL;
    double *dist = NULL;
    int32_t *prev = NULL, *prevh = NULL;
    unsigned char *vis = NULL;
    geomlib_lcq_index_move *moves = NULL;
    size_t nmoves = 0, capmoves = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (moves_out) *moves_out = NULL;
    if (move_count_out) *move_count_out = 0;
    if (!mesh || !mesh->vertices || !mesh->indices || !matching || !delta)
        return GEOMLIB_MESH_ERROR_INVALID;
    nv = mesh->vertex_count;
    for (i = 0; i < 3 * mesh->triangle_count; ++i)
        if ((size_t)mesh->indices[i] >= nv) return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < nv; ++i) dsum += delta[i];
    if (dsum != 0) return GEOMLIB_MESH_ERROR_INVALID;
    memset(&he, 0, sizeof(he));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    rc = GEOMLIB_MESH_ERROR_MEMORY;

    deg = (size_t *)calloc(nv + 1, sizeof(size_t));
    off = (size_t *)calloc(nv + 2, sizeof(size_t));
    adj = (uint32_t *)malloc((2 * he.ne + 1) * sizeof(uint32_t));
    adjh = (int32_t *)malloc((2 * he.ne + 1) * sizeof(int32_t));
    uf = (int32_t *)malloc(nv * sizeof(int32_t));
    dist = (double *)malloc(nv * sizeof(double));
    prev = (int32_t *)malloc(nv * sizeof(int32_t));
    prevh = (int32_t *)malloc(nv * sizeof(int32_t));
    vis = (unsigned char *)malloc(nv);
    fill = (size_t *)calloc(nv + 1, sizeof(size_t));
    if (!deg || !off || !adj || !adjh || !uf || !dist || !prev || !prevh ||
        !vis || !fill)
        goto done;
    for (e = 0; e < he.ne; ++e) {
        deg[he.etail[e]]++;
        deg[he.ehead[e]]++;
    }
    for (i = 0; i < nv; ++i) off[i + 1] = off[i] + deg[i];
    for (e = 0; e < he.ne; ++e) {
        uint32_t u = he.etail[e], v = he.ehead[e];
        int32_t hu = -1, hv = -1;
        size_t k;
        for (k = 0; k < 3; ++k) {
            uint32_t fa = he.ea[e];
            if (mesh->indices[3 * (size_t)fa + k] == u &&
                mesh->indices[3 * (size_t)fa + (k + 1) % 3] == v) {
                hu = (int32_t)(3 * (size_t)fa + k);
                break;
            }
        }
        if (hu < 0) continue;
        hv = he.opp[hu];
        adj[off[u] + fill[u]] = v;
        adjh[off[u] + fill[u]] = hu;
        ++fill[u];
        adj[off[v] + fill[v]] = u;
        adjh[off[v] + fill[v]] = hv;
        ++fill[v];
    }
    for (i = 0; i < nv; ++i) uf[i] = (int32_t)i;
    for (i = 0; i < nv; ++i) {
        size_t j;
        for (j = off[i]; j < off[i + 1]; ++j) {
            int32_t a = lcq_ufi_find(uf, (int32_t)i);
            int32_t b = lcq_ufi_find(uf, (int32_t)adj[j]);
            if (a != b) uf[a] = b;
        }
    }
    /* Per component the surplus must balance, else no pairing exists. */
    {
        int64_t *comp = (int64_t *)calloc(nv, sizeof(int64_t));
        if (!comp) goto done;
        for (i = 0; i < nv; ++i) comp[lcq_ufi_find(uf, (int32_t)i)] += delta[i];
        for (i = 0; i < nv; ++i)
            if (comp[i] != 0) {
                free(comp);
                rc = GEOMLIB_MESH_ERROR_INVALID;
                goto done;
            }
        free(comp);
    }
    for (;;) {
        size_t a = nv, b = nv, p;
        int32_t amt;
        for (i = 0; i < nv; ++i)
            if (delta[i] > 0) { a = i; break; }
        if (a == nv) break;
        for (i = 0; i < nv; ++i)
            if (i != a && delta[i] < 0 &&
                lcq_ufi_find(uf, (int32_t)i) == lcq_ufi_find(uf, (int32_t)a)) {
                b = i;
                break;
            }
        if (b == nv) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        /* Dijkstra (O(V^2)) over interior edges from a. */
        for (i = 0; i < nv; ++i) {
            dist[i] = 1e300;
            vis[i] = 0;
            prev[i] = -1;
            prevh[i] = -1;
        }
        dist[a] = 0.0;
        for (;;) {
            size_t u = nv;
            double best = 1e300;
            for (i = 0; i < nv; ++i)
                if (!vis[i] && dist[i] < best) { best = dist[i]; u = i; }
            if (u == nv) break;
            vis[u] = 1;
            if (u == b) break;
            for (p = off[u]; p < off[u + 1]; ++p) {
                size_t w = adj[p];
                float el = geomlib_vec3_length(geomlib_vec3_sub(
                    mesh->vertices[w], mesh->vertices[u]));
                if (dist[u] + (double)el < dist[w]) {
                    dist[w] = dist[u] + (double)el;
                    prev[w] = (int32_t)u;
                    prevh[w] = adjh[p];
                }
            }
        }
        if (!vis[b]) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        amt = delta[a] < -delta[b] ? delta[a] : -delta[b];
        {
            size_t edges = 0;
            int32_t v = (int32_t)b;
            while (v != (int32_t)a) {
                int32_t h = prevh[v];
                if (h < 0 || he.opp[h] < 0) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
                matching[h] += amt;
                matching[he.opp[h]] -= amt;
                v = prev[v];
                ++edges;
            }
            if (nmoves == capmoves) {
                size_t nc = capmoves ? capmoves * 2 : 16;
                geomlib_lcq_index_move *nm = (geomlib_lcq_index_move *)realloc(
                    moves, nc * sizeof(geomlib_lcq_index_move));
                if (!nm) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                moves = nm;
                capmoves = nc;
            }
            moves[nmoves].from = (uint32_t)a;
            moves[nmoves].to = (uint32_t)b;
            moves[nmoves].quarters = amt;
            moves[nmoves].edges = edges;
            ++nmoves;
        }
        delta[a] -= amt;
        delta[b] += amt;
    }
    if (moves_out) {
        *moves_out = moves;
        moves = NULL;
    }
    if (move_count_out) *move_count_out = nmoves;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(deg);
    free(off);
    free(fill);
    free(adj);
    free(adjh);
    free(uf);
    free(dist);
    free(prev);
    free(prevh);
    free(vis);
    free(moves);
    lcq_halfedges_free(&he);
    return rc;
}

/* Vertex index (quarter turns) for an existing matching; boundary 0. */
static int lcq_index_core(const geomlib_trimesh *mesh, const lcq_halfedges *he,
                          const double *theta, const int32_t *matching,
                          int32_t *index)
{
    const double half_pi = 1.5707963267948966;
    size_t nf = mesh->triangle_count, nv = mesh->vertex_count, i, k, e;
    double *residual = (double *)calloc(3 * nf, sizeof(double));
    double *total = (double *)calloc(nv, sizeof(double));
    double *defect = (double *)malloc(nv * sizeof(double));
    unsigned char *on_rim = (unsigned char *)calloc(nv, sizeof(unsigned char));
    if (!residual || !total || !defect || !on_rim) {
        free(residual);
        free(total);
        free(defect);
        free(on_rim);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (e = 0; e < he->ne; ++e) {
        uint32_t fa = he->ea[e], fb = he->eb[e];
        for (k = 0; k < 3; ++k) {
            int32_t opp;
            if (mesh->indices[3 * (size_t)fa + k] != he->etail[e] ||
                mesh->indices[3 * (size_t)fa + (k + 1) % 3] != he->ehead[e])
                continue;
            opp = he->opp[3 * (size_t)fa + k];
            if (opp < 0) break;
            residual[3 * fa + k] =
                theta[fa] - theta[fb] - he->kappa[e] -
                half_pi * (double)matching[3 * fa + k];
            residual[opp] = theta[fb] - theta[fa] + he->kappa[e] -
                            half_pi * (double)matching[opp];
            break;
        }
    }
    for (i = 0; i < 3 * nf; ++i) total[mesh->indices[i]] += residual[i];
    for (i = 0; i < nv; ++i) defect[i] = 2.0 * acos(-1.0);
    for (i = 0; i < nf; ++i) {
        const uint32_t *idx = &mesh->indices[3 * i];
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 p = mesh->vertices[idx[k]];
            geomlib_vec3 a = geomlib_vec3_sub(mesh->vertices[idx[(k + 1) % 3]], p);
            geomlib_vec3 b = geomlib_vec3_sub(mesh->vertices[idx[(k + 2) % 3]], p);
            double ang = atan2((double)geomlib_vec3_length(geomlib_vec3_cross(a, b)),
                               (double)geomlib_vec3_dot(a, b));
            defect[idx[k]] -= ang;
        }
    }
    for (i = 0; i < 3 * nf; ++i) {
        size_t j = (i % 3 + 1) % 3;
        if (he->opp[i] < 0) {
            on_rim[mesh->indices[3 * (i / 3) + (i % 3)]] = 1;
            on_rim[mesh->indices[3 * (i / 3) + j]] = 1;
        }
    }
    for (i = 0; i < nv; ++i)
        index[i] = on_rim[i] ? 0
                             : (int32_t)llround((total[i] + defect[i]) / half_pi);
    free(residual);
    free(total);
    free(defect);
    free(on_rim);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_lcq_field_matching(const geomlib_trimesh *mesh,
                               const geomlib_face_field *field,
                               geomlib_lcq_matching *out)
{
    const double half_pi = 1.5707963267948966;
    lcq_halfedges he;
    geomlib_lcq_matching res;
    double *theta = NULL;
    size_t nf, nv, i, k, e;
    int rc;

    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    geomlib_lcq_matching_free(out);
    rc = lcq_validate_face_field_mesh(mesh, field);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    nf = mesh->triangle_count;
    nv = mesh->vertex_count;
    if (nf == 0) return GEOMLIB_MESH_SUCCESS;
    memset(&he, 0, sizeof(he));
    memset(&res, 0, sizeof(res));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    res.face_count = nf;
    res.vertex_count = nv;
    res.matching = (int32_t *)calloc(3 * nf, sizeof(int32_t));
    res.index = (int32_t *)calloc(nv, sizeof(int32_t));
    theta = (double *)malloc(nf * sizeof(double));
    if (!res.matching || !res.index || !theta) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < nf; ++i) {
        int ok = 0;
        theta[i] = he.valid[i] ? lcq_dir_angle(&he, i, field->directions[i], &ok)
                               : 0.0;
    }
    /* Matching: one decision per canonical edge, mirrored to the twin. */
    for (e = 0; e < he.ne; ++e) {
        uint32_t fa = he.ea[e], fb = he.eb[e];
        int64_t ha = -1, hb = -1;
        int32_t q;
        for (k = 0; k < 3; ++k) {
            int32_t opp;
            if (mesh->indices[3 * (size_t)fa + k] != he.etail[e] ||
                mesh->indices[3 * (size_t)fa + (k + 1) % 3] != he.ehead[e])
                continue;
            ha = (int64_t)(3 * fa + k);
            opp = he.opp[3 * (size_t)fa + k];
            if (opp >= 0) hb = (int64_t)opp;
            break;
        }
        if (ha < 0 || hb < 0) continue;
        q = (int32_t)llround((theta[fa] - theta[fb] - he.kappa[e]) / half_pi);
        if (ha < hb) {
            res.matching[ha] = q;
            res.matching[hb] = -q;
        } else {
            res.matching[hb] = -q;
            res.matching[ha] = q;
        }
    }
    rc = lcq_index_core(mesh, &he, theta, res.matching, res.index);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    *out = res;
    memset(&res, 0, sizeof(res));
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(theta);
    geomlib_lcq_matching_free(&res);
    lcq_halfedges_free(&he);
    return rc;
}

int geomlib_face_field_align_boundary(const geomlib_trimesh *mesh,
                                      geomlib_face_field *field,
                                      const geomlib_lcq_boundary_options *opts)
{
    return lcq_align_impl(mesh, field, opts, NULL, 0.0);
}

int geomlib_face_field_align_boundary_collars(
    const geomlib_trimesh *mesh, geomlib_face_field *field,
    const geomlib_lcq_boundary_options *opts,
    const geomlib_lcq_collar *collar, double collar_weight)
{
    if (!collar) return lcq_align_impl(mesh, field, opts, NULL, 0.0);
    if (!mesh || collar->face_count != mesh->triangle_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (collar->band_count > 0 &&
        (!collar->band || !collar->margin || !collar->direction))
        return GEOMLIB_MESH_ERROR_INVALID;
    return lcq_align_impl(mesh, field, opts, collar, collar_weight);
}

void geomlib_lcq_collar_free(geomlib_lcq_collar *c)
{
    if (!c) return;
    free(c->band);
    free(c->margin);
    free(c->direction);
    memset(c, 0, sizeof(*c));
}

int geomlib_lcq_collar_build(const geomlib_trimesh *mesh,
                             const geomlib_lcq_collar_source *sources,
                             size_t source_count,
                             const float *local_edge_length,
                             double collar_smoothing,
                             geomlib_lcq_collar *out)
{
    lcq_halfedges he;
    geomlib_lcq_collar res;
    size_t nf, i, s;
    double *best = NULL, *width = NULL;
    geomlib_vec3 *grad = NULL;
    float *local = NULL;
    float mean_edge;
    int rc;
    size_t usable = 0;

    if (!mesh || !sources || source_count == 0 || !out ||
        !mesh->vertices || !mesh->indices || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (!(collar_smoothing > 0.0)) return GEOMLIB_MESH_ERROR_INVALID;
    nf = mesh->triangle_count;
    for (i = 0; i < 3 * nf; ++i)
        if ((size_t)mesh->indices[i] >= mesh->vertex_count)
            return GEOMLIB_MESH_ERROR_INVALID;
    for (s = 0; s < source_count; ++s) {
        size_t k;
        if (sources[s].vertex_count == 0 || !sources[s].vertices)
            return GEOMLIB_MESH_ERROR_INVALID;
        for (k = 0; k < sources[s].vertex_count; ++k)
            if ((size_t)sources[s].vertices[k] >= mesh->vertex_count)
                return GEOMLIB_MESH_ERROR_INVALID;
        if (sources[s].levels > 0) ++usable;
    }
    geomlib_lcq_collar_free(out);
    if (usable == 0) return GEOMLIB_MESH_SUCCESS;

    memset(&he, 0, sizeof(he));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memset(&res, 0, sizeof(res));
    res.face_count = nf;
    res.band = (uint8_t *)calloc(nf, sizeof(uint8_t));
    res.margin = (uint8_t *)calloc(nf, sizeof(uint8_t));
    res.direction = (double *)calloc(nf, sizeof(double));
    best = (double *)malloc(nf * sizeof(double));
    width = (double *)malloc(nf * sizeof(double));
    grad = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    local = (float *)malloc(mesh->vertex_count * sizeof(float));
    if (!res.band || !res.margin || !res.direction || !best || !width ||
        !grad || !local) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    mean_edge = geomlib_compute_mean_edge_length_for_geodesic(mesh);
    /* Local edge length per vertex (mean incident edge), or the caller's. */
    if (local_edge_length) {
        memcpy(local, local_edge_length, mesh->vertex_count * sizeof(float));
    } else {
        float *total = (float *)calloc(mesh->vertex_count, sizeof(float));
        uint32_t *count = (uint32_t *)calloc(mesh->vertex_count, sizeof(uint32_t));
        if (!total || !count) {
            free(total);
            free(count);
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        for (i = 0; i < 3 * nf; ++i) {
            uint32_t a = mesh->indices[i];
            uint32_t b = mesh->indices[3 * (i / 3) + (i % 3 + 1) % 3];
            float len = geomlib_vec3_length(
                geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]));
            total[a] += len;
            count[a] += 1;
        }
        for (i = 0; i < mesh->vertex_count; ++i)
            local[i] = count[i] ? total[i] / (float)count[i] : mean_edge;
        free(total);
        free(count);
    }
    for (i = 0; i < nf; ++i) {
        best[i] = 1e300;
        width[i] = 1.0;
        grad[i] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    }
    for (s = 0; s < source_count; ++s) {
        geomlib_geodesic_distances dist = geomlib_geodesic_create(mesh->vertex_count);
        float tstep = (float)((double)collar_smoothing * (double)mean_edge *
                              (double)mean_edge);
        if (sources[s].levels <= 0) continue;
        if (dist.distances == NULL) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        rc = geomlib_compute_geodesic_heat(mesh, sources[s].vertices,
                                           sources[s].vertex_count, tstep,
                                           &dist);
        if (rc != 0) {
            geomlib_geodesic_free(&dist);
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto done;
        }
        for (i = 0; i < nf; ++i) {
            const uint32_t *idx = &mesh->indices[3 * i];
            double dmean = ((double)dist.distances[idx[0]] +
                            (double)dist.distances[idx[1]] +
                            (double)dist.distances[idx[2]]) / 3.0;
            double reach = ((double)local[idx[0]] + (double)local[idx[1]] +
                            (double)local[idx[2]]) / 3.0;
            double level;
            if (reach < 1e-9) reach = 1e-9;
            level = dmean / ((double)sources[s].levels * reach);
            if (level < best[i]) {
                geomlib_vec3 p0 = mesh->vertices[idx[0]];
                geomlib_vec3 p1 = mesh->vertices[idx[1]];
                geomlib_vec3 p2 = mesh->vertices[idx[2]];
                geomlib_vec3 g = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
                int k;
                best[i] = level;
                width[i] = (double)sources[s].levels;
                for (k = 0; k < 3; ++k) {
                    uint32_t vi = idx[k];
                    geomlib_vec3 ea = geomlib_vec3_sub(
                        mesh->vertices[idx[(k + 1) % 3]],
                        mesh->vertices[idx[(k + 2) % 3]]);
                    g = geomlib_vec3_add(
                        g, geomlib_vec3_mul(geomlib_vec3_cross(he.nrm[i], ea),
                                            (double)dist.distances[vi]));
                }
                /* |cross(p1-p0, p2-p0)| = twice the area. */
                {
                    double twice_area = (double)geomlib_vec3_length(
                        geomlib_vec3_cross(geomlib_vec3_sub(p1, p0),
                                           geomlib_vec3_sub(p2, p0)));
                    if (twice_area > 1e-12)
                        grad[i] = geomlib_vec3_div(g, (float)twice_area);
                    else
                        grad[i] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
                }
            }
        }
        geomlib_geodesic_free(&dist);
    }
    for (i = 0; i < nf; ++i) {
        float glen;
        if (!he.valid[i]) continue;
        glen = geomlib_vec3_length(grad[i]);
        if (best[i] < 1.0 && best[i] >= 0.0 && glen > 0.5f) {
            geomlib_vec3 along = geomlib_vec3_cross(he.nrm[i], grad[i]);
            res.band[i] = 1;
            ++res.band_count;
            res.direction[i] = atan2((double)geomlib_vec3_dot(along, he.e2[i]),
                                     (double)geomlib_vec3_dot(along, he.e1[i]));
        }
        if ((best[i] >= 1.0 && best[i] < 1.0 + 3.0 / (width[i] > 0.0 ? width[i] : 1.0))) {
            res.margin[i] = 1;
            ++res.margin_count;
        }
    }
    *out = res;
    memset(&res, 0, sizeof(res));
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(best);
    free(width);
    free(grad);
    free(local);
    geomlib_lcq_collar_free(&res);
    lcq_halfedges_free(&he);
    return rc;
}

int geomlib_face_field_curvature(const geomlib_trimesh *mesh,
                                 geomlib_face_field *out, int iterations,
                                 double held_weight)
{
    lcq_halfedges he;
    double *vtensor = NULL;   /* [V][6] symmetric, xx xy xz yy yz zz */
    double *ftensor = NULL;   /* [F][9] row-major */
    double *certainty = NULL, *weights = NULL;
    double *tre = NULL, *tim = NULL, *zre = NULL, *zim = NULL;
    double *rim_re = NULL, *rim_im = NULL;
    unsigned char *is_rim = NULL;
    geomlib_vec3 *centroid = NULL, *principal = NULL, *new_dirs = NULL;
    size_t nf, i, e;
    double cert_max = 0.0;
    int rc;

    if (!out || iterations < 1 || !(held_weight > 0.0))
        return GEOMLIB_MESH_ERROR_INVALID;
    {
        geomlib_face_field dummy;
        memset(&dummy, 0, sizeof(dummy));
        dummy.directions = (geomlib_vec3 *)1; /* non-NULL sentinel */
        dummy.face_count = mesh ? mesh->triangle_count : 0;
        rc = lcq_validate_face_field_mesh(mesh, &dummy);
        if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    }
    nf = mesh->triangle_count;
    if (nf == 0) {
        geomlib_face_field empty = geomlib_face_field_create(0);
        geomlib_face_field_free(out);
        *out = empty;
        return GEOMLIB_MESH_SUCCESS;
    }
    memset(&he, 0, sizeof(he));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    vtensor = (double *)calloc(mesh->vertex_count * 6, sizeof(double));
    ftensor = (double *)malloc(nf * 9 * sizeof(double));
    certainty = (double *)calloc(nf, sizeof(double));
    weights = (double *)malloc(nf * sizeof(double));
    tre = (double *)malloc(nf * sizeof(double));
    tim = (double *)malloc(nf * sizeof(double));
    zre = (double *)malloc(nf * sizeof(double));
    zim = (double *)malloc(nf * sizeof(double));
    rim_re = (double *)calloc(nf, sizeof(double));
    rim_im = (double *)calloc(nf, sizeof(double));
    is_rim = (unsigned char *)calloc(nf, sizeof(unsigned char));
    centroid = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    principal = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    new_dirs = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    if (!vtensor || !ftensor || !certainty || !weights || !tre || !tim ||
        !zre || !zim || !rim_re || !rim_im || !is_rim || !centroid ||
        !principal || !new_dirs) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }

    /* Vertex dihedral tensors over canonical interior edges. */
    for (e = 0; e < he.ne; ++e) {
        uint32_t fa = he.ea[e], fb = he.eb[e];
        uint32_t u = he.etail[e], v = he.ehead[e];
        geomlib_vec3 ev = geomlib_vec3_sub(mesh->vertices[v], mesh->vertices[u]);
        float elen = geomlib_vec3_length(ev);
        geomlib_vec3 eh;
        double beta, wgt;
        double *su, *sv;
        if (elen < LCQ_EPS || !he.valid[fa] || !he.valid[fb]) continue;
        eh = geomlib_vec3_div(ev, elen);
        beta = atan2((double)geomlib_vec3_dot(
                         geomlib_vec3_cross(he.nrm[fa], he.nrm[fb]), eh),
                     (double)geomlib_vec3_dot(he.nrm[fa], he.nrm[fb]));
        wgt = (double)elen * beta;
        su = &vtensor[6 * (size_t)u];
        sv = &vtensor[6 * (size_t)v];
        su[0] += wgt * eh.x * eh.x; su[1] += wgt * eh.x * eh.y;
        su[2] += wgt * eh.x * eh.z; su[3] += wgt * eh.y * eh.y;
        su[4] += wgt * eh.y * eh.z; su[5] += wgt * eh.z * eh.z;
        sv[0] += wgt * eh.x * eh.x; sv[1] += wgt * eh.x * eh.y;
        sv[2] += wgt * eh.x * eh.z; sv[3] += wgt * eh.y * eh.y;
        sv[4] += wgt * eh.y * eh.z; sv[5] += wgt * eh.z * eh.z;
    }

    lcq_rim_targets(mesh, &he, is_rim, rim_re, rim_im, centroid, NULL);

    for (i = 0; i < nf; ++i) {
        double *S = &ftensor[9 * i];
        double evals[3], evecs[9];
        double trace, reg;
        int j, best = 0;
        double top1, top2, ang;
        for (j = 0; j < 9; ++j) S[j] = 0.0;
        for (j = 0; j < 3; ++j) {
            const double *sv = &vtensor[6 * (size_t)mesh->indices[3 * i + j]];
            S[0] += sv[0]; S[1] += sv[1]; S[2] += sv[2];
            S[3] += sv[1]; S[4] += sv[3]; S[5] += sv[4];
            S[6] += sv[2]; S[7] += sv[4]; S[8] += sv[5];
        }
        trace = S[0] + S[4] + S[8];
        reg = (trace == 0.0 ? 1e-6 : 1e-6 * fabs(trace));
        S[0] += reg; S[4] += reg; S[8] += reg;
        principal[i] = geomlib_vec3_create(0.0f, 0.0f, 0.0f);
        if (!he.valid[i]) {
            certainty[i] = 0.0;
            weights[i] = 0.0;
            tre[i] = 1.0;
            tim[i] = 0.0;
            zre[i] = 1.0;
            zim[i] = 0.0;
            continue;
        }
        if (geomlib_eigen_sym_dense(S, 3, evals, evecs) !=
            GEOMLIB_SPARSE_SUCCESS) {
            certainty[i] = 0.0;
            weights[i] = 0.0;
            tre[i] = 1.0;
            tim[i] = 0.0;
            zre[i] = 1.0;
            zim[i] = 0.0;
            continue;
        }
        if (fabs(evals[1]) > fabs(evals[best])) best = 1;
        if (fabs(evals[2]) > fabs(evals[best])) best = 2;
        top1 = fabs(evals[best]);
        top2 = 0.0;
        for (j = 0; j < 3; ++j)
            if (j != best && fabs(evals[j]) > top2) top2 = fabs(evals[j]);
        certainty[i] = top1 - top2;
        if (certainty[i] > cert_max) cert_max = certainty[i];
        principal[i] = geomlib_vec3_create((float)evecs[3 * best],
                                           (float)evecs[3 * best + 1],
                                           (float)evecs[3 * best + 2]);
        ang = 0.0;
        {
            geomlib_vec3 p = lcq_project_tangent(principal[i], he.nrm[i]);
            if (geomlib_vec3_length(p) >= LCQ_EPS)
                ang = atan2((double)geomlib_vec3_dot(p, he.e2[i]),
                            (double)geomlib_vec3_dot(p, he.e1[i]));
        }
        tre[i] = cos(4.0 * ang);
        tim[i] = sin(4.0 * ang);
        zre[i] = tre[i];
        zim[i] = tim[i];
        weights[i] = 0.0; /* filled after certainty normalization */
    }
    if (cert_max < 1e-300) cert_max = 1.0;
    for (i = 0; i < nf; ++i) {
        double c01 = certainty[i] / cert_max;
        certainty[i] = c01;
        weights[i] = he.valid[i] ? c01 * c01 : 0.0;
        if (is_rim[i]) {
            weights[i] = held_weight;
            if (hypot(rim_re[i], rim_im[i]) > 1e-12) {
                double ang = atan2(rim_im[i], rim_re[i]) / 4.0;
                tre[i] = cos(4.0 * ang);
                tim[i] = sin(4.0 * ang);
                zre[i] = tre[i];
                zim[i] = tim[i];
            }
        }
    }

    rc = lcq_power_solve(&he, weights, tre, tim, iterations, zre, zim);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < nf; ++i) {
        geomlib_vec3 p = lcq_project_tangent(principal[i], he.nrm[i]);
        float pl = geomlib_vec3_length(p);
        new_dirs[i] = pl >= LCQ_EPS ? geomlib_vec3_div(p, pl)
                                    : geomlib_vec3_create(0.0f, 0.0f, 0.0f);
    }
    lcq_dirs_from_z(&he, zre, zim, new_dirs, new_dirs);
    {
        geomlib_face_field result = geomlib_face_field_create(nf);
        if (nf != 0 && !result.directions) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        memcpy(result.directions, new_dirs, nf * sizeof(geomlib_vec3));
        for (i = 0; i < nf; ++i) {
            double c = certainty[i];
            if (c < 0.0) c = 0.0;
            if (c > 1.0) c = 1.0;
            result.confidence[i] = (float)c;
        }
        geomlib_face_field_free(out);
        *out = result;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(vtensor);
    free(ftensor);
    free(certainty);
    free(weights);
    free(tre);
    free(tim);
    free(zre);
    free(zim);
    free(rim_re);
    free(rim_im);
    free(is_rim);
    free(centroid);
    free(principal);
    free(new_dirs);
    lcq_halfedges_free(&he);
    return rc;
}

static int lcq_cmp_float(const void *pa, const void *pb)
{
    float a = *(const float *)pa, b = *(const float *)pb;
    if (a < b) return -1;
    if (a > b) return 1;
    return 0;
}

int geomlib_face_field_blend_curvature(const geomlib_trimesh *mesh,
                                       geomlib_face_field *field, float share,
                                       int iterations, uint8_t *taken_out,
                                       size_t *taken_count)
{
    float *sorted = NULL;
    geomlib_face_field curv;
    double qpos, frac, q;
    size_t lo, nf, i, taken = 0;
    int rc;

    if (!mesh || !field || !field->directions || !field->confidence)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (!(share >= 0.0f && share <= 1.0f) || iterations < 1)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = lcq_validate_face_field_mesh(mesh, field);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    nf = field->face_count;
    if (taken_out && nf > 0) memset(taken_out, 0, nf * sizeof(uint8_t));
    if (taken_count) *taken_count = 0;
    if (share == 0.0f || nf == 0) return GEOMLIB_MESH_SUCCESS;

    sorted = (float *)malloc(nf * sizeof(float));
    if (!sorted) return GEOMLIB_MESH_ERROR_MEMORY;
    memcpy(sorted, field->confidence, nf * sizeof(float));
    qsort(sorted, nf, sizeof(float), lcq_cmp_float);
    if (nf == 1) {
        q = sorted[0];
    } else {
        qpos = (double)share * (double)(nf - 1);
        lo = (size_t)floor(qpos);
        frac = qpos - (double)lo;
        if (lo + 1 >= nf) {
            q = sorted[nf - 1];
        } else {
            q = (double)sorted[lo] * (1.0 - frac) + (double)sorted[lo + 1] * frac;
        }
    }
    free(sorted);

    memset(&curv, 0, sizeof(curv));
    rc = geomlib_face_field_curvature(mesh, &curv, iterations, 1e6);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < nf; ++i) {
        if ((double)field->confidence[i] <= q) {
            field->directions[i] = curv.directions[i];
            if (taken_out) taken_out[i] = 1;
            ++taken;
        }
    }
    if (taken_count) *taken_count = taken;
    geomlib_face_field_free(&curv);
    return GEOMLIB_MESH_SUCCESS;
}

/* ==========================================================================
 * Rim clearance (LCQ repair stage)
 *
 * Singular vertices closer than `clearance` h to a rim are moved to a band
 * vertex `target`..`target+0.5 h` from the rim: the index travels along the
 * matching (geomlib_lcq_move_index), the angles are refitted by one sparse
 * solve with the matching held and free faces near the edit (the upstream
 * `_prescribe`/`refit_angles`), and the move is accepted only when the
 * recomputed index set is exactly the intended one.
 *
 * Note on delta: geomlib_lcq_move_index follows the upstream matching edit
 * (matching[h] += step along the path), under which a vertex's index changes
 * by -delta[v]. To move one quarter turn from `cone` to `target` we therefore
 * pass delta[cone] = +1, delta[target] = -1.
 * ======================================================================== */

typedef struct {
    double d;
    uint32_t v;
} lcq_cand;

static int lcq_cmp_cand(const void *pa, const void *pb)
{
    const lcq_cand *a = (const lcq_cand *)pa;
    const lcq_cand *b = (const lcq_cand *)pb;
    if (a->d < b->d) return -1;
    if (a->d > b->d) return 1;
    if (a->v < b->v) return -1;
    if (a->v > b->v) return 1;
    return 0;
}

/*
 * Angles for a fixed matching, pulled toward theta0 with per-face weights:
 *   min sum_edges (theta_f - theta_g - kappa - pi/2 m)^2
 *       + sum_f w_f (theta_f - theta0_f)^2
 * assembled as the normal equations and solved by Jacobi PCG.
 */
static int lcq_refit_angles(const geomlib_trimesh *mesh,
                            const lcq_halfedges *he, const double *theta0,
                            const int32_t *matching, const double *weights,
                            double *theta_out)
{
    const double half_pi = 1.5707963267948966;
    size_t nf = he->nf, ne = he->ne, e, i, ntr = 0;
    size_t cap = 4 * ne + nf + 1;
    uint32_t *rows = NULL, *cols = NULL;
    double *vals = NULL, *b = NULL, *x = NULL;
    geomlib_spmat mat;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    memset(&mat, 0, sizeof(mat));
    rows = (uint32_t *)malloc(cap * sizeof(uint32_t));
    cols = (uint32_t *)malloc(cap * sizeof(uint32_t));
    vals = (double *)malloc(cap * sizeof(double));
    b = (double *)calloc(nf, sizeof(double));
    x = (double *)malloc(nf * sizeof(double));
    if (!rows || !cols || !vals || !b || !x) goto done;
    memcpy(x, theta0, nf * sizeof(double));

    for (e = 0; e < ne; ++e) {
        uint32_t fa = he->ea[e], fb = he->eb[e];
        size_t k;
        int64_t ha = -1;
        double target;
        for (k = 0; k < 3; ++k) {
            if (mesh->indices[3 * (size_t)fa + k] == he->etail[e] &&
                mesh->indices[3 * (size_t)fa + (k + 1) % 3] == he->ehead[e]) {
                ha = (int64_t)(3 * (size_t)fa + k);
                break;
            }
        }
        if (ha < 0) continue;
        target = he->kappa[e] + half_pi * (double)matching[ha];
        /* A row [ +1 at fa, -1 at fb ]; accumulate A^T A and A^T target. */
        rows[ntr] = fa; cols[ntr] = fa; vals[ntr++] = 1.0;
        rows[ntr] = fb; cols[ntr] = fb; vals[ntr++] = 1.0;
        rows[ntr] = fa; cols[ntr] = fb; vals[ntr++] = -1.0;
        rows[ntr] = fb; cols[ntr] = fa; vals[ntr++] = -1.0;
        b[fa] += target;
        b[fb] -= target;
    }
    for (i = 0; i < nf; ++i) {
        double w = weights[i] > 0.0 ? weights[i] : 1e-12;
        rows[ntr] = (uint32_t)i; cols[ntr] = (uint32_t)i; vals[ntr++] = w;
        b[i] += w * theta0[i];
    }
    if (geomlib_spmat_from_triplets(rows, cols, vals, ntr, nf, nf, &mat) !=
        GEOMLIB_SPARSE_SUCCESS) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    {
        geomlib_sparse_solve_params params = geomlib_sparse_solve_params_default();
        int src;
        params.tolerance = 1e-8;
        params.max_iterations = (int)(200 + 20 * (nf > 100000 ? 100000 : nf));
        params.use_jacobi = true;
        src = geomlib_solve_cg_sparse(&mat, b, x, &params);
        if (src == GEOMLIB_SPARSE_ERROR_MEMORY) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        if (src != GEOMLIB_SPARSE_SUCCESS) {
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto done;
        }
    }
    memcpy(theta_out, x, nf * sizeof(double));
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(rows);
    free(cols);
    free(vals);
    free(b);
    free(x);
    if (mat.rowptr) geomlib_spmat_free(&mat);
    return rc;
}

/*
 * Try moving `cone`'s whole index charge to `target`. On success the field
 * directions and *mt (matching/index) are updated and *accepted is set; on a
 * rejected candidate nothing is modified. Returns an error code (a rejection
 * is GEOMLIB_MESH_SUCCESS with *accepted == 0).
 */
static int lcq_clear_attempt(const geomlib_trimesh *mesh,
                             const lcq_halfedges *he,
                             geomlib_face_field *field,
                             geomlib_lcq_matching *mt, size_t cone,
                             size_t target, double h, int *accepted)
{
    size_t nf = he->nf, nv = mesh->vertex_count, i;
    int32_t *m2 = NULL, *delta = NULL, *intended = NULL;
    double *weights = NULL, *theta0 = NULL, *theta = NULL;
    geomlib_vec3 *new_dirs = NULL;
    geomlib_lcq_matching nm;
    geomlib_vec3 pc, pt, ab;
    double ab2, radius;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    memset(&nm, 0, sizeof(nm));
    *accepted = 0;
    m2 = (int32_t *)malloc(3 * nf * sizeof(int32_t));
    delta = (int32_t *)calloc(nv, sizeof(int32_t));
    intended = (int32_t *)malloc(nv * sizeof(int32_t));
    weights = (double *)malloc(nf * sizeof(double));
    theta0 = (double *)malloc(nf * sizeof(double));
    theta = (double *)malloc(nf * sizeof(double));
    new_dirs = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    if (!m2 || !delta || !intended || !weights || !theta0 || !theta ||
        !new_dirs)
        goto done;
    memcpy(m2, mt->matching, 3 * nf * sizeof(int32_t));
    memcpy(intended, mt->index, nv * sizeof(int32_t));

    /* Upstream matching-edit semantics: index changes by -delta[v], and
     * delta is the index in excess of what it should be. Moving `cone`'s
     * whole charge q to `target` means delta[cone] = q, delta[target] = -q. */
    {
        int32_t q = mt->index[cone];
        delta[cone] = q;
        delta[target] = -q;
        intended[cone] = 0;
        intended[target] += q;
    }
    rc = geomlib_lcq_move_index(mesh, m2, delta, NULL, NULL);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        rc = GEOMLIB_MESH_SUCCESS; /* unreachable target: reject */
        goto done;
    }
    pc = mesh->vertices[cone];
    pt = mesh->vertices[target];
    ab = geomlib_vec3_sub(pt, pc);
    ab2 = (double)geomlib_vec3_dot(ab, ab);
    radius = 3.0 * h + 0.5 * sqrt(ab2);
    for (i = 0; i < nf; ++i) {
        const uint32_t *idx = &mesh->indices[3 * i];
        geomlib_vec3 c = geomlib_vec3_div(
            geomlib_vec3_add(geomlib_vec3_add(mesh->vertices[idx[0]],
                                              mesh->vertices[idx[1]]),
                             mesh->vertices[idx[2]]),
            3.0f);
        geomlib_vec3 ac = geomlib_vec3_sub(c, pc);
        double t = ab2 > 0.0 ? (double)geomlib_vec3_dot(ac, ab) / ab2 : 0.0;
        geomlib_vec3 q;
        double d;
        int ok = 0;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        q = geomlib_vec3_sub(c, geomlib_vec3_add(
            pc, geomlib_vec3_mul(ab, (float)t)));
        d = (double)geomlib_vec3_length(q);
        weights[i] = d < radius ? 0.001 : 10.0;
        theta0[i] = he->valid[i]
                        ? lcq_dir_angle(he, i, field->directions[i], &ok)
                        : 0.0;
    }
    rc = lcq_refit_angles(mesh, he, theta0, m2, weights, theta);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < nf; ++i) {
        if (he->valid[i])
            new_dirs[i] = geomlib_vec3_add(
                geomlib_vec3_mul(he->e1[i], (float)cos(theta[i])),
                geomlib_vec3_mul(he->e2[i], (float)sin(theta[i])));
        else
            new_dirs[i] = field->directions[i];
    }
    {
        geomlib_face_field tmp = *field;
        tmp.directions = new_dirs;
        rc = geomlib_lcq_field_matching(mesh, &tmp, &nm);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        int same = 1;
        for (i = 0; i < nv; ++i)
            if (nm.index[i] != intended[i]) {
                same = 0;
                break;
            }
        if (!same) {
            rc = GEOMLIB_MESH_SUCCESS;
            goto done;
        }
    }
    memcpy(field->directions, new_dirs, nf * sizeof(geomlib_vec3));
    geomlib_lcq_matching_free(mt);
    *mt = nm;
    memset(&nm, 0, sizeof(nm));
    *accepted = 1;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_lcq_matching_free(&nm);
    free(m2);
    free(delta);
    free(intended);
    free(weights);
    free(theta0);
    free(theta);
    free(new_dirs);
    return rc;
}

int geomlib_lcq_clear_rims(const geomlib_trimesh *mesh,
                           geomlib_face_field *field, double h,
                           double clearance, double target, int candidates,
                           size_t *moved_out, size_t *failed_out)
{
    lcq_halfedges he;
    geomlib_lcq_matching mt;
    unsigned char *on_rim = NULL;
    geomlib_vec3 *rim_pts = NULL;
    double *dist = NULL;
    unsigned char *band = NULL;
    geomlib_kdtree *tree = NULL;
    int32_t *cones = NULL;
    size_t n_cones = 0, ci;
    size_t nf, nv, i, n_rim = 0, moved = 0, failed = 0;
    int rc;

    if (moved_out) *moved_out = 0;
    if (failed_out) *failed_out = 0;
    rc = lcq_validate_face_field_mesh(mesh, field);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (!(h > 0.0) || !(clearance >= 0.0) || !(target >= 0.0) ||
        candidates < 1)
        return GEOMLIB_MESH_ERROR_INVALID;
    nf = mesh->triangle_count;
    nv = mesh->vertex_count;
    if (nf == 0) return GEOMLIB_MESH_SUCCESS;

    memset(&he, 0, sizeof(he));
    memset(&mt, 0, sizeof(mt));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    on_rim = (unsigned char *)calloc(nv, sizeof(unsigned char));
    if (!on_rim) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < 3 * nf; ++i) {
        if (he.opp[i] >= 0) continue;
        on_rim[mesh->indices[i]] = 1;
        on_rim[mesh->indices[(i % 3 + 1) % 3 + 3 * (i / 3)]] = 1;
    }
    for (i = 0; i < nv; ++i) n_rim += on_rim[i];
    if (n_rim == 0) { rc = GEOMLIB_MESH_SUCCESS; goto done; } /* closed */

    rim_pts = (geomlib_vec3 *)malloc(n_rim * sizeof(geomlib_vec3));
    dist = (double *)malloc(nv * sizeof(double));
    band = (unsigned char *)calloc(nv, sizeof(unsigned char));
    if (!rim_pts || !dist || !band) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t w = 0;
        for (i = 0; i < nv; ++i)
            if (on_rim[i]) rim_pts[w++] = mesh->vertices[i];
    }
    tree = geomlib_kdtree_build(rim_pts, n_rim);
    if (!tree) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < nv; ++i) {
        uint32_t hit = 0;
        float d = 0.0f;
        if (geomlib_kdtree_knn(tree, mesh->vertices[i], 1, &hit, &d) != 1) {
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto done;
        }
        dist[i] = (double)d / h;
        (void)hit;
    }
    for (i = 0; i < nv; ++i)
        if (!on_rim[i] && dist[i] >= target && dist[i] < target + 0.5)
            band[i] = 1;

    rc = geomlib_lcq_field_matching(mesh, field, &mt);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;

    /* Snapshot the singular vertices (upstream iterates a sorted snapshot;
     * singularities created by an accepted move are left for a later call). */
    cones = (int32_t *)malloc((nv + 1) * sizeof(int32_t));
    if (!cones) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < nv; ++i)
        if (mt.index[i] != 0) cones[n_cones++] = (int32_t)i;

    for (ci = 0; ci < n_cones; ++ci) {
        lcq_cand *cands = NULL;
        size_t nc = 0, cj;
        int accepted = 0;
        i = (size_t)cones[ci];
        if (mt.index[i] == 0 || on_rim[i] || dist[i] >= clearance) continue;
        cands = (lcq_cand *)malloc(nv * sizeof(lcq_cand));
        if (!cands) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (cj = 0; cj < nv; ++cj) {
            if (!band[cj] || mt.index[cj] != 0) continue;
            cands[nc].v = (uint32_t)cj;
            cands[nc].d = (double)geomlib_vec3_length(geomlib_vec3_sub(
                mesh->vertices[cj], mesh->vertices[i]));
            ++nc;
        }
        qsort(cands, nc, sizeof(lcq_cand), lcq_cmp_cand);
        for (cj = 0; cj < nc && cj < (size_t)candidates; ++cj) {
            rc = lcq_clear_attempt(mesh, &he, field, &mt, i, cands[cj].v, h,
                                   &accepted);
            if (rc != GEOMLIB_MESH_SUCCESS) {
                free(cands);
                goto done;
            }
            if (accepted) break;
        }
        free(cands);
        if (accepted) ++moved; else ++failed;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    if (tree) geomlib_kdtree_free(tree);
    free(cones);
    free(rim_pts);
    free(dist);
    free(band);
    free(on_rim);
    geomlib_lcq_matching_free(&mt);
    lcq_halfedges_free(&he);
    if (moved_out) *moved_out = moved;
    if (failed_out) *failed_out = failed;
    return rc;
}

/* ==========================================================================
 * Dipole cancellation (LCQ repair stage)
 *
 * +1/-1 singular pairs closer than `max_units` local edge lengths are
 * cancelled closest first, with multiplicity |index|. Each pair moves one
 * quarter turn from the negative vertex to the positive one along the
 * matching (geomlib_lcq_move_index), refits the angles by one sparse solve
 * with the matching held (the upstream `_prescribe`/`refit_angles`), and is
 * kept only when the recomputed index set is exactly the intended one.
 * ======================================================================== */

typedef struct {
    double d;
    uint32_t a, b;
} lcq_dipole;

static int lcq_cmp_dipole(const void *pa, const void *pb)
{
    const lcq_dipole *a = (const lcq_dipole *)pa;
    const lcq_dipole *b = (const lcq_dipole *)pb;
    if (a->d < b->d) return -1;
    if (a->d > b->d) return 1;
    if (a->a < b->a) return -1;
    if (a->a > b->a) return 1;
    if (a->b < b->b) return -1;
    if (a->b > b->b) return 1;
    return 0;
}

/*
 * Per-vertex local edge length: the mean incident edge length, rescaled so
 * that the mesh-wide mean is h when h > 0 (h == 0 keeps the raw lengths).
 */
static int lcq_local_edge_lengths(const geomlib_trimesh *mesh, double h,
                                  double *local)
{
    size_t nv = mesh->vertex_count, t, i, k, n = 0;
    double *count = (double *)calloc(nv, sizeof(double));
    double mean = 0.0;
    if (!count) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < nv; ++i) local[i] = 0.0;
    for (t = 0; t < mesh->triangle_count; ++t) {
        const uint32_t *idx = &mesh->indices[3 * t];
        for (k = 0; k < 3; ++k) {
            uint32_t a = idx[k], b = idx[(k + 1) % 3];
            double l = (double)geomlib_vec3_length(
                geomlib_vec3_sub(mesh->vertices[a], mesh->vertices[b]));
            local[a] += l;
            local[b] += l;
            count[a] += 1.0;
            count[b] += 1.0;
        }
    }
    for (i = 0; i < nv; ++i) {
        if (count[i] > 0.0) {
            local[i] /= count[i];
            mean += local[i];
            ++n;
        } else {
            local[i] = 0.0;
        }
    }
    free(count);
    if (n) mean /= (double)n;
    if (h > 0.0 && mean > 0.0)
        for (i = 0; i < nv; ++i) local[i] *= h / mean;
    return GEOMLIB_MESH_SUCCESS;
}

/*
 * Try to cancel one dipole: move a quarter turn from b to a, refit the
 * angles, and accept only if the recomputed index set is exactly the
 * intended one. On a rejected pair nothing is modified. Returns an error
 * code (a rejection is GEOMLIB_MESH_SUCCESS with *accepted == 0).
 */
static int lcq_dipole_attempt(const geomlib_trimesh *mesh,
                              const lcq_halfedges *he,
                              geomlib_face_field *field,
                              geomlib_lcq_matching *mt, size_t a, size_t b,
                              const double *local, int *accepted)
{
    size_t nf = he->nf, nv = mesh->vertex_count, i;
    int32_t *m2 = NULL, *delta = NULL, *intended = NULL;
    double *weights = NULL, *theta0 = NULL, *theta = NULL;
    geomlib_vec3 *new_dirs = NULL;
    geomlib_lcq_matching nm;
    geomlib_vec3 pa, pb, ab;
    double ab2, radius;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    memset(&nm, 0, sizeof(nm));
    *accepted = 0;
    if (mt->index[a] <= 0 || mt->index[b] >= 0) return GEOMLIB_MESH_SUCCESS;
    m2 = (int32_t *)malloc(3 * nf * sizeof(int32_t));
    delta = (int32_t *)calloc(nv, sizeof(int32_t));
    intended = (int32_t *)malloc(nv * sizeof(int32_t));
    weights = (double *)malloc(nf * sizeof(double));
    theta0 = (double *)malloc(nf * sizeof(double));
    theta = (double *)malloc(nf * sizeof(double));
    new_dirs = (geomlib_vec3 *)malloc(nf * sizeof(geomlib_vec3));
    if (!m2 || !delta || !intended || !weights || !theta0 || !theta ||
        !new_dirs)
        goto done;
    memcpy(m2, mt->matching, 3 * nf * sizeof(int32_t));
    memcpy(intended, mt->index, nv * sizeof(int32_t));

    /* Upstream `_prescribe`: delta = index - wanted. Cancelling a +1 at a
     * and a -1 at b wants (a-1, b+1), so delta[a] = +1, delta[b] = -1 and
     * the index changes by -delta. */
    intended[a] -= 1;
    intended[b] += 1;
    delta[a] = 1;
    delta[b] = -1;
    rc = geomlib_lcq_move_index(mesh, m2, delta, NULL, NULL);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        rc = GEOMLIB_MESH_SUCCESS; /* unreachable pair: reject */
        goto done;
    }
    pa = mesh->vertices[a];
    pb = mesh->vertices[b];
    ab = geomlib_vec3_sub(pb, pa);
    ab2 = (double)geomlib_vec3_dot(ab, ab);
    radius = 4.0 * 0.5 * (local[a] + local[b]) + 0.5 * sqrt(ab2);
    for (i = 0; i < nf; ++i) {
        const uint32_t *idx = &mesh->indices[3 * i];
        geomlib_vec3 c = geomlib_vec3_div(
            geomlib_vec3_add(geomlib_vec3_add(mesh->vertices[idx[0]],
                                              mesh->vertices[idx[1]]),
                             mesh->vertices[idx[2]]),
            3.0f);
        geomlib_vec3 ac = geomlib_vec3_sub(c, pa);
        double t = ab2 > 0.0 ? (double)geomlib_vec3_dot(ac, ab) / ab2 : 0.0;
        geomlib_vec3 q;
        double d;
        int ok = 0;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        q = geomlib_vec3_sub(c, geomlib_vec3_add(
            pa, geomlib_vec3_mul(ab, (float)t)));
        d = (double)geomlib_vec3_length(q);
        weights[i] = d < radius ? 0.001 : 10.0;
        theta0[i] = he->valid[i]
                        ? lcq_dir_angle(he, i, field->directions[i], &ok)
                        : 0.0;
    }
    rc = lcq_refit_angles(mesh, he, theta0, m2, weights, theta);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < nf; ++i) {
        if (he->valid[i])
            new_dirs[i] = geomlib_vec3_add(
                geomlib_vec3_mul(he->e1[i], (float)cos(theta[i])),
                geomlib_vec3_mul(he->e2[i], (float)sin(theta[i])));
        else
            new_dirs[i] = field->directions[i];
    }
    {
        geomlib_face_field tmp = *field;
        tmp.directions = new_dirs;
        rc = geomlib_lcq_field_matching(mesh, &tmp, &nm);
    }
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        int same = 1;
        for (i = 0; i < nv; ++i)
            if (nm.index[i] != intended[i]) {
                same = 0;
                break;
            }
        if (!same) {
            rc = GEOMLIB_MESH_SUCCESS;
            goto done;
        }
    }
    memcpy(field->directions, new_dirs, nf * sizeof(geomlib_vec3));
    geomlib_lcq_matching_free(mt);
    *mt = nm;
    memset(&nm, 0, sizeof(nm));
    *accepted = 1;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_lcq_matching_free(&nm);
    free(m2);
    free(delta);
    free(intended);
    free(weights);
    free(theta0);
    free(theta);
    free(new_dirs);
    return rc;
}

int geomlib_lcq_cancel_dipoles(const geomlib_trimesh *mesh,
                               geomlib_face_field *field, double h,
                               double max_units, size_t *pairs_out,
                               size_t *failed_out)
{
    lcq_halfedges he;
    geomlib_lcq_matching mt;
    double *local = NULL;
    lcq_dipole *pairs = NULL, *chosen = NULL;
    int32_t *used = NULL;
    size_t nf, nv, i, j, np = 0, nch = 0, npos = 0, nneg = 0;
    size_t accepted = 0, failed = 0;
    int rc;

    if (pairs_out) *pairs_out = 0;
    if (failed_out) *failed_out = 0;
    rc = lcq_validate_face_field_mesh(mesh, field);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (!isfinite(h) || h < 0.0 || !isfinite(max_units) || max_units < 0.0)
        return GEOMLIB_MESH_ERROR_INVALID;
    nf = mesh->triangle_count;
    nv = mesh->vertex_count;
    if (nf == 0 || max_units == 0.0) return GEOMLIB_MESH_SUCCESS;

    memset(&he, 0, sizeof(he));
    memset(&mt, 0, sizeof(mt));
    rc = lcq_halfedges_build(mesh, &he);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    local = (double *)malloc(nv * sizeof(double));
    if (!local) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    rc = lcq_local_edge_lengths(mesh, h, local);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = geomlib_lcq_field_matching(mesh, field, &mt);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;

    for (i = 0; i < nv; ++i) {
        if (mt.index[i] > 0) ++npos;
        if (mt.index[i] < 0) ++nneg;
    }
    if (npos == 0 || nneg == 0) { rc = GEOMLIB_MESH_SUCCESS; goto done; }
    pairs = (lcq_dipole *)malloc(npos * nneg * sizeof(lcq_dipole));
    chosen = (lcq_dipole *)malloc(npos * nneg * sizeof(lcq_dipole));
    used = (int32_t *)calloc(nv, sizeof(int32_t));
    if (!pairs || !chosen || !used) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }

    for (i = 0; i < nv; ++i) {
        if (mt.index[i] <= 0) continue;
        for (j = 0; j < nv; ++j) {
            double den, d;
            if (mt.index[j] >= 0) continue;
            den = 0.5 * (local[i] + local[j]);
            if (!(den > 0.0)) continue;
            d = (double)geomlib_vec3_length(
                    geomlib_vec3_sub(mesh->vertices[i], mesh->vertices[j])) /
                den;
            if (d < max_units) {
                pairs[np].d = d;
                pairs[np].a = (uint32_t)i;
                pairs[np].b = (uint32_t)j;
                ++np;
            }
        }
    }
    qsort(pairs, np, sizeof(lcq_dipole), lcq_cmp_dipole);
    for (i = 0; i < np; ++i) {
        uint32_t a = pairs[i].a, b = pairs[i].b;
        int32_t ca = mt.index[a], cb = mt.index[b];
        if (used[a] < (ca > 0 ? ca : -ca) && used[b] < (cb > 0 ? cb : -cb)) {
            used[a] += 1;
            used[b] += 1;
            chosen[nch++] = pairs[i];
        }
    }

    for (i = 0; i < nch; ++i) {
        int ok = 0;
        rc = lcq_dipole_attempt(mesh, &he, field, &mt, chosen[i].a,
                                chosen[i].b, local, &ok);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        if (ok)
            ++accepted;
        else if (mt.index[chosen[i].a] > 0 && mt.index[chosen[i].b] < 0)
            ++failed;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(local);
    free(pairs);
    free(chosen);
    free(used);
    geomlib_lcq_matching_free(&mt);
    lcq_halfedges_free(&he);
    if (pairs_out) *pairs_out = accepted;
    if (failed_out) *failed_out = failed;
    return rc;
}
