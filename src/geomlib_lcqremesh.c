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
