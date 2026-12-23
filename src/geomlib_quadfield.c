/*
 * geomlib - Field-aligned quadrangulation, driver.
 *
 * Splits the input into connected parts and hands them to geomlib_quadfield_part.c
 * one by one. Also holds the hash map that the other files share.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_topology.h"

#include <stdlib.h>
#include <string.h>

void geomlib_fq_map_free(fq_map *m)
{
    if (!m) return;
    free(m->keys);
    free(m->used);
    free(m->val);
    memset(m, 0, sizeof(*m));
}

static size_t fq_hash(uint64_t k, size_t mask)
{
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    return (size_t)k & mask;
}

int geomlib_fq_map_init(fq_map *m, size_t want)
{
    size_t cap = 16;
    memset(m, 0, sizeof(*m));
    while (cap < want * 2 + 16) cap <<= 1;
    m->keys = (uint64_t *)malloc(cap * sizeof(uint64_t));
    m->used = (uint8_t *)calloc(cap, 1);
    m->val = (uint32_t *)malloc(cap * sizeof(uint32_t));
    if (!m->keys || !m->used || !m->val) {
        geomlib_fq_map_free(m);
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
    uint32_t *val = (uint32_t *)malloc(new_cap * sizeof(uint32_t));
    if (!keys || !used || !val) {
        free(keys); free(used); free(val);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < old_cap; ++i) {
        size_t s;
        if (!m->used[i]) continue;
        s = fq_hash(m->keys[i], mask);
        while (used[s]) s = (s + 1) & mask;
        used[s] = 1;
        keys[s] = m->keys[i];
        val[s] = m->val[i];
    }
    free(m->keys); free(m->used); free(m->val);
    m->keys = keys; m->used = used; m->val = val;
    m->cap = new_cap;
    return GEOMLIB_MESH_SUCCESS;
}

size_t geomlib_fq_map_slot(fq_map *m, uint64_t key, int *created)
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

size_t geomlib_fq_map_find(const fq_map *m, uint64_t key)
{
    size_t mask = m->cap - 1, s = fq_hash(key, mask);
    if (!m->cap) return SIZE_MAX;
    while (m->used[s]) {
        if (m->keys[s] == key) return s;
        s = (s + 1) & mask;
    }
    return SIZE_MAX;
}

/* Copy the triangles of `m` whose label is `c`, with their own vertices. */
static int fq_extract_part(const geomlib_trimesh *m, const uint32_t *label, uint32_t c,
                           geomlib_trimesh *out)
{
    size_t t, nt = 0, nv = 0, i;
    uint32_t *map = (uint32_t *)malloc((m->vertex_count + 1) * sizeof(uint32_t));
    geomlib_trimesh src = {0};
    int rc;
    if (!map) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(map, 0xff, m->vertex_count * sizeof(uint32_t));
    for (t = 0; t < m->triangle_count; ++t) nt += label[t] == c;
    src.indices = (uint32_t *)malloc((3 * nt + 1) * sizeof(uint32_t));
    src.vertices = (geomlib_vec3 *)malloc((3 * nt + 1) * sizeof(geomlib_vec3));
    if (!src.indices || !src.vertices) {
        free(map); free(src.indices); free(src.vertices);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (t = 0, i = 0; t < m->triangle_count; ++t) {
        int k;
        if (label[t] != c) continue;
        for (k = 0; k < 3; ++k) {
            uint32_t v = m->indices[3 * t + (size_t)k];
            if (map[v] == UINT32_MAX) { map[v] = (uint32_t)nv; src.vertices[nv++] = m->vertices[v]; }
            src.indices[i++] = map[v];
        }
    }
    src.vertex_count = nv;
    src.triangle_count = nt;
    rc = geomlib_qm_copy_trimesh(&src, out);
    free(map); free(src.indices); free(src.vertices);
    return rc;
}

/* Label the triangles by parts connected through edges; closed[c] tells whether
 * every edge of part c has two triangles. */
static int fq_label_parts(const geomlib_trimesh *m, uint32_t **label_out,
                          uint8_t **closed_out, uint32_t *count_out)
{
    size_t T = m->triangle_count, t, i, n = 0;
    qm_corner *cs = (qm_corner *)malloc((3 * T + 1) * sizeof(qm_corner));
    uint32_t *up = (uint32_t *)malloc((T + 1) * sizeof(uint32_t));
    uint32_t *label = (uint32_t *)malloc((T + 1) * sizeof(uint32_t));
    uint8_t *closed = (uint8_t *)malloc(T + 1);
    if (!cs || !up || !label || !closed) {
        free(cs); free(up); free(label); free(closed);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (t = 0; t < T; ++t) up[t] = (uint32_t)t;
    for (i = 0; i < 3 * T; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        cs[i].a = a < b ? a : b;
        cs[i].b = a < b ? b : a;
        cs[i].face = (uint32_t)(i / 3);
    }
    geomlib_qm_sort_corners(cs, 3 * T);
    for (i = 1; i < 3 * T; ++i) {
        uint32_t a = cs[i - 1].face, b = cs[i].face;
        if (cs[i].a != cs[i - 1].a || cs[i].b != cs[i - 1].b) continue;
        while (up[a] != a) a = up[a] = up[up[a]];
        while (up[b] != b) b = up[b] = up[up[b]];
        if (a < b) up[b] = a; else up[a] = b;
    }
    /* A root is the smallest triangle of its part, so it is labelled first. */
    for (t = 0; t < T; ++t) {
        uint32_t r = (uint32_t)t;
        while (up[r] != r) r = up[r];
        if (r == t) { closed[n] = 1; label[t] = (uint32_t)n++; }
        else label[t] = label[r];
    }
    for (i = 0; i < 3 * T;) {
        size_t j = i + 1;
        while (j < 3 * T && cs[j].a == cs[i].a && cs[j].b == cs[i].b) ++j;
        if (j - i != 2) closed[label[cs[i].face]] = 0;
        i = j;
    }
    free(cs); free(up);
    *label_out = label;
    *closed_out = closed;
    *count_out = (uint32_t)n;
    return GEOMLIB_MESH_SUCCESS;
}

/* Append b to a and free b. */
static int fq_append(geomlib_quadmesh *a, geomlib_quadmesh *b)
{
    geomlib_vec3 *v;
    uint32_t *q;
    size_t i;
    if (a->quad_count == 0) { geomlib_quadmesh_free(a); *a = *b; memset(b, 0, sizeof(*b)); return GEOMLIB_MESH_SUCCESS; }
    v = (geomlib_vec3 *)realloc(a->vertices, (a->vertex_count + b->vertex_count) * sizeof(geomlib_vec3));
    if (v) a->vertices = v;
    q = (uint32_t *)realloc(a->quads, 4 * (a->quad_count + b->quad_count) * sizeof(uint32_t));
    if (q) a->quads = q;
    if (!v || !q) { geomlib_quadmesh_free(b); return GEOMLIB_MESH_ERROR_MEMORY; }
    memcpy(v + a->vertex_count, b->vertices, b->vertex_count * sizeof(geomlib_vec3));
    for (i = 0; i < 4 * b->quad_count; ++i)
        q[4 * a->quad_count + i] = b->quads[i] + (uint32_t)a->vertex_count;
    a->vertex_count += b->vertex_count;
    a->quad_count += b->quad_count;
    geomlib_quadmesh_free(b);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work = {0}, part = {0};
    geomlib_quadmesh q = {0};
    uint32_t *label = NULL, count = 0, c;
    uint8_t *closed = NULL;
    float quad = p->target_edge_length;
    int rc;
    size_t i;

    if (!output) return GEOMLIB_MESH_ERROR_INVALID;
    memset(output, 0, sizeof(*output));
    if (!input || !input->vertices || !input->indices || input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    /* The same working set limit as the pairing method, checked before any large
     * allocation. */
    {
        size_t cap = p->max_memory_bytes;
        if (!cap) cap = sizeof(size_t) >= 8 ? ((size_t)10 << 30) : (size_t)-1;
        if (input->triangle_count > cap / QM_BYTES_PER_TRIANGLE)
            return GEOMLIB_MESH_ERROR_MEMORY;
    }
    rc = geomlib_qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    geomlib_remove_duplicate_faces(&work);
    geomlib_orient_consistently(&work);
    geomlib_remove_isolated_vertices(&work);
    if (work.triangle_count == 0) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }

    /* Quad size: the mean edge length of the input unless requested. */
    if (!(quad > 0.0f)) {
        double sum = 0.0;
        for (i = 0; i < 3 * work.triangle_count; ++i)
            sum += (double)geomlib_vec3_length(geomlib_vec3_sub(
                work.vertices[work.indices[i % 3 == 2 ? i - 2 : i + 1]], work.vertices[work.indices[i]]));
        quad = (float)(sum / (3.0 * (double)work.triangle_count));
        if (!(quad > 1e-12f)) quad = 1.0f;
    }

    rc = fq_label_parts(&work, &label, &closed, &count);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (c = 0; c < count; ++c) {
        rc = fq_extract_part(&work, label, c, &part);
        if (rc == GEOMLIB_MESH_SUCCESS)
            rc = closed[c] ? geomlib_fq_closed_part(&part, (double)quad, p, &q)
                           : geomlib_fq_open_part(&part, (double)quad, p, &q);
        geomlib_trimesh_free(&part);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = fq_append(output, &q);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
done:
    free(label); free(closed);
    geomlib_trimesh_free(&work);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(output);
    return rc;
}
