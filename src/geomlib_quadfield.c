/*
 * geomlib - Field-aligned quadrangulation, driver.
 *
 * Splits the input into connected parts and hands them to geomlib_quadfield_part.c
 * one by one. Also holds the hash map that the other files share.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"
#include "geomlib_closest_triangle.h"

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

/* Group face numbers once in input order. Sharing the vertex remap
 * avoids a full scene scan and reset for every disconnected piece. */
typedef struct {
    uint32_t count, *faces, *end, *map;
    uint8_t *closed;
} fq_parts;

static void fq_parts_free(fq_parts *parts)
{
    free(parts->faces); free(parts->end); free(parts->map); free(parts->closed);
    memset(parts, 0, sizeof(*parts));
}

static int fq_extract_part(const geomlib_trimesh *m, const fq_parts *parts, uint32_t c,
                           geomlib_trimesh *out)
{
    size_t first = c ? parts->end[c - 1] : 0, nt = parts->end[c] - first;
    uint32_t *map = parts->map;
    geomlib_trimesh src = {0};
    src.indices = (uint32_t *)malloc(3 * nt * sizeof(uint32_t));
    src.vertex_capacity = m->vertex_count < 3 * nt ? m->vertex_count : 3 * nt;
    src.triangle_capacity = nt;
    src.vertices = (geomlib_vec3 *)malloc(src.vertex_capacity * sizeof(geomlib_vec3));
    if (!src.indices || !src.vertices) {
        geomlib_trimesh_free(&src);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t t = 0; t < nt; ++t) {
        const uint32_t *f = m->indices + 3 * (size_t)parts->faces[first + t];
        for (size_t k = 0; k < 3; ++k) {
            uint32_t v = f[k];
            if (map[v] == UINT32_MAX) {
                map[v] = (uint32_t)src.vertex_count;
                src.vertices[src.vertex_count++] = m->vertices[v];
            }
            src.indices[3 * t + k] = map[v];
        }
    }
    /* Edge-disconnected components can still share a vertex. */
    if (c + 1 < parts->count) {
        for (size_t t = 0; t < nt; ++t) {
            const uint32_t *f = m->indices + 3 * (size_t)parts->faces[first + t];
            for (size_t k = 0; k < 3; ++k) map[f[k]] = UINT32_MAX;
        }
    }
    src.triangle_count = nt;
    *out = src;
    return GEOMLIB_MESH_SUCCESS;
}

/* Label parts connected through edges. A part is closed if every edge
 * has two incident triangles. */
static int fq_label_parts(const geomlib_trimesh *m, fq_parts *parts)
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
    free(cs);
    /* Reuse the union-find storage for the stable scatter. The start
     * offsets become exclusive ends as we insert each component's faces. */
    uint32_t *end = (uint32_t *)calloc(n + 1, sizeof(uint32_t));
    uint32_t *map = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    if (!end || !map) {
        free(end); free(map); free(label); free(up); free(closed);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (t = 0; t < T; ++t) ++end[label[t] + 1];
    for (i = 1; i < n; ++i) end[i] += end[i - 1];
    for (t = 0; t < T; ++t) up[end[label[t]]++] = (uint32_t)t;
    free(label);
    memset(map, 0xff, m->vertex_count * sizeof(uint32_t));
    parts->faces = up;
    parts->map = map;
    parts->end = end;
    parts->closed = closed;
    parts->count = (uint32_t)n;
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

/* Check source samples against the same two triangles per quad as the
 * distance benchmark. Any nearby point on a triangle proves the sample
 * is covered. Bins only narrow the search, so a missed long face causes
 * conservative rejection, never acceptance. */
typedef struct {
    const geomlib_trimesh *src;
    const geomlib_quadmesh *out;
    const uint8_t *sharp;
    uint32_t *head, *next;
    size_t mask;
    double inv, size;
    int failed[QM_MAX_WORKERS];
} fq_coverage;

static int fq_bin(geomlib_vec3 p, double inv, uint32_t cell[3])
{
    double v[3] = {p.x * inv, p.y * inv, p.z * inv};
    for (int k = 0; k < 3; ++k) {
        if (!(fabs(v[k]) < INT32_MAX)) return 0;
        cell[k] = (uint32_t)(int32_t)floor(v[k]);
    }
    return 1;
}

static size_t fq_bin_hash(uint32_t x, uint32_t y, uint32_t z, size_t mask)
{
    return ((x * 73856093u) ^ (y * 19349663u) ^ (z * 83492791u)) & mask;
}

static double fq_distance2(geomlib_vec3 p, geomlib_vec3 q)
{
    double x = (double)p.x - q.x, y = (double)p.y - q.y, z = (double)p.z - q.z;
    return x*x + y*y + z*z;
}

double geomlib_fq_face_distance2(const geomlib_quadmesh *q, size_t i, geomlib_vec3 p)
{
    const uint32_t *f = q->quads + 4 * i;
    const geomlib_vec3 *v = q->vertices;
    geomlib_vec3 a = cp_triangle(p, v[f[0]], v[f[1]], v[f[2]]);
    geomlib_vec3 b = cp_triangle(p, v[f[0]], v[f[2]], v[f[3]]);
    return fmin(fq_distance2(p, a), fq_distance2(p, b));
}

/* On a miss, optionally report the closest face among the bins visited.
 * This hint is only used to choose a fitting target. */
static int fq_search(const fq_coverage *c, geomlib_vec3 p, double limit, uint32_t *nearest)
{
    const geomlib_vec3 *v = c->out->vertices;
    uint32_t cell[3];
    double d2 = limit * limit, best = HUGE_VAL;
    if (!fq_bin(p, c->inv, cell)) return 0;
    /* Start in the sample's own bin. Most samples are within range of a
     * vertex or a diagonal midpoint and need no triangle projection. */
    for (int k = 0; k < 27; ++k) {
        int b = (k + 13) % 27;
        size_t h = fq_bin_hash(cell[0] + b % 3 - 1, cell[1] + b / 3 % 3 - 1,
                               cell[2] + b / 9 - 1, c->mask);
        for (uint32_t i = c->head[h]; i != UINT32_MAX; i = c->next[i]) {
            const uint32_t *f = c->out->quads + 4 * (size_t)i;
            geomlib_vec3 a = v[f[0]], b1 = v[f[1]], d = v[f[2]], e = v[f[3]];
            if (fq_distance2(p, a) <= d2 || fq_distance2(p, b1) <= d2 ||
                fq_distance2(p, d) <= d2 || fq_distance2(p, e) <= d2 ||
                fq_distance2(p, geomlib_vec3_mul(geomlib_vec3_add(a, d), 0.5f)) <= d2)
                return 1;
            double dist2 = geomlib_fq_face_distance2(c->out, i, p);
            if (dist2 <= d2) return 1;
            if (nearest && dist2 < best) { best = dist2; *nearest = i; }
        }
    }
    return 0;
}

static int fq_covered(const fq_coverage *c, geomlib_vec3 p, double limit)
{
    return fq_search(c, p, limit, NULL);
}

static void fq_coverage_range(size_t begin, size_t end, unsigned id, void *user)
{
    fq_coverage *c = user;
    const geomlib_vec3 *v = c->src->vertices;
    if (c->failed[id]) return;
    for (size_t i = begin; i < end; ++i) {
        if (i < c->src->vertex_count) {
            if (!fq_covered(c, v[i], 1.1 * c->size)) goto fail;
        } else {
            size_t t = i - c->src->vertex_count;
            const uint32_t *f = c->src->indices + 3 * t;
            geomlib_vec3 center = geomlib_vec3_mul(geomlib_vec3_add(v[f[0]],
                geomlib_vec3_add(v[f[1]], v[f[2]])), 1.0f / 3);
            if (!fq_covered(c, center, 1.1 * c->size)) goto fail;
            if (!c->sharp[t]) continue;
            for (int j = 0; j < 3; ++j) {
                if (!(c->sharp[t] & (1u << j))) continue;
                geomlib_vec3 a = v[f[j]], b = v[f[(j + 1) % 3]];
                if (!fq_covered(c, a, c->size) || !fq_covered(c, b, c->size) ||
                    !fq_covered(c, geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f), c->size)) goto fail;
            }
        }
    }
    return;
fail:
    c->failed[id] = 1;
}

static int fq_coverage_init(fq_coverage *c, const geomlib_quadmesh *out, double size)
{
    size_t cap = 1;
    if (out->quad_count > UINT32_MAX || out->quad_count > SIZE_MAX / (4 * sizeof(uint32_t)))
        return GEOMLIB_MESH_ERROR_MEMORY;
    while (cap < 2 * out->quad_count) cap *= 2;
    c->out = out;
    c->size = size;
    c->inv = 0.5 / size;
    c->mask = cap - 1;
    c->head = (uint32_t *)malloc(cap * sizeof(uint32_t));
    c->next = (uint32_t *)malloc(out->quad_count * sizeof(uint32_t));
    if (!c->head || !c->next) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(c->head, 0xff, cap * sizeof(uint32_t));
    for (size_t i = 0; i < out->quad_count; ++i) {
        const uint32_t *f = out->quads + 4 * i;
        uint32_t cell[3];
        geomlib_vec3 mid = geomlib_vec3_mul(geomlib_vec3_add(out->vertices[f[0]], out->vertices[f[2]]), 0.5f);
        if (!fq_bin(mid, c->inv, cell)) return GEOMLIB_MESH_ERROR_INVALID;
        size_t h = fq_bin_hash(cell[0], cell[1], cell[2], c->mask);
        c->next[i] = c->head[h];
        c->head[h] = (uint32_t)i;
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Pin the worst missed input vertex to each nearby face for ridge
 * fitting. The final coverage check rebuilds the bins after fitting. */
int geomlib_fq_ridge_targets(const geomlib_trimesh *src, const geomlib_quadmesh *out,
                             double size, uint32_t *targets)
{
    fq_coverage c = {0};
    int rc = fq_coverage_init(&c, out, size);
    if (rc == GEOMLIB_MESH_SUCCESS) {
        const geomlib_vec3 *v = src->vertices;
        memset(targets, 0, out->quad_count * sizeof(*targets));
        for (size_t i = 0; i < src->vertex_count; ++i) {
            uint32_t f = UINT32_MAX;
            if (fq_search(&c, v[i], 0.85 * size, &f) || f == UINT32_MAX) continue;
            if (!targets[f] || geomlib_fq_face_distance2(out, f, v[i]) >
                               geomlib_fq_face_distance2(out, f, v[targets[f] - 1]))
                targets[f] = (uint32_t)i + 1;
        }
    }
    free(c.head); free(c.next);
    return rc;
}

int geomlib_fq_covers_source(const geomlib_trimesh *src, const geomlib_quadmesh *out,
                             const uint8_t *sharp, double size)
{
    fq_coverage c = {0};
    int rc = fq_coverage_init(&c, out, size);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    c.src = src;
    c.sharp = sharp;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    qm_project_batch(src->vertex_count + src->triangle_count, fq_coverage_range, &c);
    for (size_t i = 0; i < QM_MAX_WORKERS; ++i) if (c.failed[i]) goto done;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(c.head); free(c.next);
    return rc;
}

/* A scene may mix large shells with sheets and higher genus parts.
 * All components inherit the same requested edge length. */
static int fq_solve_part(const geomlib_trimesh *part, int closed, int probe, float quad,
                         const geomlib_quadremesh_params *p, geomlib_quadmesh *q)
{
    if (!closed) return geomlib_fq_open_part(part, quad, p, q);
    if (probe && part->triangle_count >= 65536) {
        geomlib_quadremesh_params local = *p;
        local.target_edge_length = quad;
        int rc = geomlib_fq_try_proxy(part, &local, q);
        if (rc == GEOMLIB_MESH_SUCCESS || rc == GEOMLIB_MESH_ERROR_MEMORY) return rc;
    }
    return geomlib_fq_closed_part(part, quad, p, q);
}

int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work = {0}, part = {0};
    geomlib_quadmesh q = {0};
    fq_parts parts = {0};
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
    /* The reducer checks indices too, but rejected inputs also reach
     * component extraction, where indices address the vertex remap. */
    if (!input->vertex_count || input->vertex_count > UINT32_MAX ||
        input->vertex_count > SIZE_MAX / sizeof(geomlib_vec3))
        return GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < 3 * input->triangle_count; ++i)
        if (input->indices[i] >= input->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;

    /* A single clean shell can avoid copying, repairing and labelling
     * the full mesh. The reducer verifies connectedness before solving. */
    if (input->triangle_count >= 65536) {
        rc = geomlib_fq_try_proxy(input, p, output);
        if (rc == GEOMLIB_MESH_SUCCESS || rc == GEOMLIB_MESH_ERROR_MEMORY) return rc;
    }
    rc = geomlib_qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = geomlib_fq_repair_stacks(&work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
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

    rc = fq_label_parts(&work, &parts);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* Do not solve a rejected single shell twice. Cleanup can change
     * the topology, for instance by removing duplicated triangles. */
    uint32_t count = parts.count;
    int probe = count > 1 || work.triangle_count != input->triangle_count ||
                work.vertex_count != input->vertex_count;
    for (uint32_t c = 0; c < count; ++c) {
        int closed = parts.closed[c];
        rc = fq_extract_part(&work, &parts, c, &part);
        if (c + 1 == count) {
            geomlib_trimesh_free(&work);
            fq_parts_free(&parts);
        }
        if (rc == GEOMLIB_MESH_SUCCESS)
            rc = fq_solve_part(&part, closed, probe, quad, p, &q);
        geomlib_trimesh_free(&part);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = fq_append(output, &q);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
done:
    fq_parts_free(&parts);
    geomlib_trimesh_free(&work);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(output);
    return rc;
}
