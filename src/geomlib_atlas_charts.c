/*
 * geomlib - Disk charts for the texture atlas: growth, merging and splitting.
 * See docs/contracts/atlas.md. C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_atlas_internal.h"
#include "geomlib_corners.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NONE UINT32_MAX

static uint32_t next_corner(uint32_t c) { return c - c % 3 + (c + 1) % 3; }

void geomlib_chart_graph_free(geomlib_chart_graph *g)
{
    free(g->twin); free(g->start); free(g->corner);
    free(g->normal); free(g->area); free(g->label);
    memset(g, 0, sizeof(*g));
}

/* The only other face at the edge, if it is wound the same way. */
static uint32_t find_twin(const geomlib_chart_graph *g, uint32_t c, const uint32_t *face_labels)
{
    const uint32_t *idx = g->mesh->indices;
    uint32_t a = idx[c], b = idx[next_corner(c)], twin = NONE, uses = 0;
    if (a == b) return NONE;
    for (uint32_t i = g->start[a]; i < g->start[a + 1]; ++i) {
        uint32_t d = g->corner[i], n = next_corner(d), p = next_corner(n);
        if (idx[n] == b) uses++;
        if (idx[p] == b) { uses++; twin = p; }
        if (uses > 2) return NONE;
    }
    if (uses != 2 || twin == NONE) return NONE;
    if (face_labels && face_labels[c / 3] != face_labels[twin / 3]) return NONE;
    return twin;
}

/* Average the normals of neighbors that face about the same way, so that noise at the
 * scale of the triangles does not decide where charts end. */
static int smooth_normals(geomlib_chart_graph *g)
{
    size_t n = g->mesh->triangle_count;
    geomlib_vec3 *next = (geomlib_vec3 *)malloc(n * sizeof(*next));
    if (!next) return GEOMLIB_MESH_ERROR_MEMORY;
    for (int pass = 0; pass < 8; ++pass) {
        for (size_t t = 0; t < n; ++t) {
            geomlib_vec3 sum = geomlib_vec3_mul(g->normal[t], g->area[t]);
            float length;
            for (int k = 0; k < 3; ++k) {
                uint32_t c = g->twin[3 * t + k];
                float dot;
                if (c == NONE) continue;
                dot = geomlib_vec3_dot(g->normal[t], g->normal[c / 3]);
                if (dot > 0.0f)
                    sum = geomlib_vec3_add(sum, geomlib_vec3_mul(g->normal[c / 3],
                                                                 dot * dot * g->area[c / 3]));
            }
            length = geomlib_vec3_length(sum);
            next[t] = length > 0.0f ? geomlib_vec3_mul(sum, 1.0f / length) : g->normal[t];
        }
        { geomlib_vec3 *swap = g->normal; g->normal = next; next = swap; }
    }
    free(next);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_chart_graph_init(geomlib_chart_graph *g, const geomlib_trimesh *mesh,
                             const uint32_t *face_labels)
{
    size_t nv = mesh->vertex_count, nt = mesh->triangle_count, nc = 3 * nt;
    float unit = 0.0f;
    memset(g, 0, sizeof(*g));
    if (nt > GEOMLIB_CORNERS_MAX_TRIANGLES || nv >= UINT32_MAX) return GEOMLIB_MESH_ERROR_MEMORY;
    g->mesh = mesh;
    g->twin = (uint32_t *)malloc(nc * sizeof(uint32_t));
    g->start = (uint32_t *)calloc(nv + 1, sizeof(uint32_t));
    g->corner = (uint32_t *)malloc(nc * sizeof(uint32_t));
    g->normal = (geomlib_vec3 *)malloc(nt * sizeof(geomlib_vec3));
    g->area = (float *)malloc(nt * sizeof(float));
    g->label = (uint32_t *)malloc(nt * sizeof(uint32_t));
    if (!g->twin || !g->start || !g->corner || !g->normal || !g->area || !g->label) {
        geomlib_chart_graph_free(g);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(g->label, 0xff, nt * sizeof(uint32_t));
    for (size_t c = 0; c < nc; ++c) g->start[mesh->indices[c] + 1]++;
    for (size_t v = 0; v < nv; ++v) g->start[v + 1] += g->start[v];
    for (size_t c = 0; c < nc; ++c) g->corner[g->start[mesh->indices[c]]++] = (uint32_t)c;
    for (size_t v = nv; v > 0; --v) g->start[v] = g->start[v - 1];
    g->start[0] = 0;
    for (size_t c = 0; c < nc; ++c) g->twin[c] = find_twin(g, (uint32_t)c, face_labels);
    for (size_t t = 0; t < nt; ++t) {
        const uint32_t *v = &mesh->indices[3 * t];
        geomlib_vec3 a = mesh->vertices[v[0]];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(mesh->vertices[v[1]], a),
                                            geomlib_vec3_sub(mesh->vertices[v[2]], a));
        float length = geomlib_vec3_length(n);
        if (!isfinite(length)) length = 0.0f;
        g->area[t] = 0.5f * length;
        g->normal[t] = length > 0.0f ? geomlib_vec3_mul(n, 1.0f / length)
                                     : geomlib_vec3_create(0, 0, 0);
        unit += g->area[t] / (float)nt;
    }
    /* Faces without an area still take the normal of their neighbors. */
    for (size_t t = 0; t < nt; ++t)
        if (!(g->area[t] > 1e-6f * unit)) g->area[t] = 1e-6f * unit;
    if (smooth_normals(g) != GEOMLIB_MESH_SUCCESS) {
        geomlib_chart_graph_free(g);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    return GEOMLIB_MESH_SUCCESS;
}

static bool vertex_in_chart(const geomlib_chart_graph *g, uint32_t v, uint32_t chart)
{
    for (uint32_t i = g->start[v]; i < g->start[v + 1]; ++i)
        if (g->label[g->corner[i] / 3] == chart) return true;
    return false;
}

static bool edge_in_chart(const geomlib_chart_graph *g, uint32_t a, uint32_t b, uint32_t chart)
{
    for (uint32_t i = g->start[a]; i < g->start[a + 1]; ++i) {
        uint32_t c = g->corner[i], n = next_corner(c);
        if (g->label[c / 3] == chart &&
            (g->mesh->indices[n] == b || g->mesh->indices[next_corner(n)] == b)) return true;
    }
    return false;
}

/* Whether the chart stays a disk with one more face. */
static bool can_add(const geomlib_chart_graph *g, uint32_t t, uint32_t chart)
{
    const uint32_t *v = &g->mesh->indices[3 * (size_t)t];
    int shared = 0, in = 0, out = 0;
    for (int k = 0; k < 3; ++k) {
        uint32_t c = g->twin[3 * (size_t)t + k];
        if (c != NONE && g->label[c / 3] == chart) { shared++; in = k; } else out = k;
    }
    if (shared == 1) return !vertex_in_chart(g, v[(in + 2) % 3], chart);
    if (shared == 2) return !edge_in_chart(g, v[out], v[(out + 1) % 3], chart);
    return false;
}

/* ------------------------------------------------------------------------- */
/* Growth                                                                    */
/* ------------------------------------------------------------------------- */

typedef struct { float cost; uint32_t face; } heap_item;
typedef struct { heap_item *items; size_t count, capacity; } heap;

static bool heap_less(heap_item a, heap_item b)
{
    return a.cost != b.cost ? a.cost < b.cost : a.face < b.face;
}

static bool heap_push(heap *h, float cost, uint32_t face)
{
    heap_item item = {cost, face};
    size_t i;
    if (h->count == h->capacity) {
        size_t capacity = h->capacity ? 2 * h->capacity : 256;
        heap_item *grown = (heap_item *)realloc(h->items, capacity * sizeof(*grown));
        if (!grown) return false;
        h->items = grown;
        h->capacity = capacity;
    }
    for (i = h->count++; i > 0 && heap_less(item, h->items[(i - 1) / 2]); i = (i - 1) / 2)
        h->items[i] = h->items[(i - 1) / 2];
    h->items[i] = item;
    return true;
}

static heap_item heap_pop(heap *h)
{
    heap_item top = h->items[0];
    heap_item last = h->items[--h->count];
    size_t i = 0;
    for (;;) {
        size_t child = 2 * i + 1;
        if (child >= h->count) break;
        if (child + 1 < h->count && heap_less(h->items[child + 1], h->items[child])) child++;
        if (!heap_less(h->items[child], last)) break;
        h->items[i] = h->items[child];
        i = child;
    }
    h->items[i] = last;
    return top;
}

static geomlib_vec3 face_center(const geomlib_trimesh *mesh, uint32_t t)
{
    const uint32_t *v = &mesh->indices[3 * (size_t)t];
    return geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(mesh->vertices[v[0]],
                                                              mesh->vertices[v[1]]),
                                             mesh->vertices[v[2]]), 1.0f / 3.0f);
}

/* Grow a disk from a face of chart `from` and label it `chart`. Faces closest to the seed
 * go first, which keeps charts round: ragged ones overlap themselves when unfolded. With
 * `limit` > -1 faces must lie within that cosine of the mean normal, and ways over faces
 * that turn away from it count as longer. */
static int grow_disk(geomlib_chart_graph *g, heap *h, uint32_t seed, uint32_t from, uint32_t chart,
                     float limit, size_t budget, uint32_t *members, size_t *count)
{
    geomlib_vec3 sum = {0, 0, 0};
    size_t n = 0;
    h->count = 0;
    if (!heap_push(h, 0.0f, seed)) return GEOMLIB_MESH_ERROR_MEMORY;
    while (h->count && n < budget) {
        heap_item top = heap_pop(h);
        uint32_t t = top.face;
        geomlib_vec3 center;
        if (g->label[t] != from) continue;
        if (n && !can_add(g, t, chart)) continue;
        if (n && limit > -1.0f) {
            float length = geomlib_vec3_length(sum);
            if (!(geomlib_vec3_dot(sum, g->normal[t]) >= limit * length)) continue;
        }
        g->label[t] = chart;
        members[n++] = t;
        sum = geomlib_vec3_add(sum, geomlib_vec3_mul(g->normal[t], g->area[t]));
        center = face_center(g->mesh, t);
        for (int k = 0; k < 3; ++k) {
            uint32_t c = g->twin[3 * (size_t)t + k];
            float cost;
            if (c == NONE || g->label[c / 3] != from) continue;
            cost = geomlib_vec3_length(geomlib_vec3_sub(face_center(g->mesh, c / 3), center));
            if (limit > -1.0f)
                cost *= 5.0f - 4.0f * geomlib_vec3_dot(sum, g->normal[c / 3]) /
                                   fmaxf(geomlib_vec3_length(sum), 1e-30f);
            cost += top.cost;
            if (!isfinite(cost)) cost = 0.0f;
            if (!heap_push(h, cost, c / 3)) return GEOMLIB_MESH_ERROR_MEMORY;
        }
    }
    *count = n;
    return GEOMLIB_MESH_SUCCESS;
}

/* Hand faces that stick out between two sides of one other chart to that chart. Every
 * move shortens the borders by an edge, so this ends. */
static void trim_borders(geomlib_chart_graph *g, uint32_t *sizes)
{
    size_t nt = g->mesh->triangle_count;
    for (bool changed = true; changed;) {
        changed = false;
        for (size_t t = 0; t < nt; ++t) {
            uint32_t own = g->label[t], other = NONE;
            int kept = 0, away = 0;
            if (own >= NONE - 1 || sizes[own] < 2) continue;
            for (int k = 0; k < 3; ++k) {
                uint32_t c = g->twin[3 * t + k], l = c == NONE ? NONE : g->label[c / 3];
                if (l == own) kept++;
                else if (l != NONE && (other == NONE || other == l)) { other = l; away++; }
            }
            if (kept != 1 || away != 2 || other == NONE - 1 || !can_add(g, (uint32_t)t, other)) continue;
            g->label[t] = other;
            sizes[own]--;
            sizes[other]++;
            changed = true;
        }
    }
}

int geomlib_atlas_split_faces(geomlib_chart_graph *g, const uint32_t *faces, size_t count,
                              geomlib_atlas *atlas)
{
    const uint32_t from = NONE - 1;
    uint32_t *members = (uint32_t *)malloc(count * sizeof(uint32_t));
    heap h = {0};
    uint32_t seed = faces[0];
    float farthest = -1.0f;
    geomlib_vec3 center = face_center(g->mesh, faces[0]);
    int rc = members ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_MEMORY;

    /* Start at one end */
    for (size_t i = 0; i < count; ++i) {
        float d = geomlib_vec3_length(geomlib_vec3_sub(face_center(g->mesh, faces[i]), center));
        g->label[faces[i]] = from;
        if (d > farthest) { farthest = d; seed = faces[i]; }
    }
    for (size_t i = 0; rc == GEOMLIB_MESH_SUCCESS && i <= count; ++i) {
        size_t n = 0;
        if (i) {
            seed = faces[i - 1];
            if (g->label[seed] != from) continue;
        }
        rc = grow_disk(g, &h, seed, from, (uint32_t)atlas->chart_count, -1.0f,
                       i ? count : (count + 1) / 2, members, &n);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = geomlib_atlas_add_chart(atlas, members, n);
    }
    free(members);
    free(h.items);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* Merging                                                                   */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint32_t *faces;
    size_t count, capacity;
    double area, debt;       /* debt: area added since the chart was last flattened */
    uint32_t stamp;          /* changes with the faces */
    bool alive;
} part;

typedef struct { uint32_t chart; double length, facing, score; } neighbor;

typedef struct { uint64_t *keys; size_t count, mask; } key_set;

static size_t key_slot(const key_set *s, uint64_t key)
{
    uint64_t h = key * 0x9e3779b97f4a7c15u;
    size_t i = (size_t)(h ^ (h >> 32)) & s->mask;
    while (s->keys[i] && s->keys[i] != key) i = (i + 1) & s->mask;
    return i;
}

static bool key_has(const key_set *s, uint64_t key)
{
    return s->keys && s->keys[key_slot(s, key)] == key;
}

static bool key_add(key_set *s, uint64_t key)
{
    if (!s->keys || 2 * (s->count + 1) > s->mask) {
        key_set grown = {NULL, 0, s->keys ? 2 * s->mask + 1 : 1023};
        grown.keys = (uint64_t *)calloc(grown.mask + 1, sizeof(uint64_t));
        if (!grown.keys) return false;
        for (size_t i = 0; s->keys && i <= s->mask; ++i)
            if (s->keys[i]) { grown.keys[key_slot(&grown, s->keys[i])] = s->keys[i]; grown.count++; }
        free(s->keys);
        *s = grown;
    }
    s->keys[key_slot(s, key)] = key;
    s->count++;
    return true;
}

static uint64_t pair_key(const part *a, const part *b)
{
    uint32_t x = a->stamp, y = b->stamp;
    return x < y ? ((uint64_t)x << 32) | y : ((uint64_t)y << 32) | x;
}

/* Whether two disks make one: their common border must be a single path, and they must
 * not touch anywhere else. Looks at the smaller chart only. `flags` holds a zero per
 * vertex, before and after. */
static bool can_merge(const geomlib_chart_graph *g, const part *small_part, uint32_t s, uint32_t b,
                      uint8_t *flags)
{
    const uint32_t *idx = g->mesh->indices;
    size_t shared = 0, border = 0, starts = 0;
    bool ok = true;
    for (size_t i = 0; i < small_part->count; ++i)
        for (uint32_t c = 3 * small_part->faces[i], e = c + 3; c < e; ++c) {
            uint32_t other = g->twin[c] == NONE ? NONE : g->label[g->twin[c] / 3];
            if (other == s) continue;
            border++;
            if (other == b) {
                shared++;
                flags[idx[c]] |= 1;                /* leaves on the common border */
                flags[idx[next_corner(c)]] |= 2;   /* arrives on it */
            } else if (edge_in_chart(g, idx[c], idx[next_corner(c)], b)) {
                ok = false;
            }
        }
    if (!shared || shared == border) ok = false;
    for (size_t i = 0; i < small_part->count; ++i)
        for (uint32_t c = 3 * small_part->faces[i], e = c + 3; c < e; ++c) {
            uint32_t other = g->twin[c] == NONE ? NONE : g->label[g->twin[c] / 3];
            if (other == s) continue;
            if (flags[idx[c]] == 1) starts++;
            if (ok && !flags[idx[c]] && vertex_in_chart(g, idx[c], b)) ok = false;
        }
    for (size_t i = 0; i < small_part->count; ++i)
        for (int k = 0; k < 3; ++k) flags[idx[3 * (size_t)small_part->faces[i] + k]] = 0;
    return ok && starts == 1;
}

static int compare_neighbors(const void *pa, const void *pb)
{
    const neighbor *a = (const neighbor *)pa, *b = (const neighbor *)pb;
    if (a->score != b->score) return a->score > b->score ? -1 : 1;
    return a->chart < b->chart ? -1 : a->chart > b->chart;
}

typedef struct { double area; uint32_t chart; } by_area;

static int compare_area(const void *pa, const void *pb)
{
    const by_area *a = (const by_area *)pa, *b = (const by_area *)pb;
    if (a->area != b->area) return a->area < b->area ? -1 : 1;
    return a->chart < b->chart ? -1 : a->chart > b->chart;
}

typedef struct {
    geomlib_chart_graph *g;
    part *parts;
    size_t count;
    uint8_t *flags;
    uint32_t *local, *faces;
    uint32_t *slot;          /* per chart: index in `near_by` or NONE */
    neighbor *near_by;
    key_set failed;
    uint32_t stamp;
    float max_stretch, crease;
} merger;

static size_t find_neighbors(merger *m, uint32_t s)
{
    const geomlib_chart_graph *g = m->g;
    const part *p = &m->parts[s];
    double border = 0.0;
    size_t n = 0;
    for (size_t i = 0; i < p->count; ++i)
        for (uint32_t c = 3 * p->faces[i], e = c + 3; c < e; ++c) {
            uint32_t t = g->twin[c] == NONE ? NONE : g->twin[c] / 3, other;
            double length;
            if (t != NONE && g->label[t] == s) continue;
            length = geomlib_vec3_length(geomlib_vec3_sub(
                g->mesh->vertices[g->mesh->indices[c]],
                g->mesh->vertices[g->mesh->indices[next_corner(c)]]));
            border += length;
            if (t == NONE) continue;
            other = g->label[t];
            if (m->slot[other] == NONE) {
                m->slot[other] = (uint32_t)n;
                m->near_by[n++] = (neighbor){other, 0.0, 0.0, 0.0};
            }
            m->near_by[m->slot[other]].length += length;
            m->near_by[m->slot[other]].facing +=
                length * geomlib_vec3_dot(g->normal[c / 3], g->normal[t]);
        }
    for (size_t i = 0; i < n; ++i) {
        neighbor *q = &m->near_by[i];
        m->slot[q->chart] = NONE;
        q->facing = q->length > 0.0 ? q->facing / q->length : 1.0;
        q->score = border > 0.0 ? q->length / border * (0.25 + fmax(q->facing, 0.0)) : 0.0;
        if (!isfinite(q->score)) q->score = 0.0;
    }
    qsort(m->near_by, n, sizeof(neighbor), compare_neighbors);
    return n;
}

static int join(merger *m, uint32_t a, uint32_t b)
{
    part *big = &m->parts[a], *add = &m->parts[b];
    size_t total = big->count + add->count;
    if (total > big->capacity) {
        size_t capacity = total + total / 2;
        uint32_t *grown = (uint32_t *)realloc(big->faces, capacity * sizeof(uint32_t));
        if (!grown) return GEOMLIB_MESH_ERROR_MEMORY;
        big->faces = grown;
        big->capacity = capacity;
    }
    memcpy(big->faces + big->count, add->faces, add->count * sizeof(uint32_t));
    for (size_t i = 0; i < add->count; ++i) m->g->label[add->faces[i]] = a;
    big->count = total;
    big->area += add->area;
    big->stamp = ++m->stamp;
    free(add->faces);
    memset(add, 0, sizeof(*add));
    return GEOMLIB_MESH_SUCCESS;
}

/* Join the chart to one of its neighbors if possible. */
static int merge_one(merger *m, uint32_t s, bool *merged)
{
    size_t n = find_neighbors(m, s);
    *merged = false;
    for (size_t i = 0; i < n; ++i) {
        uint32_t o = m->near_by[i].chart, a, b;
        part *big, *add;
        uint64_t key = pair_key(&m->parts[s], &m->parts[o]);
        double debt;
        bool ok = m->near_by[i].facing >= m->crease && !key_has(&m->failed, key);
        if (!ok) continue;
        a = m->parts[s].count > m->parts[o].count ? s : o;
        b = a == s ? o : s;
        big = &m->parts[a];
        add = &m->parts[b];
        ok = can_merge(m->g, add, b, a, m->flags);
        /* Crumbs join without a trial map until they add up. The final map is always
         * checked, so a wrong guess here costs a split. */
        debt = big->debt + add->debt + add->area;
        if (ok && (add->area > 0.02 * big->area || debt > 0.1 * big->area)) {
            int rc;
            memcpy(m->faces, big->faces, big->count * sizeof(uint32_t));
            memcpy(m->faces + big->count, add->faces, add->count * sizeof(uint32_t));
            rc = geomlib_atlas_can_flatten(m->g->mesh, m->faces, big->count + add->count,
                                           m->max_stretch, m->local, &ok);
            if (rc != GEOMLIB_MESH_SUCCESS) return rc;
            debt = 0.0;
        }
        if (!ok) {
            if (!key_add(&m->failed, key)) return GEOMLIB_MESH_ERROR_MEMORY;
            continue;
        }
        *merged = true;
        big->debt = debt;
        return join(m, a, b);
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_atlas_segment_merge(const geomlib_trimesh *mesh, const geomlib_atlas_params *params,
                                geomlib_atlas *atlas)
{
    size_t nt = mesh->triangle_count, capacity = 0;
    geomlib_chart_graph g;
    merger m;
    heap h = {0};
    by_area *order = NULL;
    float limit = cosf(params->normal_threshold * (float)M_PI / 180.0f);
    int rc = geomlib_chart_graph_init(&g, mesh, params->face_labels);

    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    memset(&m, 0, sizeof(m));
    m.g = &g;
    m.max_stretch = params->distortion_threshold;
    m.crease = params->crease_angle > 0.0f ? cosf(params->crease_angle * (float)M_PI / 180.0f)
                                           : -2.0f;
    m.faces = (uint32_t *)malloc(nt * sizeof(uint32_t));
    m.local = (uint32_t *)malloc((mesh->vertex_count + 1) * sizeof(uint32_t));
    m.flags = (uint8_t *)calloc(mesh->vertex_count + 1, 1);
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!m.faces || !m.local || !m.flags) goto done;
    memset(m.local, 0xff, mesh->vertex_count * sizeof(uint32_t));

    if (!(limit > 0.0f)) limit = 0.0f;
    for (size_t seed = 0; seed < nt; ++seed) {
        size_t n = 0;
        part *p;
        if (g.label[seed] != NONE) continue;
        if (m.count == capacity) {
            size_t grown_capacity = capacity ? 2 * capacity : 256;
            part *grown = (part *)realloc(m.parts, grown_capacity * sizeof(part));
            if (!grown) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            m.parts = grown;
            capacity = grown_capacity;
        }
        p = &m.parts[m.count];
        memset(p, 0, sizeof(*p));
        rc = grow_disk(&g, &h, (uint32_t)seed, NONE, (uint32_t)m.count, limit, nt, m.faces, &n);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        m.count++;
        p->count = n;
    }
    m.slot = (uint32_t *)malloc(m.count * sizeof(uint32_t));
    if (!m.slot) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (size_t c = 0; c < m.count; ++c) m.slot[c] = (uint32_t)m.parts[c].count;
    trim_borders(&g, m.slot);
    for (size_t c = 0; c < m.count; ++c) {
        part *p = &m.parts[c];
        p->capacity = m.slot[c];
        p->count = 0;
        p->alive = true;
        p->stamp = ++m.stamp;
        p->faces = (uint32_t *)malloc(p->capacity * sizeof(uint32_t));
        if (!p->faces) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    }
    for (size_t t = 0; t < nt; ++t) {
        part *p = &m.parts[g.label[t]];
        p->faces[p->count++] = (uint32_t)t;
        p->area += g.area[t];
    }

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    m.near_by = (neighbor *)malloc(m.count * sizeof(neighbor));
    order = (by_area *)malloc(m.count * sizeof(by_area));
    if (!m.slot || !m.near_by || !order) goto done;
    memset(m.slot, 0xff, m.count * sizeof(uint32_t));
    for (bool changed = true; changed;) {
        size_t n = 0;
        changed = false;
        for (size_t c = 0; c < m.count; ++c)
            if (m.parts[c].alive) order[n++] = (by_area){m.parts[c].area, (uint32_t)c};
        qsort(order, n, sizeof(*order), compare_area);
        for (size_t i = 0; i < n; ++i) {
            bool merged;
            if (!m.parts[order[i].chart].alive) continue;
            rc = merge_one(&m, order[i].chart, &merged);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
            changed |= merged;
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
    for (size_t c = 0; c < m.count && rc == GEOMLIB_MESH_SUCCESS; ++c)
        if (m.parts[c].alive) rc = geomlib_atlas_add_chart(atlas, m.parts[c].faces, m.parts[c].count);

done:
    for (size_t c = 0; c < m.count; ++c) free(m.parts[c].faces);
    free(m.parts); free(m.faces); free(m.local); free(m.flags); free(m.slot); free(m.near_by);
    free(m.failed.keys); free(order); free(h.items);
    geomlib_chart_graph_free(&g);
    return rc;
}
