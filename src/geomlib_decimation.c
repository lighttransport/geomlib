/*
 * geomlib - QEM Decimation Implementation
 * Quadric-error edge-collapse decimation (Garland-Heckbert)
 */

#include "geomlib/geomlib_decimation.h"
#include "geomlib_corners.h"
#include "geomlib/geomlib_healing.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* Create default decimation parameters */
geomlib_decimation_params geomlib_decimation_params_default(float target_reduction) {
    geomlib_decimation_params params;
    params.target_reduction = target_reduction;
    params.target_vertex_count = 0;
    params.target_triangle_count = 0;
    params.max_error = 0.0f;  /* No limit */
    params.preserve_boundaries = true;
    params.preserve_topology = true;
    params.boundary_weight = 1000.0f;
    return params;
}

/* Initialize a quadric from a plane */
geomlib_quadric geomlib_quadric_from_plane(float a, float b, float c, float d) {
    geomlib_quadric q;
    q.a2 = a * a;
    q.ab = a * b;
    q.ac = a * c;
    q.ad = a * d;
    q.b2 = b * b;
    q.bc = b * c;
    q.bd = b * d;
    q.c2 = c * c;
    q.cd = c * d;
    q.d2 = d * d;
    return q;
}

/* Add two quadrics */
geomlib_quadric geomlib_quadric_add(geomlib_quadric q1, geomlib_quadric q2) {
    geomlib_quadric result;
    result.a2 = q1.a2 + q2.a2;
    result.ab = q1.ab + q2.ab;
    result.ac = q1.ac + q2.ac;
    result.ad = q1.ad + q2.ad;
    result.b2 = q1.b2 + q2.b2;
    result.bc = q1.bc + q2.bc;
    result.bd = q1.bd + q2.bd;
    result.c2 = q1.c2 + q2.c2;
    result.cd = q1.cd + q2.cd;
    result.d2 = q1.d2 + q2.d2;
    return result;
}

/* Compute quadric error for a vertex position */
double geomlib_quadric_error(geomlib_quadric q, geomlib_vec3 v) {
    double x = v.x, y = v.y, z = v.z;

    double error =
        q.a2 * x * x + 2.0 * q.ab * x * y + 2.0 * q.ac * x * z + 2.0 * q.ad * x +
        q.b2 * y * y + 2.0 * q.bc * y * z + 2.0 * q.bd * y +
        q.c2 * z * z + 2.0 * q.cd * z +
        q.d2;

    return error;
}

/* ============================================================================
 * Quadric error edge-collapse decimation
 * ============================================================================ */

/* Solve the quadric for its optimal position, falling back to the endpoints and midpoint. */
static geomlib_vec3 qem_optimal_position(geomlib_quadric q, geomlib_vec3 a, geomlib_vec3 b,
                                         double *cost) {
    double a2 = q.a2, ab = q.ab, ac = q.ac, b2 = q.b2, bc = q.bc, c2 = q.c2;
    double det = a2 * (b2 * c2 - bc * bc) - ab * (ab * c2 - bc * ac) +
                 ac * (ab * bc - b2 * ac);
    if (fabs(det) > 1e-18) {
        double r0 = -q.ad, r1 = -q.bd, r2 = -q.cd;
        double x = (r0 * (b2 * c2 - bc * bc) - ab * (r1 * c2 - bc * r2) +
                    ac * (r1 * bc - b2 * r2)) / det;
        double y = (a2 * (r1 * c2 - bc * r2) - r0 * (ab * c2 - bc * ac) +
                    ac * (ab * r2 - r1 * ac)) / det;
        double z = (a2 * (b2 * r2 - r1 * bc) - ab * (ab * r2 - r1 * ac) +
                    r0 * (ab * bc - b2 * ac)) / det;
        if (isfinite(x) && isfinite(y) && isfinite(z)) {
            geomlib_vec3 point = {(float)x, (float)y, (float)z};
            *cost = geomlib_quadric_error(q, point);
            if (isfinite(*cost)) return point;
        }
    }
    geomlib_vec3 midpoint = geomlib_vec3_mul(geomlib_vec3_add(a, b), 0.5f);
    geomlib_vec3 candidates[3] = {a, b, midpoint};
    geomlib_vec3 best = midpoint;
    double best_cost = DBL_MAX;
    for (int i = 0; i < 3; i++) {
        double value = geomlib_quadric_error(q, candidates[i]);
        if (value < best_cost) { best_cost = value; best = candidates[i]; }
    }
    *cost = best_cost;
    return best;
}

typedef struct qem_face {
    uint32_t key[3];
    uint32_t v[3];
    size_t order;
} qem_face;

static int compare_qem_faces(const void *left, const void *right) {
    const qem_face *x = left, *y = right;
    for (int i = 0; i < 3; i++)
        if (x->key[i] != y->key[i]) return x->key[i] < y->key[i] ? -1 : 1;
    return (x->order > y->order) - (x->order < y->order);
}

static void qem_sort3(const uint32_t v[3], uint32_t key[3]) {
    memcpy(key, v, 3 * sizeof(*key));
    for (int i = 0; i < 3; i++)
        for (int j = i + 1; j < 3; j++)
            if (key[j] < key[i]) {
                uint32_t swap = key[i];
                key[i] = key[j];
                key[j] = swap;
            }
}

static bool qem_key_less(const uint32_t x[3], const uint32_t y[3]) {
    for (int i = 0; i < 3; i++) if (x[i] != y[i]) return x[i] < y[i];
    return false;
}

typedef struct qem_state {
    geomlib_trimesh *mesh;
    const geomlib_decimation_params *params;
    geomlib_quadric *quadrics;
    geomlib_corners table;
    geomlib_heap heap;
    uint32_t *mark, stamp;      /* per vertex: visited when equal to stamp */
    uint32_t *ring;             /* scratch, one entry per vertex */
    uint8_t *parked;            /* per vertex: has edges that could not collapse */
    uint8_t *boundary;          /* per vertex: 0, 1 or QEM_UNKNOWN */
    size_t live_triangles;
    bool weighted_borders;      /* flat faces could fold over the fixed outline */
} qem_state;

enum { QEM_UNKNOWN = 2 };

static void qem_next_stamp(qem_state *s) {
    if (++s->stamp == 0) {
        memset(s->mark, 0, s->mesh->vertex_count * sizeof(*s->mark));
        s->stamp = 1;
    }
}

/* Best position and cost for collapsing the edge a < b. */
static bool qem_edge_cost(const qem_state *s, uint32_t a, uint32_t b,
                          geomlib_vec3 *target, double *cost) {
    geomlib_quadric sum = geomlib_quadric_add(s->quadrics[a], s->quadrics[b]);
    *target = qem_optimal_position(sum, s->mesh->vertices[a], s->mesh->vertices[b], cost);
    if (!isfinite(*cost)) return false;
    if (*cost < 0.0) *cost = 0.0;
    return !(s->params->max_error > 0.0f && *cost > s->params->max_error) && *cost < DBL_MAX;
}

/* Order among edges of equal cost: the shorter first, then the lower a. On flat
 * ground every cost is zero, and by index alone one vertex would take in all
 * others. The bits of a float that is not negative sort like the float. */
static uint64_t qem_edge_tie(const qem_state *s, uint32_t a, uint32_t b) {
    geomlib_vec3 p = s->mesh->vertices[a], q = s->mesh->vertices[b];
    double x = (double)p.x - q.x, y = (double)p.y - q.y, z = (double)p.z - q.z;
    float length = (float)sqrt(x * x + y * y + z * z);
    uint32_t bits;
    memcpy(&bits, &length, sizeof(bits));
    return (uint64_t)bits << 32 | a;
}

/* Queue the edges of vertex v, or only those that were set aside. */
static bool qem_push_edges(qem_state *s, uint32_t v, bool only_parked) {
    const uint32_t *indices = s->mesh->indices;
    qem_next_stamp(s);
    for (uint32_t c = s->table.first[v]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t others[2] = {indices[geomlib_corner_next(c)], indices[geomlib_corner_prev(c)]};
        for (int k = 0; k < 2; k++) {
            uint32_t o = others[k];
            geomlib_heap_entry entry;
            geomlib_vec3 target;
            if (o == v || s->mark[o] == s->stamp) continue;
            s->mark[o] = s->stamp;
            if (only_parked && !s->parked[o]) continue;
            entry.data[0] = v < o ? v : o;
            entry.data[1] = v < o ? o : v;
            if (!qem_edge_cost(s, entry.data[0], entry.data[1], &target, &entry.key)) continue;
            entry.tie = qem_edge_tie(s, entry.data[0], entry.data[1]);
            if (!geomlib_heap_push(&s->heap, entry)) return false;
        }
    }
    return true;
}

/* Cached, as a vertex with many neighbors is asked about often. */
static bool qem_on_boundary(qem_state *s, uint32_t v) {
    if (s->boundary[v] == QEM_UNKNOWN)
        s->boundary[v] = geomlib_corners_on_boundary(&s->table, s->mesh->indices, v);
    return s->boundary[v] != 0;
}

/* Whether merging a and b keeps the surface as it is connected: no new holes,
 * no edges with three faces, no pinched vertices and no lost parts. The ends may
 * have only the vertices opposite the edge as common neighbors, and those may
 * not be connected. The outside of a border acts like one more vertex that all
 * border vertices are connected to. */
static bool qem_keeps_topology(qem_state *s, uint32_t a, uint32_t b, size_t faces,
                               const uint32_t halves[2]) {
    const uint32_t *indices = s->mesh->indices;
    uint32_t unused[2], x = indices[geomlib_corner_prev(halves[0])], y = x;
    if (faces == 2) {
        y = indices[geomlib_corner_prev(halves[1])];
        if (x == y || geomlib_corners_edge(&s->table, indices, x, y, unused)) return false;
        if (qem_on_boundary(s, a) && qem_on_boundary(s, b)) return false;
    } else if (geomlib_corners_edge(&s->table, indices, a, x, unused) == 1 &&
               geomlib_corners_edge(&s->table, indices, b, x, unused) == 1) {
        return false;
    }
    if (s->table.degree[b] < s->table.degree[a]) { uint32_t swap = a; a = b; b = swap; }
    for (uint32_t c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t others[2] = {indices[geomlib_corner_next(c)], indices[geomlib_corner_prev(c)]};
        for (int k = 0; k < 2; k++)
            if (others[k] != a && others[k] != b && others[k] != x && others[k] != y &&
                geomlib_corners_edge(&s->table, indices, b, others[k], unused)) return false;
    }
    return true;
}

/* Whether moving a and b to `target` turns one of the remaining faces over. */
static bool qem_turns_face(const qem_state *s, uint32_t a, uint32_t b, geomlib_vec3 target) {
    uint32_t ends[2] = {a, b};
    for (int k = 0; k < 2; k++)
        for (uint32_t c = s->table.first[ends[k]]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
            uint32_t v = s->mesh->indices[geomlib_corner_next(c)];
            uint32_t w = s->mesh->indices[geomlib_corner_prev(c)];
            if (v == ends[1 - k] || w == ends[1 - k]) continue;
            geomlib_vec3 p = s->mesh->vertices[v], side = geomlib_vec3_sub(s->mesh->vertices[w], p);
            geomlib_vec3 before = geomlib_vec3_cross(
                side, geomlib_vec3_sub(s->mesh->vertices[ends[k]], p));
            geomlib_vec3 after = geomlib_vec3_cross(side, geomlib_vec3_sub(target, p));
            if (geomlib_vec3_length(before) > 0.0f && !(geomlib_vec3_dot(before, after) > 0.0f))
                return true;
        }
    return false;
}

/* If collapsing to `target` would turn a face over, look for another position
 * that is as good: on flat ground many are. */
static bool qem_avoid_folds(const qem_state *s, uint32_t a, uint32_t b, geomlib_vec3 *target,
                            double *cost) {
    if (!qem_turns_face(s, a, b, *target)) return true;
    geomlib_vec3 p = s->mesh->vertices[a], q = s->mesh->vertices[b], side = geomlib_vec3_sub(p, q);
    geomlib_vec3 candidates[3] = {p, q, geomlib_vec3_mul(geomlib_vec3_add(p, q), 0.5f)};
    geomlib_quadric sum = geomlib_quadric_add(s->quadrics[a], s->quadrics[b]);
    double limit = *cost + 1e-6 * geomlib_vec3_dot(side, side);
    for (int i = 0; i < 3; i++) {
        double value = geomlib_quadric_error(sum, candidates[i]);
        if (!(value <= limit) || qem_turns_face(s, a, b, candidates[i])) continue;
        *target = candidates[i];
        *cost = value > 0.0 ? value : 0.0;
        return true;
    }
    return false;
}

static bool qem_can_collapse(qem_state *s, uint32_t a, uint32_t b) {
    uint32_t halves[2];
    size_t faces = geomlib_corners_edge(&s->table, s->mesh->indices, a, b, halves);
    if (faces == 0 || faces > 2) return false;
    if (s->params->preserve_boundaries && (qem_on_boundary(s, a) || qem_on_boundary(s, b)))
        return false;
    return !s->params->preserve_topology || qem_keeps_topology(s, a, b, faces, halves);
}

/* Cheapest edge that may collapse. Edges that may not collapse now are set aside
 * until something around them changes. */
static bool qem_next_edge(qem_state *s, uint32_t *a, uint32_t *b, geomlib_vec3 *target,
                          double *cost) {
    geomlib_heap_entry entry;
    uint32_t halves[2];
    while (geomlib_heap_pop(&s->heap, &entry)) {
        *a = entry.data[0];
        *b = entry.data[1];
        if (!geomlib_corners_edge(&s->table, s->mesh->indices, *a, *b, halves)) continue;
        /* Entries from before a change to a or b are followed by a new one. */
        if (!qem_edge_cost(s, *a, *b, target, cost) || *cost != entry.key ||
            qem_edge_tie(s, *a, *b) != entry.tie) continue;
        if (qem_can_collapse(s, *a, *b) &&
            (!s->weighted_borders || qem_avoid_folds(s, *a, *b, target, cost))) return true;
        s->parked[*a] = s->parked[*b] = 1;
    }
    return false;
}

/* Take a triangle out of the table, leaving its three corners equal. */
static void qem_remove_triangle(qem_state *s, uint32_t t) {
    uint32_t *v = s->mesh->indices + (size_t)t * 3;
    for (uint32_t j = 0; j < 3; j++) geomlib_corners_unlink(&s->table, t * 3 + j, v[j]);
    v[1] = v[2] = v[0];
    s->live_triangles--;
}

/* Move every corner of `drop` to `keep`. Triangles that lose their area go. Of
 * two with the same vertices, the one whose sorted vertices came first stays. */
static void qem_merge_vertices(qem_state *s, uint32_t keep, uint32_t drop, bool find_repeats) {
    uint32_t *indices = s->mesh->indices, c;
    while ((c = s->table.first[drop]) != GEOMLIB_NO_CORNER) {
        uint32_t t = c / 3, key[3], old_key[3];
        qem_sort3(indices + (size_t)t * 3, old_key);
        geomlib_corners_unlink(&s->table, c, drop);
        indices[c] = keep;
        geomlib_corners_link(&s->table, c, keep);
        if (indices[geomlib_corner_next(c)] == keep || indices[geomlib_corner_prev(c)] == keep) {
            qem_remove_triangle(s, t);
            continue;
        }
        if (!find_repeats) continue;
        qem_sort3(indices + (size_t)t * 3, key);
        /* A repeat also touches the other two vertices; `keep` may touch many. */
        uint32_t p = indices[geomlib_corner_next(c)], q = indices[geomlib_corner_prev(c)];
        if (s->table.degree[q] < s->table.degree[p]) p = q;
        for (uint32_t o = s->table.first[p]; o != GEOMLIB_NO_CORNER; o = s->table.next[o]) {
            uint32_t other[3];
            if (o / 3 == t) continue;
            qem_sort3(indices + (size_t)(o / 3) * 3, other);
            if (memcmp(other, key, sizeof(key)) != 0) continue;
            qem_remove_triangle(s, qem_key_less(old_key, other) ? o / 3 : t);
            break;
        }
    }
}

/* Drop triangles without area and repeated ones, and sort by vertices. */
static bool qem_clean_triangles(geomlib_trimesh *mesh) {
    size_t count = 0, unique = 0;
    qem_face *list = malloc((mesh->triangle_count ? mesh->triangle_count : 1) * sizeof(*list));
    if (!list) return false;
    for (size_t t = 0; t < mesh->triangle_count; t++) {
        const uint32_t *v = mesh->indices + t * 3;
        if (v[0] == v[1] || v[1] == v[2] || v[2] == v[0]) continue;
        memcpy(list[count].v, v, 3 * sizeof(*v));
        qem_sort3(v, list[count].key);
        list[count].order = t;
        count++;
    }
    qsort(list, count, sizeof(*list), compare_qem_faces);
    for (size_t t = 0; t < count; t++) {
        if (t && memcmp(list[t - 1].key, list[t].key, sizeof(list[t].key)) == 0) continue;
        memcpy(mesh->indices + unique * 3, list[t].v, sizeof(list[t].v));
        unique++;
    }
    mesh->triangle_count = unique;
    free(list);
    return true;
}

static bool qem_start(qem_state *s) {
    s->heap.count = 0;
    s->live_triangles = s->mesh->triangle_count;
    memset(s->parked, 0, s->mesh->vertex_count);
    memset(s->boundary, QEM_UNKNOWN, s->mesh->vertex_count);
    if (!geomlib_corners_build(&s->table, s->mesh->indices, s->mesh->triangle_count,
                               s->mesh->vertex_count)) return false;
    for (size_t v = 0; v < s->mesh->vertex_count; v++)
        if (!qem_push_edges(s, (uint32_t)v, false)) return false;
    return true;
}

/* Vertices around a and b, without a and b themselves. */
static size_t qem_collect_ring(qem_state *s, uint32_t a, uint32_t b) {
    const uint32_t *indices = s->mesh->indices;
    uint32_t ends[2] = {a, b};
    size_t count = 0;
    qem_next_stamp(s);
    s->mark[a] = s->mark[b] = s->stamp;
    for (int k = 0; k < 2; k++)
        for (uint32_t c = s->table.first[ends[k]]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
            uint32_t others[2] = {indices[geomlib_corner_next(c)], indices[geomlib_corner_prev(c)]};
            for (int o = 0; o < 2; o++)
                if (s->mark[others[o]] != s->stamp) {
                    s->mark[others[o]] = s->stamp;
                    s->ring[count++] = others[o];
                }
        }
    return count;
}

static void qem_free(qem_state *s) {
    free(s->heap.entries);
    free(s->mark);
    free(s->ring);
    free(s->parked);
    free(s->boundary);
    geomlib_corners_free(&s->table);
    memset(s, 0, sizeof(*s));
}

/* Give every border edge a plane through it at a right angle to its face, so that
 * pulling the border inward costs weight times the squared distance. */
static bool qem_add_border_planes(const geomlib_trimesh *mesh, float weight,
                                  geomlib_quadric *quadrics) {
    const uint32_t *indices = mesh->indices;
    geomlib_corners table = {0};
    float scale = sqrtf(weight);
    if (!geomlib_corners_build(&table, indices, mesh->triangle_count, mesh->vertex_count)) {
        geomlib_corners_free(&table);
        return false;
    }
    for (uint32_t c = 0; c < mesh->triangle_count * 3; c++) {
        uint32_t a = indices[c], b = indices[geomlib_corner_next(c)], halves[2];
        if (a == b || geomlib_corners_edge(&table, indices, a, b, halves) != 1) continue;
        geomlib_vec3 p = mesh->vertices[a], along = geomlib_vec3_sub(mesh->vertices[b], p);
        geomlib_vec3 face = geomlib_vec3_cross(
            along, geomlib_vec3_sub(mesh->vertices[indices[geomlib_corner_prev(c)]], p));
        geomlib_vec3 n = geomlib_vec3_mul(
            geomlib_vec3_normalize(geomlib_vec3_cross(along, geomlib_vec3_normalize(face))), scale);
        geomlib_quadric plane = geomlib_quadric_from_plane(n.x, n.y, n.z, -geomlib_vec3_dot(n, p));
        quadrics[a] = geomlib_quadric_add(quadrics[a], plane);
        quadrics[b] = geomlib_quadric_add(quadrics[b], plane);
    }
    geomlib_corners_free(&table);
    return true;
}

int geomlib_decimate_qem(
    geomlib_trimesh *mesh,
    const geomlib_decimation_params *params,
    geomlib_decimation_stats *stats
) {
    if (!mesh || !params) return GEOMLIB_MESH_ERROR_INVALID;
    if (mesh->triangle_count > GEOMLIB_CORNERS_MAX_TRIANGLES) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < mesh->triangle_count * 3; i++)
        if (mesh->indices[i] >= mesh->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;

    size_t original_vertices = mesh->vertex_count;
    size_t original_triangles = mesh->triangle_count;
    size_t target_triangles;
    if (params->target_triangle_count > 0) {
        target_triangles = params->target_triangle_count;
    } else if (params->target_vertex_count > 0) {
        target_triangles = params->target_vertex_count > 2
            ? (params->target_vertex_count - 2) * 2 : 4;
    } else {
        double reduction = params->target_reduction;
        if (reduction < 0.0) reduction = 0.0;
        if (reduction > 1.0) reduction = 1.0;
        target_triangles = (size_t)((1.0 - reduction) * (double)original_triangles);
    }
    if (target_triangles < 4) target_triangles = 4;
    if (target_triangles >= original_triangles) {
        if (stats) {
            memset(stats, 0, sizeof(*stats));
            stats->original_vertices = original_vertices;
            stats->original_triangles = original_triangles;
            stats->final_vertices = original_vertices;
            stats->final_triangles = original_triangles;
        }
        return GEOMLIB_MESH_SUCCESS;
    }

    geomlib_decimation_stats local_stats;
    memset(&local_stats, 0, sizeof(local_stats));
    local_stats.original_vertices = original_vertices;
    local_stats.original_triangles = original_triangles;

    geomlib_quadric *quadrics = calloc(mesh->vertex_count, sizeof(*quadrics));
    bool *removed = calloc(mesh->vertex_count, sizeof(*removed));
    if (!quadrics || !removed) {
        free(quadrics); free(removed);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t t = 0; t < mesh->triangle_count; t++) {
        uint32_t i0 = mesh->indices[t * 3], i1 = mesh->indices[t * 3 + 1],
                 i2 = mesh->indices[t * 3 + 2];
        geomlib_vec3 p0 = mesh->vertices[i0], p1 = mesh->vertices[i1], p2 = mesh->vertices[i2];
        geomlib_vec3 normal = geomlib_vec3_normalize(geomlib_vec3_cross(
            geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0)));
        float d = -(normal.x * p0.x + normal.y * p0.y + normal.z * p0.z);
        geomlib_quadric plane = geomlib_quadric_from_plane(normal.x, normal.y, normal.z, d);
        quadrics[i0] = geomlib_quadric_add(quadrics[i0], plane);
        quadrics[i1] = geomlib_quadric_add(quadrics[i1], plane);
        quadrics[i2] = geomlib_quadric_add(quadrics[i2], plane);
    }

    bool weighted_borders = !params->preserve_boundaries && params->boundary_weight > 0.0f &&
                            isfinite(params->boundary_weight);
    if (weighted_borders && !qem_add_border_planes(mesh, params->boundary_weight, quadrics)) {
        free(quadrics); free(removed);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    size_t collapsed = 0;
    double error_sum = 0.0;
    qem_state state = {0};
    state.mesh = mesh;
    state.params = params;
    state.weighted_borders = weighted_borders;
    state.quadrics = quadrics;
    state.mark = calloc(mesh->vertex_count, sizeof(*state.mark));
    state.ring = malloc(mesh->vertex_count * sizeof(*state.ring));
    state.parked = malloc(mesh->vertex_count);
    state.boundary = malloc(mesh->vertex_count);
    bool ok = state.mark && state.ring && state.parked && state.boundary && qem_start(&state);
    while (ok && state.live_triangles > target_triangles) {
        uint32_t keep, drop;
        geomlib_vec3 target;
        double cost;
        if (!qem_next_edge(&state, &keep, &drop, &target, &cost)) break;

        size_t ring_count = qem_collect_ring(&state, keep, drop);
        mesh->vertices[keep] = target;
        quadrics[keep] = geomlib_quadric_add(quadrics[keep], quadrics[drop]);
        removed[drop] = true;
        local_stats.edges_collapsed++;
        local_stats.max_error = (float)fmax(local_stats.max_error, cost);
        error_sum += cost;
        qem_merge_vertices(&state, keep, drop, collapsed > 0);

        if (collapsed++ == 0) {
            /* The input may contain degenerate and repeated triangles too, so
             * clean all of it once. */
            geomlib_corners_free(&state.table);
            ok = qem_clean_triangles(mesh) && qem_start(&state);
            continue;
        }
        state.boundary[keep] = QEM_UNKNOWN;
        for (size_t i = 0; i < ring_count; i++) state.boundary[state.ring[i]] = QEM_UNKNOWN;
        ok = qem_push_edges(&state, keep, false);
        for (size_t i = 0; i < ring_count && ok; i++)
            if (state.parked[state.ring[i]]) ok = qem_push_edges(&state, state.ring[i], true);
    }
    qem_free(&state);
    if (ok && collapsed) ok = qem_clean_triangles(mesh);
    if (!ok) {
        free(quadrics); free(removed);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    if (collapsed) local_stats.mean_error = (float)(error_sum / (double)collapsed);

    /* Compact removed vertices. */
    uint32_t *vertex_map = malloc(mesh->vertex_count * sizeof(*vertex_map));
    if (!vertex_map) { free(quadrics); free(removed); return GEOMLIB_MESH_ERROR_MEMORY; }
    uint32_t new_vertex_count = 0;
    for (size_t v = 0; v < mesh->vertex_count; v++)
        vertex_map[v] = removed[v] ? UINT32_MAX : new_vertex_count++;
    geomlib_vec3 *new_vertices = malloc((new_vertex_count ? new_vertex_count : 1) *
                                        sizeof(*new_vertices));
    if (!new_vertices) { free(vertex_map); free(quadrics); free(removed);
                         return GEOMLIB_MESH_ERROR_MEMORY; }
    for (size_t v = 0; v < mesh->vertex_count; v++)
        if (!removed[v]) new_vertices[vertex_map[v]] = mesh->vertices[v];
    size_t new_triangle_count = 0;
    for (size_t t = 0; t < mesh->triangle_count; t++) {
        uint32_t i0 = mesh->indices[t * 3], i1 = mesh->indices[t * 3 + 1],
                 i2 = mesh->indices[t * 3 + 2];
        if (i0 >= mesh->vertex_count || i1 >= mesh->vertex_count || i2 >= mesh->vertex_count)
            continue;
        if (vertex_map[i0] == UINT32_MAX || vertex_map[i1] == UINT32_MAX ||
            vertex_map[i2] == UINT32_MAX) continue;
        mesh->indices[new_triangle_count * 3] = vertex_map[i0];
        mesh->indices[new_triangle_count * 3 + 1] = vertex_map[i1];
        mesh->indices[new_triangle_count * 3 + 2] = vertex_map[i2];
        new_triangle_count++;
    }

    free(mesh->vertices);
    if (mesh->normals) { free(mesh->normals); mesh->normals = NULL; }
    if (mesh->texcoords) { free(mesh->texcoords); mesh->texcoords = NULL; }
    mesh->vertices = new_vertices;
    mesh->vertex_count = new_vertex_count;
    mesh->vertex_capacity = new_vertex_count;
    mesh->triangle_count = new_triangle_count;
    mesh->triangle_capacity = new_triangle_count;

    local_stats.final_vertices = new_vertex_count;
    local_stats.final_triangles = new_triangle_count;
    local_stats.reduction_ratio = original_vertices
        ? 1.0f - (float)new_vertex_count / (float)original_vertices : 0.0f;
    if (stats) *stats = local_stats;

    free(vertex_map);
    free(quadrics);
    free(removed);
    return GEOMLIB_MESH_SUCCESS;
}

/* Simplified interfaces */
int geomlib_decimate_to_ratio(geomlib_trimesh *mesh, float target_ratio) {
    geomlib_decimation_params params = geomlib_decimation_params_default(1.0f - target_ratio);
    return geomlib_decimate_qem(mesh, &params, NULL);
}

int geomlib_decimate_to_vertex_count(geomlib_trimesh *mesh, size_t target_vertices) {
    geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
    params.target_vertex_count = target_vertices;
    return geomlib_decimate_qem(mesh, &params, NULL);
}

int geomlib_decimate_to_triangle_count(geomlib_trimesh *mesh, size_t target_triangles) {
    geomlib_decimation_params params = geomlib_decimation_params_default(0.0f);
    params.target_triangle_count = target_triangles;
    return geomlib_decimate_qem(mesh, &params, NULL);
}
