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

static geomlib_quadric qem_plane(double a, double b, double c, double d) {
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

/* Initialize a quadric from a plane */
geomlib_quadric geomlib_quadric_from_plane(float a, float b, float c, float d) {
    return qem_plane(a, b, c, d);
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

typedef struct { double x, y, z; } qem_vec;

static qem_vec qem_sub(geomlib_vec3 a, geomlib_vec3 b) {
    return (qem_vec){(double)a.x - b.x, (double)a.y - b.y, (double)a.z - b.z};
}

static qem_vec qem_cross(qem_vec a, qem_vec b) {
    return (qem_vec){a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

static double qem_dot(qem_vec a, qem_vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

/* Weighted square of the distance to the plane through p at a right angle to n.
 * Zero for n = 0. */
static geomlib_quadric qem_plane_through(geomlib_vec3 p, qem_vec n, double weight) {
    double length = sqrt(qem_dot(n, n));
    double scale = length > 0.0 ? sqrt(weight) / length : 0.0;
    double x = n.x * scale, y = n.y * scale, z = n.z * scale;
    return qem_plane(x, y, z, -(x * p.x + y * p.y + z * p.z));
}

/* Position of least error near m. Along a flat or straight part the error changes
 * little or only by rounding, so moving away from m costs something too: 1e-5 of
 * what the steepest direction costs, which hardly shifts the others. */
static geomlib_vec3 qem_optimal_position(geomlib_quadric q, geomlib_vec3 m) {
    double pull = 1e-5 * (q.a2 + q.b2 + q.c2);
    double a2 = q.a2 + pull, b2 = q.b2 + pull, c2 = q.c2 + pull;
    double ab = q.ab, ac = q.ac, bc = q.bc;
    /* Gradient at m, so that the solution is a move away from m. */
    double r0 = -(q.a2 * m.x + ab * m.y + ac * m.z + q.ad);
    double r1 = -(ab * m.x + q.b2 * m.y + bc * m.z + q.bd);
    double r2 = -(ac * m.x + bc * m.y + q.c2 * m.z + q.cd);
    double det = a2 * (b2 * c2 - bc * bc) - ab * (ab * c2 - bc * ac) + ac * (ab * bc - b2 * ac);
    double x = (r0 * (b2 * c2 - bc * bc) - ab * (r1 * c2 - bc * r2) + ac * (r1 * bc - b2 * r2)) / det;
    double y = (a2 * (r1 * c2 - bc * r2) - r0 * (ab * c2 - bc * ac) + ac * (ab * r2 - r1 * ac)) / det;
    double z = (a2 * (b2 * r2 - r1 * bc) - ab * (ab * r2 - r1 * ac) + r0 * (ab * bc - b2 * ac)) / det;
    geomlib_vec3 p = {(float)(m.x + x), (float)(m.y + y), (float)(m.z + z)};
    return isfinite(p.x) && isfinite(p.y) && isfinite(p.z) ? p : m;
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
    double rounding;            /* square of a distance that is lost to rounding */
} qem_state;

enum { QEM_UNKNOWN = 2 };

static void qem_next_stamp(qem_state *s) {
    if (++s->stamp == 0) {
        memset(s->mark, 0, s->mesh->vertex_count * sizeof(*s->mark));
        s->stamp = 1;
    }
}

/* Error of moving a and b to p. What is lost to rounding counts as zero. */
static double qem_cost(const qem_state *s, geomlib_quadric sum, geomlib_vec3 p) {
    double cost = geomlib_quadric_error(sum, p);
    return cost <= s->rounding * (sum.a2 + sum.b2 + sum.c2) ? 0.0 : cost;
}

static bool qem_cost_allowed(const qem_state *s, double cost) {
    return cost < DBL_MAX && !(s->params->max_error > 0.0f && cost > s->params->max_error);
}

static geomlib_vec3 qem_midpoint(const qem_state *s, uint32_t a, uint32_t b) {
    geomlib_vec3 p = s->mesh->vertices[a], q = s->mesh->vertices[b];
    return geomlib_vec3_mul(geomlib_vec3_add(p, q), 0.5f);
}

/* Best position and cost for collapsing the edge a < b. */
static bool qem_edge_cost(const qem_state *s, uint32_t a, uint32_t b,
                          geomlib_vec3 *target, double *cost) {
    geomlib_quadric sum = geomlib_quadric_add(s->quadrics[a], s->quadrics[b]);
    *target = qem_optimal_position(sum, qem_midpoint(s, a, b));
    *cost = qem_cost(s, sum, *target);
    return qem_cost_allowed(s, *cost);
}

/* Order among edges of equal cost: the shorter first, then the lower a. On flat
 * ground every cost is zero, and by index alone one vertex would take in all
 * others. The bits of a float that is not negative sort like the float. */
static uint64_t qem_edge_tie(const qem_state *s, uint32_t a, uint32_t b) {
    qem_vec side = qem_sub(s->mesh->vertices[a], s->mesh->vertices[b]);
    float length = (float)sqrt(qem_dot(side, side));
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

/* Whether a, x and y are the corners of a face. */
static bool qem_has_face(const qem_state *s, uint32_t a, uint32_t x, uint32_t y) {
    for (uint32_t c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t v = s->mesh->indices[geomlib_corner_next(c)];
        uint32_t w = s->mesh->indices[geomlib_corner_prev(c)];
        if ((v == x && w == y) || (v == y && w == x)) return true;
    }
    return false;
}

/* Whether merging a and b keeps the surface as it is connected: no new holes,
 * no edges with three faces, no pinched vertices and no lost parts. The ends may
 * have only the vertices opposite the edge as common neighbors, and may not both
 * have a face with these two. The outside of a border acts like one more vertex
 * that all border vertices are connected to. */
static bool qem_keeps_topology(qem_state *s, uint32_t a, uint32_t b, size_t faces,
                               const uint32_t halves[2]) {
    const uint32_t *indices = s->mesh->indices;
    uint32_t unused[2], x = indices[geomlib_corner_prev(halves[0])], y = x;
    if (faces == 2) {
        y = indices[geomlib_corner_prev(halves[1])];
        if (x == y || (qem_has_face(s, a, x, y) && qem_has_face(s, b, x, y))) return false;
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

/* Below this a triangle is so thin, at a height of 1/100 of its longest side, that
 * small moves decide which way it faces. */
#define QEM_THIN 1e-4

/* Square of a triangle's height over its longest side, relative to that side. */
static double qem_width(qem_vec normal, qem_vec e0, qem_vec e1, qem_vec e2) {
    double longest = fmax(qem_dot(e0, e0), fmax(qem_dot(e1, e1), qem_dot(e2, e2)));
    return longest > 0.0 ? qem_dot(normal, normal) / (longest * longest) : 0.0;
}

/* Sum of the normals of the faces around a and b, by area. */
static qem_vec qem_surroundings(const qem_state *s, uint32_t a, uint32_t b) {
    const geomlib_vec3 *p = s->mesh->vertices;
    uint32_t ends[2] = {a, b};
    qem_vec sum = {0, 0, 0};
    for (int k = 0; k < 2; k++)
        for (uint32_t c = s->table.first[ends[k]]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
            uint32_t v = s->mesh->indices[geomlib_corner_next(c)];
            uint32_t w = s->mesh->indices[geomlib_corner_prev(c)];
            if (k == 1 && (v == a || w == a)) continue;
            qem_vec n = qem_cross(qem_sub(p[v], p[ends[k]]), qem_sub(p[w], p[ends[k]]));
            sum.x += n.x;
            sum.y += n.y;
            sum.z += n.z;
        }
    return sum;
}

/* Whether moving a and b to `target` turns one of the remaining faces over: by 90
 * degrees from its own direction, or to 78 degrees from the faces around it (a
 * cosine of 0.2), which also catches a turn made in several small steps. Making a
 * face thin counts too, as nothing could tell its direction afterwards. */
static bool qem_turns_face(const qem_state *s, uint32_t a, uint32_t b, geomlib_vec3 target) {
    const geomlib_vec3 *p = s->mesh->vertices;
    uint32_t ends[2] = {a, b};
    qem_vec around = qem_surroundings(s, a, b);
    for (int k = 0; k < 2; k++)
        for (uint32_t c = s->table.first[ends[k]]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
            uint32_t v = s->mesh->indices[geomlib_corner_next(c)];
            uint32_t w = s->mesh->indices[geomlib_corner_prev(c)];
            if (v == ends[1 - k] || w == ends[1 - k]) continue;
            qem_vec side = qem_sub(p[w], p[v]);
            qem_vec from = qem_sub(p[ends[k]], p[v]), to = qem_sub(target, p[v]);
            qem_vec before = qem_cross(side, from), after = qem_cross(side, to);
            double old_width = qem_width(before, side, from, qem_sub(p[ends[k]], p[w]));
            double new_width = qem_width(after, side, to, qem_sub(target, p[w]));
            if (new_width < QEM_THIN && new_width < old_width) return true;
            if (old_width >= QEM_THIN && !(qem_dot(before, after) > 0.0)) return true;
            double facing = qem_dot(after, around);
            if (qem_dot(before, around) > 0.0 &&
                !(facing > 0.0 && 25 * facing * facing > qem_dot(after, after) * qem_dot(around, around)))
                return true;
        }
    return false;
}

/* Cheapest position for collapsing a and b that turns no face over. */
static bool qem_safe_position(const qem_state *s, uint32_t a, uint32_t b, geomlib_vec3 *target,
                              double *cost) {
    if (!qem_turns_face(s, a, b, *target)) return true;
    geomlib_vec3 candidates[3] = {s->mesh->vertices[a], s->mesh->vertices[b], qem_midpoint(s, a, b)};
    geomlib_quadric sum = geomlib_quadric_add(s->quadrics[a], s->quadrics[b]);
    bool found = false;
    for (int i = 0; i < 3; i++) {
        double value = qem_cost(s, sum, candidates[i]);
        if (!qem_cost_allowed(s, value) || (found && value >= *cost) ||
            qem_turns_face(s, a, b, candidates[i])) continue;
        *target = candidates[i];
        *cost = value;
        found = true;
    }
    return found;
}

static bool qem_can_collapse(qem_state *s, uint32_t a, uint32_t b) {
    uint32_t halves[2];
    size_t faces = geomlib_corners_edge(&s->table, s->mesh->indices, a, b, halves);
    if (faces == 0 || faces > 2) return false;
    if (s->params->preserve_boundaries && (qem_on_boundary(s, a) || qem_on_boundary(s, b)))
        return false;
    return !s->params->preserve_topology || qem_keeps_topology(s, a, b, faces, halves);
}

/* Marks an edge whose best position would turn a face over. It waits at the cost
 * of the next best. */
#define QEM_SECOND_CHOICE ((uint64_t)1 << 63)

/* Cheapest edge that may collapse: false when there is none, or when out of
 * memory. Edges that may not collapse now are set aside until something around
 * them changes. */
static bool qem_next_edge(qem_state *s, uint32_t *a, uint32_t *b, geomlib_vec3 *target,
                          double *cost, bool *ok) {
    geomlib_heap_entry entry;
    uint32_t halves[2];
    while (geomlib_heap_pop(&s->heap, &entry)) {
        *a = entry.data[0];
        *b = entry.data[1];
        if (!geomlib_corners_edge(&s->table, s->mesh->indices, *a, *b, halves)) continue;
        /* Entries from before a change to a or b are followed by a new one. */
        if (qem_edge_tie(s, *a, *b) != (entry.tie & ~QEM_SECOND_CHOICE) ||
            !qem_edge_cost(s, *a, *b, target, cost) ||
            (*cost != entry.key && !(entry.tie & QEM_SECOND_CHOICE))) continue;
        if (qem_can_collapse(s, *a, *b) && qem_safe_position(s, *a, *b, target, cost)) {
            if (*cost <= entry.key) return true;
            entry.key = *cost;
            entry.tie |= QEM_SECOND_CHOICE;
            if (geomlib_heap_push(&s->heap, entry)) continue;
            *ok = false;
            return false;
        }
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
    if (!geomlib_corners_build(&table, indices, mesh->triangle_count, mesh->vertex_count)) {
        geomlib_corners_free(&table);
        return false;
    }
    for (uint32_t c = 0; c < mesh->triangle_count * 3; c++) {
        uint32_t a = indices[c], b = indices[geomlib_corner_next(c)], halves[2];
        if (a == b || geomlib_corners_edge(&table, indices, a, b, halves) != 1) continue;
        geomlib_vec3 p = mesh->vertices[a];
        qem_vec along = qem_sub(mesh->vertices[b], p);
        qem_vec face = qem_cross(along, qem_sub(mesh->vertices[indices[geomlib_corner_prev(c)]], p));
        geomlib_quadric plane = qem_plane_through(p, qem_cross(along, face), weight);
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
        geomlib_vec3 p = mesh->vertices[i0];
        geomlib_quadric plane = qem_plane_through(
            p, qem_cross(qem_sub(mesh->vertices[i1], p), qem_sub(mesh->vertices[i2], p)), 1.0);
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
    double error_sum = 0.0, rounding = 0.0;
    /* Coordinates are exact to about 6e-8 of the largest. */
    for (size_t i = 0; i < mesh->triangle_count * 3; i++) {
        geomlib_vec3 p = mesh->vertices[mesh->indices[i]];
        double size = fmax(fabs(p.x), fmax(fabs(p.y), fabs(p.z)));
        if (isfinite(size)) rounding = fmax(rounding, 1e-7 * size);
    }
    qem_state state = {0};
    state.mesh = mesh;
    state.params = params;
    state.rounding = rounding * rounding;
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
        if (!qem_next_edge(&state, &keep, &drop, &target, &cost, &ok)) break;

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
