/*
 * geomlib - Simplification of meshes with UVs (see geomlib_decimate_textured.h and
 * docs/contracts/decimate_textured.md)
 *
 * Points are positions; vertices are positions with one set of attributes. Both are named by
 * the lowest input vertex that is the same. Points collapse, and take their vertices along.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_decimate_textured.h"
#include "geomlib/geomlib_predicates.h"
#include "geomlib_corners.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define NONE UINT32_MAX
#define MOST_FACES 128        /* around a point that collapses */
#define LEAST_TURN 0.3        /* cosine between a face before and after */
#define OUTLINE_WEIGHT 10.0

enum { INNER, BORDER, FIXED };

/* x'Ax + 2b'x + c over position and scaled UV; the upper triangle of A by rows */
typedef struct { double a[15], b[5], c; } quadric;
typedef struct { double x, y, z; } vec;

typedef struct {
    const geomlib_trimesh *in;
    const geomlib_lod_params *p;
    size_t vertices, faces, live;
    uint32_t *point, *vertex;       /* per corner */
    geomlib_corners table;          /* by points */
    uint8_t *kind, *rim, *parked;   /* per point */
    quadric *q;                     /* per vertex */
    geomlib_heap heap;
    uint32_t *stamp, now;           /* per point */
    uint32_t *sample_head, *sample_next;    /* removed vertices, per face */
    geomlib_vec3 center;
    double uv_scale;                /* surface length per unit of UV */
    /* Vertices on outlines of charts, in a grid over UV */
    uint32_t *cell_start, *cell_vertex;
    uint8_t *on_outline;
    float cell_min[2], cell_size;
    int cells[2];
    /* New faces of the samples of the collapse at hand */
    uint32_t *moved, *moved_to;
    size_t moved_count, moved_room;
} state;

static vec sub(geomlib_vec3 a, geomlib_vec3 b)
{
    vec r = {(double)a.x - b.x, (double)a.y - b.y, (double)a.z - b.z};
    return r;
}
static vec cross(vec a, vec b)
{
    vec r = {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    return r;
}
static double dot(vec a, vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }

/* Sign, exact */
static int turn(geomlib_vec2 a, geomlib_vec2 b, geomlib_vec2 c)
{
    return geomlib_pred_orient2d(a.x, a.y, b.x, b.y, c.x, c.y);
}

/* -------------------------------------------------------------- quadrics */

static void coordinates(const state *s, uint32_t v, double x[5])
{
    x[0] = (double)s->in->vertices[v].x - s->center.x;
    x[1] = (double)s->in->vertices[v].y - s->center.y;
    x[2] = (double)s->in->vertices[v].z - s->center.z;
    x[3] = s->in->texcoords[v].x * s->uv_scale * s->p->uv_weight;
    x[4] = s->in->texcoords[v].y * s->uv_scale * s->p->uv_weight;
}

/* Squared distance to the plane through x along unit vectors e and f at right angles, or to a
 * line if f is NULL */
static quadric distance_to(const double x[5], const double e[5], const double *f, double weight)
{
    quadric q;
    double xe = 0, xf = 0, xx = 0;
    int k = 0;
    for (int i = 0; i < 5; ++i) { xe += x[i] * e[i]; xf += f ? x[i] * f[i] : 0; xx += x[i] * x[i]; }
    for (int i = 0; i < 5; ++i) {
        for (int j = i; j < 5; ++j) q.a[k++] = weight * ((i == j) - e[i] * e[j] - (f ? f[i] * f[j] : 0));
        q.b[i] = weight * (xe * e[i] + (f ? xf * f[i] : 0) - x[i]);
    }
    q.c = weight * (xx - xe * xe - xf * xf);
    return q;
}

static void quadric_add(quadric *q, const quadric *r)
{
    for (int i = 0; i < 15; ++i) q->a[i] += r->a[i];
    for (int i = 0; i < 5; ++i) q->b[i] += r->b[i];
    q->c += r->c;
}

static double quadric_at(const quadric *q, const double x[5])
{
    double r = q->c;
    int k = 0;
    for (int i = 0; i < 5; ++i) {
        r += 2 * q->b[i] * x[i];
        for (int j = i; j < 5; ++j) r += (i == j ? 1 : 2) * q->a[k++] * x[i] * x[j];
    }
    return r;
}

static bool unit(double e[5])
{
    double n = 0;
    for (int i = 0; i < 5; ++i) n += e[i] * e[i];
    n = sqrt(n);
    if (!(n > 0)) return false;
    for (int i = 0; i < 5; ++i) e[i] /= n;
    return true;
}

/* ---------------------------------------------------------- connectivity */

/* Corner at the same point whose face lies across the edge from corner c to the next one. NONE
 * at a rim or for a face that runs the other way. */
static uint32_t across(const state *s, uint32_t c)
{
    uint32_t a = s->point[c], b = s->point[geomlib_corner_next(c)];
    for (uint32_t d = s->table.first[a]; d != GEOMLIB_NO_CORNER; d = s->table.next[d])
        if (s->point[geomlib_corner_prev(d)] == b) return d;
    return NONE;
}

/* Is the edge from corner c to the next one a seam or a rim? */
static bool is_outline(const state *s, uint32_t c)
{
    uint32_t d = across(s, c);
    return d == NONE || s->vertex[d] != s->vertex[c] ||
           s->vertex[geomlib_corner_prev(d)] != s->vertex[geomlib_corner_next(c)];
}

static void classify(state *s, uint32_t a)
{
    size_t degree = s->table.degree[a], seams = 0, starts = 0, seen = 1, kinds = 0;
    uint32_t start = s->table.first[a], c, first;
    if (start == GEOMLIB_NO_CORNER) return;
    first = s->vertex[start];
    for (c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t halves[2], b = s->point[geomlib_corner_prev(c)];
        bool open = true;
        if (geomlib_corners_edge(&s->table, s->point, a, b, halves) > 2 ||
            geomlib_corners_edge(&s->table, s->point, a, s->point[geomlib_corner_next(c)], halves) > 2)
            s->kind[a] = FIXED;
        for (uint32_t d = s->table.first[a]; d != GEOMLIB_NO_CORNER; d = s->table.next[d])
            open = open && s->point[geomlib_corner_next(d)] != b;
        if (open) { start = c; ++starts; }
        if (is_outline(s, c)) ++seams;
        if (s->vertex[c] != first) ++kinds;
    }
    s->rim[a] = starts > 0;
    for (c = start; (c = across(s, c)) != NONE && c != start && seen <= degree;) ++seen;
    if (seen != degree || starts > 1 || degree > MOST_FACES) s->kind[a] = FIXED;
    if (s->kind[a] == FIXED) return;
    if (!seams && !starts) { s->kind[a] = INNER; return; }
    /* A rim has one edge that leaves and one that arrives; a seam two that both leave. */
    s->kind[a] = FIXED;
    if (starts ? seams == 1 && !kinds : seams == 2 && kinds) s->kind[a] = BORDER;
    if (!starts && s->kind[a] == BORDER) {
        /* One vertex on either side */
        uint32_t other = NONE;
        for (c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
            if (s->vertex[c] == first) continue;
            if (other != NONE && other != s->vertex[c]) s->kind[a] = FIXED;
            other = s->vertex[c];
        }
        /* and it changes at both seams */
        for (c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c])
            if (is_outline(s, c) && s->vertex[across(s, c)] == s->vertex[c]) s->kind[a] = FIXED;
    }
}

/* ----------------------------------------------------- outlines of charts */

static void cell_of(const state *s, geomlib_vec2 p, int at[2])
{
    float x[2] = {(p.x - s->cell_min[0]) / s->cell_size, (p.y - s->cell_min[1]) / s->cell_size};
    for (int k = 0; k < 2; ++k) at[k] = x[k] <= 0 ? 0 : x[k] >= (float)s->cells[k] ? s->cells[k] - 1 : (int)x[k];
}

static bool build_cells(state *s)
{
    const geomlib_vec2 *uv = s->in->texcoords;
    float hi[2] = {-INFINITY, -INFINITY};
    size_t n = 0, total;
    s->cell_min[0] = s->cell_min[1] = INFINITY;
    for (size_t v = 0; v < s->vertices; ++v) {
        if (!s->on_outline[v]) continue;
        ++n;
        s->cell_min[0] = fminf(s->cell_min[0], uv[v].x); s->cell_min[1] = fminf(s->cell_min[1], uv[v].y);
        hi[0] = fmaxf(hi[0], uv[v].x); hi[1] = fmaxf(hi[1], uv[v].y);
    }
    s->cells[0] = s->cells[1] = 1;
    s->cell_size = 1;
    if (n) {
        float w = hi[0] - s->cell_min[0], h = hi[1] - s->cell_min[1], longest = fmaxf(w, h);
        s->cell_size = fmaxf(sqrtf(w * h / (float)n), longest / 2048.0f);
        if (!(s->cell_size > 0)) s->cell_size = 1;
        s->cells[0] = (int)(w / s->cell_size) + 1;
        s->cells[1] = (int)(h / s->cell_size) + 1;
    }
    total = (size_t)s->cells[0] * (size_t)s->cells[1];
    s->cell_start = (uint32_t *)calloc(total + 2, sizeof(uint32_t));
    s->cell_vertex = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    if (!s->cell_start || !s->cell_vertex) return false;
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t v = 0; v < s->vertices; ++v) {
            int at[2];
            size_t cell;
            if (!s->on_outline[v]) continue;
            cell_of(s, uv[v], at);
            cell = (size_t)at[1] * (size_t)s->cells[0] + (size_t)at[0];
            if (pass) s->cell_vertex[s->cell_start[cell + 1]++] = (uint32_t)v;
            else if (cell + 2 < total + 2) s->cell_start[cell + 2]++;
        }
        if (!pass) for (size_t i = 0; i < total; ++i) s->cell_start[i + 1] += s->cell_start[i];
    }
    return true;
}

/* Would an outline that goes from u to w instead of over v pass over another one? */
static bool outline_hits(const state *s, uint32_t u, uint32_t v, uint32_t w)
{
    const geomlib_vec2 *uv = s->in->texcoords;
    geomlib_vec2 a = uv[u], b = uv[v], c = uv[w], lo, hi;
    int side = turn(a, b, c);
    int from[2], to[2];
    lo.x = fminf(a.x, fminf(b.x, c.x)); lo.y = fminf(a.y, fminf(b.y, c.y));
    hi.x = fmaxf(a.x, fmaxf(b.x, c.x)); hi.y = fmaxf(a.y, fmaxf(b.y, c.y));
    if (side < 0) { geomlib_vec2 t = a; a = b; b = t; }
    cell_of(s, lo, from);
    cell_of(s, hi, to);
    for (int y = from[1]; y <= to[1]; ++y)
        for (int x = from[0]; x <= to[0]; ++x) {
            size_t cell = (size_t)y * (size_t)s->cells[0] + (size_t)x;
            for (uint32_t i = s->cell_start[cell]; i < s->cell_start[cell + 1]; ++i) {
                uint32_t o = s->cell_vertex[i];
                geomlib_vec2 p = uv[o];
                if (!s->on_outline[o] || o == u || o == v || o == w || p.x < lo.x || p.x > hi.x || p.y < lo.y ||
                    p.y > hi.y) continue;
                if (turn(a, b, p) >= 0 && turn(b, c, p) >= 0 && turn(c, a, p) >= 0) return true;
            }
        }
    return false;
}

/* --------------------------------------------------------------- samples */

/* Point of the UV triangle closest to p, as weights; returns the squared distance */
static double closest_in_uv(const geomlib_vec2 t[3], geomlib_vec2 p, double w[3])
{
    double x[3], y[3], area, best = INFINITY;
    for (int i = 0; i < 3; ++i) { x[i] = (double)t[i].x - p.x; y[i] = (double)t[i].y - p.y; }
    area = (x[1] - x[0]) * (y[2] - y[0]) - (y[1] - y[0]) * (x[2] - x[0]);
    if (area != 0) {
        for (int i = 0; i < 3; ++i) {
            int j = (i + 1) % 3, k = (i + 2) % 3;
            w[i] = (x[j] * y[k] - y[j] * x[k]) / area;
        }
        if (w[0] >= 0 && w[1] >= 0 && w[2] >= 0) return 0;
    }
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3;
        double dx = x[j] - x[i], dy = y[j] - y[i], n = dx * dx + dy * dy;
        double f = n > 0 ? -(x[i] * dx + y[i] * dy) / n : 0, d;
        f = f < 0 ? 0 : f > 1 ? 1 : f;
        d = (x[i] + f * dx) * (x[i] + f * dx) + (y[i] + f * dy) * (y[i] + f * dy);
        if (d < best) {
            best = d;
            w[i] = 1 - f; w[j] = f; w[(i + 2) % 3] = 0;
        }
    }
    return best;
}

/* Shift in texels and distance of input vertex v where face t, with corners v3, covers its UV */
static void deviation(const state *s, const uint32_t v3[3], uint32_t v, const double w[3], double uv_distance2,
                      double *shift, double *distance)
{
    const geomlib_vec3 *p = s->in->vertices;
    const geomlib_vec2 *uv = s->in->texcoords;
    vec e = sub(p[v3[1]], p[v3[0]]), f = sub(p[v3[2]], p[v3[0]]), n = cross(e, f), d = {0, 0, 0};
    double area = sqrt(dot(n, n)), flat, along, size = s->p->texture_size;
    double uv_area = fabs((double)(uv[v3[1]].x - uv[v3[0]].x) * (uv[v3[2]].y - uv[v3[0]].y) -
                          (double)(uv[v3[1]].y - uv[v3[0]].y) * (uv[v3[2]].x - uv[v3[0]].x));
    for (int i = 0; i < 3; ++i) {
        vec k = sub(p[v], p[v3[i]]);
        d.x += w[i] * k.x; d.y += w[i] * k.y; d.z += w[i] * k.z;
    }
    flat = area > 0 ? fabs(dot(d, n)) / area : 0;
    along = sqrt(fmax(0, dot(d, d) - flat * flat));
    *distance = flat;
    *shift = area > 0 ? along * sqrt(uv_area / area) * size : 0;
    *shift = fmax(*shift, sqrt(uv_distance2) * size);
}

/* ------------------------------------------------------------- collapsing */

typedef struct { uint32_t from, to; } pair;   /* vertices */

/* Vertices of a that go into those of b: one pair, or two at a seam. 0 if there is no edge, or
 * if a may not go there. */
static int pairs_of(const state *s, uint32_t a, uint32_t b, pair out[2])
{
    int n = 0;
    bool outline = false;
    if (s->kind[a] == FIXED) return 0;
    for (uint32_t c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t x = geomlib_corner_next(c), y = geomlib_corner_prev(c), o;
        if (s->point[x] == b) { o = x; outline = outline || is_outline(s, c); }
        else if (s->point[y] == b) { o = y; outline = outline || is_outline(s, y); }
        else continue;
        if (n && out[0].from == s->vertex[c]) continue;
        if (n == 2) return 0;
        out[n].from = s->vertex[c];
        out[n++].to = s->vertex[o];
    }
    return s->kind[a] == BORDER && !outline ? 0 : n;
}

static double cost_of(const state *s, uint32_t a, uint32_t b, const pair *pairs, int n)
{
    vec d = sub(s->in->vertices[a], s->in->vertices[b]);
    double cost = 1e-6 * dot(d, d) * dot(d, d);   /* short edges first where all is flat */
    for (int i = 0; i < n; ++i) {
        double x[5];
        coordinates(s, pairs[i].to, x);
        cost += fmax(0, quadric_at(&s->q[pairs[i].from], x)) + fmax(0, quadric_at(&s->q[pairs[i].to], x));
    }
    return cost;
}

static bool push_edge(state *s, uint32_t a, uint32_t b)
{
    pair pairs[2];
    geomlib_heap_entry e;
    int n = pairs_of(s, a, b, pairs);
    if (!n) return true;
    e.key = cost_of(s, a, b, pairs, n);
    e.tie = (uint64_t)a << 32 | b;
    e.data[0] = a;
    e.data[1] = b;
    return geomlib_heap_push(&s->heap, e);
}

/* Edges out of a, or also those into it */
static bool push_edges(state *s, uint32_t a, bool both)
{
    for (uint32_t c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t b = s->point[geomlib_corner_next(c)], d = s->point[geomlib_corner_prev(c)];
        if (!push_edge(s, a, b) || (both && !push_edge(s, b, a))) return false;
        /* The other one comes up as the next of another face, but at a rim. */
        if (s->rim[a] && (!push_edge(s, a, d) || (both && !push_edge(s, d, a)))) return false;
    }
    return true;
}

static bool keep_sample(state *s, uint32_t v, uint32_t face)
{
    if (s->moved_count == s->moved_room) {
        size_t room = s->moved_room ? 2 * s->moved_room : 1024;
        uint32_t *a = (uint32_t *)realloc(s->moved, room * sizeof(uint32_t)), *b;
        if (a) s->moved = a;
        b = (uint32_t *)realloc(s->moved_to, room * sizeof(uint32_t));
        if (b) s->moved_to = b;
        if (!a || !b) return false;
        s->moved_room = room;
    }
    s->moved[s->moved_count] = v;
    s->moved_to[s->moved_count++] = face;
    return true;
}

/* Find the face for vertex v among those with corners rest[] once they have moved. False if it
 * would be too far off. */
static bool place_sample(state *s, uint32_t v, const uint32_t *rest, size_t count, const pair *move, bool *memory)
{
    const geomlib_vec2 *uv = s->in->texcoords;
    double best = INFINITY, weight[3] = {0, 0, 0}, shift, distance;
    uint32_t face = NONE, at[3] = {0, 0, 0};
    for (size_t i = 0; i < count && best > 0; ++i) {
        uint32_t t[3] = {move->to, s->vertex[geomlib_corner_next(rest[i])], s->vertex[geomlib_corner_prev(rest[i])]};
        geomlib_vec2 q[3] = {uv[t[0]], uv[t[1]], uv[t[2]]};
        double w[3], d;
        if (s->vertex[rest[i]] != move->from) continue;
        d = closest_in_uv(q, uv[v], w);
        if (d >= best) continue;
        best = d;
        face = rest[i] / 3;
        memcpy(weight, w, sizeof(w));
        memcpy(at, t, sizeof(t));
    }
    if (face == NONE) return false;
    deviation(s, at, v, weight, best, &shift, &distance);
    if ((s->p->max_uv_error > 0 && shift > s->p->max_uv_error) || (s->p->max_error > 0 && distance > s->p->max_error))
        return false;
    *memory = keep_sample(s, v, face);
    return *memory;
}

/* May a go into b? Finds the new faces of samples. *memory is cleared without memory. */
static bool may_collapse(state *s, uint32_t a, uint32_t b, const pair *pairs, int n, bool *memory)
{
    const geomlib_vec3 *p = s->in->vertices;
    const geomlib_vec2 *uv = s->in->texcoords;
    size_t shared = 0, common = 0, count = 0;
    uint32_t left[2] = {0, 0}, rest[MOST_FACES];
    s->moved_count = 0;
    if (s->table.degree[a] > MOST_FACES) return false;
    /* Neighbors of both must be those of the faces that go. */
    s->now += 2;
    for (uint32_t c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t x = geomlib_corner_next(c), y = geomlib_corner_prev(c);
        s->stamp[s->point[x]] = s->stamp[s->point[y]] = s->now;
        if (s->point[x] != b && s->point[y] != b) { rest[count++] = c; continue; }
        ++shared;
        /* The third corner keeps a face for its vertex, and three if it is inside. */
        x = s->point[x] == b ? y : x;
        {
            uint32_t o = s->point[x], same = 0;
            for (uint32_t d = s->table.first[o]; d != GEOMLIB_NO_CORNER; d = s->table.next[d])
                same += s->vertex[d] == s->vertex[x];
            if (same < 2 || (!s->rim[o] && s->table.degree[o] < 4)) return false;
        }
    }
    for (uint32_t c = s->table.first[b]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
        uint32_t around[2] = {s->point[geomlib_corner_next(c)], s->point[geomlib_corner_prev(c)]};
        for (int k = 0; k < 2; ++k)
            if (s->stamp[around[k]] == s->now) { s->stamp[around[k]] = s->now - 1; ++common; }
    }
    if (common != shared) return false;
    /* No face may turn over, in space or in the texture. */
    for (size_t i = 0; i < count; ++i) {
        uint32_t c = rest[i], x = s->vertex[geomlib_corner_next(c)], y = s->vertex[geomlib_corner_prev(c)];
        int k = n == 2 && s->vertex[c] == pairs[1].from;
        uint32_t to = pairs[k].to;
        vec e = sub(p[y], p[x]), was = cross(e, sub(p[a], p[x])), is = cross(e, sub(p[b], p[x]));
        double ww = dot(was, was), ii = dot(is, is), longest;
        int before, after;
        vec f = sub(p[b], p[x]), g = sub(p[b], p[y]);
        if (s->vertex[c] != pairs[k].from) return false;
        ++left[k];
        if (!(ii > 0) || (ww > 0 && !(dot(was, is) > LEAST_TURN * sqrt(ww * ii)))) return false;
        before = turn(uv[pairs[k].from], uv[x], uv[y]);
        after = turn(uv[to], uv[x], uv[y]);
        if (after == 0 || (before > 0 && after < 0) || (before < 0 && after > 0)) return false;
        /* No needles, unless it was one */
        longest = fmax(dot(e, e), fmax(dot(f, f), dot(g, g)));
        if (ii < 1e-4 * longest * longest) {
            vec f0 = sub(p[a], p[x]), g0 = sub(p[a], p[y]);
            double was_longest = fmax(dot(e, e), fmax(dot(f0, f0), dot(g0, g0)));
            if (ii * was_longest * was_longest < ww * longest * longest) return false;
        }
    }
    for (int k = 0; k < n; ++k) if (!left[k]) return false;
    /* Outlines of charts, on each side: the vertex before a is the other end that is on one. */
    if (s->kind[a] == BORDER)
        for (size_t i = 0; i < count; ++i) {
            uint32_t c = rest[i], ends[2] = {geomlib_corner_next(c), geomlib_corner_prev(c)};
            int k = n == 2 && s->vertex[c] == pairs[1].from;
            if (is_outline(s, c) && outline_hits(s, s->vertex[ends[0]], pairs[k].from, pairs[k].to)) return false;
            if (is_outline(s, ends[1]) && outline_hits(s, s->vertex[ends[1]], pairs[k].from, pairs[k].to)) return false;
        }
    /* The vertex that goes now, and those removed before */
    for (int k = 0; k < n; ++k) {
        if (!place_sample(s, pairs[k].from, rest, count, &pairs[k], memory)) return false;
        for (uint32_t c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c])
            for (uint32_t v = s->vertex[c] == pairs[k].from ? s->sample_head[c / 3] : NONE; v != NONE; v = s->sample_next[v])
                if (!place_sample(s, v, rest, count, &pairs[k], memory)) return false;
    }
    return true;
}

static void collapse(state *s, uint32_t a, uint32_t b, const pair *pairs, int n)
{
    uint32_t c;
    for (c = s->table.first[a]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) s->sample_head[c / 3] = NONE;
    for (size_t i = 0; i < s->moved_count; ++i) {
        s->sample_next[s->moved[i]] = s->sample_head[s->moved_to[i]];
        s->sample_head[s->moved_to[i]] = s->moved[i];
    }
    while ((c = s->table.first[a]) != GEOMLIB_NO_CORNER) {
        uint32_t f = 3 * (c / 3);
        if (s->point[geomlib_corner_next(c)] == b || s->point[geomlib_corner_prev(c)] == b) {
            for (uint32_t k = f; k < f + 3; ++k) geomlib_corners_unlink(&s->table, k, s->point[k]);
            s->point[f] = s->point[f + 1] = s->point[f + 2] = NONE;
            s->live--;
            continue;
        }
        geomlib_corners_unlink(&s->table, c, a);
        s->point[c] = b;
        s->vertex[c] = pairs[n == 2 && s->vertex[c] == pairs[1].from].to;
        geomlib_corners_link(&s->table, c, b);
    }
    for (int k = 0; k < n; ++k) {
        quadric_add(&s->q[pairs[k].to], &s->q[pairs[k].from]);
        s->on_outline[pairs[k].from] = 0;
    }
}

static int simplify(state *s, size_t target)
{
    geomlib_heap_entry e;
    while (s->live > target && geomlib_heap_pop(&s->heap, &e)) {
        uint32_t a = e.data[0], b = e.data[1];
        bool memory = true;
        pair pairs[2];
        int n = pairs_of(s, a, b, pairs);
        /* Changed since: a newer entry has the right cost. */
        if (!n || cost_of(s, a, b, pairs, n) != e.key) continue;
        if (!may_collapse(s, a, b, pairs, n, &memory)) {
            if (!memory) return GEOMLIB_MESH_ERROR_MEMORY;
            s->parked[a] = 1;
            continue;
        }
        collapse(s, a, b, pairs, n);
        if (!push_edges(s, b, true)) return GEOMLIB_MESH_ERROR_MEMORY;
        /* What was refused around here may be possible now. */
        for (uint32_t c = s->table.first[b]; c != GEOMLIB_NO_CORNER; c = s->table.next[c]) {
            uint32_t o[2] = {s->point[geomlib_corner_next(c)], s->point[geomlib_corner_prev(c)]};
            for (int k = 0; k < 2; ++k)
                if (s->parked[o[k]]) {
                    s->parked[o[k]] = 0;
                    if (!push_edges(s, o[k], false)) return GEOMLIB_MESH_ERROR_MEMORY;
                }
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* ----------------------------------------------------------- start and end */

typedef struct { float key[8]; uint32_t v; } same_key;

static int cmp_same(const void *pa, const void *pb)
{
    const same_key *a = (const same_key *)pa, *b = (const same_key *)pb;
    for (int i = 0; i < 8; ++i) if (a->key[i] != b->key[i]) return a->key[i] < b->key[i] ? -1 : 1;
    return a->v < b->v ? -1 : a->v > b->v;
}

static bool same_start(const same_key *a, const same_key *b, int n)
{
    for (int i = 0; i < n; ++i) if (a->key[i] != b->key[i]) return false;
    return true;
}

static int weld(state *s)
{
    const geomlib_trimesh *m = s->in;
    same_key *k = (same_key *)malloc((s->vertices + 1) * sizeof(*k));
    uint32_t *point = (uint32_t *)malloc((s->vertices + 1) * sizeof(uint32_t));
    uint32_t *vertex = (uint32_t *)malloc((s->vertices + 1) * sizeof(uint32_t));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!k || !point || !vertex) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (size_t v = 0; v < s->vertices; ++v) {
        float x[8] = {m->vertices[v].x, m->vertices[v].y, m->vertices[v].z, m->texcoords[v].x, m->texcoords[v].y,
                      m->normals ? m->normals[v].x : 0, m->normals ? m->normals[v].y : 0, m->normals ? m->normals[v].z : 0};
        for (int i = 0; i < 8; ++i) {
            if (!isfinite(x[i])) goto done;
            k[v].key[i] = x[i] + 0.0f;
        }
        k[v].v = (uint32_t)v;
    }
    qsort(k, s->vertices, sizeof(*k), cmp_same);
    for (size_t i = 0, j; i < s->vertices; i = j) {
        uint32_t low = k[i].v;
        for (j = i; j < s->vertices && same_start(&k[i], &k[j], 3); ++j) {
            if (j == i || !same_start(&k[j - 1], &k[j], 8)) vertex[k[j].v] = k[j].v;
            else vertex[k[j].v] = vertex[k[j - 1].v];
            if (k[j].v < low) low = k[j].v;
        }
        for (size_t q = i; q < j; ++q) point[k[q].v] = low;
    }
    s->faces = 0;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        const uint32_t *v = &m->indices[3 * t];
        if (v[0] >= s->vertices || v[1] >= s->vertices || v[2] >= s->vertices) goto done;
        if (point[v[0]] == point[v[1]] || point[v[1]] == point[v[2]] || point[v[2]] == point[v[0]]) continue;
        for (int i = 0; i < 3; ++i) {
            s->point[3 * s->faces + i] = point[v[i]];
            s->vertex[3 * s->faces + i] = vertex[v[i]];
        }
        s->faces++;
    }
    s->live = s->faces;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(k); free(point); free(vertex);
    return rc;
}

static void start_quadrics(state *s)
{
    for (uint32_t t = 0; t < s->faces; ++t) {
        const uint32_t *v = &s->vertex[3 * t];
        double x[3][5], e[5], f[5], ef = 0;
        vec n = cross(sub(s->in->vertices[v[1]], s->in->vertices[v[0]]), sub(s->in->vertices[v[2]], s->in->vertices[v[0]]));
        double area = 0.5 * sqrt(dot(n, n));
        quadric q;
        for (int i = 0; i < 3; ++i) coordinates(s, v[i], x[i]);
        for (int i = 0; i < 5; ++i) { e[i] = x[1][i] - x[0][i]; f[i] = x[2][i] - x[0][i]; }
        if (unit(e)) {
            for (int i = 0; i < 5; ++i) ef += e[i] * f[i];
            for (int i = 0; i < 5; ++i) f[i] -= ef * e[i];
            if (unit(f)) {
                q = distance_to(x[0], e, f, area);
                for (int i = 0; i < 3; ++i) quadric_add(&s->q[v[i]], &q);
            }
        }
        for (uint32_t i = 0; i < 3; ++i) {
            uint32_t j = (i + 1) % 3;
            vec d;
            if (!is_outline(s, 3 * t + i)) continue;
            s->on_outline[v[i]] = s->on_outline[v[j]] = 1;
            d = sub(s->in->vertices[v[j]], s->in->vertices[v[i]]);
            for (int k = 0; k < 5; ++k) e[k] = x[j][k] - x[i][k];
            if (!unit(e)) continue;
            q = distance_to(x[i], e, NULL, OUTLINE_WEIGHT * dot(d, d));
            quadric_add(&s->q[v[i]], &q);
            quadric_add(&s->q[v[j]], &q);
        }
    }
}

static void state_free(state *s)
{
    free(s->point); free(s->vertex); free(s->kind); free(s->rim); free(s->parked); free(s->q);
    free(s->heap.entries); free(s->stamp); free(s->sample_head); free(s->sample_next); free(s->cell_start);
    free(s->cell_vertex); free(s->on_outline); free(s->moved); free(s->moved_to);
    geomlib_corners_free(&s->table);
}

static int start(state *s)
{
    size_t n = s->vertices, t = s->in->triangle_count;
    double area = 0, uv_area = 0;
    geomlib_aabb box = geomlib_trimesh_compute_aabb(s->in);
    int rc;
    s->point = (uint32_t *)malloc((3 * t + 1) * sizeof(uint32_t));
    s->vertex = (uint32_t *)malloc((3 * t + 1) * sizeof(uint32_t));
    s->kind = (uint8_t *)calloc(n + 1, 1);
    s->rim = (uint8_t *)calloc(n + 1, 1);
    s->parked = (uint8_t *)calloc(n + 1, 1);
    s->on_outline = (uint8_t *)calloc(n + 1, 1);
    s->stamp = (uint32_t *)calloc(n + 1, sizeof(uint32_t));
    s->q = (quadric *)calloc(n + 1, sizeof(quadric));
    s->sample_head = (uint32_t *)malloc((t + 1) * sizeof(uint32_t));
    s->sample_next = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    if (!s->point || !s->vertex || !s->kind || !s->rim || !s->parked || !s->on_outline || !s->stamp || !s->q ||
        !s->sample_head || !s->sample_next) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(s->sample_head, 0xff, (t + 1) * sizeof(uint32_t));
    memset(s->sample_next, 0xff, (n + 1) * sizeof(uint32_t));
    if ((rc = weld(s)) != GEOMLIB_MESH_SUCCESS) return rc;
    if (!geomlib_corners_build(&s->table, s->point, s->faces, n)) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t f = 0; f < s->faces; ++f) {
        const uint32_t *v = &s->vertex[3 * f];
        const geomlib_vec2 *uv = s->in->texcoords;
        vec c = cross(sub(s->in->vertices[v[1]], s->in->vertices[v[0]]), sub(s->in->vertices[v[2]], s->in->vertices[v[0]]));
        area += sqrt(dot(c, c));
        uv_area += fabs((double)(uv[v[1]].x - uv[v[0]].x) * (uv[v[2]].y - uv[v[0]].y) -
                        (double)(uv[v[1]].y - uv[v[0]].y) * (uv[v[2]].x - uv[v[0]].x));
    }
    s->uv_scale = uv_area > 0 ? sqrt(area / uv_area) : 0;
    s->center = geomlib_vec3_mul(geomlib_vec3_add(box.min, box.max), 0.5f);
    for (size_t v = 0; v < n; ++v) classify(s, (uint32_t)v);
    start_quadrics(s);
    if (!build_cells(s)) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t v = 0; v < n; ++v) if (!push_edges(s, (uint32_t)v, false)) return GEOMLIB_MESH_ERROR_MEMORY;
    return GEOMLIB_MESH_SUCCESS;
}

static int extract(const state *s, geomlib_lod *out)
{
    const geomlib_trimesh *in = s->in;
    uint32_t *number = (uint32_t *)malloc((s->vertices + 1) * sizeof(uint32_t));
    size_t n = 0;
    int rc;
    memset(out, 0, sizeof(*out));
    if (!number) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(number, 0xff, (s->vertices + 1) * sizeof(uint32_t));
    for (size_t c = 0; c < 3 * s->faces; ++c)
        if (s->point[3 * (c / 3)] != NONE) number[s->vertex[c]] = 0;
    for (size_t v = 0; v < s->vertices; ++v) if (number[v] != NONE) number[v] = (uint32_t)n++;
    rc = geomlib_trimesh_init(&out->mesh, n, s->live);
    out->source = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    if (rc == GEOMLIB_MESH_SUCCESS && !out->source) rc = GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t v = 0; v < s->vertices && rc == GEOMLIB_MESH_SUCCESS; ++v) {
        if (number[v] == NONE) continue;
        out->source[number[v]] = (uint32_t)v;
        rc = geomlib_trimesh_add_vertex(&out->mesh, in->vertices[v], in->normals ? &in->normals[v] : NULL,
                                        &in->texcoords[v]);
    }
    for (uint32_t t = 0; t < s->faces && rc == GEOMLIB_MESH_SUCCESS; ++t) {
        const uint32_t *v = &s->vertex[3 * t];
        geomlib_vec2 q[3];
        if (s->point[3 * t] == NONE) continue;
        rc = geomlib_trimesh_add_triangle(&out->mesh, number[v[0]], number[v[1]], number[v[2]]);
        for (int i = 0; i < 3; ++i) q[i] = in->texcoords[v[i]];
        for (uint32_t o = s->sample_head[t]; o != NONE; o = s->sample_next[o]) {
            double w[3], d = closest_in_uv(q, in->texcoords[o], w), shift, distance;
            deviation(s, v, o, w, d, &shift, &distance);
            out->uv_error = fmaxf(out->uv_error, (float)shift);
            out->error = fmaxf(out->error, (float)distance);
        }
    }
    free(number);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_lods_free(out, 1);
    return rc;
}

geomlib_lod_params geomlib_lod_params_default(void)
{
    geomlib_lod_params p = {1024, 4.0f, 0.0f, 1.0f};
    return p;
}

void geomlib_lods_free(geomlib_lod *lods, size_t count)
{
    for (size_t i = 0; lods && i < count; ++i) {
        geomlib_trimesh_free(&lods[i].mesh);
        free(lods[i].source);
        memset(&lods[i], 0, sizeof(lods[i]));
    }
}

int geomlib_make_lods(const geomlib_trimesh *mesh, const size_t *triangle_counts, size_t count,
                      const geomlib_lod_params *params, geomlib_lod *lods)
{
    geomlib_lod_params p = params ? *params : geomlib_lod_params_default();
    state s;
    size_t made = 0;
    int rc;
    if (!mesh || !mesh->vertices || !mesh->indices || !mesh->texcoords || !triangle_counts || !count || !lods ||
        !p.texture_size || !(p.max_uv_error >= 0) || !isfinite(p.max_uv_error) || !(p.max_error >= 0) ||
        !isfinite(p.max_error) || !(p.uv_weight >= 0) || !isfinite(p.uv_weight) ||
        mesh->triangle_count > GEOMLIB_CORNERS_MAX_TRIANGLES) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 1; i < count; ++i) if (triangle_counts[i] > triangle_counts[i - 1]) return GEOMLIB_MESH_ERROR_INVALID;
    memset(&s, 0, sizeof(s));
    s.in = mesh;
    s.p = &p;
    s.vertices = mesh->vertex_count;
    rc = start(&s);
    for (; made < count && rc == GEOMLIB_MESH_SUCCESS; ++made) {
        rc = simplify(&s, triangle_counts[made]);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = extract(&s, &lods[made]);
        if (rc != GEOMLIB_MESH_SUCCESS) break;
    }
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_lods_free(lods, made);
    state_free(&s);
    return rc;
}

int geomlib_decimate_textured(geomlib_trimesh *mesh, size_t triangle_count, const geomlib_lod_params *params,
                              float *uv_error)
{
    geomlib_lod lod;
    int rc = geomlib_make_lods(mesh, &triangle_count, 1, params, &lod);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    if (uv_error) *uv_error = lod.uv_error;
    geomlib_trimesh_free(mesh);
    *mesh = lod.mesh;
    free(lod.source);
    return GEOMLIB_MESH_SUCCESS;
}
