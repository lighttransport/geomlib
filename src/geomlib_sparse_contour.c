/*
 * geomlib - Closed manifold surfaces from an inside test on a sparse grid (internal, see
 * geomlib_sparse_contour.h)
 *
 * Manifold dual contouring: one vertex per sheet of a cell, link vertices on faces that two
 * sheets share, placed by the normals at the crossings and backed off where faces cross.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_sparse_contour.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_topology.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------ inside or outside */

static void state_range(size_t begin, size_t end, unsigned worker, void *user)
{
    contour *g = (contour *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        size_t n = g->known + i;
        g->state[n] = g->inside(g, g->nodes.key[n]) ? INSIDE : OUTSIDE;
    }
}

/* Corners of the face of a cell across `axis`, on its near or far side, in a ring that is
 * counterclockwise seen from the far end of the axis. */
static void face_ring(int axis, int far_side, int ring[4])
{
    int u = 1 << ((axis + 1) % 3), v = 1 << ((axis + 2) % 3), s = far_side ? 1 << axis : 0;
    ring[0] = s; ring[1] = s | u; ring[2] = s | u | v; ring[3] = s | v;
}

/* Follow the surface from the cells at `from` on. */
bool contour_follow(contour *g, size_t from)
{
    while (from < g->cells.count) {
        size_t to = g->cells.count;
        for (size_t i = from; i < to; ++i)
            for (int c = 0; c < 8; ++c)
                if (set_add(&g->mem, &g->nodes, corner_key(g->cells.key[i], c)) == NONE) return false;
        if (g->nodes.count > g->state_capacity) {
            size_t n = g->nodes.capacity;
            uint8_t *s = (uint8_t *)take(&g->mem, g->state, g->state_capacity, n);
            if (!s) return false;
            g->state = s;
            g->state_capacity = n;
        }
        geomlib_parallel_for(g->nodes.count - g->known, 256, g->num_threads, state_range, g);
        g->known = g->nodes.count;
        for (size_t i = from; i < to; ++i) {
            uint64_t cell = g->cells.key[i];
            unsigned mask = cell_mask(g, cell);
            if (mask == 0 || mask == 255) continue;
            for (int f = 0; f < 6; ++f) {
                int ring[4], in = 0;
                face_ring(f / 2, f % 2, ring);
                for (int k = 0; k < 4; ++k) in += mask >> ring[k] & 1;
                if (in == 0 || in == 4) continue;
                if (f % 2 ? key_axis(cell, f / 2) + 1 >= g->size[f / 2] : key_axis(cell, f / 2) == 0) continue;
                if (set_add(&g->mem, &g->cells, f % 2 ? cell + axis_step(f / 2) : cell - axis_step(f / 2)) == NONE)
                    return false;
            }
        }
        from = to;
    }
    return true;
}

/* Two known points may differ although no stored cell holds the edge between them. Add the
 * cells around such edges and go on from there. */
static bool close_surface(contour *g)
{
    size_t from;
    do {
        from = g->cells.count;
        for (size_t i = 0; i < g->nodes.count; ++i)
            for (int k = 0; k < 3; ++k) {
                uint64_t key = g->nodes.key[i], u = axis_step((k + 1) % 3), v = axis_step((k + 2) % 3);
                int other = state_of(g, key + axis_step(k));
                if (other < 0 || (other > 0) == (g->state[i] > 0)) continue;
                for (int c = 0; c < 4; ++c)
                    if (set_add(&g->mem, &g->cells, key - (c & 1 ? u : 0) - (c & 2 ? v : 0)) == NONE) return false;
            }
        if (!contour_follow(g, from)) return false;
    } while (g->cells.count > from);
    return true;
}

static void cross_range(size_t begin, size_t end, unsigned worker, void *user)
{
    contour *g = (contour *)user;
    (void)worker;
    g->cross(g, begin, end);
}

bool contour_cross(contour *g)
{
    if (!close_surface(g)) return false;
    for (size_t i = 0; i < g->nodes.count; ++i)
        for (int k = 0; k < 3; ++k) {
            int other = state_of(g, g->nodes.key[i] + axis_step(k));
            if (other < 0 || (other > 0) == (g->state[i] > 0)) continue;
            if (set_add(&g->mem, &g->crossings, g->nodes.key[i] | (uint64_t)k << (3 * BITS)) == NONE) return false;
        }
    g->cross_t = (float *)take(&g->mem, NULL, 0, g->crossings.count * sizeof(float));
    g->cross_tag = (uint32_t *)take(&g->mem, NULL, 0, g->crossings.count * sizeof(uint32_t));
    if (!g->cross_t || !g->cross_tag) return false;
    geomlib_parallel_for(g->crossings.count, 64, g->num_threads, cross_range, g);
    return true;
}

/* --------------------------------------------------------------- surface */

/* Edge e of a cell: axis e / 4, from this corner */
static int edge_corner(int e)
{
    int a = e / 4, u = (a + 1) % 3, v = (a + 2) % 3;
    return (e & 1 ? 1 << u : 0) | (e & 2 ? 1 << v : 0);
}

static int edge_between(int c, int d)
{
    int low = c < d ? c : d, bit = c ^ d, a = bit == 1 ? 0 : bit == 2 ? 1 : 2;
    int u = (a + 1) % 3, v = (a + 2) % 3;
    return 4 * a + (low >> u & 1) + 2 * (low >> v & 1);
}

/* Sheet of every crossed edge of a cell, 15 for the others. Returns the number of sheets.
 * On a face with four crossings each inside corner is cut off by itself, a rule that both
 * cells of the face agree on. */
static int cell_sheets(unsigned mask, uint8_t sheet[12])
{
    int up[12], count = 0;
    for (int e = 0; e < 12; ++e) {
        int c = edge_corner(e), d = c | 1 << (e / 4);
        sheet[e] = 15;
        up[e] = (mask >> c & 1) != (mask >> d & 1) ? e : -1;
    }
    for (int f = 0; f < 6; ++f) {
        int ring[4], edge[4], cut[4], n = 0;
        face_ring(f / 2, f % 2, ring);
        for (int k = 0; k < 4; ++k) {
            edge[k] = edge_between(ring[k], ring[(k + 1) % 4]);
            if (up[edge[k]] >= 0) cut[n++] = edge[k];
        }
        for (int k = 0; k < 4; ++k) {
            int a, b;
            if (n == 4 && (mask >> ring[k] & 1)) { a = edge[(k + 3) % 4]; b = edge[k]; }
            else if (n == 2 && k == 0) { a = cut[0]; b = cut[1]; }
            else continue;
            while (up[a] != a) a = up[a];
            while (up[b] != b) b = up[b];
            up[a] = b;
        }
    }
    for (int e = 0; e < 12; ++e) {
        int r = e;
        if (up[e] < 0) continue;
        while (up[r] != r) r = up[r];
        if (sheet[r] == 15) sheet[r] = (uint8_t)count++;
        sheet[e] = sheet[r];
    }
    return count;
}

typedef struct {
    contour *g;
    uint32_t *first;       /* per cell: its first vertex */
    uint32_t *vertex_cell; /* per vertex */
    uint8_t *back_off;     /* per vertex: 0 best place ... 3 middle of the crossings */
    geomlib_vec3 *position;
} sheet_job;

/* Eigenvectors of a symmetric matrix by Jacobi rotations: columns of v */
static void eigen(double a[3][3], double v[3][3])
{
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) v[i][j] = i == j;
    for (int sweep = 0; sweep < 12; ++sweep)
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q) {
                double t, c, s, theta;
                if (fabs(a[p][q]) < 1e-15) continue;
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                t = (theta >= 0.0 ? 1.0 : -1.0) / (fabs(theta) + sqrt(theta * theta + 1.0));
                c = 1.0 / sqrt(t * t + 1.0);
                s = t * c;
                for (int k = 0; k < 3; ++k) {
                    double x = a[k][p], y = a[k][q];
                    a[k][p] = c * x - s * y; a[k][q] = s * x + c * y;
                }
                for (int k = 0; k < 3; ++k) {
                    double x = a[p][k], y = a[q][k];
                    a[p][k] = c * x - s * y; a[q][k] = s * x + c * y;
                }
                for (int k = 0; k < 3; ++k) {
                    double x = v[k][p], y = v[k][q];
                    v[k][p] = c * x - s * y; v[k][q] = s * x + c * y;
                }
            }
}

#define EDGE_OF_CELL 0.01   /* vertices keep this far from the sides of their cell, in cells */

/* Is x in the unit cell, made smaller by `inset`? Move it there along `along` if that is
 * possible. */
static bool fit_cell(double x[3], const double *along, double inset)
{
    double lo = -INFINITY, hi = INFINITY, s;
    bool in = true;
    for (int k = 0; k < 3; ++k) {
        double a = inset - x[k], b = 1.0 - inset - x[k];
        if (a <= 0.0 && b >= 0.0) { if (!along) continue; } else in = false;
        if (!along) return false;
        if (fabs(along[k]) < 1e-9) { if (a > 0.0 || b < 0.0) return false; continue; }
        a /= along[k]; b /= along[k];
        lo = fmax(lo, fmin(a, b));
        hi = fmin(hi, fmax(a, b));
    }
    if (in) return true;
    if (!along || lo > hi) return false;
    s = lo > 0.0 ? lo : hi < 0.0 ? hi : 0.0;
    for (int k = 0; k < 3; ++k) x[k] += s * along[k];
    return true;
}

static void place_vertex(const sheet_job *j, uint32_t vertex)
{
    const contour *g = j->g;
    uint32_t cell_index = j->vertex_cell[vertex];
    uint64_t cell = g->cells.key[cell_index];
    int sheet = (int)(vertex - j->first[cell_index]), n = 0, rank;
    uint8_t sheets[12];
    double p[12][3], normal[12][3], mean[3] = {0, 0, 0}, x[3];
    double a[3][3] = {{0}}, v[3][3], b[3] = {0, 0, 0}, largest;
    bool planes = true, placed = false;
    int order[3] = {0, 1, 2};
    geomlib_vec3 corner = node_position(g, cell);
    (void)cell_sheets(cell_mask(g, cell), sheets);
    for (int e = 0; e < 12; ++e) {
        int c = edge_corner(e), axis = e / 4;
        uint32_t i;
        double t;
        geomlib_vec3 f = {0, 0, 0};
        if (sheets[e] != sheet) continue;
        i = set_find(&g->crossings, corner_key(cell, c) | (uint64_t)axis << (3 * BITS));
        t = g->cross_t[i];
        if (j->back_off[vertex] >= 3) t = 0.5;
        for (int k = 0; k < 3; ++k) p[n][k] = k == axis ? t : (c >> k & 1);
        if (g->cross_tag[i] == NONE) planes = false;
        else f = g->normal(g, i);
        normal[n][0] = f.x; normal[n][1] = f.y; normal[n][2] = f.z;
        for (int k = 0; k < 3; ++k) mean[k] += p[n][k];
        ++n;
    }
    for (int k = 0; k < 3; ++k) {
        mean[k] /= n;
        mean[k] = fmin(1.0 - EDGE_OF_CELL, fmax(EDGE_OF_CELL, mean[k]));
        x[k] = mean[k];
    }
    if (planes && j->back_off[vertex] < 2) {
        for (int i = 0; i < n; ++i) {
            double d = 0.0;
            for (int k = 0; k < 3; ++k) d += normal[i][k] * (p[i][k] - mean[k]);
            for (int k = 0; k < 3; ++k) {
                b[k] += d * normal[i][k];
                for (int l = 0; l < 3; ++l) a[k][l] += normal[i][k] * normal[i][l];
            }
        }
        eigen(a, v);
        for (int i = 0; i < 2; ++i)
            for (int l = 0; l < 2 - i; ++l)
                if (a[order[l]][order[l]] < a[order[l + 1]][order[l + 1]]) {
                    int s = order[l]; order[l] = order[l + 1]; order[l + 1] = s;
                }
        largest = a[order[0]][order[0]];
        for (rank = 3; rank > 1 && a[order[rank - 1]][order[rank - 1]] < 0.05 * largest; --rank) {}
        /* Fewer planes when they do not meet in this cell */
        for (; rank > 0 && !placed; --rank) {
            double along[3];
            for (int k = 0; k < 3; ++k) { x[k] = mean[k]; along[k] = v[k][order[2]]; }
            for (int r = 0; r < rank; ++r) {
                int o = order[r];
                double s = (v[0][o] * b[0] + v[1][o] * b[1] + v[2][o] * b[2]) / a[o][o];
                for (int k = 0; k < 3; ++k) x[k] += s * v[k][o];
            }
            placed = fit_cell(x, rank == 2 ? along : NULL, rank > 1 ? -g->sharp_reach : EDGE_OF_CELL);
            if (placed) break;
        }
        if (!placed) for (int k = 0; k < 3; ++k) x[k] = mean[k];
        if (rank <= 1) {
            /* A smooth spot: the caller may know better still. */
            geomlib_vec3 q, f, at = geomlib_vec3_add(corner, geomlib_vec3_mul(
                geomlib_vec3_create((float)x[0], (float)x[1], (float)x[2]), (float)g->h));
            if (g->snap && g->snap(g, at, &q, &f)) {
                double y[3], agree = 0.0;
                y[0] = (q.x - corner.x) / g->h; y[1] = (q.y - corner.y) / g->h; y[2] = (q.z - corner.z) / g->h;
                for (int i = 0; i < n; ++i)
                    agree += fabs(f.x * normal[i][0] + f.y * normal[i][1] + f.z * normal[i][2]) / n;
                if (agree > 0.8 && fit_cell(y, NULL, EDGE_OF_CELL)) memcpy(x, y, sizeof(x));
            }
        }
        if (j->back_off[vertex] == 1) for (int k = 0; k < 3; ++k) x[k] = 0.5 * (x[k] + mean[k]);
    }
    j->position[vertex] = geomlib_vec3_add(corner, geomlib_vec3_mul(
        geomlib_vec3_create((float)x[0], (float)x[1], (float)x[2]), (float)g->h));
}

static void place_range(size_t begin, size_t end, unsigned worker, void *user)
{
    (void)worker;
    for (size_t i = begin; i < end; ++i) place_vertex((const sheet_job *)user, (uint32_t)i);
}

static geomlib_vec3 crossing_position(const contour *g, uint32_t i)
{
    uint64_t key = g->crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1);
    int axis = (int)(g->crossings.key[i] >> (3 * BITS));
    float t = g->cross_t[i] * (float)g->h;
    return geomlib_vec3_add(node_position(g, key), geomlib_vec3_create(axis == 0 ? t : 0, axis == 1 ? t : 0,
                                                                       axis == 2 ? t : 0));
}

/* How well two triangles face along d: the worse of both cosines */
static float facing(const geomlib_vec3 *p, uint32_t a, uint32_t b, uint32_t c, uint32_t e, geomlib_vec3 d)
{
    geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p[b], p[a]), geomlib_vec3_sub(p[c], p[a]));
    geomlib_vec3 m = geomlib_vec3_cross(geomlib_vec3_sub(p[c], p[a]), geomlib_vec3_sub(p[e], p[a]));
    float x = geomlib_vec3_length(n), y = geomlib_vec3_length(m);
    x = x > 0.0f ? geomlib_vec3_dot(n, d) / x : -1.0f;
    y = y > 0.0f ? geomlib_vec3_dot(m, d) / y : -1.0f;
    return x < y ? x : y;
}

/* The faces around each crossing. Vertices of cells come first in the mesh. */
static int connect_sheets(contour *g, const sheet_job *j, size_t vertices, geomlib_trimesh *out)
{
    key_set links;    /* faces of the grid with a vertex of their own */
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&links, 0, sizeof(links));
    for (size_t i = 0; i < g->crossings.count; ++i) {
        uint64_t key = g->crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1), cell[4];
        int axis = (int)(g->crossings.key[i] >> (3 * BITS)), u = (axis + 1) % 3, v = (axis + 2) % 3;
        bool up = state_of(g, key) > 0;
        uint32_t ring[8], corner[4];
        uint8_t sheets[4][12];
        int n = 0, start = -1;
        geomlib_vec3 d = geomlib_vec3_create(axis == 0, axis == 1, axis == 2);
        cell[0] = key - axis_step(u) - axis_step(v);
        cell[1] = key - axis_step(v);
        cell[2] = key;
        cell[3] = key - axis_step(u);
        for (int k = 0; k < 4; ++k) {
            uint32_t c = set_find(&g->cells, cell[k]);
            int from = (k == 0 || k == 3 ? 1 << u : 0) | (k < 2 ? 1 << v : 0);
            if (c == NONE) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
            cell_sheets(cell_mask(g, cell[k]), sheets[k]);
            corner[k] = j->first[c] + sheets[k][edge_between(from, from | 1 << axis)];
        }
        for (int k = 0; k < 4; ++k) {
            /* The face between this cell and the next one. Both sheets of a face with four
             * crossings may belong together on both sides. */
            int next = (k + 1) % 4, side_axis = k % 2 == 0 ? u : v, mine[4], theirs[4], crossed = 0;
            bool far_side = k == 0 || k == 1;
            unsigned mask = cell_mask(g, cell[k]);
            ring[n++] = corner[k];
            face_ring(side_axis, far_side, mine);
            face_ring(side_axis, !far_side, theirs);
            for (int s = 0; s < 4; ++s) crossed += (mask >> mine[s] & 1) != (mask >> mine[(s + 1) % 4] & 1);
            if (crossed == 4) {
                int in = mask >> mine[0] & 1 ? 0 : 1;   /* corners in and in + 2 are inside */
                int e0 = edge_between(mine[in], mine[in + 1]), e1 = edge_between(mine[in + 2], mine[(in + 3) % 4]);
                int f0 = edge_between(theirs[in], theirs[in + 1]);
                int f1 = edge_between(theirs[in + 2], theirs[(in + 3) % 4]);
                if (sheets[k][e0] == sheets[k][e1] && sheets[next][f0] == sheets[next][f1]) {
                    uint64_t inside = up ? key : key + axis_step(axis);
                    for (int s = in; s < 4; s += 2) {
                        uint64_t c = corner_key(cell[k], mine[s]);
                        uint32_t link;
                        size_t had = links.count;
                        if (c != inside) continue;
                        /* The point, and which of the faces around it: three normals, four quarters */
                        {
                            int a = (side_axis + 1) % 3, b = (side_axis + 2) % 3;
                            uint64_t quarter = (uint64_t)(mine[s] >> a & 1) | (uint64_t)(mine[s] >> b & 1) << 1;
                            link = set_add(&g->mem, &links,
                                           c | (uint64_t)side_axis << (3 * BITS) | quarter << (3 * BITS + 2));
                        }
                        if (link == NONE) goto done;
                        if (links.count > had) {
                            geomlib_vec3 sum = {0, 0, 0};
                            for (int w = 1; w < 4; w += 2) {
                                uint64_t o = corner_key(cell[k], mine[(s + w) % 4]);
                                uint64_t low = o < c ? o : c;
                                int edge_axis = (o < c ? c - o : o - c) == axis_step(0) ? 0
                                              : (o < c ? c - o : o - c) == axis_step(1) ? 1 : 2;
                                sum = geomlib_vec3_add(sum, crossing_position(g, set_find(&g->crossings,
                                                       low | (uint64_t)edge_axis << (3 * BITS))));
                            }
                            if (geomlib_trimesh_add_vertex(out, geomlib_vec3_mul(sum, 0.5f), NULL, NULL)) goto done;
                        }
                        start = n;
                        ring[n++] = (uint32_t)(vertices + link);
                    }
                }
            }
        }
        if (!up) {
            for (int a = 0, b = n - 1; a < b; ++a, --b) { uint32_t s = ring[a]; ring[a] = ring[b]; ring[b] = s; }
            d = geomlib_vec3_mul(d, -1.0f);
            if (start >= 0) start = n - 1 - start;
        }
        if (start < 0) {
            if (g->cross_tag[i] != NONE) {
                geomlib_vec3 f = g->normal(g, (uint32_t)i);
                float s = geomlib_vec3_dot(f, d);
                if (s != 0.0f) d = s < 0.0f ? geomlib_vec3_mul(f, -1.0f) : f;
            }
            start = facing(out->vertices, ring[1], ring[2], ring[3], ring[0], d) >
                    facing(out->vertices, ring[0], ring[1], ring[2], ring[3], d) + 1e-5f;
        }
        for (int k = 1; k + 1 < n; ++k)
            if (geomlib_trimesh_add_triangle(out, ring[start], ring[(start + k) % n], ring[(start + k + 1) % n]))
                goto done;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    set_free(&g->mem, &links);
    return rc;
}

int contour_build(contour *g, geomlib_trimesh *out)
{
    sheet_job j;
    size_t vertices = 0, cells = g->cells.count, at = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&j, 0, sizeof(j));
    memset(out, 0, sizeof(*out));
    j.g = g;
    j.first = (uint32_t *)take(&g->mem, NULL, 0, cells * sizeof(uint32_t));
    if (!j.first) return rc;
    for (size_t i = 0; i < cells; ++i) {
        uint8_t sheets[12];
        int n = cell_sheets(cell_mask(g, g->cells.key[i]), sheets);
        j.first[i] = (uint32_t)vertices;
        vertices += (size_t)n;
        g->surface_cells += n > 0;
    }
    if (!vertices) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    j.vertex_cell = (uint32_t *)take(&g->mem, NULL, 0, vertices * sizeof(uint32_t));
    j.back_off = (uint8_t *)take(&g->mem, NULL, 0, vertices);
    if (!j.vertex_cell || !j.back_off) goto done;
    memset(j.back_off, 0, vertices);
    for (size_t i = 0; i < cells; ++i)
        for (size_t end = i + 1 < cells ? j.first[i + 1] : vertices; at < end; ++at) j.vertex_cell[at] = (uint32_t)i;
    /* The mesh counts as well: a vertex takes 12 bytes and belongs to two faces of 12. */
    if (vertices > (g->mem.limit - g->mem.used) / 48) goto done;
    rc = geomlib_trimesh_init(out, vertices, 2 * vertices + 16);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (g->mem.used + 48 * vertices > g->mem.peak) g->mem.peak = g->mem.used + 48 * vertices;
    out->vertex_count = vertices;
    j.position = out->vertices;
    geomlib_parallel_for(vertices, 64, g->num_threads, place_range, &j);
    rc = connect_sheets(g, &j, vertices, out);
    for (int round = 0; round < 8 && rc == GEOMLIB_MESH_SUCCESS; ++round) {
        geomlib_self_intersection x = geomlib_detect_self_intersections(out);
        size_t moved = 0;
        g->crossing_pairs = x.pair_count;
        j.position = out->vertices;
        if (round < 7)
            for (size_t i = 0; i < x.pair_count; ++i)
                for (int k = 0; k < 6; ++k) {
                    uint32_t v = out->indices[3 * (size_t)(k < 3 ? x.pairs[i].face0 : x.pairs[i].face1) + k % 3];
                    /* At most one step a round: the top bit marks those done. */
                    if (v >= vertices || j.back_off[v] >= 3) continue;
                    j.back_off[v] = (uint8_t)((j.back_off[v] + 1) | 128);
                    moved++;
                }
        geomlib_self_intersection_free(&x);
        if (!moved) break;
        for (size_t v = 0; v < vertices; ++v)
            if (j.back_off[v] & 128) {
                j.back_off[v] &= 127;
                place_vertex(&j, (uint32_t)v);
            }
    }
done:
    give(&g->mem, j.first, cells * sizeof(uint32_t));
    give(&g->mem, j.vertex_cell, vertices * sizeof(uint32_t));
    give(&g->mem, j.back_off, vertices);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_trimesh_free(out);
    return rc;
}

void contour_free(contour *g)
{
    set_free(&g->mem, &g->nodes);
    set_free(&g->mem, &g->cells);
    set_free(&g->mem, &g->crossings);
    free(g->state); free(g->cross_t); free(g->cross_tag);
    g->state = NULL; g->cross_t = NULL; g->cross_tag = NULL;
}
