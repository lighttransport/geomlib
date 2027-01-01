/*
 * geomlib - Scalable locally injective mappings (see geomlib_slim.h)
 *
 * Written from the papers listed in docs/contracts/slim.md. C11, no external
 * dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_slim.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib_sparse_chol.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Gradient of the hat functions of the three corners in the plane of the triangle,
 * and its area. */
typedef struct { double gx[3], gy[3], area; } rest_shape;

/* A 2x2 map: rows are u and v. */
typedef struct { double a, b, c, d; } map2;

typedef struct {
    const uint32_t *tri;
    size_t nt, nv;
    rest_shape *rest;
    double *uv, *trial, *step, *rhs; /* u of all vertices, then v */
    double total_area;
    /* System pattern, the same in every iteration */
    geomlib_spmat a;
    size_t *slot;                    /* 36 value indices per triangle */
    size_t *diagonal;
} slim;

geomlib_slim_params geomlib_slim_params_default(void)
{
    geomlib_slim_params p;
    p.max_iterations = 30;
    p.tolerance = 1e-3;
    p.use_initial = false;
    return p;
}

static map2 jacobian(const slim *s, size_t t, const double *x)
{
    const rest_shape *r = &s->rest[t];
    const uint32_t *v = &s->tri[3 * t];
    map2 j = {0, 0, 0, 0};
    for (int k = 0; k < 3; ++k) {
        j.a += x[v[k]] * r->gx[k];
        j.b += x[v[k]] * r->gy[k];
        j.c += x[s->nv + v[k]] * r->gx[k];
        j.d += x[s->nv + v[k]] * r->gy[k];
    }
    return j;
}

/* s1^2 + s1^-2 + s2^2 + s2^-2 without the singular values themselves. */
static double energy(const slim *s, const double *x)
{
    double sum = 0.0;
    for (size_t t = 0; t < s->nt; ++t) {
        map2 j = jacobian(s, t, x);
        double det = j.a * j.d - j.b * j.c;
        double norm = j.a * j.a + j.b * j.b + j.c * j.c + j.d * j.d;
        if (!(det > 0.0)) return INFINITY;
        sum += s->rest[t].area * norm * (1.0 + 1.0 / (det * det));
    }
    return sum;
}

static double corner_cross(const slim *s, size_t t, const double *x, const double *y)
{
    const uint32_t *v = &s->tri[3 * t];
    size_t n = s->nv;
    return (x[v[1]] - x[v[0]]) * (y[n + v[2]] - y[n + v[0]]) -
           (x[n + v[1]] - x[n + v[0]]) * (y[v[2]] - y[v[0]]);
}

/* Largest step at which no triangle has lost its area. */
static double largest_step(const slim *s)
{
    double best = INFINITY;
    for (size_t t = 0; t < s->nt; ++t) {
        /* The area along the step is c + b h + a h^2 with c > 0. */
        double c = corner_cross(s, t, s->uv, s->uv), a = corner_cross(s, t, s->step, s->step);
        double b = corner_cross(s, t, s->uv, s->step) + corner_cross(s, t, s->step, s->uv);
        double disc = b * b - 4.0 * a * c, h;
        if (disc < 0.0) continue;
        disc = sqrt(disc);
        /* The smallest positive root, without cancellation */
        if (b < 0.0) h = 2.0 * c / (disc - b);
        else h = a < 0.0 ? (-b - disc) / (2.0 * a) : INFINITY;
        if (h > 0.0 && h < best) best = h;
    }
    return best;
}

static double weight(double s)
{
    /* (s - s^-3) / (s - 1) with the common factor divided out */
    return sqrt((s + 1.0) * (s * s + 1.0) / (s * s * s));
}

/* Boundary vertices in order, counterclockwise. Fails unless the mesh is a disk:
 * connected, manifold, consistently wound and with one simple boundary. */
static int disk_boundary(const geomlib_trimesh *mesh, uint32_t **loop_out, size_t *count_out)
{
    size_t nv = mesh->vertex_count, nc = 3 * mesh->triangle_count, edges = 0, boundary = 0;
    uint32_t *start = (uint32_t *)calloc(nv + 1, sizeof(uint32_t)); /* corners by vertex */
    uint32_t *corner = (uint32_t *)malloc(nc * sizeof(uint32_t));
    uint32_t *next = (uint32_t *)malloc(nv * sizeof(uint32_t));
    uint32_t *loop = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!start || !corner || !next) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (size_t c = 0; c < nc; ++c) start[mesh->indices[c]]++;
    for (size_t v = 0, sum = 0; v <= nv; ++v) {
        size_t n = start[v];
        if (v < nv && !n) goto done; /* unused vertex */
        start[v] = (uint32_t)sum;
        sum += n;
    }
    for (size_t c = 0; c < nc; ++c) corner[start[mesh->indices[c]]++] = (uint32_t)c;
    for (size_t v = nv; v > 0; --v) start[v] = start[v - 1];
    start[0] = 0;
    memset(next, 0xff, nv * sizeof(uint32_t));
    for (size_t c = 0; c < nc; ++c) {
        uint32_t a = mesh->indices[c], b = mesh->indices[c - c % 3 + (c + 1) % 3];
        size_t same = 0, opposite = 0;
        if (a == b) goto done;
        for (uint32_t i = start[a]; i < start[a + 1]; ++i) {
            uint32_t d = corner[i], f = d - d % 3;
            same += mesh->indices[f + (d + 1) % 3] == b;
            opposite += mesh->indices[f + (d + 2) % 3] == b;
        }
        if (same != 1 || opposite > 1) goto done;
        if (!opposite) {
            if (next[a] != UINT32_MAX) goto done;
            next[a] = b;
            boundary++;
        }
        edges += !opposite ? 2 : 1;
    }
    edges /= 2;
    if (!boundary || nv + mesh->triangle_count != edges + 1) goto done;
    loop = (uint32_t *)malloc(boundary * sizeof(uint32_t));
    if (!loop) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        uint32_t v = 0;
        size_t n = 0;
        while (next[v] == UINT32_MAX) v++;
        for (uint32_t w = v; n < boundary; ) {
            loop[n++] = w;
            w = next[w];
            if (w == UINT32_MAX) goto done;
            if (w == v) break;
        }
        if (n != boundary || next[loop[n - 1]] != v) goto done;
    }
    /* With one boundary, V - E + F = 1 leaves a disk, or a disk next to a torus. */
    {
        uint32_t *stack = next, seen = 1, top = 0;
        uint8_t *mark = (uint8_t *)calloc(nv, 1);
        if (!mark) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        stack[top++] = 0;
        mark[0] = 1;
        while (top) {
            uint32_t v = stack[--top];
            for (uint32_t i = start[v]; i < start[v + 1]; ++i)
                for (uint32_t k = 1; k < 3; ++k) {
                    uint32_t d = corner[i], w = mesh->indices[d - d % 3 + (d + k) % 3];
                    if (!mark[w]) { mark[w] = 1; seen++; stack[top++] = w; }
                }
        }
        free(mark);
        if (seen != nv) goto done;
    }
    rc = GEOMLIB_MESH_SUCCESS;

done:
    free(start); free(corner); free(next);
    if (rc != GEOMLIB_MESH_SUCCESS) { free(loop); loop = NULL; }
    *loop_out = loop;
    *count_out = loop ? boundary : 0;
    return rc;
}

static void set_rest_shapes(slim *s, const geomlib_trimesh *mesh)
{
    double mean;
    s->total_area = 0.0;
    for (size_t t = 0; t < s->nt; ++t) {
        double p[3][3], e1[3], e2[3], l = 0.0, dot = 0.0, height2 = 0.0, x;
        for (int k = 0; k < 3; ++k) {
            geomlib_vec3 q = mesh->vertices[s->tri[3 * t + k]];
            p[k][0] = q.x; p[k][1] = q.y; p[k][2] = q.z;
        }
        for (int i = 0; i < 3; ++i) {
            e1[i] = p[1][i] - p[0][i];
            e2[i] = p[2][i] - p[0][i];
            l += e1[i] * e1[i];
            dot += e1[i] * e2[i];
        }
        x = l > 0.0 ? dot / l : 0.0;
        for (int i = 0; i < 3; ++i) height2 += (e2[i] - x * e1[i]) * (e2[i] - x * e1[i]);
        /* For now: length, foot of the third corner, height */
        s->rest[t].gx[0] = sqrt(l);
        s->rest[t].gx[1] = x * sqrt(l);
        s->rest[t].gx[2] = sqrt(height2);
        s->rest[t].area = 0.5 * sqrt(l) * sqrt(height2);
        s->total_area += s->rest[t].area;
    }
    mean = s->total_area / (double)s->nt;
    for (size_t t = 0; t < s->nt; ++t) {
        rest_shape *r = &s->rest[t];
        double l = r->gx[0], x = r->gx[1], h = r->gx[2];
        double longest = fmax(l, fmax(hypot(x, h), hypot(l - x, h)));
        if (!(r->area > 1e-8 * mean) || !(r->area > 1e-6 * longest * longest)) {
            r->area = 1e-4 * mean;
            l = sqrt(4.0 * r->area / sqrt(3.0));
            x = 0.5 * l;
            h = 2.0 * r->area / l;
        }
        r->gx[0] = -1.0 / l;
        r->gx[1] = 1.0 / l;
        r->gx[2] = 0.0;
        r->gy[0] = (x / l - 1.0) / h;
        r->gy[1] = -x / l / h;
        r->gy[2] = 1.0 / h;
    }
}

static size_t find_slot(const geomlib_spmat *a, uint32_t row, uint32_t col)
{
    size_t lo = a->rowptr[row], hi = a->rowptr[row + 1];
    while (hi - lo > 1) {
        size_t mid = lo + (hi - lo) / 2;
        if (a->colidx[mid] <= col) lo = mid; else hi = mid;
    }
    return lo;
}

/* Pattern of the system over both coordinates */
static int build_pattern(slim *s)
{
    size_t count = 36 * s->nt, n = 2 * s->nv;
    uint32_t *rows = (uint32_t *)malloc(count * sizeof(uint32_t));
    uint32_t *cols = (uint32_t *)malloc(count * sizeof(uint32_t));
    double *vals = (double *)malloc(count * sizeof(double));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    s->slot = (size_t *)malloc(count * sizeof(size_t));
    s->diagonal = (size_t *)malloc(n * sizeof(size_t));
    if (rows && cols && vals && s->slot && s->diagonal) {
        for (size_t i = 0; i < count; ++i) {
            const uint32_t *v = &s->tri[i / 36 * 3];
            size_t r = i % 36 / 6, c = i % 6;
            rows[i] = v[r % 3] + (r >= 3 ? (uint32_t)s->nv : 0);
            cols[i] = v[c % 3] + (c >= 3 ? (uint32_t)s->nv : 0);
            vals[i] = 1.0;
        }
        if (geomlib_spmat_from_triplets(rows, cols, vals, count, n, n, &s->a) == GEOMLIB_SPARSE_SUCCESS) {
            for (size_t i = 0; i < count; ++i) s->slot[i] = find_slot(&s->a, rows[i], cols[i]);
            for (size_t i = 0; i < n; ++i) s->diagonal[i] = find_slot(&s->a, (uint32_t)i, (uint32_t)i);
            rc = GEOMLIB_MESH_SUCCESS;
        }
    }
    free(rows); free(cols); free(vals);
    return rc;
}

/* Fill the system for the change of the UVs. */
static void assemble(slim *s)
{
    double proximal, scale = 0.0;
    memset(s->a.values, 0, s->a.nnz * sizeof(double));
    memset(s->rhs, 0, 2 * s->nv * sizeof(double));
    for (size_t t = 0; t < s->nt; ++t) {
        const rest_shape *r = &s->rest[t];
        const uint32_t *v = &s->tri[3 * t];
        map2 j = jacobian(s, t, s->uv);
        /* Sum and difference of the singular values, and the angles of the frames */
        double e = 0.5 * (j.a + j.d), f = 0.5 * (j.a - j.d);
        double g = 0.5 * (j.c + j.b), h = 0.5 * (j.c - j.b);
        double q = hypot(e, h), p = hypot(f, g);
        double s1 = q + p, s2 = (j.a * j.d - j.b * j.c) / s1;
        double cr = q > 0.0 ? e / q : 1.0, sr = q > 0.0 ? h / q : 0.0; /* closest rotation */
        double w1 = weight(s1), w2 = weight(s2);
        double both = atan2(h, e), diff = p > 0.0 ? atan2(g, f) : 0.0;
        double angle = 0.5 * (both + diff), cu = cos(angle), su = sin(angle);
        double d1 = w1 * w1, d2 = w2 * w2; /* W^2 = U diag(d) U^T */
        double m[2][2], dx[2], dy[2];
        m[0][0] = r->area * (d1 * cu * cu + d2 * su * su);
        m[1][1] = r->area * (d1 * su * su + d2 * cu * cu);
        m[0][1] = m[1][0] = r->area * (d1 - d2) * cu * su;
        dx[0] = cr - j.a; dy[0] = -sr - j.b;
        dx[1] = sr - j.c; dy[1] = cr - j.d;
        for (int i = 0; i < 6; ++i) {
            int vi = i % 3, ci = i / 3;
            double b = 0.0;
            for (int k = 0; k < 2; ++k)
                b += m[ci][k] * (r->gx[vi] * dx[k] + r->gy[vi] * dy[k]);
            s->rhs[(ci ? s->nv : 0) + v[vi]] += b;
            for (int k = 0; k < 6; ++k) {
                int vk = k % 3, ck = k / 3;
                double value = m[ci][ck] * (r->gx[vi] * r->gx[vk] + r->gy[vi] * r->gy[vk]);
                s->a.values[s->slot[36 * t + (size_t)(6 * i + k)]] += value;
            }
        }
    }
    for (size_t i = 0; i < 2 * s->nv; ++i) scale += s->a.values[s->diagonal[i]];
    /* The entries have no unit. The first term is far below the smallest eigenvalue that
     * matters; the second keeps the matrix definite where the weights are large. */
    proximal = fmax(1e-4 / (double)s->nv, 1e-12 * scale / (2.0 * (double)s->nv));
    for (size_t i = 0; i < 2 * s->nv; ++i) s->a.values[s->diagonal[i]] += proximal;
}

/* Equal weights and a circle: folds nothing, whatever the triangles look like. */
static int tutte_start(slim *s, const uint32_t *loop, size_t boundary)
{
    size_t interior = 0, count = 0, cap = 12 * s->nt;
    double radius = sqrt(s->total_area / M_PI);
    uint32_t *id = (uint32_t *)malloc(s->nv * sizeof(uint32_t));
    uint32_t *rows = (uint32_t *)malloc(cap * sizeof(uint32_t));
    uint32_t *cols = (uint32_t *)malloc(cap * sizeof(uint32_t));
    double *vals = (double *)malloc(cap * sizeof(double));
    double *b = (double *)calloc(2 * s->nv, sizeof(double));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (!id || !rows || !cols || !vals || !b) goto done;
    memset(id, 0, s->nv * sizeof(uint32_t));
    for (size_t i = 0; i < boundary; ++i) {
        double angle = 2.0 * M_PI * (double)i / (double)boundary;
        id[loop[i]] = UINT32_MAX;
        s->uv[loop[i]] = radius * cos(angle);
        s->uv[s->nv + loop[i]] = radius * sin(angle);
    }
    for (size_t v = 0; v < s->nv; ++v)
        if (id[v] != UINT32_MAX) id[v] = (uint32_t)interior++;
    rc = GEOMLIB_MESH_SUCCESS;
    if (interior) {
        geomlib_spmat a;
        geomlib_chol f;
        /* Both triangles at an inner edge add 1/2 on either side: symmetric. */
        for (size_t c = 0; c < 3 * s->nt; ++c) {
            uint32_t v[2] = {s->tri[c], s->tri[c - c % 3 + (c + 1) % 3]};
            for (int k = 0; k < 2; ++k) {
                uint32_t i = id[v[k]], o = id[v[1 - k]];
                if (i == UINT32_MAX) continue;
                rows[count] = i; cols[count] = i; vals[count++] = 1.0;
                if (o != UINT32_MAX) {
                    rows[count] = i; cols[count] = o; vals[count++] = -1.0;
                } else {
                    b[i] += s->uv[v[1 - k]];
                    b[interior + i] += s->uv[s->nv + v[1 - k]];
                }
            }
        }
        if (geomlib_spmat_from_triplets(rows, cols, vals, count, interior, interior, &a) !=
            GEOMLIB_SPARSE_SUCCESS) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        rc = geomlib_chol_factor(&a, &f) == GEOMLIB_SPARSE_SUCCESS ? GEOMLIB_MESH_SUCCESS
                                                                   : GEOMLIB_MESH_ERROR_INVALID;
        geomlib_spmat_free(&a);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        geomlib_chol_solve(&f, b, b);
        geomlib_chol_solve(&f, b + interior, b + interior);
        geomlib_chol_free(&f);
        for (size_t v = 0; v < s->nv; ++v) {
            if (id[v] == UINT32_MAX) continue;
            s->uv[v] = b[id[v]];
            s->uv[s->nv + v] = b[interior + id[v]];
        }
    }
done:
    free(id); free(rows); free(cols); free(vals); free(b);
    return rc;
}

/* Best common scale for the UVs: minimize A k^2 + B / k^2. */
static void scale_start(slim *s)
{
    double grow = 0.0, shrink = 0.0, k;
    for (size_t t = 0; t < s->nt; ++t) {
        map2 j = jacobian(s, t, s->uv);
        double det = j.a * j.d - j.b * j.c;
        double norm = j.a * j.a + j.b * j.b + j.c * j.c + j.d * j.d;
        grow += s->rest[t].area * norm;
        shrink += s->rest[t].area * norm / (det * det);
    }
    k = pow(shrink / grow, 0.25);
    if (!isfinite(k) || !(k > 0.0)) return;
    for (size_t i = 0; i < 2 * s->nv; ++i) s->uv[i] *= k;
}

int geomlib_parameterize_slim(const geomlib_trimesh *mesh, const geomlib_slim_params *params,
                              geomlib_uv_coords *uvs, geomlib_slim_stats *stats)
{
    geomlib_slim_params p = params ? *params : geomlib_slim_params_default();
    slim s;
    geomlib_chol factor = {0};
    uint32_t *loop = NULL;
    size_t boundary = 0;
    double now;
    int rc, iteration = 0;

    if (stats) memset(stats, 0, sizeof(*stats));
    if (!mesh || !uvs || !uvs->uvs || !mesh->vertices || !mesh->indices || !mesh->triangle_count ||
        mesh->vertex_count > INT32_MAX / 2 || mesh->triangle_count > SIZE_MAX / (36 * sizeof(double)) ||
        mesh->triangle_count > UINT32_MAX / 36) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t c = 0; c < 3 * mesh->triangle_count; ++c)
        if (mesh->indices[c] >= mesh->vertex_count) return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t v = 0; v < mesh->vertex_count; ++v)
        if (!isfinite(mesh->vertices[v].x) || !isfinite(mesh->vertices[v].y) ||
            !isfinite(mesh->vertices[v].z)) return GEOMLIB_MESH_ERROR_INVALID;
    rc = disk_boundary(mesh, &loop, &boundary);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;

    memset(&s, 0, sizeof(s));
    s.tri = mesh->indices;
    s.nt = mesh->triangle_count;
    s.nv = mesh->vertex_count;
    s.rest = (rest_shape *)malloc(s.nt * sizeof(rest_shape));
    s.uv = (double *)malloc(2 * s.nv * sizeof(double));
    s.trial = (double *)malloc(2 * s.nv * sizeof(double));
    s.step = (double *)malloc(2 * s.nv * sizeof(double));
    s.rhs = (double *)malloc(2 * s.nv * sizeof(double));
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!s.rest || !s.uv || !s.trial || !s.step || !s.rhs) goto done;
    set_rest_shapes(&s, mesh);
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (!(s.total_area > 0.0) || !isfinite(s.total_area)) goto done;

    now = INFINITY;
    if (p.use_initial) {
        for (size_t v = 0; v < s.nv; ++v) {
            s.uv[v] = uvs->uvs[v].x;
            s.uv[s.nv + v] = uvs->uvs[v].y;
        }
        if (isfinite(energy(&s, s.uv))) scale_start(&s);
        now = energy(&s, s.uv);
    }
    if (!isfinite(now)) {
        rc = tutte_start(&s, loop, boundary);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        rc = GEOMLIB_MESH_ERROR_INVALID;
        if (!isfinite(energy(&s, s.uv))) goto done; /* folded by rounding */
        scale_start(&s);
        now = energy(&s, s.uv);
        if (!isfinite(now)) goto done;
    }
    if (stats) stats->initial_energy = now / s.total_area;

    rc = build_pattern(&s);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    while (iteration < p.max_iterations) {
        double h, lower = INFINITY;
        assemble(&s);
        int status = iteration ? geomlib_chol_refactor(&s.a, &factor) : geomlib_chol_factor(&s.a, &factor);
        if (status != GEOMLIB_SPARSE_SUCCESS) break;
        geomlib_chol_solve(&factor, s.rhs, s.step);
        h = fmin(1.0, 0.8 * largest_step(&s));
        for (int k = 0; k < 40 && h > 0.0; ++k, h *= 0.5) {
            for (size_t i = 0; i < 2 * s.nv; ++i) s.trial[i] = s.uv[i] + h * s.step[i];
            lower = energy(&s, s.trial);
            if (lower < now) break;
        }
        if (!(lower < now)) break;
        { double *swap = s.uv; s.uv = s.trial; s.trial = swap; }
        iteration++;
        h = now - lower;
        now = lower;
        /* Go on while a step removes a good part of the distortion that is left. */
        if (h < p.tolerance * now && !(h > 0.1 * (now - 4.0 * s.total_area))) break;
        if (now - 4.0 * s.total_area < 1e-6 * s.total_area) break;
    }
    {
        /* Near the origin floats are the most precise. */
        double lo[2] = {INFINITY, INFINITY}, hi[2] = {-INFINITY, -INFINITY};
        size_t flipped = 0;
        for (size_t i = 0; i < 2 * s.nv; ++i) {
            int k = i >= s.nv;
            if (s.uv[i] < lo[k]) lo[k] = s.uv[i];
            if (s.uv[i] > hi[k]) hi[k] = s.uv[i];
        }
        for (size_t v = 0; v < s.nv; ++v) {
            uvs->uvs[v].x = (float)(s.uv[v] - 0.5 * (lo[0] + hi[0]));
            uvs->uvs[v].y = (float)(s.uv[s.nv + v] - 0.5 * (lo[1] + hi[1]));
        }
        for (size_t t = 0; t < s.nt; ++t) {
            geomlib_vec2 a = uvs->uvs[s.tri[3 * t]], b = uvs->uvs[s.tri[3 * t + 1]],
                         c = uvs->uvs[s.tri[3 * t + 2]];
            flipped += !(((double)b.x - a.x) * ((double)c.y - a.y) -
                         ((double)b.y - a.y) * ((double)c.x - a.x) > 0.0);
        }
        if (stats) {
            stats->final_energy = now / s.total_area;
            stats->iterations = iteration;
            stats->flipped = flipped;
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;

done:
    free(loop);
    geomlib_chol_free(&factor);
    free(s.rest); free(s.uv); free(s.trial); free(s.step); free(s.rhs);
    free(s.slot); free(s.diagonal);
    geomlib_spmat_free(&s.a);
    return rc;
}
