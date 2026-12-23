/*
 * geomlib - Mesh Parameterization
 *
 * Wave 1: cotangent/Tutte harmonic Dirichlet solves, free-boundary LSCM
 * (complex least squares) and ARAP UV (local/global), all built on the
 * C11 sparse solver module.
 *
 * Papers (clean-room, no library source consulted):
 *  - Levy, Petitjean, Ray, Maillot, "Least Squares Conformal Maps for
 *    Automatic Texture Atlas Generation", SIGGRAPH 2002.
 *  - Liu, Zhang, Gotsman, Gu, "A Local/Global Approach to Mesh
 *    Parameterization", SGP 2008.
 *  - Tutte, "How to draw a graph", Proc. LMS 1963.
 */

#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_healing.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib_sparse_chol.h"
#include "geomlib_parameterization_internal.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------------- */
/* Boundary helpers (kept from the original API)                             */
/* ------------------------------------------------------------------------- */

typedef struct { uint32_t a, b; } boundary_edge;

static int compare_boundary_edge(const void *pa, const void *pb)
{
    const boundary_edge *x = (const boundary_edge *)pa;
    const boundary_edge *y = (const boundary_edge *)pb;
    if (x->a < y->a) return -1;
    if (x->a > y->a) return 1;
    if (x->b < y->b) return -1;
    if (x->b > y->b) return 1;
    return 0;
}

int geomlib_find_boundary_loop(
    const geomlib_trimesh *mesh,
    uint32_t **boundary_vertices,
    size_t *boundary_count
) {
    size_t nedge, i, nboundary = 0, count = 0;
    boundary_edge *edges;
    uint32_t *boundary, *degree, *adj;
    size_t *offset;
    uint32_t start, cur, prev;

    if (!mesh || !boundary_vertices || !boundary_count || !mesh->indices)
        return GEOMLIB_MESH_ERROR_INVALID;
    nedge = mesh->triangle_count * 3;
    edges = (boundary_edge *)malloc((nedge ? nedge : 1) * sizeof(boundary_edge));
    degree = (uint32_t *)calloc(mesh->vertex_count, sizeof(uint32_t));
    if (!edges || !degree) {
        free(edges); free(degree);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < nedge; ++i) {
        uint32_t a = mesh->indices[i];
        uint32_t b = mesh->indices[(i / 3) * 3 + ((i + 1) % 3)];
        if (a > b) { uint32_t t = a; a = b; b = t; }
        edges[i].a = a;
        edges[i].b = b;
    }
    qsort(edges, nedge, sizeof(boundary_edge), compare_boundary_edge);

    /* Keep edges with odd multiplicity (normally exactly one incident face). */
    for (i = 0; i < nedge;) {
        size_t j = i + 1;
        while (j < nedge && compare_boundary_edge(&edges[i], &edges[j]) == 0) ++j;
        if (((j - i) & 1u) != 0) {
            edges[nboundary++] = edges[i];
            degree[edges[i].a]++;
            degree[edges[i].b]++;
        }
        i = j;
    }
    if (nboundary == 0) {
        free(edges); free(degree);
        *boundary_vertices = NULL;
        *boundary_count = 0;
        return GEOMLIB_MESH_ERROR_INVALID;
    }

    offset = (size_t *)calloc(mesh->vertex_count + 1, sizeof(size_t));
    adj = (uint32_t *)malloc(nboundary * 2 * sizeof(uint32_t));
    boundary = (uint32_t *)malloc(mesh->vertex_count * sizeof(uint32_t));
    if (!offset || !adj || !boundary) {
        free(edges); free(degree); free(offset); free(adj); free(boundary);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < mesh->vertex_count; ++i) offset[i+1] = offset[i] + degree[i];
    {
        size_t *cursor = (size_t *)malloc(mesh->vertex_count * sizeof(size_t));
        if (!cursor) {
            free(edges); free(degree); free(offset); free(adj); free(boundary);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        memcpy(cursor, offset, mesh->vertex_count * sizeof(size_t));
        for (i = 0; i < nboundary; ++i) {
            uint32_t a = edges[i].a, b = edges[i].b;
            adj[cursor[a]++] = b;
            adj[cursor[b]++] = a;
        }
        free(cursor);
    }

    start = edges[0].a;
    cur = start;
    prev = UINT32_MAX;
    do {
        if (count >= mesh->vertex_count) break;
        boundary[count++] = cur;
        uint32_t next = UINT32_MAX;
        for (i = offset[cur]; i < offset[cur+1]; ++i) {
            if (adj[i] != prev) { next = adj[i]; break; }
        }
        if (next == UINT32_MAX) break;
        prev = cur;
        cur = next;
    } while (cur != start);

    free(edges); free(degree); free(offset); free(adj);
    *boundary_vertices = boundary;
    *boundary_count = count;
    return GEOMLIB_MESH_SUCCESS;
}

void geomlib_pin_boundary_circle(const uint32_t *boundary_vertices,
                                 size_t boundary_count, geomlib_vec2 *uvs)
{
    for (size_t i = 0; i < boundary_count; ++i) {
        float angle = 2.0f * (float)M_PI * (float)i / (float)boundary_count;
        uint32_t v = boundary_vertices[i];
        uvs[v].x = cosf(angle) * 0.5f + 0.5f;
        uvs[v].y = sinf(angle) * 0.5f + 0.5f;
    }
}

void geomlib_pin_boundary_square(const uint32_t *boundary_vertices,
                                 size_t boundary_count, geomlib_vec2 *uvs)
{
    for (size_t i = 0; i < boundary_count; ++i) {
        float t = (float)i / (float)boundary_count;
        uint32_t v = boundary_vertices[i];
        if (t < 0.25f) { uvs[v].x = t * 4.0f; uvs[v].y = 0.0f; }
        else if (t < 0.5f) { uvs[v].x = 1.0f; uvs[v].y = (t - 0.25f) * 4.0f; }
        else if (t < 0.75f) { uvs[v].x = 1.0f - (t - 0.5f) * 4.0f; uvs[v].y = 1.0f; }
        else { uvs[v].x = 0.0f; uvs[v].y = 1.0f - (t - 0.75f) * 4.0f; }
    }
}

/* ------------------------------------------------------------------------- */
/* Dirichlet solver on a sparse SPD matrix                                   */
/* ------------------------------------------------------------------------- */

/* Solve L_II x_I = -L_IB x_B with x_B = values on fixed vertices.
 * Fixed rows/columns are replaced by identity so the system stays SPD. */
static int solve_dirichlet(const geomlib_spmat *l, const bool *fixed,
                           const double *values, double *x)
{
    size_t n = l->nrows;
    size_t cap = l->nnz + n + 1;
    uint32_t *rows = (uint32_t *)malloc(cap * sizeof(uint32_t));
    uint32_t *cols = (uint32_t *)malloc(cap * sizeof(uint32_t));
    double *vals = (double *)malloc(cap * sizeof(double));
    double *b = (double *)calloc(n, sizeof(double));
    geomlib_spmat a;
    geomlib_sparse_solve_params params = geomlib_sparse_solve_params_default();
    size_t k, count = 0;
    int rc;

    if (!rows || !cols || !vals || !b) {
        free(rows); free(cols); free(vals); free(b);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    for (size_t r = 0; r < n; ++r) {
        if (fixed[r]) {
            rows[count] = (uint32_t)r;
            cols[count] = (uint32_t)r;
            vals[count++] = 1.0;
            b[r] = values[r];
            continue;
        }
        b[r] = 0.0;
        for (k = l->rowptr[r]; k < l->rowptr[r + 1]; ++k) {
            uint32_t c = l->colidx[k];
            if (fixed[c]) {
                b[r] -= l->values[k] * values[c];
            } else {
                rows[count] = (uint32_t)r;
                cols[count] = c;
                vals[count++] = l->values[k];
            }
        }
    }

    /* The Dirichlet system is a cotan Laplacian, which is SPD but can have a
     * large condition number (it grows like the square of the mesh diameter in
     * grid cells). Jacobi-preconditioned CG stalls at a relative residual near
     * 1e-8 on realistic meshes, so demanding 1e-11 made CG report NO_CONVERGE
     * and parameterization fail even though the result was already accurate to
     * well below a pixel. Ask only for what CG can actually deliver. */
    params.max_iterations = (int)(50 * n + 100);
    params.tolerance = 1e-8;
    rc = geomlib_spmat_from_triplets(rows, cols, vals, count, n, n, &a);
    if (rc == GEOMLIB_SPARSE_SUCCESS) {
        rc = geomlib_solve_cg_sparse(&a, b, x, &params);
        geomlib_spmat_free(&a);
    }
    free(rows); free(cols); free(vals); free(b);
    return rc == GEOMLIB_SPARSE_SUCCESS ? GEOMLIB_MESH_SUCCESS
                                        : GEOMLIB_MESH_ERROR_INVALID;
}

/* ------------------------------------------------------------------------- */
/* Cotangent / Tutte harmonic parameterization                               */
/* ------------------------------------------------------------------------- */

int geomlib_parameterize_harmonic(const geomlib_trimesh *mesh,
                                  geomlib_boundary_shape boundary,
                                  geomlib_uv_coords *uvs)
{
    uint32_t *boundary_verts = NULL;
    size_t boundary_count = 0;
    bool *fixed;
    geomlib_spmat l;
    double *u, *v;
    int rc;

    if (!mesh || !uvs || !uvs->uvs) return GEOMLIB_MESH_ERROR_INVALID;
    rc = geomlib_find_boundary_loop(mesh, &boundary_verts, &boundary_count);
    if (rc != GEOMLIB_MESH_SUCCESS || boundary_count == 0) return GEOMLIB_MESH_ERROR_INVALID;

    fixed = (bool *)calloc(mesh->vertex_count, sizeof(bool));
    u = (double *)calloc(mesh->vertex_count, sizeof(double));
    v = (double *)calloc(mesh->vertex_count, sizeof(double));
    if (!fixed || !u || !v) {
        free(fixed); free(u); free(v); free(boundary_verts);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (size_t i = 0; i < boundary_count; ++i) fixed[boundary_verts[i]] = true;
    if (boundary == GEOMLIB_BOUNDARY_CIRCLE)
        geomlib_pin_boundary_circle(boundary_verts, boundary_count, uvs->uvs);
    else
        geomlib_pin_boundary_square(boundary_verts, boundary_count, uvs->uvs);
    for (size_t i = 0; i < mesh->vertex_count; ++i) {
        u[i] = uvs->uvs[i].x;
        v[i] = uvs->uvs[i].y;
    }

    rc = geomlib_cotmatrix(mesh, &l);
    if (rc == GEOMLIB_SPARSE_SUCCESS) {
        rc = solve_dirichlet(&l, fixed, u, u);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = solve_dirichlet(&l, fixed, v, v);
        geomlib_spmat_free(&l);
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (size_t i = 0; i < mesh->vertex_count; ++i) {
            uvs->uvs[i].x = (float)u[i];
            uvs->uvs[i].y = (float)v[i];
        }
    }

    free(fixed); free(u); free(v); free(boundary_verts);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* Sparse least-squares helper (used by LSCM and ARAP)                       */
/* ------------------------------------------------------------------------- */

typedef struct {
    uint32_t *rows, *cols;
    double *vals;
    double *b;
    size_t count, cap;
    size_t ncols;
} ls_system;

static int ls_init(ls_system *s, size_t ncols, size_t hint)
{
    s->cap = hint ? hint : 256;
    s->rows = (uint32_t *)malloc(s->cap * sizeof(uint32_t));
    s->cols = (uint32_t *)malloc(s->cap * sizeof(uint32_t));
    s->vals = (double *)malloc(s->cap * sizeof(double));
    s->b = NULL;
    s->count = 0;
    s->ncols = ncols;
    if (!s->rows || !s->cols || !s->vals) {
        free(s->rows); free(s->cols); free(s->vals);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    return GEOMLIB_MESH_SUCCESS;
}

static int ls_add(ls_system *s, uint32_t row, uint32_t col, double val)
{
    if (s->count == s->cap) {
        size_t nc = s->cap * 2;
        uint32_t *r = (uint32_t *)realloc(s->rows, nc * sizeof(uint32_t));
        uint32_t *c = (uint32_t *)realloc(s->cols, nc * sizeof(uint32_t));
        double *v = (double *)realloc(s->vals, nc * sizeof(double));
        if (!r || !c || !v) { free(r); free(c); free(v); return GEOMLIB_MESH_ERROR_MEMORY; }
        s->rows = r; s->cols = c; s->vals = v; s->cap = nc;
    }
    s->rows[s->count] = row;
    s->cols[s->count] = col;
    s->vals[s->count++] = val;
    return GEOMLIB_MESH_SUCCESS;
}

static int ls_solve(ls_system *s, size_t nrows, double *x)
{
    geomlib_spmat a;
    geomlib_sparse_solve_params params = geomlib_sparse_solve_params_default();
    int rc = geomlib_spmat_from_triplets(s->rows, s->cols, s->vals, s->count,
                                         nrows, s->ncols, &a);
    if (rc != GEOMLIB_SPARSE_SUCCESS) return GEOMLIB_MESH_ERROR_INVALID;
    params.max_iterations = (int)(50 * s->ncols + 200);
    params.tolerance = 1e-10;
    rc = geomlib_solve_cgls(&a, s->b, x, &params);
    geomlib_spmat_free(&a);
    return rc == GEOMLIB_SPARSE_SUCCESS ? GEOMLIB_MESH_SUCCESS
                                        : GEOMLIB_MESH_ERROR_INVALID;
}

/* Solve the normal equations by factorization. Fails when they are singular. */
static int ls_solve_direct(const ls_system *s, size_t nrows, double *x)
{
    geomlib_spmat a = {0}, ata = {0};
    geomlib_chol chol;
    uint32_t *rows = NULL, *cols = NULL;
    double *vals = NULL, *rhs = NULL;
    size_t r, i, j, n = 0, cap = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    if (geomlib_spmat_from_triplets(s->rows, s->cols, s->vals, s->count, nrows,
                                    s->ncols, &a) != GEOMLIB_SPARSE_SUCCESS)
        return GEOMLIB_MESH_ERROR_INVALID;
    for (r = 0; r < nrows; ++r) {
        size_t len = a.rowptr[r + 1] - a.rowptr[r];
        cap += len * len;
    }
    rows = (uint32_t *)malloc((cap + 1) * sizeof(uint32_t));
    cols = (uint32_t *)malloc((cap + 1) * sizeof(uint32_t));
    vals = (double *)malloc((cap + 1) * sizeof(double));
    rhs = (double *)calloc(s->ncols + 1, sizeof(double));
    if (!rows || !cols || !vals || !rhs) goto cleanup;
    for (r = 0; r < nrows; ++r) {
        for (i = a.rowptr[r]; i < a.rowptr[r + 1]; ++i) {
            rhs[a.colidx[i]] += a.values[i] * s->b[r];
            for (j = a.rowptr[r]; j < a.rowptr[r + 1]; ++j) {
                rows[n] = a.colidx[i];
                cols[n] = a.colidx[j];
                vals[n++] = a.values[i] * a.values[j];
            }
        }
    }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (geomlib_spmat_from_triplets(rows, cols, vals, n, s->ncols, s->ncols, &ata) !=
        GEOMLIB_SPARSE_SUCCESS) goto cleanup;
    if (geomlib_chol_factor(&ata, &chol) == GEOMLIB_SPARSE_SUCCESS) {
        geomlib_chol_solve(&chol, rhs, x);
        geomlib_chol_free(&chol);
        rc = GEOMLIB_MESH_SUCCESS;
        for (i = 0; i < s->ncols; ++i)
            if (!isfinite(x[i])) rc = GEOMLIB_MESH_ERROR_INVALID;
    }

cleanup:
    free(rows); free(cols); free(vals); free(rhs);
    geomlib_spmat_free(&a);
    geomlib_spmat_free(&ata);
    return rc;
}

static void ls_free(ls_system *s)
{
    free(s->rows); free(s->cols); free(s->vals); free(s->b);
    memset(s, 0, sizeof(*s));
}

/* ------------------------------------------------------------------------- */
/* Free-boundary LSCM                                                        */
/* ------------------------------------------------------------------------- */

static int lscm_free(const geomlib_trimesh *mesh, uint32_t pin_a, uint32_t pin_b,
                     int direct, geomlib_uv_coords *uvs)
{
    uint32_t *bverts = NULL;
    size_t bcount = 0;
    ls_system s;
    size_t nrows, t, i;
    double *x;
    int rc;

    if (!mesh || !uvs || !uvs->uvs || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (pin_a == UINT32_MAX || pin_b == UINT32_MAX ||
        pin_a >= mesh->vertex_count || pin_b >= mesh->vertex_count ||
        pin_a == pin_b) {
        rc = geomlib_find_boundary_loop(mesh, &bverts, &bcount);
        if (rc != GEOMLIB_MESH_SUCCESS || bcount < 2) {
            free(bverts);
            return GEOMLIB_MESH_ERROR_INVALID;
        }
        /* Pick the farthest-apart boundary pair for stability. */
        {
            float best = -1.0f;
            size_t p = 0, q = 0;
            for (size_t a = 0; a < bcount; ++a) {
                for (size_t b = a + 1; b < bcount; ++b) {
                    geomlib_vec3 d = geomlib_vec3_sub(mesh->vertices[bverts[a]],
                                                      mesh->vertices[bverts[b]]);
                    float dist = geomlib_vec3_length(d);
                    if (dist > best) { best = dist; p = a; q = b; }
                }
            }
            pin_a = bverts[p];
            pin_b = bverts[q];
        }
    }

    nrows = mesh->triangle_count * 2 + 4;
    if (ls_init(&s, (uint32_t)(mesh->vertex_count * 2),
                mesh->triangle_count * 12 + 8) != GEOMLIB_MESH_SUCCESS) {
        free(bverts);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    s.b = (double *)calloc(nrows, sizeof(double));
    x = (double *)calloc(mesh->vertex_count * 2, sizeof(double));
    if (!s.b || !x) {
        ls_free(&s); free(x); free(bverts);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }

    for (t = 0; t < mesh->triangle_count; ++t) {
        uint32_t v[3];
        geomlib_vec3 p0, e1, e2, n, t1, t2;
        double z1r, z1i, z2r, z2i, denom;
        double c0r, c0i, c1r, c1i, c2r, c2i;
        uint32_t re = (uint32_t)(2 * t), im = re + 1;

        v[0] = mesh->indices[t * 3 + 0];
        v[1] = mesh->indices[t * 3 + 1];
        v[2] = mesh->indices[t * 3 + 2];
        p0 = mesh->vertices[v[0]];
        e1 = geomlib_vec3_sub(mesh->vertices[v[1]], p0);
        e2 = geomlib_vec3_sub(mesh->vertices[v[2]], p0);
        n = geomlib_vec3_cross(e1, e2);
        if (geomlib_vec3_length(n) < 1e-12f) continue;
        n = geomlib_vec3_normalize(n);
        t1 = geomlib_vec3_normalize(e1);
        t2 = geomlib_vec3_cross(n, t1);
        z1r = geomlib_vec3_dot(e1, t1);
        z1i = geomlib_vec3_dot(e1, t2);
        z2r = geomlib_vec3_dot(e2, t1);
        z2i = geomlib_vec3_dot(e2, t2);
        denom = sqrt((z1r*z1r + z1i*z1i + z2r*z2r + z2i*z2i) * 0.5);
        if (denom < 1e-12) continue;
        z1r /= denom; z1i /= denom; z2r /= denom; z2i /= denom;

        /* (z1 - z2) w0 + z2 w1 - z1 w2 = 0 */
        c0r = z1r - z2r; c0i = z1i - z2i;
        c1r = z2r;       c1i = z2i;
        c2r = -z1r;      c2i = -z1i;
        {
            double cr[3] = {c0r, c1r, c2r};
            double ci[3] = {c0i, c1i, c2i};
            for (i = 0; i < 3; ++i) {
                if (ls_add(&s, re, 2*v[i], cr[i]) != GEOMLIB_MESH_SUCCESS ||
                    ls_add(&s, re, 2*v[i]+1, -ci[i]) != GEOMLIB_MESH_SUCCESS ||
                    ls_add(&s, im, 2*v[i], ci[i]) != GEOMLIB_MESH_SUCCESS ||
                    ls_add(&s, im, 2*v[i]+1, cr[i]) != GEOMLIB_MESH_SUCCESS) {
                    ls_free(&s); free(x); free(bverts);
                    return GEOMLIB_MESH_ERROR_MEMORY;
                }
            }
        }
    }

    /* Pin two vertices: w_a = 0, w_b = 1. Heavy rows make them exact. */
    {
        uint32_t row = (uint32_t)(mesh->triangle_count * 2);
        const double weight = 1000.0;
        ls_add(&s, row, 2*pin_a, weight); s.b[row] = 0.0;
        ls_add(&s, row+1, 2*pin_a+1, weight); s.b[row+1] = 0.0;
        ls_add(&s, row+2, 2*pin_b, weight); s.b[row+2] = weight;
        ls_add(&s, row+3, 2*pin_b+1, weight); s.b[row+3] = 0.0;
    }

    /* The iterative solver loses accuracy on meshes with many thousands of
     * triangles. It is only for singular systems, such as loose vertices. */
    rc = direct ? ls_solve_direct(&s, nrows, x) : GEOMLIB_MESH_ERROR_INVALID;
    if (rc != GEOMLIB_MESH_SUCCESS) {
        memset(x, 0, mesh->vertex_count * 2 * sizeof(double));
        rc = ls_solve(&s, nrows, x);
    }
    if (rc == GEOMLIB_MESH_SUCCESS) {
        for (i = 0; i < mesh->vertex_count; ++i) {
            uvs->uvs[i].x = (float)x[2*i];
            uvs->uvs[i].y = (float)x[2*i+1];
        }
    }
    ls_free(&s); free(x); free(bverts);
    return rc;
}

int geomlib_parameterize_lscm_free(const geomlib_trimesh *mesh,
                                   uint32_t pin_a, uint32_t pin_b,
                                   geomlib_uv_coords *uvs)
{
    return lscm_free(mesh, pin_a, pin_b, 1, uvs);
}

int geomlib_parameterize_lscm_iterative(const geomlib_trimesh *mesh,
                                        uint32_t pin_a, uint32_t pin_b,
                                        geomlib_uv_coords *uvs)
{
    return lscm_free(mesh, pin_a, pin_b, 0, uvs);
}

/* ------------------------------------------------------------------------- */
/* ARAP parameterization (local/global)                                      */
/* ------------------------------------------------------------------------- */

typedef struct {
    size_t count, cap;
    uint32_t *neighbor;
    double *ax, *ay;     /* local 3D coordinates relative to the center */
} one_ring;

static void ring_free(one_ring *r)
{
    free(r->neighbor); free(r->ax); free(r->ay);
    memset(r, 0, sizeof(*r));
}

static int build_rings(const geomlib_trimesh *mesh, one_ring *rings)
{
    size_t v, t, i;
    memset(rings, 0, mesh->vertex_count * sizeof(one_ring));
    /* Count incidences first. */
    size_t *counts = (size_t *)calloc(mesh->vertex_count, sizeof(size_t));
    if (!counts) return GEOMLIB_MESH_ERROR_MEMORY;
    for (t = 0; t < mesh->triangle_count; ++t) {
        for (i = 0; i < 3; ++i) counts[mesh->indices[t*3+i]] += 2;
    }
    for (v = 0; v < mesh->vertex_count; ++v) {
        rings[v].cap = counts[v] + 1;
        rings[v].neighbor = (uint32_t *)malloc(rings[v].cap * sizeof(uint32_t));
        rings[v].ax = (double *)malloc(rings[v].cap * sizeof(double));
        rings[v].ay = (double *)malloc(rings[v].cap * sizeof(double));
        if (!rings[v].neighbor || !rings[v].ax || !rings[v].ay) {
            for (i = 0; i <= v; ++i) ring_free(&rings[i]);
            free(counts);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        rings[v].count = 0;
    }
    free(counts);

    /* Compute ONE stable tangent frame per vertex. Recomputing it per
     * incident triangle would make the local rest coordinates inconsistent
     * and systematically drift the ARAP solution. */
    {
        geomlib_vec3 *normals = (geomlib_vec3 *)calloc(mesh->vertex_count, sizeof(geomlib_vec3));
        geomlib_vec3 *t1s = (geomlib_vec3 *)calloc(mesh->vertex_count, sizeof(geomlib_vec3));
        geomlib_vec3 *t2s = (geomlib_vec3 *)calloc(mesh->vertex_count, sizeof(geomlib_vec3));
        if (!normals || !t1s || !t2s) {
            free(normals); free(t1s); free(t2s);
            for (v = 0; v < mesh->vertex_count; ++v) ring_free(&rings[v]);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (t = 0; t < mesh->triangle_count; ++t) {
            uint32_t a = mesh->indices[t*3], b = mesh->indices[t*3+1], c = mesh->indices[t*3+2];
            geomlib_vec3 n = geomlib_vec3_cross(
                geomlib_vec3_sub(mesh->vertices[b], mesh->vertices[a]),
                geomlib_vec3_sub(mesh->vertices[c], mesh->vertices[a]));
            normals[a] = geomlib_vec3_add(normals[a], n);
            normals[b] = geomlib_vec3_add(normals[b], n);
            normals[c] = geomlib_vec3_add(normals[c], n);
        }
        for (v = 0; v < mesh->vertex_count; ++v) {
            geomlib_vec3 nrm = geomlib_vec3_normalize(normals[v]);
            geomlib_vec3 ref = geomlib_vec3_create(1, 0, 0);
            if (geomlib_vec3_length(nrm) < 0.5f) nrm = geomlib_vec3_create(0, 0, 1);
            t1s[v] = geomlib_vec3_sub(ref, geomlib_vec3_mul(nrm, geomlib_vec3_dot(ref, nrm)));
            if (geomlib_vec3_length(t1s[v]) < 1e-6f) {
                ref = geomlib_vec3_create(0, 1, 0);
                t1s[v] = geomlib_vec3_sub(ref, geomlib_vec3_mul(nrm, geomlib_vec3_dot(ref, nrm)));
            }
            t1s[v] = geomlib_vec3_normalize(t1s[v]);
            t2s[v] = geomlib_vec3_cross(nrm, t1s[v]);
        }
        for (t = 0; t < mesh->triangle_count; ++t) {
            for (i = 0; i < 3; ++i) {
                uint32_t center = mesh->indices[t*3+i];
                uint32_t next = mesh->indices[t*3 + (i+1)%3];
                uint32_t prev = mesh->indices[t*3 + (i+2)%3];
                int k;
                for (k = 0; k < 2; ++k) {
                    uint32_t nb = (k == 0) ? next : prev;
                    geomlib_vec3 dv = geomlib_vec3_sub(mesh->vertices[nb], mesh->vertices[center]);
                    one_ring *r = &rings[center];
                    if (r->count >= r->cap) break;
                    r->neighbor[r->count] = nb;
                    /* The boundary is pinned into [0,1]^2, so rest edges use
                     * half the 3D length to match that scale. */
                    r->ax[r->count] = 0.5 * geomlib_vec3_dot(dv, t1s[center]);
                    r->ay[r->count] = 0.5 * geomlib_vec3_dot(dv, t2s[center]);
                    r->count++;
                }
            }
        }
        free(normals); free(t1s); free(t2s);
    }
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_parameterize_arap(const geomlib_trimesh *mesh,
                              geomlib_boundary_shape boundary,
                              int max_iterations, geomlib_uv_coords *uvs)
{
    uint32_t *bverts = NULL;
    size_t bcount = 0;
    bool *fixed;
    one_ring *rings;
    double *cos_r, *sin_r;
    double *target_u, *target_v;
    int rc, iter;
    size_t v, i;

    if (!mesh || !uvs || !uvs->uvs || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    rc = geomlib_find_boundary_loop(mesh, &bverts, &bcount);
    if (rc != GEOMLIB_MESH_SUCCESS || bcount < 3) {
        free(bverts);
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    if (max_iterations <= 0) max_iterations = 10;

    fixed = (bool *)calloc(mesh->vertex_count, sizeof(bool));
    rings = (one_ring *)calloc(mesh->vertex_count, sizeof(one_ring));
    cos_r = (double *)calloc(mesh->vertex_count, sizeof(double));
    sin_r = (double *)calloc(mesh->vertex_count, sizeof(double));
    target_u = (double *)calloc(mesh->vertex_count, sizeof(double));
    target_v = (double *)calloc(mesh->vertex_count, sizeof(double));
    if (!fixed || !rings || !cos_r || !sin_r || !target_u || !target_v) {
        free(fixed); free(rings); free(cos_r); free(sin_r);
        free(target_u); free(target_v); free(bverts);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < bcount; ++i) fixed[bverts[i]] = true;
    if (boundary == GEOMLIB_BOUNDARY_CIRCLE)
        geomlib_pin_boundary_circle(bverts, bcount, uvs->uvs);
    else
        geomlib_pin_boundary_square(bverts, bcount, uvs->uvs);
    for (v = 0; v < mesh->vertex_count; ++v) {
        target_u[v] = uvs->uvs[v].x;
        target_v[v] = uvs->uvs[v].y;
    }

    /* Initialize with the cotangent harmonic solution. */
    rc = geomlib_parameterize_harmonic(mesh, boundary, uvs);
    if (rc != GEOMLIB_MESH_SUCCESS) goto arap_done;
    rc = build_rings(mesh, rings);
    if (rc != GEOMLIB_MESH_SUCCESS) goto arap_done;

    for (iter = 0; iter < max_iterations; ++iter) {
        ls_system s;
        double *x = (double *)calloc(mesh->vertex_count * 2, sizeof(double));
        size_t nrows;
        if (!x) { rc = GEOMLIB_MESH_ERROR_MEMORY; break; }

        /* Local step: best-fit 2D rotation per vertex (complex unit phase). */
        for (v = 0; v < mesh->vertex_count; ++v) {
            one_ring *r = &rings[v];
            double re = 0.0, im = 0.0, len;
            for (i = 0; i < r->count; ++i) {
                uint32_t nb = r->neighbor[i];
                double bu = uvs->uvs[nb].x - uvs->uvs[v].x;
                double bv = uvs->uvs[nb].y - uvs->uvs[v].y;
                double au = r->ax[i], av = r->ay[i];
                re += bu * au + bv * av;
                im += bv * au - bu * av;
            }
            len = sqrt(re*re + im*im);
            if (len > 1e-12) { cos_r[v] = re / len; sin_r[v] = im / len; }
            else { cos_r[v] = 1.0; sin_r[v] = 0.0; }
        }

        /* Global step: solve for w minimizing the ARAP residual. */
        nrows = 0;
        for (v = 0; v < mesh->vertex_count; ++v) nrows += 2 * rings[v].count;
        nrows += 2 * bcount;
        rc = ls_init(&s, (uint32_t)(mesh->vertex_count * 2), nrows * 2 + 8);
        if (rc != GEOMLIB_MESH_SUCCESS) { free(x); break; }
        s.b = (double *)calloc(nrows, sizeof(double));
        if (!s.b) { ls_free(&s); free(x); rc = GEOMLIB_MESH_ERROR_MEMORY; break; }
        {
            size_t row = 0;
            for (v = 0; v < mesh->vertex_count; ++v) {
                one_ring *r = &rings[v];
                for (i = 0; i < r->count; ++i) {
                    uint32_t nb = r->neighbor[i];
                    double au = r->ax[i], av = r->ay[i];
                    double ru = cos_r[v]*au - sin_r[v]*av;
                    double rv = sin_r[v]*au + cos_r[v]*av;
                    ls_add(&s, (uint32_t)row, 2*nb, 1.0);
                    ls_add(&s, (uint32_t)row, 2*v, -1.0);
                    s.b[row] = ru; row++;
                    ls_add(&s, (uint32_t)row, 2*nb+1, 1.0);
                    ls_add(&s, (uint32_t)row, 2*v+1, -1.0);
                    s.b[row] = rv; row++;
                }
            }
            for (i = 0; i < bcount; ++i) {
                uint32_t bv = bverts[i];
                /* Boundary constraints must dominate the many edge residuals;
                 * a weak pin lets the whole map drift outside the disk. */
                const double weight = 100.0;
                ls_add(&s, (uint32_t)row, 2*bv, weight);
                s.b[row] = weight * target_u[bv]; row++;
                ls_add(&s, (uint32_t)row, 2*bv+1, weight);
                s.b[row] = weight * target_v[bv]; row++;
            }
        }
        rc = ls_solve(&s, nrows, x);
        if (rc == GEOMLIB_MESH_SUCCESS) {
            for (v = 0; v < mesh->vertex_count; ++v) {
                uvs->uvs[v].x = (float)x[2*v];
                uvs->uvs[v].y = (float)x[2*v+1];
            }
        }
        ls_free(&s);
        free(x);
        if (rc != GEOMLIB_MESH_SUCCESS) break;
    }

arap_done:
    for (v = 0; v < mesh->vertex_count; ++v) ring_free(&rings[v]);
    free(rings); free(fixed); free(cos_r); free(sin_r);
    free(target_u); free(target_v); free(bverts);
    return rc;
}

/* ------------------------------------------------------------------------- */
/* Dispatcher and UV management                                              */
/* ------------------------------------------------------------------------- */

/* Public LSCM entry point. A pinned boundary uses the cotangent/Tutte solve;
 * a natural (free) boundary uses the two-pin complex least-squares solver. */
int geomlib_parameterize_lscm(const geomlib_trimesh *mesh,
                              geomlib_boundary_shape boundary,
                              geomlib_uv_coords *uvs)
{
    if (!mesh || !uvs) return GEOMLIB_MESH_ERROR_INVALID;
    if (boundary == GEOMLIB_BOUNDARY_NATURAL)
        return geomlib_parameterize_lscm_free(mesh, UINT32_MAX, UINT32_MAX, uvs);
    return geomlib_parameterize_harmonic(mesh, boundary, uvs);
}

geomlib_param_params geomlib_param_params_default(geomlib_param_method method)
{
    geomlib_param_params p;
    p.method = method;
    /* A pinned boundary would turn LSCM into the harmonic map. */
    p.boundary = method == GEOMLIB_PARAM_LSCM ? GEOMLIB_BOUNDARY_NATURAL
                                              : GEOMLIB_BOUNDARY_CIRCLE;
    p.pin_vertex_0 = UINT32_MAX;
    p.pin_vertex_1 = UINT32_MAX;
    p.max_iterations = 10;
    p.normalize_uvs = true;
    return p;
}

/* Fit the UVs into [0,1]. With `keep_aspect` both axes get the same scale, which
 * keeps the angles; the shorter side then ends below 1. */
static void normalize_uvs(geomlib_uv_coords *uvs, int keep_aspect)
{
    if (!uvs || !uvs->uvs || uvs->vertex_count == 0) return;
    float min_u = FLT_MAX, min_v = FLT_MAX, max_u = -FLT_MAX, max_v = -FLT_MAX;
    for (size_t i = 0; i < uvs->vertex_count; ++i) {
        if (uvs->uvs[i].x < min_u) min_u = uvs->uvs[i].x;
        if (uvs->uvs[i].y < min_v) min_v = uvs->uvs[i].y;
        if (uvs->uvs[i].x > max_u) max_u = uvs->uvs[i].x;
        if (uvs->uvs[i].y > max_v) max_v = uvs->uvs[i].y;
    }
    float su = (max_u > min_u) ? 1.0f / (max_u - min_u) : 1.0f;
    float sv = (max_v > min_v) ? 1.0f / (max_v - min_v) : 1.0f;
    if (keep_aspect) {
        float range = max_u - min_u > max_v - min_v ? max_u - min_u : max_v - min_v;
        su = sv = range > 0.0f ? 1.0f / range : 1.0f;
    }
    for (size_t i = 0; i < uvs->vertex_count; ++i) {
        uvs->uvs[i].x = (uvs->uvs[i].x - min_u) * su;
        uvs->uvs[i].y = (uvs->uvs[i].y - min_v) * sv;
    }
}

int geomlib_parameterize(const geomlib_trimesh *mesh,
                         const geomlib_param_params *params,
                         geomlib_uv_coords *uvs)
{
    int rc;
    if (!mesh || !params || !uvs) return GEOMLIB_MESH_ERROR_INVALID;
    switch (params->method) {
        case GEOMLIB_PARAM_LSCM:
            if (params->boundary == GEOMLIB_BOUNDARY_NATURAL)
                rc = geomlib_parameterize_lscm_free(mesh, params->pin_vertex_0,
                                                    params->pin_vertex_1, uvs);
            else
                rc = geomlib_parameterize_harmonic(mesh, params->boundary, uvs);
            break;
        case GEOMLIB_PARAM_HARMONIC:
            rc = geomlib_parameterize_harmonic(mesh, params->boundary, uvs);
            break;
        case GEOMLIB_PARAM_ARAP:
            rc = geomlib_parameterize_arap(mesh, params->boundary,
                                           params->max_iterations, uvs);
            break;
        default:
            return GEOMLIB_MESH_ERROR_INVALID;
    }
    if (rc == GEOMLIB_MESH_SUCCESS && params->normalize_uvs)
        normalize_uvs(uvs, params->method == GEOMLIB_PARAM_LSCM &&
                           params->boundary == GEOMLIB_BOUNDARY_NATURAL);
    return rc;
}

void geomlib_normalize_uvs(geomlib_uv_coords *uvs)
{
    normalize_uvs(uvs, 0);
}

geomlib_uv_coords geomlib_uv_coords_create(size_t vertex_count, size_t triangle_count)
{
    geomlib_uv_coords u;
    u.uvs = (geomlib_vec2 *)calloc(vertex_count, sizeof(geomlib_vec2));
    u.vertex_count = vertex_count;
    u.distortion = triangle_count ? (float *)calloc(triangle_count, sizeof(float)) : NULL;
    u.triangle_count = triangle_count;
    return u;
}

void geomlib_uv_coords_free(geomlib_uv_coords *u)
{
    if (!u) return;
    free(u->uvs); free(u->distortion);
    u->uvs = NULL; u->distortion = NULL;
    u->vertex_count = u->triangle_count = 0;
}

/* ------------------------------------------------------------------------- */
/* Distortion statistics                                                     */
/* ------------------------------------------------------------------------- */

void geomlib_compute_param_distortion(const geomlib_trimesh *mesh,
                                      const geomlib_uv_coords *uvs)
{
    if (!mesh || !uvs || !uvs->distortion) return;
    for (size_t t = 0; t < mesh->triangle_count; ++t) {
        uint32_t i0 = mesh->indices[t*3], i1 = mesh->indices[t*3+1], i2 = mesh->indices[t*3+2];
        geomlib_vec3 p0 = mesh->vertices[i0], p1 = mesh->vertices[i1], p2 = mesh->vertices[i2];
        geomlib_vec2 w0 = uvs->uvs[i0], w1 = uvs->uvs[i1], w2 = uvs->uvs[i2];
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0), e2 = geomlib_vec3_sub(p2, p0);
        geomlib_vec2 f1 = geomlib_vec2_sub(w1, w0), f2 = geomlib_vec2_sub(w2, w0);
        float a3 = geomlib_vec3_length(geomlib_vec3_cross(e1, e2)) * 0.5f;
        float a2 = fabsf(f1.x*f2.y - f1.y*f2.x) * 0.5f;
        uvs->distortion[t] = (a3 > 1e-10f) ? (a2 / a3) : 0.0f;
    }
}

void geomlib_compute_param_stats(const geomlib_trimesh *mesh,
                                 const geomlib_uv_coords *uvs,
                                 geomlib_param_stats *stats)
{
    if (!mesh || !uvs || !stats) return;
    memset(stats, 0, sizeof(*stats));
    if (mesh->triangle_count == 0) return;

    double angle_err = 0.0;
    double stretch2 = 0.0, stretch_inf = 0.0;
    double area_err = 0.0;
    size_t angles = 0;

    for (size_t t = 0; t < mesh->triangle_count; ++t) {
        uint32_t idx[3] = { mesh->indices[t*3], mesh->indices[t*3+1], mesh->indices[t*3+2] };
        geomlib_vec3 p[3];
        geomlib_vec2 w[3];
        double s3[3], s2[3];
        for (int k = 0; k < 3; ++k) {
            p[k] = mesh->vertices[idx[k]];
            w[k] = uvs->uvs[idx[k]];
        }
        for (int k = 0; k < 3; ++k) {
            geomlib_vec3 d3 = geomlib_vec3_sub(p[(k+1)%3], p[k]);
            geomlib_vec2 d2 = geomlib_vec2_sub(w[(k+1)%3], w[k]);
            s3[k] = geomlib_vec3_length(d3);
            s2[k] = sqrt(d2.x*d2.x + d2.y*d2.y);
        }
        double signed_area = (w[1].x-w[0].x)*(w[2].y-w[0].y) - (w[1].y-w[0].y)*(w[2].x-w[0].x);
        if (signed_area < 0.0) { stats->has_flips = true; stats->flipped_count++; }

        /* Per-corner angle distortion (radians), matched by sorted edge order. */
        for (int k = 0; k < 3; ++k) {
            double a3, a2;
            int j = (k+1)%3, l = (k+2)%3;
            if (s3[j] < 1e-12 || s3[l] < 1e-12 || s2[j] < 1e-12 || s2[l] < 1e-12) continue;
            /* Use the vector dot product directly for robustness. */
            geomlib_vec3 vj = geomlib_vec3_sub(p[j], p[k]);
            geomlib_vec3 vl = geomlib_vec3_sub(p[l], p[k]);
            geomlib_vec2 uj = geomlib_vec2_sub(w[j], w[k]);
            geomlib_vec2 ul = geomlib_vec2_sub(w[l], w[k]);
            double d3d = geomlib_vec3_dot(vj, vl) / (s3[j]*s3[l]);
            double d2d = (uj.x*ul.x + uj.y*ul.y) / (s2[j]*s2[l]);
            if (d3d < -1.0) d3d = -1.0;
            if (d3d > 1.0) d3d = 1.0;
            if (d2d < -1.0) d2d = -1.0;
            if (d2d > 1.0) d2d = 1.0;
            a3 = acos(d3d); a2 = acos(d2d);
            angle_err += (a2 - a3) * (a2 - a3);
            angles++;
        }

        /* Stretch: singular-value-like ratios from the two edge directions.
         * Using edge-length ratios gives a conservative, well-defined metric. */
        for (int k = 0; k < 3; ++k) {
            if (s3[k] < 1e-12) continue;
            double r = s2[k] / s3[k];
            stretch2 += r*r;
            if (r > stretch_inf) stretch_inf = r;
        }
        if (uvs->distortion) {
            double r = uvs->distortion[t];
            area_err += (r - 1.0)*(r - 1.0);
        }
    }

    if (angles) stats->angle_distortion = (float)sqrt(angle_err / angles);
    stats->stretch_L2 = (float)sqrt(stretch2 / (3.0 * mesh->triangle_count));
    stats->stretch_Linf = (float)stretch_inf;
    stats->area_distortion = (float)sqrt(area_err / mesh->triangle_count);
}

/* ------------------------------------------------------------------------- */
/* Cutting to a topological disk (tree-cotree)                               */
/* ------------------------------------------------------------------------- */

typedef struct cut_edge {
    uint32_t a, b;    /* endpoints, a < b */
    uint32_t corner;  /* temporary: directed corner (face * 3 + slot) */
    uint32_t f[2];    /* incident faces */
    uint8_t nf;       /* incident faces (1 = boundary, 2 = interior) */
    uint8_t intree;   /* in the primal spanning tree */
    uint8_t dualtree; /* dual edge used by the dual spanning tree */
} cut_edge;

typedef struct dir_edge {
    uint32_t a, b;
    uint32_t corner;
} dir_edge;

static int cut_edge_cmp(const void *pa, const void *pb)
{
    const cut_edge *x = (const cut_edge *)pa;
    const cut_edge *y = (const cut_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    if (x->corner != y->corner) return x->corner < y->corner ? -1 : 1;
    return 0;
}

static int dir_edge_cmp(const void *pa, const void *pb)
{
    const dir_edge *x = (const dir_edge *)pa;
    const dir_edge *y = (const dir_edge *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return 0;
}

static int uint_pair_cmp(const void *pa, const void *pb)
{
    const uint32_t *x = (const uint32_t *)pa;
    const uint32_t *y = (const uint32_t *)pb;
    if (x[0] != y[0]) return x[0] < y[0] ? -1 : 1;
    if (x[1] != y[1]) return x[1] < y[1] ? -1 : 1;
    return 0;
}

static uint32_t uf_find(uint32_t *parent, uint32_t x)
{
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static void uf_union(uint32_t *parent, uint32_t a, uint32_t b)
{
    a = uf_find(parent, a);
    b = uf_find(parent, b);
    if (a != b) parent[b] = a;
}

/* Sorted (a, b) pair lookup, a < b. */
static int seam_contains(const uint32_t *seams, size_t n, uint32_t a, uint32_t b)
{
    size_t lo = 0, hi = n;
    uint32_t key[2];
    if (a > b) { uint32_t t = a; a = b; b = t; }
    key[0] = a;
    key[1] = b;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (uint_pair_cmp(&seams[2 * mid], key) < 0) lo = mid + 1;
        else hi = mid;
    }
    return lo < n && seams[2 * lo] == a && seams[2 * lo + 1] == b;
}

/* Unique undirected edges with incident faces and a corner -> edge map. */
static int build_cut_edges(const geomlib_trimesh *m, cut_edge **edges_out, size_t *n_out,
                           uint32_t **face_edge_out)
{
    size_t corners = m->triangle_count * 3, i, n = 0;
    cut_edge *e = (cut_edge *)malloc((corners ? corners : 1) * sizeof(cut_edge));
    uint32_t *fe = (uint32_t *)malloc((corners ? corners : 1) * sizeof(uint32_t));
    if (!e || !fe) { free(e); free(fe); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (i = 0; i < corners; ++i) {
        uint32_t a = m->indices[i];
        uint32_t b = m->indices[(i / 3) * 3 + ((i + 1) % 3)];
        if (a >= m->vertex_count || b >= m->vertex_count || a == b) {
            free(e); free(fe);
            return GEOMLIB_MESH_ERROR_INVALID;
        }
        e[i].a = a < b ? a : b;
        e[i].b = a < b ? b : a;
        e[i].corner = (uint32_t)i;
    }
    qsort(e, corners, sizeof(cut_edge), cut_edge_cmp);
    for (i = 0; i < corners;) {
        size_t j = i;
        e[n] = e[i];
        e[n].nf = 0;
        e[n].intree = e[n].dualtree = 0;
        while (j < corners && e[j].a == e[i].a && e[j].b == e[i].b) {
            if (e[n].nf < 2) e[n].f[e[n].nf] = e[j].corner / 3;
            if (e[n].nf < 255) ++e[n].nf;
            fe[e[j].corner] = (uint32_t)n;
            ++j;
        }
        if (e[n].nf > 2) { free(e); free(fe); return GEOMLIB_MESH_ERROR_INVALID; }
        ++n;
        i = j;
    }
    *edges_out = e;
    *n_out = n;
    *face_edge_out = fe;
    return GEOMLIB_MESH_SUCCESS;
}

/* BFS spanning forest of the vertex graph. */
static int mark_primal_tree(const geomlib_trimesh *m, cut_edge *e, size_t ne)
{
    size_t nv = m->vertex_count, i, v;
    uint32_t *deg = NULL, *off = NULL, *adj = NULL, *fill = NULL, *queue = NULL;
    uint8_t *seen = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;
    deg = (uint32_t *)calloc(nv + 1, sizeof(uint32_t));
    off = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
    adj = (uint32_t *)malloc((2 * ne + 1) * sizeof(uint32_t));
    fill = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    seen = (uint8_t *)calloc(nv ? nv : 1, 1);
    if (!deg || !off || !adj || !fill || !queue || !seen) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < ne; ++i) { ++deg[e[i].a]; ++deg[e[i].b]; }
    off[0] = 0;
    for (v = 0; v < nv; ++v) off[v + 1] = off[v] + deg[v];
    memcpy(fill, off, (nv + 1) * sizeof(uint32_t));
    for (i = 0; i < ne; ++i) {
        adj[fill[e[i].a]++] = (uint32_t)i;
        adj[fill[e[i].b]++] = (uint32_t)i;
    }
    for (v = 0; v < nv; ++v) {
        size_t head = 0, tail = 0;
        if (seen[v]) continue;
        seen[v] = 1;
        queue[tail++] = (uint32_t)v;
        while (head < tail) {
            uint32_t x = queue[head++], k;
            for (k = off[x]; k < off[x + 1]; ++k) {
                uint32_t ei = adj[k];
                uint32_t y;
                /* Boundary edges are already cuts; keeping the tree interior
                 * avoids pruning down to a seam that opens nothing. */
                if (e[ei].nf != 2) continue;
                y = e[ei].a == x ? e[ei].b : e[ei].a;
                if (!seen[y]) {
                    seen[y] = 1;
                    e[ei].intree = 1;
                    queue[tail++] = (uint32_t)y;
                }
            }
        }
    }
done:
    free(deg); free(off); free(adj); free(fill); free(queue); free(seen);
    return rc;
}

/* BFS spanning forest of the dual graph over non-tree edges; boundary edges
 * connect a face to one outside node per boundary loop. */
static int mark_dual_tree(cut_edge *e, size_t ne, size_t nf, size_t nv)
{
    uint32_t *parent = NULL, *root_id = NULL, *deg = NULL, *off = NULL, *adj = NULL;
    uint32_t *fill = NULL, *queue = NULL;
    uint8_t *seen = NULL;
    size_t i, v, dn = nf, b = 0;
    int rc = GEOMLIB_MESH_SUCCESS;

    parent = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    root_id = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!parent || !root_id) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (v = 0; v < nv; ++v) { parent[v] = (uint32_t)v; root_id[v] = UINT32_MAX; }
    for (i = 0; i < ne; ++i)
        if (e[i].nf == 1) uf_union(parent, e[i].a, e[i].b);
    for (i = 0; i < ne; ++i)
        if (e[i].nf == 1) {
            uint32_t r = uf_find(parent, e[i].a);
            if (root_id[r] == UINT32_MAX) root_id[r] = (uint32_t)(nf + b++);
        }
    dn = nf + b;

    deg = (uint32_t *)calloc(dn + 1, sizeof(uint32_t));
    off = (uint32_t *)malloc((dn + 1) * sizeof(uint32_t));
    adj = (uint32_t *)malloc((2 * ne + 1) * sizeof(uint32_t));
    fill = (uint32_t *)malloc((dn + 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((dn ? dn : 1) * sizeof(uint32_t));
    seen = (uint8_t *)calloc(dn ? dn : 1, 1);
    if (!deg || !off || !adj || !fill || !queue || !seen) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < ne; ++i) {
        if (e[i].intree) continue;
        if (e[i].nf == 2) {
            ++deg[e[i].f[0]];
            ++deg[e[i].f[1]];
        } else if (e[i].nf == 1) {
            ++deg[e[i].f[0]];
            ++deg[root_id[uf_find(parent, e[i].a)]];
        }
    }
    off[0] = 0;
    for (v = 0; v < dn; ++v) off[v + 1] = off[v] + deg[v];
    memcpy(fill, off, (dn + 1) * sizeof(uint32_t));
    for (i = 0; i < ne; ++i) {
        uint32_t n0, n1;
        if (e[i].intree) continue;
        n0 = e[i].f[0];
        if (e[i].nf == 2) n1 = e[i].f[1];
        else if (e[i].nf == 1) n1 = root_id[uf_find(parent, e[i].a)];
        else continue;
        adj[fill[n0]++] = (uint32_t)i;
        adj[fill[n1]++] = (uint32_t)i;
    }
    for (v = 0; v < dn; ++v) {
        size_t head = 0, tail = 0;
        if (seen[v]) continue;
        seen[v] = 1;
        queue[tail++] = (uint32_t)v;
        while (head < tail) {
            uint32_t x = queue[head++], k;
            for (k = off[x]; k < off[x + 1]; ++k) {
                uint32_t ei = adj[k], y;
                if (e[ei].dualtree) continue;
                if (e[ei].nf == 2) y = e[ei].f[0] == x ? e[ei].f[1] : e[ei].f[0];
                else {
                    uint32_t o = root_id[uf_find(parent, e[ei].a)];
                    y = e[ei].f[0] == x ? o : e[ei].f[0];
                }
                if (!seen[y]) {
                    seen[y] = 1;
                    e[ei].dualtree = 1;
                    queue[tail++] = (uint32_t)y;
                }
            }
        }
    }
done:
    free(parent); free(root_id); free(deg); free(off); free(adj); free(fill); free(queue); free(seen);
    return rc;
}

/* Cone-spanning cut graph for genus > 0 and open surfaces.  Build a primal
 * spanning tree, protect the BFS paths from each connected component root to
 * every cone, extend to the dual spanning tree, and keep the leftover homology
 * generators plus the protected cone paths.  Pruning only removes unprotected
 * tree leaves, so the cut graph remains a connected disk cut with cone
 * branches. */
static int cut_graph_cones_spanning(const geomlib_trimesh *mesh, cut_edge *e,
                                    size_t ne, size_t nf,
                                    const uint32_t *cv, size_t nc,
                                    uint32_t **seam_edges, size_t *seam_count)
{
    size_t nv = mesh->vertex_count, i, v;
    uint32_t *deg = NULL, *off = NULL, *adj = NULL, *fill = NULL, *queue = NULL;
    uint32_t *parent_v = NULL, *parent_e = NULL, *cdeg = NULL, *coff = NULL;
    uint32_t *cadj = NULL, *cfill = NULL, *cq = NULL;
    uint8_t *seen = NULL, *kept = NULL, *alive = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    *seam_edges = NULL;
    *seam_count = 0;
    deg = (uint32_t *)calloc(nv + 1, sizeof(uint32_t));
    off = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
    adj = (uint32_t *)malloc((2 * ne + 1) * sizeof(uint32_t));
    fill = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    seen = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent_v = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    parent_e = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!deg || !off || !adj || !fill || !queue || !seen || !parent_v || !parent_e) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (v = 0; v < nv; ++v) { parent_v[v] = (uint32_t)v; parent_e[v] = UINT32_MAX; }
    for (i = 0; i < ne; ++i) { ++deg[e[i].a]; ++deg[e[i].b]; }
    off[0] = 0;
    for (v = 0; v < nv; ++v) off[v + 1] = off[v] + deg[v];
    memcpy(fill, off, (nv + 1) * sizeof(uint32_t));
    for (i = 0; i < ne; ++i) {
        adj[fill[e[i].a]++] = (uint32_t)i;
        adj[fill[e[i].b]++] = (uint32_t)i;
    }
    /* Primal spanning forest (interior edges only; boundary is already open). */
    for (v = 0; v < nv; ++v) {
        size_t head = 0, tail = 0;
        if (seen[v]) continue;
        seen[v] = 1;
        parent_v[v] = (uint32_t)v;
        parent_e[v] = UINT32_MAX;
        queue[tail++] = (uint32_t)v;
        while (head < tail) {
            uint32_t x = queue[head++], k;
            for (k = off[x]; k < off[x + 1]; ++k) {
                uint32_t ei = adj[k], y;
                if (e[ei].nf != 2 || e[ei].intree) continue;
                y = e[ei].a == x ? e[ei].b : e[ei].a;
                if (!seen[y]) {
                    seen[y] = 1;
                    parent_v[y] = x;
                    parent_e[y] = ei;
                    e[ei].intree = 1;
                    queue[tail++] = y;
                }
            }
        }
    }
    /* Protect the tree paths to every cone (intree == 2). */
    for (i = 0; i < nc; ++i) {
        uint32_t x = cv[i];
        if (x >= nv || !seen[x]) continue;
        while (parent_e[x] != UINT32_MAX) {
            e[parent_e[x]].intree = 2;
            x = parent_v[x];
        }
    }
    rc = mark_dual_tree(e, ne, nf, nv);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    kept = (uint8_t *)calloc(ne ? ne : 1, 1);
    alive = (uint8_t *)calloc(ne ? ne : 1, 1);
    cdeg = (uint32_t *)calloc(nv ? nv : 1, sizeof(uint32_t));
    coff = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
    cadj = (uint32_t *)malloc((2 * ne + 1) * sizeof(uint32_t));
    cfill = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
    cq = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!kept || !alive || !cdeg || !coff || !cadj || !cfill || !cq) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < ne; ++i) {
        if (e[i].intree || !e[i].dualtree) {
            kept[i] = 1;
            alive[i] = 1;
            ++cdeg[e[i].a];
            ++cdeg[e[i].b];
        }
    }
    coff[0] = 0;
    for (v = 0; v < nv; ++v) coff[v + 1] = coff[v] + cdeg[v];
    memcpy(cfill, coff, (nv + 1) * sizeof(uint32_t));
    for (i = 0; i < ne; ++i)
        if (kept[i]) {
            cadj[cfill[e[i].a]++] = (uint32_t)i;
            cadj[cfill[e[i].b]++] = (uint32_t)i;
        }
    {
        size_t head = 0, tail = 0;
        for (v = 0; v < nv; ++v) if (cdeg[v] == 1) cq[tail++] = (uint32_t)v;
        while (head < tail) {
            uint32_t x = cq[head++], k, ei = UINT32_MAX;
            if (cdeg[x] != 1) continue;
            for (k = coff[x]; k < coff[x + 1]; ++k)
                if (alive[cadj[k]]) { ei = cadj[k]; break; }
            if (ei == UINT32_MAX) continue;
            if (e[ei].intree == 2) continue; /* protected cone path */
            alive[ei] = 0;
            --cdeg[e[ei].a];
            --cdeg[e[ei].b];
            if (cdeg[e[ei].a] == 1) cq[tail++] = e[ei].a;
            if (cdeg[e[ei].b] == 1) cq[tail++] = e[ei].b;
        }
    }
    {
        size_t ns = 0, w = 0;
        for (i = 0; i < ne; ++i) if (alive[i]) ++ns;
        *seam_edges = (uint32_t *)malloc((ns ? 2 * ns : 2) * sizeof(uint32_t));
        if (!*seam_edges) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (i = 0; i < ne; ++i)
            if (alive[i]) {
                (*seam_edges)[2 * w] = e[i].a;
                (*seam_edges)[2 * w + 1] = e[i].b;
                ++w;
            }
        *seam_count = w;
    }
done:
    free(deg); free(off); free(adj); free(fill); free(queue); free(seen);
    free(parent_v); free(parent_e);
    free(kept); free(alive); free(cdeg); free(coff); free(cadj); free(cfill); free(cq);
    return rc;
}

/* Shortest-path tree through the cone set: a Steiner-like cut graph for the
 * cone prescription. Dijkstra runs from every cone (unit edge weights), an
 * MST connects the cones, and the union of the tree paths is the cut. It spans
 * all cones and has no cycle, so a sphere cut along it becomes a disk. */
static int cut_heap_less(const float *d, uint32_t a, uint32_t b)
{
    if (d[a] < d[b]) return 1;
    if (d[a] > d[b]) return 0;
    return a < b;
}

int geomlib_cut_graph_through_cones(const geomlib_trimesh *mesh,
                                    const int32_t *cones,
                                    uint32_t **seam_edges, size_t *seam_count)
{
    cut_edge *e = NULL;
    uint32_t *fe = NULL;
    uint32_t *cv = NULL;
    size_t ne = 0, nc = 0, i, j, k, ns = 0;
    int rc;

    if (!mesh || !cones || !seam_edges || !seam_count || mesh->vertex_count == 0 ||
        mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    *seam_edges = NULL;
    *seam_count = 0;
    cv = (uint32_t *)malloc(mesh->vertex_count * sizeof(uint32_t));
    if (!cv) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < mesh->vertex_count; ++i)
        if (cones[i] != 0) cv[nc++] = (uint32_t)i;
    rc = build_cut_edges(mesh, &e, &ne, &fe);
    if (rc != GEOMLIB_MESH_SUCCESS) { free(cv); return rc; }
    {
        long long chi = (long long)mesh->vertex_count - (long long)ne +
                        (long long)mesh->triangle_count;
        int has_boundary = 0;
        for (i = 0; i < ne; ++i) if (e[i].nf == 1) { has_boundary = 1; break; }
        if (nc == 0) {
            free(e); free(fe); free(cv);
            return geomlib_compute_cut_graph(mesh, seam_edges, seam_count);
        }
        if (has_boundary) {
            /* Open/boundary: start from the disk cut graph (empty for an
             * already-disk mesh), then attach cone shortest paths to existing
             * seam anchors. For a bare disk with no seam anchors, seed from
             * boundary vertices so interior cones can be reached; avoid
             * boundary-terminating long slits (stop before boundary) and use a
             * short interior spur for length-1 boundary contacts. */
            uint32_t *base = NULL; size_t nbase = 0;
            uint32_t *out = NULL; size_t cap = 0, nout = 0;
            uint8_t *is_anchor = NULL, *is_bv = NULL, *seen = NULL;
            int32_t *comp = NULL;
            uint8_t *comp_anchor = NULL, *comp_cone = NULL;
            uint32_t *parent = NULL, *queue = NULL;
            size_t *degc = NULL; uint32_t *offc = NULL, *adjc = NULL, *fillc = NULL;
            if (chi == 1) {
                rc = GEOMLIB_MESH_SUCCESS; base = NULL; nbase = 0;
            } else {
                rc = geomlib_compute_cut_graph(mesh, &base, &nbase);
            }
            if (rc != GEOMLIB_MESH_SUCCESS) { free(e); free(fe); free(cv); return rc; }
            cap = nbase + mesh->vertex_count + 8;
            out = (uint32_t *)malloc((cap ? 2 * cap : 2) * sizeof(uint32_t));
            is_anchor = (uint8_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, 1);
            is_bv = (uint8_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, 1);
            seen = (uint8_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, 1);
            parent = (uint32_t *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(uint32_t));
            queue = (uint32_t *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(uint32_t));
            degc = (size_t *)calloc(mesh->vertex_count + 1, sizeof(size_t));
            offc = (uint32_t *)malloc((mesh->vertex_count + 1) * sizeof(uint32_t));
            {
                size_t adj_n = 2 * ne;
                adjc = (uint32_t *)malloc((adj_n ? adj_n : 1) * sizeof(uint32_t));
            }
            fillc = (uint32_t *)malloc((mesh->vertex_count + 1) * sizeof(uint32_t));
            comp = (int32_t *)malloc((mesh->vertex_count ? mesh->vertex_count : 1) * sizeof(int32_t));
            comp_anchor = (uint8_t *)calloc(mesh->vertex_count + 1, 1);
            comp_cone = (uint8_t *)calloc(mesh->vertex_count + 1, 1);
            if (!out || !is_anchor || !is_bv || !seen || !parent || !queue || !degc || !offc || !adjc || !fillc ||
                !comp || !comp_anchor || !comp_cone) {
                free(base); free(out); free(is_anchor); free(is_bv); free(seen); free(parent); free(queue);
                free(degc); free(offc); free(adjc); free(fillc); free(comp); free(comp_anchor); free(comp_cone);
                free(e); free(fe); free(cv);
                return GEOMLIB_MESH_ERROR_MEMORY;
            }
            for (i = 0; i < nbase; ++i) {
                out[2 * nout] = base[2 * i];
                out[2 * nout + 1] = base[2 * i + 1];
                is_anchor[out[2 * nout]] = 1;
                is_anchor[out[2 * nout + 1]] = 1;
                ++nout;
            }
            free(base);
            for (i = 0; i < ne; ++i)
                if (e[i].nf == 1) { is_bv[e[i].a] = 1; is_bv[e[i].b] = 1; }
            for (i = 0; i < ne; ++i) { degc[e[i].a]++; degc[e[i].b]++; }
            offc[0] = 0;
            for (i = 0; i < mesh->vertex_count; ++i) offc[i + 1] = offc[i] + (uint32_t)degc[i];
            memcpy(fillc, offc, (mesh->vertex_count + 1) * sizeof(uint32_t));
            for (i = 0; i < ne; ++i) { adjc[fillc[e[i].a]++] = e[i].b; adjc[fillc[e[i].b]++] = e[i].a; }
            {
                size_t head = 0, tail = 0, v, ncomp = 0;
                int has_seed = 0;
                for (v = 0; v < mesh->vertex_count; ++v) comp[v] = -1;
                for (v = 0; v < mesh->vertex_count; ++v) {
                    size_t ch = 0, ct = 0;
                    if (comp[v] >= 0) continue;
                    comp[v] = (int32_t)ncomp;
                    queue[ct++] = (uint32_t)v;
                    while (ch < ct) {
                        uint32_t x = queue[ch++], k;
                        for (k = offc[x]; k < offc[x + 1]; ++k) {
                            uint32_t y = adjc[k];
                            if (comp[y] >= 0) continue;
                            comp[y] = (int32_t)ncomp;
                            queue[ct++] = y;
                        }
                    }
                    ++ncomp;
                }
                memset(comp_anchor, 0, ncomp);
                memset(comp_cone, 0, ncomp);
                for (v = 0; v < mesh->vertex_count; ++v) {
                    if (is_anchor[v]) comp_anchor[comp[v]] = 1;
                    if (cones[v]) comp_cone[comp[v]] = 1;
                }
                memset(seen, 0, mesh->vertex_count);
                for (v = 0; v < mesh->vertex_count; ++v) parent[v] = (uint32_t)v;
                for (v = 0; v < mesh->vertex_count; ++v)
                    if (is_anchor[v]) { seen[v] = 1; queue[tail++] = (uint32_t)v; has_seed = 1; }
                /* Components that contain cones but no inherited anchor:
                 * seed from their boundary vertices (or, for a closed
                 * component, leave it unreachable rather than inventing a
                 * bogus path across components). */
                for (v = 0; v < mesh->vertex_count; ++v)
                    if (is_bv[v] && comp_cone[comp[v]] && !comp_anchor[comp[v]] && !seen[v]) {
                        seen[v] = 1; is_anchor[v] = 1; queue[tail++] = (uint32_t)v; has_seed = 1;
                    }
                if (has_seed) {
                    while (head < tail) {
                        uint32_t x = queue[head++], k;
                        for (k = offc[x]; k < offc[x + 1]; ++k) {
                            uint32_t y = adjc[k];
                            if (seen[y]) continue;
                            seen[y] = 1; parent[y] = x; queue[tail++] = y;
                        }
                    }
                    for (v = 0; v < mesh->vertex_count; ++v) {
                        uint32_t x;
                        size_t path_len = 0;
                        if (!cones[v] || is_anchor[v] || !seen[v]) continue;
                        x = (uint32_t)v;
                        while (!is_anchor[x]) { ++path_len; x = parent[x]; }
                        x = (uint32_t)v;
                        while (!is_anchor[x]) {
                            uint32_t px = parent[x];
                            if (is_bv[px] && path_len > 1) {
                                /* Long path to raw boundary: stop one step before
                                 * boundary to keep the cut disk-preserving. */
                                is_anchor[x] = 1;
                                break;
                            }
                            if (is_bv[px] && path_len == 1) {
                                /* Length-1 contact with boundary: add a short
                                 * interior spur when one exists; otherwise the
                                 * single fan vertex still needs a seam edge to
                                 * its boundary neighbor so the cone is attached. */
                                uint32_t k, spur = UINT32_MAX, target;
                                for (k = offc[x]; k < offc[x + 1]; ++k) {
                                    uint32_t y = adjc[k];
                                    if (!is_bv[y] && y != px) { spur = y; break; }
                                }
                                target = spur != UINT32_MAX ? spur : px;
                                if (nout + 1 > cap) {
                                    uint32_t *grown = (uint32_t *)realloc(out, 2 * (cap * 2) * sizeof(uint32_t));
                                    if (!grown) { free(out); free(is_anchor); free(is_bv); free(seen); free(parent); free(queue); free(degc); free(offc); free(adjc); free(fillc); free(comp); free(comp_anchor); free(comp_cone); free(e); free(fe); free(cv); return GEOMLIB_MESH_ERROR_MEMORY; }
                                    out = grown; cap *= 2;
                                }
                                out[2 * nout] = x; out[2 * nout + 1] = target; ++nout;
                                is_anchor[x] = 1;
                                break;
                            }
                            if (nout + 1 > cap) {
                                uint32_t *grown = (uint32_t *)realloc(out, 2 * (cap * 2) * sizeof(uint32_t));
                                if (!grown) { free(out); free(is_anchor); free(is_bv); free(seen); free(parent); free(queue); free(degc); free(offc); free(adjc); free(fillc); free(comp); free(comp_anchor); free(comp_cone); free(e); free(fe); free(cv); return GEOMLIB_MESH_ERROR_MEMORY; }
                                out = grown; cap *= 2;
                            }
                            out[2 * nout] = x; out[2 * nout + 1] = px; ++nout;
                            is_anchor[x] = 1;
                            x = px;
                            --path_len;
                        }
                    }
                }
            }
            *seam_edges = out; *seam_count = nout;
            free(is_anchor); free(is_bv); free(seen); free(parent); free(queue);
            free(degc); free(offc); free(adjc); free(fillc);
            free(comp); free(comp_anchor); free(comp_cone);
            free(e); free(fe); free(cv);
            return GEOMLIB_MESH_SUCCESS;
        }
        if (chi != 2) {
            /* Closed genus > 0: include homology generators and protect the
             * cone-spanning tree branches. */
            rc = cut_graph_cones_spanning(mesh, e, ne, mesh->triangle_count,
                                          cv, nc, seam_edges, seam_count);
            free(e); free(fe); free(cv);
            return rc;
        }
    }
    {
        size_t nv = mesh->vertex_count;
        float *dist = (float *)malloc((size_t)nc * nv * sizeof(float));
        uint32_t *pedge = (uint32_t *)malloc((size_t)nc * nv * sizeof(uint32_t));
        uint8_t *used = (uint8_t *)calloc(nv, 1);
        uint8_t *settled = (uint8_t *)calloc(nv, 1);
        uint32_t *vadj = (uint32_t *)malloc((ne ? 2 * ne : 1) * sizeof(uint32_t));
        uint32_t *voff = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
        uint32_t *vcnt = (uint32_t *)calloc(nv, sizeof(uint32_t));
        uint32_t *heap = (uint32_t *)malloc((2 * ne + nv + 1) * sizeof(uint32_t));
        int in_mst[1];
        (void)in_mst;
        if (!dist || !pedge || !used || !settled || !vadj || !voff || !vcnt || !heap) {
            free(dist); free(pedge); free(used); free(settled); free(vadj); free(voff); free(vcnt);
            free(heap);
            free(e); free(fe); free(cv);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (i = 0; i < ne; ++i) { vcnt[e[i].a]++; vcnt[e[i].b]++; }
        voff[0] = 0;
        for (i = 0; i < nv; ++i) voff[i + 1] = voff[i] + vcnt[i];
        memset(vcnt, 0, nv * sizeof(uint32_t));
        for (i = 0; i < ne; ++i) {
            vadj[voff[e[i].a] + vcnt[e[i].a]++] = (uint32_t)i;
            vadj[voff[e[i].b] + vcnt[e[i].b]++] = (uint32_t)i;
        }
        /* Binary-heap Dijkstra (unit weights) from every cone; the heap order
         * on (distance, vertex index) matches the previous O(V^2) scan so the
         * chosen shortest-path trees are identical. */
        for (k = 0; k < nc; ++k) {
            float *d = &dist[k * nv];
            uint32_t *pe = &pedge[k * nv];
            uint32_t src = cv[k];
            size_t hs = 0;
            for (i = 0; i < nv; ++i) { d[i] = 1e30f; pe[i] = UINT32_MAX; }
            memset(settled, 0, nv);
            d[src] = 0.0f;
            heap[hs++] = src;
            while (hs > 0) {
                uint32_t v = heap[0];
                size_t pos = 0;
                heap[0] = heap[--hs];
                if (hs > 0) {
                    uint32_t moved = heap[0];
                    while (pos * 2 + 1 < hs) {
                        size_t child = pos * 2 + 1;
                        if (child + 1 < hs &&
                            cut_heap_less(d, heap[child + 1], heap[child]))
                            ++child;
                        if (cut_heap_less(d, moved, heap[child]) ||
                            (d[moved] == d[heap[child]] && moved < heap[child]))
                            break;
                        heap[pos] = heap[child];
                        pos = child;
                    }
                    heap[pos] = moved;
                }
                if (settled[v]) continue;
                settled[v] = 1;
                for (j = voff[v]; j < voff[v + 1]; ++j) {
                    uint32_t ei = vadj[j];
                    uint32_t w = e[ei].a == v ? e[ei].b : e[ei].a;
                    if (settled[w]) continue;
                    if (d[v] + 1.0f < d[w]) {
                        size_t q;
                        d[w] = d[v] + 1.0f;
                        pe[w] = ei;
                        q = hs++;
                        heap[q] = w;
                        while (q > 0) {
                            size_t par = (q - 1) / 2;
                            uint32_t tv;
                            if (!cut_heap_less(d, heap[q], heap[par])) break;
                            tv = heap[par]; heap[par] = heap[q]; heap[q] = tv;
                            q = par;
                        }
                    }
                }
            }
        }
        /* Prim over the cones, marking the tree paths. */
        used[cv[0]] = 1;
        for (size_t t = 1; t < nc; ++t) {
            size_t bk = 0, bj = 0;
            float bd = 1e30f;
            for (k = 0; k < nc; ++k) {
                if (!used[cv[k]]) continue;
                for (j = 0; j < nc; ++j) {
                    if (used[cv[j]]) continue;
                    if (dist[k * nv + cv[j]] < bd) { bd = dist[k * nv + cv[j]]; bk = k; bj = j; }
                }
            }
            if (bd >= 1e30f) break;
            {
                uint32_t x = cv[bj];
                while (x != cv[bk] && pedge[bk * nv + x] != UINT32_MAX) {
                    uint32_t ei = pedge[bk * nv + x];
                    x = e[ei].a == x ? e[ei].b : e[ei].a;
                }
            }
            used[cv[bj]] = 1;
            {
                uint32_t x = cv[bj];
                while (x != cv[bk] && pedge[bk * nv + x] != UINT32_MAX) {
                    uint32_t ei = pedge[bk * nv + x];
                    e[ei].intree = 2; /* marked as cut */
                    x = e[ei].a == x ? e[ei].b : e[ei].a;
                }
            }
        }
        for (i = 0; i < ne; ++i) if (e[i].intree == 2) ++ns;
        *seam_edges = (uint32_t *)malloc((ns ? 2 * ns : 2) * sizeof(uint32_t));
        if (!*seam_edges) { ns = 0; rc = GEOMLIB_MESH_ERROR_MEMORY; }
        else {
            size_t w = 0;
            for (i = 0; i < ne; ++i)
                if (e[i].intree == 2) {
                    (*seam_edges)[2 * w] = e[i].a;
                    (*seam_edges)[2 * w + 1] = e[i].b;
                    ++w;
                }
            *seam_count = w;
            rc = GEOMLIB_MESH_SUCCESS;
        }
        free(dist); free(pedge); free(used); free(settled); free(vadj); free(voff); free(vcnt);
        free(heap);
    }
    free(e);
    free(fe);
    free(cv);
    return rc;
}

int geomlib_compute_cut_graph(const geomlib_trimesh *mesh, uint32_t **seam_edges, size_t *seam_count)
{
    cut_edge *e = NULL;
    uint32_t *fe = NULL, *seam_ids = NULL, *sdeg = NULL, *soff = NULL, *sadj = NULL;
    uint32_t *fill = NULL, *queue = NULL, *out = NULL;
    uint8_t *alive = NULL;
    size_t ne = 0, i, ns = 0, remaining, head = 0, tail = 0;
    int rc;

    if (!mesh || !seam_edges || !seam_count || !mesh->indices || mesh->vertex_count == 0 ||
        mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    *seam_edges = NULL;
    *seam_count = 0;
    rc = build_cut_edges(mesh, &e, &ne, &fe);
    if (rc != GEOMLIB_MESH_SUCCESS) return rc;
    rc = mark_primal_tree(mesh, e, ne);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = mark_dual_tree(e, ne, mesh->triangle_count, mesh->vertex_count);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        free(e); free(fe);
        return rc;
    }

    /* Cut graph = primal tree + leftover generators (not in the dual tree). */
    for (i = 0; i < ne; ++i)
        if (e[i].intree || !e[i].dualtree) ++ns;
    seam_ids = (uint32_t *)malloc((ns ? ns : 1) * sizeof(uint32_t));
    alive = (uint8_t *)malloc((ns ? ns : 1));
    if (!seam_ids || !alive) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    ns = 0;
    for (i = 0; i < ne; ++i)
        if (e[i].intree || !e[i].dualtree) { seam_ids[ns] = (uint32_t)i; alive[ns] = 1; ++ns; }
    remaining = ns;

    /* Prune dangling edges: they do not contribute to the cut, but keep at
     * least one edge (a single edge already opens a sphere to a disk). */
    {
        size_t nv = mesh->vertex_count;
        uint32_t *cd = (uint32_t *)calloc(nv ? nv : 1, sizeof(uint32_t));
        sdeg = (uint32_t *)calloc(nv + 1, sizeof(uint32_t));
        soff = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
        sadj = (uint32_t *)malloc((2 * ns + 1) * sizeof(uint32_t));
        fill = (uint32_t *)malloc((nv + 1) * sizeof(uint32_t));
        queue = (uint32_t *)malloc((2 * ns + 1) * sizeof(uint32_t));
        if (!cd || !sdeg || !soff || !sadj || !fill || !queue) {
            free(cd);
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        for (i = 0; i < ns; ++i) { ++sdeg[e[seam_ids[i]].a]; ++sdeg[e[seam_ids[i]].b]; }
        soff[0] = 0;
        for (i = 0; i < nv; ++i) soff[i + 1] = soff[i] + sdeg[i];
        memcpy(fill, soff, (nv + 1) * sizeof(uint32_t));
        for (i = 0; i < ns; ++i) {
            sadj[fill[e[seam_ids[i]].a]++] = (uint32_t)i;
            sadj[fill[e[seam_ids[i]].b]++] = (uint32_t)i;
        }
        for (i = 0; i < nv; ++i) {
            cd[i] = sdeg[i];
            if (cd[i] == 1) queue[tail++] = (uint32_t)i;
        }
        while (head < tail && remaining > 1) {
            uint32_t v = queue[head++], k, ei = UINT32_MAX;
            if (cd[v] != 1) continue;
            for (k = soff[v]; k < soff[v + 1]; ++k)
                if (alive[sadj[k]]) { ei = sadj[k]; break; }
            if (ei == UINT32_MAX) continue;
            alive[ei] = 0;
            --remaining;
            {
                cut_edge *ce = &e[seam_ids[ei]];
                uint32_t u = ce->a == v ? ce->b : ce->a;
                --cd[v];
                --cd[u];
                if (cd[u] == 1) queue[tail++] = u;
            }
        }
        free(cd);
    }

    out = (uint32_t *)malloc((2 * remaining + 1) * sizeof(uint32_t));
    if (!out) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t k = 0;
        for (i = 0; i < ns; ++i) {
            if (!alive[i]) continue;
            out[2 * k] = e[seam_ids[i]].a;
            out[2 * k + 1] = e[seam_ids[i]].b;
            ++k;
        }
    }
    *seam_edges = out;
    *seam_count = remaining;
    out = NULL;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(e); free(fe); free(seam_ids); free(alive);
    free(sdeg); free(soff); free(sadj); free(fill); free(queue); free(out);
    return rc;
}

int geomlib_cut_mesh(const geomlib_trimesh *mesh, const uint32_t *seam_edges, size_t seam_count,
                     geomlib_trimesh *out, uint32_t **orig_vertex)
{
    size_t corners, i, nnew = 0, f;
    uint32_t *seams = NULL, *parent = NULL, *map = NULL, *newidx = NULL, *orig = NULL;
    dir_edge *de = NULL;
    geomlib_vec3 *verts = NULL;
    uint32_t *idx = NULL;
    uint8_t *used = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!mesh || !out || !mesh->indices || mesh->triangle_count == 0) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    if (orig_vertex) *orig_vertex = NULL;
    corners = mesh->triangle_count * 3;

    seams = (uint32_t *)malloc((seam_count ? 2 * seam_count : 1) * sizeof(uint32_t));
    de = (dir_edge *)malloc(corners * sizeof(dir_edge));
    parent = (uint32_t *)malloc(corners * sizeof(uint32_t));
    map = (uint32_t *)malloc(corners * sizeof(uint32_t));
    newidx = (uint32_t *)malloc(corners * sizeof(uint32_t));
    orig = (uint32_t *)malloc((corners + mesh->vertex_count) * sizeof(uint32_t));
    verts = (geomlib_vec3 *)malloc((corners + mesh->vertex_count) * sizeof(geomlib_vec3));
    idx = (uint32_t *)malloc(corners * sizeof(uint32_t));
    used = (uint8_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, 1);
    if (!seams || !de || !parent || !map || !newidx || !orig || !verts || !idx || !used) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < seam_count; ++i) {
        uint32_t a = seam_edges[2 * i], b = seam_edges[2 * i + 1];
        seams[2 * i] = a < b ? a : b;
        seams[2 * i + 1] = a < b ? b : a;
    }
    qsort(seams, seam_count, 2 * sizeof(uint32_t), uint_pair_cmp);
    for (i = 0; i < corners; ++i) {
        de[i].a = mesh->indices[i];
        de[i].b = mesh->indices[(i / 3) * 3 + ((i + 1) % 3)];
        de[i].corner = (uint32_t)i;
        if (de[i].a >= mesh->vertex_count || de[i].b >= mesh->vertex_count) {
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto done;
        }
        parent[i] = (uint32_t)i;
        map[i] = UINT32_MAX;
    }
    qsort(de, corners, sizeof(dir_edge), dir_edge_cmp);

    /* Merge corner sectors across every non-seam edge. */
    for (f = 0; f < mesh->triangle_count; ++f)
        for (i = 0; i < 3; ++i) {
            uint32_t c = (uint32_t)(3 * f + i);
            uint32_t v = mesh->indices[c];
            uint32_t nxt = mesh->indices[3 * f + (i + 1) % 3];
            uint32_t prv = mesh->indices[3 * f + (i + 2) % 3];
            dir_edge key, *t;
            if (!seam_contains(seams, seam_count, v, nxt)) {
                key.a = nxt; key.b = v; key.corner = 0;
                t = (dir_edge *)bsearch(&key, de, corners, sizeof(dir_edge), dir_edge_cmp);
                if (t) {
                    /* The twin corner starts at nxt; the corner at v is the next one. */
                    uint32_t tn = (t->corner / 3) * 3 + (t->corner % 3 + 1) % 3;
                    uf_union(parent, c, tn);
                }
            }
            if (!seam_contains(seams, seam_count, prv, v)) {
                key.a = v; key.b = prv; key.corner = 0;
                t = (dir_edge *)bsearch(&key, de, corners, sizeof(dir_edge), dir_edge_cmp);
                if (t) uf_union(parent, c, t->corner);
            }
        }

    /* One output vertex per (input vertex, sector). */
    for (i = 0; i < corners; ++i) {
        uint32_t r = uf_find(parent, i);
        uint32_t v = mesh->indices[i];
        if (map[r] == UINT32_MAX) {
            map[r] = (uint32_t)nnew;
            orig[nnew] = v;
            verts[nnew] = mesh->vertices[v];
            used[v] = 1;
            ++nnew;
        }
        newidx[i] = map[r];
    }
    for (i = 0; i < mesh->vertex_count; ++i)
        if (!used[i]) {
            orig[nnew] = (uint32_t)i;
            verts[nnew] = mesh->vertices[i];
            ++nnew;
        }
    for (i = 0; i < corners; ++i) idx[i] = newidx[i];

    out->vertices = verts;
    out->vertex_count = nnew;
    out->vertex_capacity = nnew;
    out->indices = idx;
    out->triangle_count = mesh->triangle_count;
    out->triangle_capacity = mesh->triangle_count;
    verts = NULL;
    idx = NULL;
    if (orig_vertex) {
        *orig_vertex = orig;
        orig = NULL;
    }
done:
    free(seams); free(de); free(parent); free(map); free(newidx); free(orig);
    free(verts); free(idx); free(used);
    return rc;
}
