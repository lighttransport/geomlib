/*
 * geomlib - Cross fields (see geomlib_cross_field.h)
 *
 * Clean-room implementation of the standard cross-field combing procedure:
 * seed directions from principal curvature, propagate across mesh edges with
 * the 90-degree symmetry quotient taken into account.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_cross_field.h"
#include "geomlib/geomlib_curvature.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_topology.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PI_F 3.14159265358979323846f

geomlib_cross_field geomlib_cross_field_create(size_t count)
{
    geomlib_cross_field f;
    f.angles = (float *)malloc((count?count:1)*sizeof(float));
    f.normals_x = (float *)malloc((count?count:1)*sizeof(float));
    f.normals_y = (float *)malloc((count?count:1)*sizeof(float));
    f.count = count;
    if (!f.angles || !f.normals_x || !f.normals_y) geomlib_cross_field_free(&f);
    return f;
}

void geomlib_cross_field_free(geomlib_cross_field *f)
{
    if (!f) return;
    free(f->angles);
    free(f->normals_x);
    free(f->normals_y);
    f->angles = NULL;
    f->normals_x = NULL;
    f->normals_y = NULL;
    f->count = 0;
}

static float wrap90(float a)
{
    float q = PI_F*0.5f;
    while (a >= q) a -= q;
    while (a < 0.0f) a += q;
    return a;
}

int geomlib_compute_cross_field(const geomlib_trimesh *mesh,
                                geomlib_cross_field *out)
{
    geomlib_vertex_adjacency adj = {0};
    geomlib_mesh_curvature curv;
    size_t V, i, j, iter;
    geomlib_vec3 *nrm, *t1s, *t2s;
    bool *seen;

    if (!mesh || !out || !mesh->vertices || !mesh->indices ||
        mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = mesh->vertex_count;
    if (!out->angles || out->count < V) {
        geomlib_cross_field_free(out);
        *out = geomlib_cross_field_create(V);
        if (!out->angles) return GEOMLIB_MESH_ERROR_MEMORY;
    }

    geomlib_trimesh_compute_normals((geomlib_trimesh *)mesh);
    nrm = (geomlib_vec3 *)malloc(V*sizeof(geomlib_vec3));
    t1s = (geomlib_vec3 *)malloc(V*sizeof(geomlib_vec3));
    t2s = (geomlib_vec3 *)malloc(V*sizeof(geomlib_vec3));
    seen = (bool *)calloc(V, sizeof(bool));
    if (!nrm || !t1s || !t2s || !seen) {
        free(nrm); free(t1s); free(t2s); free(seen);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < V; ++i) nrm[i] = geomlib_vec3_normalize(mesh->normals[i]);

    /* Stable tangent frame per vertex. */
    for (i = 0; i < V; ++i) {
        geomlib_vec3 ref = geomlib_vec3_create(1,0,0);
        geomlib_vec3 t1, t2;
        if (fabsf(geomlib_vec3_dot(nrm[i], ref)) > 0.9f)
            ref = geomlib_vec3_create(0,1,0);
        t1 = geomlib_vec3_sub(ref, geomlib_vec3_mul(nrm[i],
                              geomlib_vec3_dot(ref, nrm[i])));
        if (geomlib_vec3_length(t1) < 1e-6f) t1 = geomlib_vec3_create(1,0,0);
        t1 = geomlib_vec3_normalize(t1);
        t2 = geomlib_vec3_cross(nrm[i], t1);
        t1s[i] = t1;
        t2s[i] = t2;
        out->normals_x[i] = t1.x;
        out->normals_y[i] = t2.x;
        out->angles[i] = 0.0f;
    }

    /* Seed from principal curvature directions. */
    curv = geomlib_curvature_create(V);
    if (curv.curvatures && geomlib_compute_curvature(mesh, &curv) == GEOMLIB_MESH_SUCCESS) {
        for (i = 0; i < V && i < curv.vertex_count; ++i) {
            geomlib_vec3 d = curv.curvatures[i].principal_dir_max;
            float u = geomlib_vec3_dot(d, t1s[i]);
            float v = geomlib_vec3_dot(d, t2s[i]);
            out->angles[i] = wrap90(atan2f(v, u));
        }
    }
    geomlib_curvature_free(&curv);

    /* Comb by propagating angles across edges with 90-degree symmetry. */
    adj = geomlib_build_vertex_adjacency(mesh);
    if (!adj.neighbor_counts) {
        free(nrm); free(t1s); free(t2s); free(seen);
        return GEOMLIB_MESH_ERROR_INVALID;
    }
    (void)seen;
    /* Relax every edge: replace each angle by the congruent representative
     * (mod 90 degrees) nearest to its neighbour's angle. */
    for (iter = 0; iter < V; ++iter) {
        int changed = 0;
        for (i = 0; i < V; ++i) {
            for (j = 0; j < adj.neighbor_counts[i]; ++j) {
                uint32_t nb = adj.neighbors[i][j];
                float q = PI_F*0.5f;
                float a = out->angles[nb];
                float target = out->angles[i];
                float k = floorf((target - a)/q + 0.5f);
                float cand = a + k*q;
                if (fabsf(cand-a) > 1e-6f) {
                    out->angles[nb] = cand;
                    changed = 1;
                }
            }
        }
        if (!changed) break;
    }

    geomlib_vertex_adjacency_free(&adj);
    free(nrm); free(t1s); free(t2s);
    free(seen);
    return GEOMLIB_MESH_SUCCESS;
}

/* ---------------------------------------------------------------------------
 * Orientation field with parallel transport
 * ------------------------------------------------------------------------- */

geomlib_orientation_field geomlib_orientation_field_create(size_t count)
{
    geomlib_orientation_field f;
    f.directions = (geomlib_vec3 *)malloc((count ? count : 1) * sizeof(geomlib_vec3));
    f.frame_x = (geomlib_vec3 *)malloc((count ? count : 1) * sizeof(geomlib_vec3));
    f.frame_y = (geomlib_vec3 *)malloc((count ? count : 1) * sizeof(geomlib_vec3));
    f.count = count;
    if (!f.directions || !f.frame_x || !f.frame_y) {
        geomlib_orientation_field_free(&f);
        f.count = 0;
    }
    return f;
}

void geomlib_orientation_field_free(geomlib_orientation_field *f)
{
    if (!f) return;
    free(f->directions);
    free(f->frame_x);
    free(f->frame_y);
    f->directions = NULL;
    f->frame_x = NULL;
    f->frame_y = NULL;
    f->count = 0;
}

/* Deterministic tangent frame from a unit normal. */
static void frame_from_normal(geomlib_vec3 n, geomlib_vec3 *t1, geomlib_vec3 *t2)
{
    geomlib_vec3 ref = geomlib_vec3_create(1, 0, 0);
    if (fabsf(geomlib_vec3_dot(n, ref)) > 0.9f) ref = geomlib_vec3_create(0, 1, 0);
    geomlib_vec3 a = geomlib_vec3_sub(ref, geomlib_vec3_mul(n, geomlib_vec3_dot(ref, n)));
    if (geomlib_vec3_length(a) < 1e-6f) a = geomlib_vec3_create(1, 0, 0);
    *t1 = geomlib_vec3_normalize(a);
    *t2 = geomlib_vec3_cross(n, *t1);
}

/* Rotate v about unit axis by angle (Rodrigues). */
static geomlib_vec3 rotate_axis(geomlib_vec3 v, geomlib_vec3 axis, float angle)
{
    float c = cosf(angle), s = sinf(angle);
    geomlib_vec3 kxv = geomlib_vec3_cross(axis, v);
    float kdv = geomlib_vec3_dot(axis, v);
    return geomlib_vec3_add(
        geomlib_vec3_add(geomlib_vec3_mul(v, c), geomlib_vec3_mul(kxv, s)),
        geomlib_vec3_mul(axis, kdv * (1.0f - c)));
}

/* Transport angle from b's frame into a's frame along edge (a, b): rotating
 * b's t1 by this angle in a's frame gives the transported direction. */
static float transport_angle(const geomlib_vec3 *nrm, const geomlib_vec3 *t1s,
                             const geomlib_vec3 *t2s, const geomlib_vec3 *pos,
                             uint32_t a, uint32_t b)
{
    geomlib_vec3 nb = nrm[b], na = nrm[a];
    geomlib_vec3 axis = geomlib_vec3_cross(nb, na);
    float s = geomlib_vec3_length(axis);
    geomlib_vec3 t;
    (void)pos;
    /* Discrete Levi-Civita transport: the minimal rotation taking n_b to n_a
     * (about n_b x n_a). Falls back to projection for nearly parallel
     * normals, where the rotation is the identity anyway. */
    if (s > 1e-6f) {
        geomlib_vec3 k = geomlib_vec3_mul(axis, 1.0f / s);
        float phi = atan2f(s, geomlib_vec3_dot(nb, na));
        t = rotate_axis(t1s[b], k, phi);
    } else {
        t = geomlib_vec3_sub(t1s[b], geomlib_vec3_mul(na, geomlib_vec3_dot(t1s[b], na)));
    }
    t = geomlib_vec3_sub(t, geomlib_vec3_mul(na, geomlib_vec3_dot(t, na)));
    return atan2f(geomlib_vec3_dot(t, t2s[a]), geomlib_vec3_dot(t, t1s[a]));
}

int geomlib_transport_angle(const geomlib_trimesh *mesh, uint32_t a, uint32_t b,
                            float *angle_out)
{
    geomlib_vec3 *nrm, *t1s, *t2s;
    size_t V, i, f;
    int rc = GEOMLIB_MESH_SUCCESS;
    if (!mesh || !mesh->vertices || !mesh->indices || !angle_out || a >= mesh->vertex_count ||
        b >= mesh->vertex_count)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = mesh->vertex_count;
    nrm = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    t1s = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    t2s = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    if (!nrm || !t1s || !t2s) {
        free(nrm); free(t1s); free(t2s);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (f = 0; f < mesh->triangle_count; ++f) {
        uint32_t i0 = mesh->indices[3 * f], i1 = mesh->indices[3 * f + 1], i2 = mesh->indices[3 * f + 2];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(mesh->vertices[i1], mesh->vertices[i0]),
                                            geomlib_vec3_sub(mesh->vertices[i2], mesh->vertices[i0]));
        nrm[i0] = geomlib_vec3_add(nrm[i0], n);
        nrm[i1] = geomlib_vec3_add(nrm[i1], n);
        nrm[i2] = geomlib_vec3_add(nrm[i2], n);
    }
    for (i = 0; i < V; ++i) {
        float l = geomlib_vec3_length(nrm[i]);
        nrm[i] = l > 1e-12f ? geomlib_vec3_mul(nrm[i], 1.0f / l) : geomlib_vec3_create(0, 0, 1);
        frame_from_normal(nrm[i], &t1s[i], &t2s[i]);
    }
    *angle_out = transport_angle(nrm, t1s, t2s, mesh->vertices, a, b);
    free(nrm); free(t1s); free(t2s);
    return rc;
}

/* Mark vertices that lie on a boundary edge (odd edge count). */
static int cmp_u32_pair(const void *pa, const void *pb)
{
    const uint32_t *x = (const uint32_t *)pa;
    const uint32_t *y = (const uint32_t *)pb;
    if (x[0] != y[0]) return x[0] < y[0] ? -1 : 1;
    if (x[1] != y[1]) return x[1] < y[1] ? -1 : 1;
    return 0;
}

static uint8_t *boundary_vertices(const geomlib_trimesh *mesh)
{
    size_t nc = mesh->triangle_count * 3, i, n = 0;
    uint32_t *keys = (uint32_t *)malloc((nc ? 2 * nc : 2) * sizeof(uint32_t));
    uint8_t *isb = (uint8_t *)calloc(mesh->vertex_count ? mesh->vertex_count : 1, 1);
    if (!keys || !isb) { free(keys); free(isb); return NULL; }
    for (i = 0; i < nc; ++i) {
        uint32_t a = mesh->indices[i], b = mesh->indices[(i / 3) * 3 + ((i + 1) % 3)];
        keys[2 * n] = a < b ? a : b;
        keys[2 * n + 1] = a < b ? b : a;
        ++n;
    }
    qsort(keys, n, 2 * sizeof(uint32_t), cmp_u32_pair);
    for (i = 0; i < n;) {
        size_t j = i + 1;
        while (j < n && keys[2 * j] == keys[2 * i] && keys[2 * j + 1] == keys[2 * i + 1]) ++j;
        if ((j - i) & 1u) { isb[keys[2 * i]] = 1; isb[keys[2 * i + 1]] = 1; }
        i = j;
    }
    free(keys);
    return isb;
}

int geomlib_compute_orientation_field(const geomlib_trimesh *mesh,
                                      geomlib_orientation_field *out)
{
    size_t V, i;
    geomlib_vec3 *nrm = NULL, *t1s = NULL, *t2s = NULL;
    float *theta = NULL, *seed = NULL, *pull = NULL;
    uint8_t *isb = NULL;
    uint32_t *ea = NULL, *eb = NULL;
    size_t ne = 0;
    geomlib_vertex_adjacency adj = {0};
    geomlib_mesh_curvature curv;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!mesh || !out || !mesh->vertices || !mesh->indices || mesh->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    V = mesh->vertex_count;
    if (!out->directions || out->count < V) {
        geomlib_orientation_field_free(out);
        *out = geomlib_orientation_field_create(V);
        if (!out->directions) return GEOMLIB_MESH_ERROR_MEMORY;
    }
    out->count = V;

    nrm = (geomlib_vec3 *)calloc(V, sizeof(geomlib_vec3));
    t1s = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    t2s = (geomlib_vec3 *)malloc(V * sizeof(geomlib_vec3));
    theta = (float *)calloc(V, sizeof(float));
    seed = (float *)calloc(V, sizeof(float));
    pull = (float *)calloc(V, sizeof(float));
    if (!nrm || !t1s || !t2s || !theta || !seed || !pull) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }

    for (i = 0; i < mesh->triangle_count; ++i) {
        uint32_t i0 = mesh->indices[3 * i], i1 = mesh->indices[3 * i + 1], i2 = mesh->indices[3 * i + 2];
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(mesh->vertices[i1], mesh->vertices[i0]),
                                            geomlib_vec3_sub(mesh->vertices[i2], mesh->vertices[i0]));
        nrm[i0] = geomlib_vec3_add(nrm[i0], n);
        nrm[i1] = geomlib_vec3_add(nrm[i1], n);
        nrm[i2] = geomlib_vec3_add(nrm[i2], n);
    }
    for (i = 0; i < V; ++i) {
        float l = geomlib_vec3_length(nrm[i]);
        nrm[i] = l > 1e-12f ? geomlib_vec3_mul(nrm[i], 1.0f / l) : geomlib_vec3_create(0, 0, 1);
        frame_from_normal(nrm[i], &t1s[i], &t2s[i]);
    }

    /* Seed from principal curvature. */
    curv = geomlib_curvature_create(V);
    if (curv.curvatures && geomlib_compute_curvature(mesh, &curv) == GEOMLIB_MESH_SUCCESS) {
        for (i = 0; i < V && i < curv.vertex_count; ++i) {
            geomlib_vec3 d = curv.curvatures[i].principal_dir_max;
            if (geomlib_vec3_length(d) < 1e-6f) continue;
            seed[i] = wrap90(atan2f(geomlib_vec3_dot(d, t2s[i]), geomlib_vec3_dot(d, t1s[i])));
            pull[i] = 0.05f;
        }
    }
    geomlib_curvature_free(&curv);

    /* Boundary vertices align with their boundary edge. */
    isb = boundary_vertices(mesh);
    if (isb) {
        adj = geomlib_build_vertex_adjacency(mesh);
        if (!adj.neighbor_counts) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        for (i = 0; i < V; ++i) {
            size_t k;
            if (!isb[i]) continue;
            for (k = 0; k < adj.neighbor_counts[i]; ++k) {
                uint32_t nb = adj.neighbors[i][k];
                if (!isb[nb]) continue;
                geomlib_vec3 d = geomlib_vec3_sub(mesh->vertices[nb], mesh->vertices[i]);
                seed[i] = wrap90(atan2f(geomlib_vec3_dot(d, t2s[i]), geomlib_vec3_dot(d, t1s[i])));
                pull[i] = 0.5f;
                break;
            }
        }
    }
    for (i = 0; i < V; ++i) theta[i] = seed[i];

    /* Edge list (i < j). */
    if (!adj.neighbor_counts) {
        adj = geomlib_build_vertex_adjacency(mesh);
        if (!adj.neighbor_counts) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    }
    for (i = 0; i < V; ++i) ne += adj.neighbor_counts[i];
    ne /= 2;
    ea = (uint32_t *)malloc((ne ? ne : 1) * sizeof(uint32_t));
    eb = (uint32_t *)malloc((ne ? ne : 1) * sizeof(uint32_t));
    if (!ea || !eb) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t m = 0;
        for (i = 0; i < V; ++i) {
            size_t k;
            for (k = 0; k < adj.neighbor_counts[i]; ++k) {
                uint32_t nb = adj.neighbors[i][k];
                if (i < nb) { ea[m] = (uint32_t)i; eb[m] = nb; ++m; }
            }
        }
    }

    /* Smooth the field in the complex representation psi = exp(i 4 theta),
     * where the 90-degree ambiguity is gone and smoothness is linear:
     *
     *     min sum_edges |psi_b - R(4 dab) psi_a|^2 + mu sum_i |psi_i - seed_i|^2.
     *
     * The normal equations are SPD (mu > 0) and are solved with CG; psi is
     * then normalized back to unit length. This replaces the former angle
     * Jacobi iteration, which could stall in rough local minima. */
    {
        geomlib_spmat A = {0};
        geomlib_sparse_solve_params sp = geomlib_sparse_solve_params_default();
        uint32_t *rows = NULL, *cols = NULL;
        double *vals = NULL, *rhs = NULL, *x = NULL;
        size_t nnz = 0, cap = 0, k;
        int push_rc = GEOMLIB_MESH_SUCCESS;
        float *cr = (float *)malloc((ne ? ne : 1) * sizeof(float));
        float *ci = (float *)malloc((ne ? ne : 1) * sizeof(float));
        if (!cr || !ci) { free(cr); free(ci); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (k = 0; k < ne; ++k) {
            float dab = transport_angle(nrm, t1s, t2s, mesh->vertices, ea[k], eb[k]);
            cr[k] = cosf(4.0f * dab);
            ci[k] = sinf(4.0f * dab);
        }
        cap = 8 * ne + 4 * V + 8;
        rows = (uint32_t *)malloc(cap * sizeof(uint32_t));
        cols = (uint32_t *)malloc(cap * sizeof(uint32_t));
        vals = (double *)malloc(cap * sizeof(double));
        rhs = (double *)calloc(2 * V, sizeof(double));
        x = (double *)calloc(2 * V, sizeof(double));
        if (!rows || !cols || !vals || !rhs || !x) {
            free(cr); free(ci); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done;
        }
#define ORIENT_PUSH(r, c, val)                                                   \
        do {                                                                    \
            if (nnz == cap) {                                                   \
                cap *= 2;                                                       \
                rows = (uint32_t *)realloc(rows, cap * sizeof(uint32_t));        \
                cols = (uint32_t *)realloc(cols, cap * sizeof(uint32_t));        \
                vals = (double *)realloc(vals, cap * sizeof(double));            \
                if (!rows || !cols || !vals) { push_rc = GEOMLIB_MESH_ERROR_MEMORY; } \
            }                                                                   \
            if (push_rc == GEOMLIB_MESH_SUCCESS) {                              \
                rows[nnz] = (r); cols[nnz] = (c); vals[nnz] = (val); ++nnz;      \
            }                                                                   \
        } while (0)
        for (k = 0; k < ne && push_rc == GEOMLIB_MESH_SUCCESS; ++k) {
            uint32_t a = ea[k], b = eb[k];
            double c = cr[k], s = ci[k];
            /* R maps a's frame to b's: blocks a-a, b-b (+1) and the
             * off-diagonal -R^T / -R. */
            ORIENT_PUSH(2 * a, 2 * a, 1.0);
            ORIENT_PUSH(2 * a + 1, 2 * a + 1, 1.0);
            ORIENT_PUSH(2 * b, 2 * b, 1.0);
            ORIENT_PUSH(2 * b + 1, 2 * b + 1, 1.0);
            ORIENT_PUSH(2 * b, 2 * a, -c);
            ORIENT_PUSH(2 * b, 2 * a + 1, -s);
            ORIENT_PUSH(2 * b + 1, 2 * a, s);
            ORIENT_PUSH(2 * b + 1, 2 * a + 1, -c);
            ORIENT_PUSH(2 * a, 2 * b, -c);
            ORIENT_PUSH(2 * a, 2 * b + 1, s);
            ORIENT_PUSH(2 * a + 1, 2 * b, -s);
            ORIENT_PUSH(2 * a + 1, 2 * b + 1, -c);
        }
        for (i = 0; i < V && push_rc == GEOMLIB_MESH_SUCCESS; ++i) {
            double mu = 0.05 + (double)pull[i];
            ORIENT_PUSH(2 * i, 2 * i, mu);
            ORIENT_PUSH(2 * i + 1, 2 * i + 1, mu);
            rhs[2 * i] = mu * cos(4.0 * (double)seed[i]);
            rhs[2 * i + 1] = mu * sin(4.0 * (double)seed[i]);
        }
#undef ORIENT_PUSH
        free(cr);
        free(ci);
        if (push_rc != GEOMLIB_MESH_SUCCESS) { rc = push_rc; goto orient_cleanup; }
        rc = geomlib_spmat_from_triplets(rows, cols, vals, nnz, 2 * V, 2 * V, &A);
        if (rc != GEOMLIB_SPARSE_SUCCESS) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto orient_cleanup; }
        sp.tolerance = 1e-6;
        /* Power iteration psi <- normalize((Lc + mu)^-1 mu psi). It converges
         * to the smoothest unit field allowed by the connection, i.e. the
         * smallest eigenvector of the connection Laplacian. */
        {
            double *psi = (double *)malloc(2 * V * sizeof(double));
            int it;
            if (!psi) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto orient_cleanup; }
            for (i = 0; i < V; ++i) {
                psi[2 * i] = cos(4.0 * (double)seed[i]);
                psi[2 * i + 1] = sin(4.0 * (double)seed[i]);
            }
            for (it = 0; it < 50; ++it) {
                double maxd = 0.0;
                if (geomlib_solve_cg_sparse(&A, rhs, x, &sp) != GEOMLIB_SPARSE_SUCCESS) {
                    rc = GEOMLIB_MESH_ERROR_INVALID;
                    free(psi);
                    goto orient_cleanup;
                }
                for (i = 0; i < V; ++i) {
                    double nx = x[2 * i], ny = x[2 * i + 1];
                    double len = sqrt(nx * nx + ny * ny);
                    double dr, di;
                    if (len < 1e-12) { nx = psi[2 * i]; ny = psi[2 * i + 1]; len = 1.0; }
                    nx /= len; ny /= len;
                    dr = fabs(nx - psi[2 * i]);
                    di = fabs(ny - psi[2 * i + 1]);
                    if (dr + di > maxd) maxd = dr + di;
                    psi[2 * i] = nx; psi[2 * i + 1] = ny;
                    /* rhs for the next solve is mu * psi */
                    x[2 * i] = 0.0; x[2 * i + 1] = 0.0;
                }
                if (maxd < 1e-7) break;
                /* rebuild rhs = mu * psi, warm start from psi */
                for (i = 0; i < 2 * V; ++i) rhs[i] = 0.0;
                for (i = 0; i < V; ++i) {
                    double mu = 0.05 + (double)pull[i];
                    rhs[2 * i] = mu * psi[2 * i];
                    rhs[2 * i + 1] = mu * psi[2 * i + 1];
                    x[2 * i] = psi[2 * i];
                    x[2 * i + 1] = psi[2 * i + 1];
                }
            }
            for (i = 0; i < V; ++i) theta[i] = 0.25f * atan2f((float)psi[2 * i + 1], (float)psi[2 * i]);
            free(psi);
        }
        rc = GEOMLIB_MESH_SUCCESS;
orient_cleanup:
        geomlib_spmat_free(&A);
        free(rows); free(cols); free(vals); free(rhs); free(x);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }

    for (i = 0; i < V; ++i) {
        out->directions[i] = geomlib_vec3_add(geomlib_vec3_mul(t1s[i], cosf(theta[i])),
                                              geomlib_vec3_mul(t2s[i], sinf(theta[i])));
        out->frame_x[i] = t1s[i];
        out->frame_y[i] = t2s[i];
    }

done:
    if (adj.neighbor_counts) geomlib_vertex_adjacency_free(&adj);
    free(nrm); free(t1s); free(t2s); free(theta); free(seed); free(pull);
    free(isb); free(ea); free(eb);
    return rc;
}
