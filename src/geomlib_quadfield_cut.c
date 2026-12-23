/*
 * geomlib - Field-aligned quadrangulation: cones, cut graph, seams and the
 * discrete conformal metric.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_cross_field_internal.h"
#include "geomlib_sparse_chol.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int geomlib_fq_comb_field(const geomlib_trimesh *m, const qm_edgeset *es,
                         const float *alpha, float *beta)
{
    size_t T = m->triangle_count, i, nn = 0;
    size_t *off = NULL, *fill = NULL;
    uint32_t *adj = NULL, *adje = NULL, *queue = NULL;
    uint8_t *seen = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    off = (size_t *)calloc(T + 1, sizeof(size_t));
    fill = (size_t *)calloc(T ? T : 1, sizeof(size_t));
    adj = (uint32_t *)malloc((2 * es->count + 1) * sizeof(uint32_t));
    adje = (uint32_t *)malloc((2 * es->count + 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((T ? T : 1) * sizeof(uint32_t));
    seen = (uint8_t *)calloc(T ? T : 1, 1);
    if (!off || !fill || !adj || !adje || !queue || !seen) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < es->count; ++i) {
        if (es->edges[i].f0 == QM_INVALID || es->edges[i].f1 == QM_INVALID) continue;
        ++off[es->edges[i].f0 + 1];
        ++off[es->edges[i].f1 + 1];
    }
    for (i = 1; i <= T; ++i) off[i] += off[i - 1];
    for (i = 0; i < es->count; ++i) {
        uint32_t a, b;
        if (es->edges[i].f0 == QM_INVALID || es->edges[i].f1 == QM_INVALID) continue;
        a = es->edges[i].f0; b = es->edges[i].f1;
        adj[off[a] + fill[a]] = b; adje[off[a] + fill[a]] = (uint32_t)i; ++fill[a];
        adj[off[b] + fill[b]] = a; adje[off[b] + fill[b]] = (uint32_t)i; ++fill[b];
    }
    for (nn = 0; nn < T; ++nn) {
        size_t head = 0, tail = 0;
        if (seen[nn]) continue;
        seen[nn] = 1;
        beta[nn] = alpha[nn];
        queue[tail++] = (uint32_t)nn;
        while (head < tail) {
            uint32_t t = queue[head++], k2;
            for (k2 = (uint32_t)off[t]; k2 < off[t + 1]; ++k2) {
                uint32_t nb = adj[k2];
                const qm_edge *e = &es->edges[adje[k2]];
                geomlib_vec3 p0 = m->vertices[e->v0], p1 = m->vertices[e->v1];
                geomlib_vec3 axis = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
                geomlib_vec3 nt, nnb, e1t, e2t, e1n, e2n, d, dt;
                float phi, ca, sa, kf, q;
                if (seen[nb]) continue;
                nt = geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[m->indices[3 * t + 1]], m->vertices[m->indices[3 * t]]),
                                                               geomlib_vec3_sub(m->vertices[m->indices[3 * t + 2]], m->vertices[m->indices[3 * t]])));
                nnb = geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(m->vertices[m->indices[3 * nb + 1]], m->vertices[m->indices[3 * nb]]),
                                                                geomlib_vec3_sub(m->vertices[m->indices[3 * nb + 2]], m->vertices[m->indices[3 * nb]])));
                {
                    geomlib_vec3 t0 = geomlib_vec3_normalize(geomlib_vec3_sub(m->vertices[m->indices[3 * t + 1]], m->vertices[m->indices[3 * t]]));
                    e1t = t0; e2t = geomlib_vec3_cross(nt, t0);
                    t0 = geomlib_vec3_normalize(geomlib_vec3_sub(m->vertices[m->indices[3 * nb + 1]], m->vertices[m->indices[3 * nb]]));
                    e1n = t0; e2n = geomlib_vec3_cross(nnb, t0);
                }
                phi = atan2f(geomlib_vec3_dot(geomlib_vec3_cross(nt, nnb), axis),
                             geomlib_vec3_dot(nt, nnb));
                ca = cosf(phi); sa = sinf(phi);
                d = geomlib_vec3_add(geomlib_vec3_mul(e1t, cosf(beta[t])),
                                     geomlib_vec3_mul(e2t, sinf(beta[t])));
                {
                    geomlib_vec3 kxv = geomlib_vec3_cross(axis, d);
                    float kdv = geomlib_vec3_dot(axis, d);
                    dt = geomlib_vec3_add(geomlib_vec3_add(geomlib_vec3_mul(d, ca), geomlib_vec3_mul(kxv, sa)),
                                          geomlib_vec3_mul(axis, kdv * (1.0f - ca)));
                }
                dt = geomlib_vec3_sub(dt, geomlib_vec3_mul(nnb, geomlib_vec3_dot(dt, nnb)));
                {
                    float at = atan2f(geomlib_vec3_dot(dt, e2n), geomlib_vec3_dot(dt, e1n));
                    q = 0.5f * (float)M_PI;
                    kf = floorf((at - alpha[nb]) / q + 0.5f);
                    beta[nb] = alpha[nb] + kf * q;
                }
                seen[nb] = 1;
                queue[tail++] = nb;
            }
        }
    }
done:
    free(off); free(fill); free(adj); free(adje); free(queue); free(seen);
    return rc;
}

/* Directed corner map (a -> b) for fan/ring traversal. */
typedef struct fq_diredge {
    uint32_t a, b, corner;
} fq_diredge;

int geomlib_fq_branch_cuts(const geomlib_trimesh *m,
                          const geomlib_orientation_field *field,
                          uint32_t **seams_io, size_t *ns_io)
{
    int32_t *quart = NULL;
    geomlib_vertex_adjacency adj = {0};
    uint32_t *parent = NULL, *queue = NULL, *out = NULL;
    uint8_t *is_seam_v = NULL, *seen = NULL;
    size_t nv = m->vertex_count, i, ns = *ns_io, nextra = 0, cap = 0;
    int rc, sum_q = 0, nsing = 0;

    /* Exact singularity index (integer matching + transport holonomy, with an
     * index-consistent rounding so the sum is 4*chi). The old raw ring-angle
     * detector sums to -24 on the sphere, so cuts built from it do not
     * trivialize the field and the combed UV folds. FQ_RAWINDEX restores the
     * old detector for comparison. */
    rc = geomlib_orientation_field_index(m, field, &quart);
    if (rc != GEOMLIB_MESH_SUCCESS) {
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: singularity index failed rc=%d\n", rc);
        return rc;
    }
    for (i = 0; i < nv; ++i) { sum_q += quart[i]; nsing += quart[i] != 0; }
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: singular vertices=%d quarter index sum=%d (4*chi), seam edges=%zu\n",
                nsing, sum_q, ns);
    if (!nsing) { free(quart); return GEOMLIB_MESH_SUCCESS; }

    adj = geomlib_build_vertex_adjacency(m);
    is_seam_v = (uint8_t *)calloc(nv ? nv : 1, 1);
    seen = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!adj.neighbor_counts || !is_seam_v || !seen || !parent || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < ns; ++i) { is_seam_v[(*seams_io)[2 * i]] = 1; is_seam_v[(*seams_io)[2 * i + 1]] = 1; }
    /* Open meshes: seed the cut paths from the input boundary as well, so the
     * cut tree attaches to it. An interior cut tree alone opens a second
     * boundary loop (the cut mesh is then an annulus, not a disk). */
    {
        qm_edgeset bset;
        if (geomlib_qm_build_edges(m, &bset) == GEOMLIB_MESH_SUCCESS) {
            size_t e;
            for (e = 0; e < bset.count; ++e) {
                const qm_edge *ed = &bset.edges[e];
                if (ed->f0 != QM_INVALID && ed->f1 == QM_INVALID) {
                    is_seam_v[ed->v0] = 1;
                    is_seam_v[ed->v1] = 1;
                }
            }
            geomlib_qm_edgeset_free(&bset);
        }
    }
    {
        size_t head = 0, tail = 0;
        for (i = 0; i < nv; ++i)
            if (is_seam_v[i]) { seen[i] = 1; parent[i] = (uint32_t)i; queue[tail++] = (uint32_t)i; }
        while (head < tail) {
            uint32_t x = queue[head++];
            for (i = 0; i < adj.neighbor_counts[x]; ++i) {
                uint32_t y = adj.neighbors[x][i];
                if (seen[y]) continue;
                seen[y] = 1;
                parent[y] = x;
                queue[tail++] = y;
            }
        }
    }
    for (i = 0; i < nv; ++i) {
        uint32_t x;
        if (!quart[i] || is_seam_v[i] || !seen[i]) continue;
        x = (uint32_t)i;
        while (!is_seam_v[x]) {
            if (nextra + 2 > cap) {
                cap = cap ? 2 * cap : 64;
                out = (uint32_t *)realloc(out, 2 * cap * sizeof(uint32_t));
                if (!out) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            }
            out[2 * nextra] = x;
            out[2 * nextra + 1] = parent[x];
            ++nextra;
            x = parent[x];
        }
        is_seam_v[i] = 1;
    }
    if (nextra) {
        uint32_t *grown = (uint32_t *)realloc(*seams_io, 2 * (ns + nextra) * sizeof(uint32_t));
        if (!grown) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        memcpy(grown + 2 * ns, out, 2 * nextra * sizeof(uint32_t));
        *seams_io = grown;
        *ns_io = ns + nextra;
    }
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: branch cuts added=%zu total seam edges=%zu\n", nextra, *ns_io);
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(out);
    free(quart);
    free(is_seam_v);
    free(seen);
    free(parent);
    free(queue);
    if (adj.neighbor_counts) geomlib_vertex_adjacency_free(&adj);
    return rc;
}

int geomlib_fq_connect_cones_to_seams(const geomlib_trimesh *m,
                                     const int32_t *cones,
                                     uint32_t **seams_io, size_t *ns_io)
{
    geomlib_vertex_adjacency adj = {0};
    uint32_t *parent = NULL, *queue = NULL;
    uint8_t *is_seam_v = NULL, *seen = NULL;
    size_t nv = m->vertex_count, i, ns = *ns_io, nextra = 0, cap = ns;
    uint32_t *seams = *seams_io;
    int need = 0;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!cones || ns == 0) return GEOMLIB_MESH_SUCCESS;
    is_seam_v = (uint8_t *)calloc(nv ? nv : 1, 1);
    seen = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!is_seam_v || !seen || !parent || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto done;
    }
    for (i = 0; i < ns; ++i) {
        is_seam_v[seams[2 * i]] = 1;
        is_seam_v[seams[2 * i + 1]] = 1;
    }
    for (i = 0; i < nv; ++i)
        if (cones[i] != 0 && !is_seam_v[i]) need = 1;
    if (!need) goto done;
    adj = geomlib_build_vertex_adjacency(m);
    if (!adj.neighbor_counts) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t head = 0, tail = 0;
        for (i = 0; i < nv; ++i)
            if (is_seam_v[i]) { seen[i] = 1; parent[i] = (uint32_t)i; queue[tail++] = (uint32_t)i; }
        while (head < tail) {
            uint32_t x = queue[head++];
            for (i = 0; i < adj.neighbor_counts[x]; ++i) {
                uint32_t y = adj.neighbors[x][i];
                if (seen[y]) continue;
                seen[y] = 1;
                parent[y] = x;
                queue[tail++] = (uint32_t)y;
            }
        }
    }
    for (i = 0; i < nv; ++i) {
        uint32_t x;
        if (cones[i] == 0 || is_seam_v[i]) continue;
        x = (uint32_t)i;
        if (!seen[x]) continue;
        while (!is_seam_v[x]) {
            if (ns + nextra + 1 > cap) {
                uint32_t *grown;
                size_t ncap = cap ? 2 * cap : 64;
                if (ncap < ns + nextra + 1) ncap = ns + nextra + 1;
                grown = (uint32_t *)realloc(seams, 2 * ncap * sizeof(uint32_t));
                if (!grown) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                seams = grown;
                cap = ncap;
            }
            seams[2 * (ns + nextra)] = x;
            seams[2 * (ns + nextra) + 1] = parent[x];
            ++nextra;
            is_seam_v[x] = 1;
            x = parent[x];
        }
    }
    /* Give every negative cone a dangling slit to a fresh neighbour until it
     * has at least seam degree 2. */
    {
        uint32_t *seamdeg = (uint32_t *)calloc(nv ? nv : 1, sizeof(uint32_t));
        if (!seamdeg) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (i = 0; i < ns + nextra; ++i) {
            seamdeg[seams[2 * i]]++;
            seamdeg[seams[2 * i + 1]]++;
        }
        for (i = 0; i < nv; ++i) {
            uint32_t y;
            if (cones[i] >= 0 || seamdeg[i] >= 2) continue;
            for (y = 0; y < adj.neighbor_counts[i]; ++y) {
                uint32_t nb = adj.neighbors[i][y];
                size_t e;
                int present = 0;
                if (seamdeg[nb] != 0) continue;
                for (e = 0; e < ns + nextra; ++e) {
                    uint32_t ea = seams[2 * e], eb = seams[2 * e + 1];
                    if ((ea == (uint32_t)i && eb == nb) || (ea == nb && eb == (uint32_t)i)) {
                        present = 1;
                        break;
                    }
                }
                if (present) continue;
                if (ns + nextra + 1 > cap) {
                    uint32_t *grown;
                    size_t ncap = cap ? 2 * cap : 64;
                    if (ncap < ns + nextra + 1) ncap = ns + nextra + 1;
                    grown = (uint32_t *)realloc(seams, 2 * ncap * sizeof(uint32_t));
                    if (!grown) { free(seamdeg); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                    seams = grown;
                    cap = ncap;
                }
                seams[2 * (ns + nextra)] = (uint32_t)i;
                seams[2 * (ns + nextra) + 1] = nb;
                ++nextra;
                seamdeg[i]++;
                seamdeg[nb]++;
                break;
            }
        }
        free(seamdeg);
    }
    if (nextra) *ns_io = ns + nextra;
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: cone seam paths added=%zu total seam edges=%zu\n",
                nextra, *ns_io);
done:
    *seams_io = seams;
    free(is_seam_v); free(seen); free(parent); free(queue);
    if (adj.neighbor_counts) geomlib_vertex_adjacency_free(&adj);
    return rc;
}

/* Discrete conformal vertex scaling for prescribed cone angles.
 * Edge lengths scale as l_ij = l0_ij * exp((u_i+u_j)/2).  The curvature
 * K_i = 2*pi - sum(angles at i) is driven to target K_i = cones[i]*pi/2
 * (regular vertices 0) by Newton with a cotangent-Laplacian CG solve.  The
 * target sum matches 2*pi*chi by construction of the cone set. */
static double fq_vs_angle(double a, double b, double c)
{
    double v = (b * b + c * c - a * a) / (2.0 * b * c);
    if (v < -1.0 + 1e-14) v = -1.0 + 1e-14;
    if (v > 1.0 - 1e-14) v = 1.0 - 1e-14;
    return acos(v);
}

static void fq_vs_curvature(const geomlib_trimesh *m, const double *l0a,
                            const double *l0b, const double *l0c, const double *u,
                            double *Ai, double *Aj, double *Ak, double *K)
{
    size_t T = m->triangle_count;
    for (size_t t = 0; t < T; ++t) {
        uint32_t i = m->indices[3 * t], j = m->indices[3 * t + 1], k = m->indices[3 * t + 2];
        double a = l0a[t] * exp(0.5 * (u[j] + u[k]));
        double b = l0b[t] * exp(0.5 * (u[i] + u[k]));
        double c = l0c[t] * exp(0.5 * (u[i] + u[j]));
        double ai = fq_vs_angle(a, b, c);
        double aj = fq_vs_angle(b, c, a);
        double ak = fq_vs_angle(c, a, b);
        if (Ai) Ai[t] = ai;
        if (Aj) Aj[t] = aj;
        if (Ak) Ak[t] = ak;
        K[i] -= ai;
        K[j] -= aj;
        K[k] -= ak;
    }
}

static void fq_vs_laplacian_mv(const geomlib_trimesh *m, const double *wi,
                               const double *wj, const double *wk,
                               const double *x, double *y)
{
    size_t T = m->triangle_count;
    memset(y, 0, m->vertex_count * sizeof(double));
    for (size_t t = 0; t < T; ++t) {
        uint32_t i = m->indices[3 * t], j = m->indices[3 * t + 1], k = m->indices[3 * t + 2];
        double d;
        d = wi[t] * (x[j] - x[k]);
        y[j] += d; y[k] -= d;
        d = wj[t] * (x[i] - x[k]);
        y[i] += d; y[k] -= d;
        d = wk[t] * (x[i] - x[j]);
        y[i] += d; y[j] -= d;
    }
}

int geomlib_fq_use_direct(const geomlib_quadremesh_params *p)
{
    return p->field_p5 && !getenv("FQ_CONT_PEN");
}

int geomlib_fq_vs_solve_direct(const geomlib_trimesh *m, const double *wi,
                              const double *wj, const double *wk,
                              const double *b, double *x)
{
    size_t T = m->triangle_count, n = m->vertex_count - 1, nnz = 0, t, v;
    uint32_t *rows, *cols;
    double *vals, mean = 0.0;
    geomlib_spmat A;
    geomlib_chol chol;
    int e, rc = GEOMLIB_SPARSE_ERROR_MEMORY;
    if (n == 0) return GEOMLIB_SPARSE_ERROR_INVALID;
    rows = (uint32_t *)malloc(12 * T * sizeof(uint32_t));
    cols = (uint32_t *)malloc(12 * T * sizeof(uint32_t));
    vals = (double *)malloc(12 * T * sizeof(double));
    if (!rows || !cols || !vals) goto done;
    for (t = 0; t < T; ++t) {
        const uint32_t *f = &m->indices[3 * t];
        double w[3];
        w[0] = wi[t]; w[1] = wj[t]; w[2] = wk[t];
        for (e = 0; e < 3; ++e) {
            uint32_t p = f[(e + 1) % 3], q = f[(e + 2) % 3];
            if (p < n) { rows[nnz] = p; cols[nnz] = p; vals[nnz++] = w[e]; }
            if (q < n) { rows[nnz] = q; cols[nnz] = q; vals[nnz++] = w[e]; }
            if (p < n && q < n) {
                rows[nnz] = p; cols[nnz] = q; vals[nnz++] = -w[e];
                rows[nnz] = q; cols[nnz] = p; vals[nnz++] = -w[e];
            }
        }
    }
    rc = geomlib_spmat_from_triplets(rows, cols, vals, nnz, n, n, &A);
    if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
    rc = geomlib_chol_factor(&A, &chol);
    geomlib_spmat_free(&A);
    if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
    geomlib_chol_solve(&chol, b, x);
    geomlib_chol_free(&chol);
    x[n] = 0.0;
    for (v = 0; v <= n; ++v) mean += x[v];
    mean /= (double)(n + 1);
    for (v = 0; v <= n; ++v) x[v] -= mean;
    if (!isfinite(mean)) rc = GEOMLIB_SPARSE_ERROR_INVALID;
done:
    free(rows); free(cols); free(vals);
    return rc;
}

int geomlib_fq_discrete_conformal_metric(const geomlib_trimesh *work,
                                        const int32_t *cones, int direct,
                                        double **u_out)
{
    size_t V = work->vertex_count, T = work->triangle_count, v, t;
    double *l0a = NULL, *l0b = NULL, *l0c = NULL, *u = NULL;
    double *K = NULL, *Kt = NULL;
    double *wi = NULL, *wj = NULL, *wk = NULL, *x = NULL;
    double *r = NULL, *p = NULL, *Ap = NULL, *delta = NULL;
    int ok = 0, nit;
    if (!work || !cones || !u_out || V == 0 || T == 0) return GEOMLIB_MESH_ERROR_INVALID;
    *u_out = NULL;
    l0a = (double *)malloc(T * sizeof(double));
    l0b = (double *)malloc(T * sizeof(double));
    l0c = (double *)malloc(T * sizeof(double));
    u = (double *)calloc(V, sizeof(double));
    K = (double *)malloc(V * sizeof(double));
    Kt = (double *)calloc(V, sizeof(double));
    wi = (double *)malloc(T * sizeof(double));
    wj = (double *)malloc(T * sizeof(double));
    wk = (double *)malloc(T * sizeof(double));
    x = (double *)malloc(V * sizeof(double));
    r = (double *)malloc(V * sizeof(double));
    p = (double *)malloc(V * sizeof(double));
    Ap = (double *)malloc(V * sizeof(double));
    delta = (double *)malloc(V * sizeof(double));
    if (!l0a || !l0b || !l0c || !u || !K || !Kt || !wi || !wj || !wk ||
        !x || !r || !p || !Ap || !delta) goto done;
    for (t = 0; t < T; ++t) {
        uint32_t i = work->indices[3 * t], j = work->indices[3 * t + 1], k = work->indices[3 * t + 2];
        geomlib_vec3 e;
        e = geomlib_vec3_sub(work->vertices[j], work->vertices[k]);
        l0a[t] = (double)geomlib_vec3_length(e);
        e = geomlib_vec3_sub(work->vertices[i], work->vertices[k]);
        l0b[t] = (double)geomlib_vec3_length(e);
        e = geomlib_vec3_sub(work->vertices[i], work->vertices[j]);
        l0c[t] = (double)geomlib_vec3_length(e);
        if (!(l0a[t] > 1e-20) || !(l0b[t] > 1e-20) || !(l0c[t] > 1e-20)) goto done;
    }
    for (v = 0; v < V; ++v) Kt[v] = (double)cones[v] * (0.5 * 3.14159265358979323846);
    for (nit = 0; nit < 20; ++nit) {
        double maxerr = 0.0, l2 = 0.0;
        for (v = 0; v < V; ++v) K[v] = 2.0 * 3.14159265358979323846;
        fq_vs_curvature(work, l0a, l0b, l0c, u, wi, wj, wk, K);
        for (v = 0; v < V; ++v) {
            double e = K[v] - Kt[v];
            if (fabs(e) > maxerr) maxerr = fabs(e);
            l2 += e * e;
        }
        l2 = sqrt(l2 / (double)V);
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: metric newton %d maxerr=%.3g l2=%.3g\n", nit, maxerr, l2);
        if (maxerr < 1e-8) { ok = 1; break; }
        /* Recompute weights from angles; fq_vs_curvature stored angles in wi/wj/wk. */
        for (t = 0; t < T; ++t) {
            double si = sin(wi[t]), sj = sin(wj[t]), sk = sin(wk[t]);
            wi[t] = (si > 1e-14) ? 0.5 * cos(wi[t]) / si : 0.0;
            wj[t] = (sj > 1e-14) ? 0.5 * cos(wj[t]) / sj : 0.0;
            wk[t] = (sk > 1e-14) ? 0.5 * cos(wk[t]) / sk : 0.0;
        }
        /* CG solve L delta = Kt - K, with mean-zero projection (L has
         * constant nullspace). */
        {
            double rhs_mean = 0.0, r2 = 0.0, b2 = 0.0;
            size_t it;
            int cg_broken = 0, solved;
            for (v = 0; v < V; ++v) {
                r[v] = Kt[v] - K[v];
                rhs_mean += r[v];
            }
            rhs_mean /= (double)V;
            for (v = 0; v < V; ++v) {
                r[v] -= rhs_mean;
                b2 += r[v] * r[v];
            }
            /* CG handles the indefinite case the factorization rejects. */
            solved = direct && geomlib_fq_vs_solve_direct(work, wi, wj, wk, r, x) == GEOMLIB_SPARSE_SUCCESS;
            if (!solved)
                for (v = 0; v < V; ++v) { x[v] = 0.0; p[v] = r[v]; }
            r2 = b2;
            for (it = 0; it < 3000 && !solved; ++it) {
                double pAp = 0.0, alpha, r2new = 0.0, mean;
                if (sqrt(r2) <= 1e-12 * fmax(1.0, sqrt(b2))) break;
                fq_vs_laplacian_mv(work, wi, wj, wk, p, Ap);
                mean = 0.0;
                for (v = 0; v < V; ++v) mean += Ap[v];
                mean /= (double)V;
                for (v = 0; v < V; ++v) { Ap[v] -= mean; pAp += p[v] * Ap[v]; }
                if (pAp <= 1e-30) { cg_broken = 1; break; }
                alpha = r2 / pAp;
                for (v = 0; v < V; ++v) {
                    x[v] += alpha * p[v];
                    r[v] -= alpha * Ap[v];
                    r2new += r[v] * r[v];
                }
                for (v = 0; v < V; ++v) p[v] = r[v] + (r2new / r2) * p[v];
                r2 = r2new;
            }
            if (cg_broken) {
                /* Cotangent weights are not guaranteed positive for a
                 * non-Delaunay cut mesh; fall back to a mean-zero gradient
                 * step so line search can still reduce the curvature error. */
                double dm = 0.0;
                for (v = 0; v < V; ++v) { delta[v] = Kt[v] - K[v]; dm += delta[v]; }
                dm /= (double)V;
                for (v = 0; v < V; ++v) delta[v] -= dm;
            } else {
                for (v = 0; v < V; ++v) delta[v] = x[v];
            }
        }
        /* Backtracking line search on the curvature residual. */
        {
            double step = 1.0, l2n = 0.0;
            int li;
            for (li = 0; li < 24; ++li) {
                for (v = 0; v < V; ++v) u[v] += step * delta[v];
                memset(K, 0, V * sizeof(double));
                for (v = 0; v < V; ++v) K[v] = 2.0 * 3.14159265358979323846;
                fq_vs_curvature(work, l0a, l0b, l0c, u, NULL, NULL, NULL, K);
                l2n = 0.0;
                for (v = 0; v < V; ++v) {
                    double e = K[v] - Kt[v];
                    l2n += e * e;
                }
                l2n = sqrt(l2n / (double)V);
                if (isfinite(l2n) && l2n < l2 * (1.0 - 1e-4)) break;
                for (v = 0; v < V; ++v) u[v] -= step * delta[v];
                step *= 0.5;
            }
            (void)l2n;
        }
    }
    if (ok) {
        *u_out = u;
        u = NULL;
    }
done:
    free(l0a); free(l0b); free(l0c); free(u);
    free(K); free(Kt); free(wi); free(wj); free(wk);
    free(x); free(r); free(p); free(Ap); free(delta);
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

static double fq_metric_edge_len(const geomlib_trimesh *cut, const uint32_t *orig,
                                 const double *u, uint32_t a, uint32_t b)
{
    geomlib_vec3 e = geomlib_vec3_sub(cut->vertices[b], cut->vertices[a]);
    double l = (double)geomlib_vec3_length(e);
    uint32_t oa = orig ? orig[a] : a, ob = orig ? orig[b] : b;
    return l * exp(0.5 * (u[oa] + u[ob]));
}

int geomlib_fq_develop_metric_uv(const geomlib_trimesh *work,
                                const geomlib_trimesh *cut,
                                const uint32_t *orig,
                                const double *u,
                                double **uvx_out, double **uvy_out)
{
    size_t T = cut->triangle_count, V = cut->vertex_count, t, i;
    qm_edgeset es;
    int *head = NULL, *to = NULL, *next = NULL;
    uint32_t *ea = NULL, *eb = NULL;
    double *ux = NULL, *uy = NULL;
    uint8_t *pt = NULL, *pv = NULL;
    uint32_t *queue = NULL;
    size_t nhe = 0, qh = 0, qt = 0;
    int ok = 0;
    (void)work;
    memset(&es, 0, sizeof(es));
    if (!cut || !orig || !u || !uvx_out || !uvy_out || T == 0 || V == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    if (geomlib_qm_build_edges(cut, &es) != GEOMLIB_MESH_SUCCESS) return GEOMLIB_MESH_ERROR_MEMORY;
    head = (int *)malloc(T * sizeof(int));
    to = (int *)malloc((es.count ? es.count : 1) * 4 * sizeof(int));
    next = (int *)malloc((es.count ? es.count : 1) * 4 * sizeof(int));
    ea = (uint32_t *)malloc((es.count ? es.count : 1) * 4 * sizeof(uint32_t));
    eb = (uint32_t *)malloc((es.count ? es.count : 1) * 4 * sizeof(uint32_t));
    if (!head || !to || !next || !ea || !eb) goto done;
    for (t = 0; t < T; ++t) head[t] = -1;
    for (i = 0; i < es.count; ++i) {
        const qm_edge *ed = &es.edges[i];
        if (ed->f0 == QM_INVALID || ed->f1 == QM_INVALID) continue;
        {
            size_t a = (size_t)ed->f0, b = (size_t)ed->f1;
            to[nhe] = (int)b; ea[nhe] = ed->v0; eb[nhe] = ed->v1;
            next[nhe] = head[a]; head[a] = (int)nhe; ++nhe;
            to[nhe] = (int)a; ea[nhe] = ed->v0; eb[nhe] = ed->v1;
            next[nhe] = head[b]; head[b] = (int)nhe; ++nhe;
        }
    }
    ux = (double *)calloc(V, sizeof(double));
    uy = (double *)calloc(V, sizeof(double));
    pt = (uint8_t *)calloc(T, 1);
    pv = (uint8_t *)calloc(V, 1);
    queue = (uint32_t *)malloc(T * sizeof(uint32_t));
    if (!ux || !uy || !pt || !pv || !queue) goto done;
    {
        uint32_t a = cut->indices[0], b = cut->indices[1], c = cut->indices[2];
        double lab = fq_metric_edge_len(cut, orig, u, a, b);
        double lac = fq_metric_edge_len(cut, orig, u, a, c);
        double lbc = fq_metric_edge_len(cut, orig, u, b, c);
        double x, y2, y;
        if (!(lab > 1e-20)) goto done;
        x = (lac * lac + lab * lab - lbc * lbc) / (2.0 * lab);
        y2 = lac * lac - x * x;
        if (y2 < 0.0) y2 = 0.0;
        y = sqrt(y2);
        ux[a] = 0.0; uy[a] = 0.0;
        ux[b] = lab; uy[b] = 0.0;
        ux[c] = x; uy[c] = y;
        pv[a] = pv[b] = pv[c] = 1;
        pt[0] = 1;
        queue[qt++] = 0;
    }
    while (qh < qt) {
        uint32_t tt = queue[qh++];
        int e;
        for (e = head[tt]; e >= 0; e = next[e]) {
            uint32_t t2 = (uint32_t)to[e];
            uint32_t a = ea[e], b = eb[e], c = 0;
            int m;
            double dx, dy, L, lac, lbc, proj, h2, h, bx, by, px, py, x1, y1, x2, y2;
            double bestx, besty;
            if (pt[t2]) continue;
            for (m = 0; m < 3; ++m) if (cut->indices[3 * t2 + m] != a && cut->indices[3 * t2 + m] != b) c = cut->indices[3 * t2 + m];
            if (pv[c]) {
                pt[t2] = 1; queue[qt++] = t2; continue;
            }
            dx = ux[b] - ux[a]; dy = uy[b] - uy[a];
            L = hypot(dx, dy);
            if (!(L > 1e-20)) goto done;
            lac = fq_metric_edge_len(cut, orig, u, a, c);
            lbc = fq_metric_edge_len(cut, orig, u, b, c);
            proj = (lac * lac + L * L - lbc * lbc) / (2.0 * L);
            h2 = lac * lac - proj * proj;
            if (h2 < 0.0) h2 = 0.0;
            h = sqrt(h2);
            bx = ux[a] + proj * dx / L;
            by = uy[a] + proj * dy / L;
            px = -dy / L * h; py = dx / L * h;
            x1 = bx + px; y1 = by + py;
            x2 = bx - px; y2 = by - py;
            {
                double px[3], py[3], px2[3], py2[3];
                int m3;
                for (m3 = 0; m3 < 3; ++m3) {
                    uint32_t vv = cut->indices[3 * t2 + (size_t)m3];
                    if (vv == c) { px[m3] = x1; py[m3] = y1; px2[m3] = x2; py2[m3] = y2; }
                    else { px[m3] = ux[vv]; py[m3] = uy[vv]; px2[m3] = ux[vv]; py2[m3] = uy[vv]; }
                }
                {
                    double det1 = (px[1] - px[0]) * (py[2] - py[0]) - (py[1] - py[0]) * (px[2] - px[0]);
                    double det2 = (px2[1] - px2[0]) * (py2[2] - py2[0]) - (py2[1] - py2[0]) * (px2[2] - px2[0]);
                    if (det1 >= det2) { bestx = x1; besty = y1; }
                    else { bestx = x2; besty = y2; }
                }
            }
            ux[c] = bestx; uy[c] = besty; pv[c] = 1;
            pt[t2] = 1; queue[qt++] = t2;
        }
    }
    if (qt != T) goto done;
    *uvx_out = ux; *uvy_out = uy;
    ux = uy = NULL;
    ok = 1;
done:
    free(head); free(to); free(next); free(ea); free(eb);
    free(ux); free(uy); free(pt); free(pv); free(queue);
    geomlib_qm_edgeset_free(&es);
    return ok ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
}

int geomlib_fq_unpinch(geomlib_trimesh *m, const uint32_t *seams, size_t ns,
                      uint32_t **orig_io)
{
    size_t V = m->vertex_count, T = m->triangle_count, nc = 3 * T, i;
    uint32_t *seamdeg = NULL, *voff = NULL, *vcorners = NULL, *vfill = NULL;
    uint32_t *orig = orig_io ? *orig_io : NULL;
    uint32_t *neworig = NULL;
    size_t nsplit = 0, split_done = 0;
    int rc = GEOMLIB_MESH_SUCCESS;

    seamdeg = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    voff = (uint32_t *)calloc(V + 1, sizeof(uint32_t));
    vcorners = (uint32_t *)malloc((nc ? nc : 1) * sizeof(uint32_t));
    vfill = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    if (!seamdeg || !voff || !vcorners || !vfill) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < ns; ++i) { ++seamdeg[seams[2 * i]]; ++seamdeg[seams[2 * i + 1]]; }
    for (i = 0; i < V; ++i) if (seamdeg[i] == 1) ++nsplit;
    for (i = 0; i < nc; ++i) ++voff[m->indices[i] + 1];
    for (i = 0; i < V; ++i) voff[i + 1] += voff[i];
    memcpy(vfill, voff, (V + 1) * sizeof(uint32_t));
    for (i = 0; i < nc; ++i) vcorners[vfill[m->indices[i]]++] = (uint32_t)i;
    if (orig && nsplit) {
        neworig = (uint32_t *)malloc((V + nsplit) * sizeof(uint32_t));
        if (!neworig) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        memcpy(neworig, orig, V * sizeof(uint32_t));
    }

    for (i = 0; i < V && split_done < nsplit; ++i) {
        uint32_t fan[64], order[64];
        size_t valence = voff[i + 1] - voff[i], n = 0, k;
        uint32_t start = UINT32_MAX, v2;
        if (seamdeg[i] != 1) continue;
        if (valence > 64) continue;
        for (k = 0; k < valence; ++k) fan[k] = vcorners[voff[i] + k];
        /* Start at a corner whose *incoming* edge is the seam half-edge, so
         * the outgoing edge starts the walk along the fan. */
        for (k = 0; k < valence && start == UINT32_MAX; ++k) {
            uint32_t c = fan[k], f = c / 3, j = c % 3;
            uint32_t prv = m->indices[3 * f + (j + 2) % 3];
            size_t t;
            for (t = 0; t < ns; ++t)
                if ((seams[2 * t] == i && seams[2 * t + 1] == prv) ||
                    (seams[2 * t] == prv && seams[2 * t + 1] == i)) { start = c; break; }
        }
        if (start == UINT32_MAX) continue;
        /* Walk the fan across non-seam edges. */
        {
            uint32_t cur = start;
            while (n < valence) {
                uint32_t f = cur / 3, j = cur % 3;
                uint32_t nxt = m->indices[3 * f + (j + 1) % 3];
                uint32_t prv = m->indices[3 * f + (j + 2) % 3];
                size_t t;
                int is_seam = 0;
                order[n++] = cur;
                for (t = 0; t < ns; ++t)
                    if ((seams[2 * t] == i && seams[2 * t + 1] == nxt) ||
                        (seams[2 * t] == nxt && seams[2 * t + 1] == i)) { is_seam = 1; break; }
                if (is_seam) break;
                /* Corner across edge (i, nxt): find directed edge (nxt, i). */
                {
                    uint32_t next = UINT32_MAX;
                    size_t f2;
                    for (f2 = 0; f2 < m->triangle_count; ++f2) {
                        int q;
                        int hit = 0;
                        for (q = 0; q < 3; ++q)
                            if (m->indices[3 * f2 + q] == nxt &&
                                m->indices[3 * f2 + (q + 1) % 3] == i) { hit = 1; break; }
                        if (hit) { next = (uint32_t)(3 * f2 + (q + 1) % 3); break; }
                    }
                    if (next == UINT32_MAX || next == cur) break;
                    cur = next;
                }
                (void)prv;
            }
        }
        if (n < 2) continue;
        v2 = (uint32_t)m->vertex_count;
        if (geomlib_trimesh_add_vertex(m, m->vertices[i], NULL, NULL) != 0) {
            rc = GEOMLIB_MESH_ERROR_MEMORY;
            goto done;
        }
        if (neworig) neworig[v2] = orig[i];
        for (k = n / 2; k < n; ++k) m->indices[order[k]] = v2;
        ++split_done;
    }
    if (orig_io) {
        free(*orig_io);
        *orig_io = neworig;
        neworig = NULL;
    }
done:
    free(neworig);
    free(seamdeg);
    free(voff);
    free(vcorners);
    free(vfill);
    return rc;
}

typedef struct fq_he_key {
    uint32_t a, b;
    uint32_t idx;
} fq_he_key;

typedef struct fq_bhe_key {
    uint32_t u, v;
    uint32_t a, b;
    uint32_t idx;
} fq_bhe_key;

static int fq_he_key_cmp(const void *pa, const void *pb)
{
    const fq_he_key *x = (const fq_he_key *)pa, *y = (const fq_he_key *)pb;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx ? 1 : 0);
}

static int fq_bhe_key_cmp(const void *pa, const void *pb)
{
    const fq_bhe_key *x = (const fq_bhe_key *)pa, *y = (const fq_bhe_key *)pb;
    if (x->u != y->u) return x->u < y->u ? -1 : 1;
    if (x->v != y->v) return x->v < y->v ? -1 : 1;
    return x->idx < y->idx ? -1 : (x->idx > y->idx ? 1 : 0);
}

int geomlib_fq_build_seam_pairs(const geomlib_trimesh *cut,
                               const uint32_t *orig_v,
                               const uint32_t *seam_edges,
                               size_t seam_count,
                               fq_seam_pair **out_pairs,
                               size_t *out_n)
{
    size_t F = cut->triangle_count, maxhe = 3 * F, i, m, np = 0;
    fq_he_key *all = NULL, *sorted = NULL;
    fq_bhe_key *bhe = NULL;
    uint8_t *used = NULL;
    size_t nhe = 0;
    fq_seam_pair *pairs = NULL;
    if (!cut || !orig_v || !seam_edges || !out_pairs || !out_n)
        return GEOMLIB_MESH_ERROR_INVALID;
    *out_pairs = NULL;
    *out_n = 0;
    all = (fq_he_key *)malloc((maxhe ? maxhe : 1) * sizeof(fq_he_key));
    sorted = (fq_he_key *)malloc((maxhe ? maxhe : 1) * sizeof(fq_he_key));
    bhe = (fq_bhe_key *)malloc((maxhe ? maxhe : 1) * sizeof(fq_bhe_key));
    used = (uint8_t *)calloc((maxhe ? maxhe : 1), 1);
    pairs = (fq_seam_pair *)malloc((seam_count ? seam_count : 1) * sizeof(fq_seam_pair));
    if (!all || !sorted || !bhe || !used || !pairs) {
        free(all); free(sorted); free(bhe); free(used); free(pairs);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < F; ++i) {
        uint32_t v0 = cut->indices[3 * i], v1 = cut->indices[3 * i + 1],
                 v2 = cut->indices[3 * i + 2];
        all[3 * i + 0].a = v0; all[3 * i + 0].b = v1; all[3 * i + 0].idx = (uint32_t)(3 * i + 0);
        all[3 * i + 1].a = v1; all[3 * i + 1].b = v2; all[3 * i + 1].idx = (uint32_t)(3 * i + 1);
        all[3 * i + 2].a = v2; all[3 * i + 2].b = v0; all[3 * i + 2].idx = (uint32_t)(3 * i + 2);
    }
    memcpy(sorted, all, maxhe * sizeof(fq_he_key));
    qsort(sorted, maxhe, sizeof(fq_he_key), fq_he_key_cmp);
    /* Boundary half-edges are those with no opposite directed half-edge. */
    for (i = 0; i < maxhe; ++i) {
        size_t lo = 0, hi = maxhe;
        int found = 0;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            uint32_t qa = all[i].b, qb = all[i].a;
            if (qa < sorted[mid].a || (qa == sorted[mid].a && qb < sorted[mid].b)) hi = mid;
            else if (qa > sorted[mid].a || (qa == sorted[mid].a && qb > sorted[mid].b)) lo = mid + 1;
            else { found = 1; break; }
        }
        if (!found) {
            uint32_t oa = orig_v[all[i].a], ob = orig_v[all[i].b];
            bhe[nhe].a = all[i].a;
            bhe[nhe].b = all[i].b;
            bhe[nhe].idx = all[i].idx;
            if (oa < ob) { bhe[nhe].u = oa; bhe[nhe].v = ob; }
            else { bhe[nhe].u = ob; bhe[nhe].v = oa; }
            ++nhe;
        }
    }
    qsort(bhe, nhe, sizeof(fq_bhe_key), fq_bhe_key_cmp);
    for (m = 0; m < seam_count; ++m) {
        uint32_t oa = seam_edges[2 * m], ob = seam_edges[2 * m + 1];
        uint32_t u = oa < ob ? oa : ob, v = oa < ob ? ob : oa;
        size_t lo = 0, hi = nhe, first, last, j, p1 = (size_t)-1, p2 = (size_t)-1;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            if (bhe[mid].u < u || (bhe[mid].u == u && bhe[mid].v < v)) lo = mid + 1;
            else hi = mid;
        }
        first = lo;
        for (j = first; j < nhe && bhe[j].u == u && bhe[j].v == v; ++j) {}
        last = j;
        if (last - first < 2) continue;
        /* Pick the boundary copy directed oa->ob as side 0, the other as side 1. */
        for (j = first; j < last; ++j) {
            uint32_t ha = bhe[j].a, hb = bhe[j].b;
            if (used[bhe[j].idx]) continue;
            if (orig_v[ha] == oa && orig_v[hb] == ob) p1 = j;
            else if (orig_v[ha] == ob && orig_v[hb] == oa) p2 = j;
        }
        if (p1 == (size_t)-1 || p2 == (size_t)-1) continue;
        if (bhe[p1].a == bhe[p2].a || bhe[p1].b == bhe[p2].b) continue;
        {
            uint32_t s0a = bhe[p1].a, s0b = bhe[p1].b;
            uint32_t s1a = bhe[p2].a, s1b = bhe[p2].b;
            uint32_t a1 = orig_v[s1a] == orig_v[s0a] ? s1a : s1b;
            uint32_t b1 = orig_v[s1a] == orig_v[s0a] ? s1b : s1a;
            pairs[np].a0 = s0a; pairs[np].b0 = s0b;
            pairs[np].a1 = a1; pairs[np].b1 = b1;
            pairs[np].orig_a = orig_v[s0a]; pairs[np].orig_b = orig_v[s0b];
            pairs[np].k = 0;
            used[bhe[p1].idx] = used[bhe[p2].idx] = 1;
            ++np;
        }
    }
    free(all); free(sorted); free(bhe); free(used);
    *out_pairs = pairs;
    *out_n = np;
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_fq_seam_k_topology(const geomlib_trimesh *work,
                              const int32_t *cones,
                              fq_seam_pair *pairs, size_t np)
{
    qm_edgeset es;
    long long chi;
    size_t need, i, m = 0;
    uint32_t nv = (uint32_t)work->vertex_count;
    int *deg = NULL;
    uint8_t *cand = NULL, *chosen = NULL;
    uint32_t *chosen_list = NULL;
    size_t nchosen = 0;
    int *target = NULL, *acc = NULL;
    size_t *offs = NULL;
    uint32_t *adj_e = NULL, *adj_w = NULL;
    size_t *cursor = NULL;
    uint8_t *vis = NULL;
    int *parent = NULL, *pedge = NULL;
    uint32_t *order = NULL, *queue = NULL;
    int rc = GEOMLIB_MESH_SUCCESS;

    if (!pairs || np == 0) return GEOMLIB_MESH_SUCCESS;
    memset(&es, 0, sizeof(es));
    if (geomlib_qm_build_edges(work, &es) != GEOMLIB_MESH_SUCCESS)
        return GEOMLIB_MESH_ERROR_MEMORY;
    chi = (long long)work->vertex_count - (long long)es.count +
          (long long)work->triangle_count;
    {
        size_t bnd = es.boundary_edges;
        geomlib_qm_edgeset_free(&es);
        if (chi == 0 || bnd != 0 || (chi < 0 && !cones)) {
            for (i = 0; i < np; ++i) pairs[i].k = 0;
            return GEOMLIB_MESH_SUCCESS;
        }
    }
    need = (size_t)(chi > 0 ? 4 * chi : -4 * chi);
    if (need == 0) {
        for (i = 0; i < np; ++i) pairs[i].k = 0;
        return GEOMLIB_MESH_SUCCESS;
    }
    deg = (int *)calloc(nv ? nv : 1, sizeof(int));
    if (!deg) return GEOMLIB_MESH_ERROR_MEMORY;
    for (i = 0; i < np; ++i) {
        uint32_t a = pairs[i].orig_a, b = pairs[i].orig_b;
        if (a >= nv || b >= nv) { rc = GEOMLIB_MESH_ERROR_INVALID; goto cleanup; }
        deg[a]++;
        deg[b]++;
    }
    {
        size_t nall = 0, ninternal = 0;
        for (i = 0; i < nv; ++i) {
            if (deg[i] > 0) ++nall;
            if (deg[i] > 1) ++ninternal;
        }
        cand = (uint8_t *)calloc(nv ? nv : 1, 1);
        if (!cand) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto cleanup; }
        if (chi > 0 && ninternal >= need) {
            for (i = 0; i < nv; ++i) if (deg[i] > 1) { cand[i] = 1; ++m; }
        } else {
            for (i = 0; i < nv; ++i) if (deg[i] > 0) { cand[i] = 1; ++m; }
        }
        if (m < need) {
            for (i = 0; i < np; ++i) pairs[i].k = 0;
            goto cleanup;
        }
    }
    chosen = (uint8_t *)calloc(nv ? nv : 1, 1);
    chosen_list = (uint32_t *)malloc(need * sizeof(uint32_t));
    if (!chosen || !chosen_list) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto cleanup; }
    {
        int used_cones = 0;
        if (chi < 0 && cones) {
            size_t ci;
            for (ci = 0; ci < nv && nchosen < need; ++ci) {
                int units = cones[ci];
                int rep;
                if (!units) continue;
                if (units < 0) units = -units;
                for (rep = 0; rep < units && nchosen < need; ++rep) {
                    int pick = -1;
                    if (cand[ci] && !chosen[ci]) pick = (int)ci;
                    else {
                        double bestd = DBL_MAX;
                        for (i = 0; i < nv; ++i) {
                            double dx, dy, dz, d;
                            if (!cand[i] || chosen[i]) continue;
                            dx = (double)work->vertices[i].x - (double)work->vertices[ci].x;
                            dy = (double)work->vertices[i].y - (double)work->vertices[ci].y;
                            dz = (double)work->vertices[i].z - (double)work->vertices[ci].z;
                            d = dx * dx + dy * dy + dz * dz;
                            if (d < bestd) { bestd = d; pick = (int)i; }
                        }
                    }
                    if (pick >= 0) {
                        chosen[pick] = 1;
                        chosen_list[nchosen++] = (uint32_t)pick;
                    }
                }
            }
            used_cones = (nchosen == need);
        }
        if (!used_cones) {
            int seed = -1;
            double bestx = -DBL_MAX;
            nchosen = 0;
            memset(chosen, 0, nv ? nv : 1);
            for (i = 0; i < nv; ++i) {
                if (!cand[i]) continue;
                if ((double)work->vertices[i].x > bestx) {
                    bestx = (double)work->vertices[i].x;
                    seed = (int)i;
                }
            }
            if (seed < 0) {
                for (i = 0; i < np; ++i) pairs[i].k = 0;
                goto cleanup;
            }
            chosen[seed] = 1;
            chosen_list[nchosen++] = (uint32_t)seed;
        }
    }
    while (nchosen < need) {
        int best = -1;
        double bestd = -1.0;
        for (i = 0; i < nv; ++i) {
            size_t ci;
            double mind = DBL_MAX;
            if (!cand[i] || chosen[i]) continue;
            for (ci = 0; ci < nchosen; ++ci) {
                const geomlib_vec3 *p = &work->vertices[i];
                const geomlib_vec3 *q = &work->vertices[chosen_list[ci]];
                double dx = (double)p->x - (double)q->x;
                double dy = (double)p->y - (double)q->y;
                double dz = (double)p->z - (double)q->z;
                double d = dx * dx + dy * dy + dz * dz;
                if (d < mind) mind = d;
            }
            if (mind > bestd) { bestd = mind; best = (int)i; }
        }
        if (best < 0) {
            for (i = 0; i < np; ++i) pairs[i].k = 0;
            goto cleanup;
        }
        chosen[best] = 1;
        chosen_list[nchosen++] = (uint32_t)best;
    }
    target = (int *)calloc(nv ? nv : 1, sizeof(int));
    acc = (int *)calloc(nv ? nv : 1, sizeof(int));
    offs = (size_t *)malloc((size_t)(nv + 1) * sizeof(size_t));
    adj_e = (uint32_t *)malloc((np ? 2 * np : 1) * sizeof(uint32_t));
    adj_w = (uint32_t *)malloc((np ? 2 * np : 1) * sizeof(uint32_t));
    cursor = (size_t *)malloc((nv ? nv : 1) * sizeof(size_t));
    vis = (uint8_t *)calloc(nv ? nv : 1, 1);
    parent = (int *)malloc((nv ? nv : 1) * sizeof(int));
    pedge = (int *)malloc((nv ? nv : 1) * sizeof(int));
    order = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    queue = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    if (!target || !acc || !offs || !adj_e || !adj_w || !cursor || !vis ||
        !parent || !pedge || !order || !queue) {
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        goto cleanup;
    }
    for (i = 0; i < nchosen; ++i) target[chosen_list[i]] = 1;
    offs[0] = 0;
    for (i = 0; i < nv; ++i) { offs[i + 1] = offs[i] + (size_t)deg[i]; cursor[i] = offs[i]; }
    for (i = 0; i < np; ++i) {
        uint32_t a = pairs[i].orig_a, b = pairs[i].orig_b;
        size_t pa = cursor[a]++;
        size_t pb = cursor[b]++;
        adj_e[pa] = (uint32_t)i; adj_w[pa] = b;
        adj_e[pb] = (uint32_t)i; adj_w[pb] = a;
    }
    {
        size_t norder = 0;
        for (i = 0; i < nv; ++i) {
            size_t qh = 0, qt = 0;
            int sumdelta = 0;
            if (deg[i] == 0 || vis[i]) continue;
            vis[i] = 1; parent[i] = -1; pedge[i] = -1;
            queue[qt++] = (uint32_t)i;
            while (qh < qt) {
                uint32_t u = queue[qh++];
                size_t e;
                order[norder++] = u;
                sumdelta += target[u];
                for (e = offs[u]; e < offs[u + 1]; ++e) {
                    uint32_t w = adj_w[e];
                    if (vis[w]) continue;
                    vis[w] = 1;
                    parent[w] = (int)u;
                    pedge[w] = (int)adj_e[e];
                    queue[qt++] = w;
                }
            }
            if ((sumdelta & 3) != 0) {
                for (m = 0; m < np; ++m) pairs[m].k = 0;
                goto cleanup;
            }
        }
        for (i = 0; i < np; ++i) pairs[i].k = 0;
        for (i = norder; i > 0; --i) {
            uint32_t v = order[i - 1];
            int e = pedge[v];
            int sign_v, rem, kv;
            int p;
            if (e < 0) continue;
            sign_v = ((int)pairs[e].orig_b == (int)v) ? -1 : 1;
            rem = ((target[v] - acc[v]) % 4 + 4) % 4;
            kv = sign_v > 0 ? rem : ((4 - rem) & 3);
            pairs[e].k = (int32_t)kv;
            acc[v] = ((acc[v] + sign_v * kv) % 4 + 4) % 4;
            p = parent[v];
            if (p >= 0) acc[p] = ((acc[p] - sign_v * kv) % 4 + 4) % 4;
        }
    }
    if (getenv("FQ_DEBUG")) {
        size_t nz = 0;
        for (i = 0; i < np; ++i) if ((((pairs[i].k % 4) + 4) % 4) != 0) ++nz;
        fprintf(stderr, "fq: seam topology chi=%lld need=%zu chosen=%zu nonzero_k=%zu\n",
                chi, need, nchosen, nz);
    }
cleanup:
    free(deg); free(cand); free(chosen); free(chosen_list);
    free(target); free(acc); free(offs); free(adj_e); free(adj_w);
    free(cursor); free(vis); free(parent); free(pedge); free(order); free(queue);
    return rc;
}
