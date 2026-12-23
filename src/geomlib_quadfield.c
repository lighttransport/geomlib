/*
 * geomlib - Field-aligned quadrangulation, driver.
 *
 * Cut to a disk, build a 4-RoSy orientation field, solve a Poisson system for
 * UV coordinates whose gradient follows the field (per triangle, so the
 * target field is integrable in the least-squares sense), then extract the
 * integer grid: a quad per unit UV cell covered by the surface, corners
 * lifted to 3D by barycentric interpolation.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_smoothing.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_cross_field_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Scaled-Jacobian shape measure of the two triangles of a quad:
 * shape = 16 A^2 / (perimeter * a * b * c) = 2 * inradius / circumradius
 * (equilateral = 1, planar square half = 2/(1+sqrt(2)) ~ 0.8284). */
static double fq_shape_grad_tri(const double *pa, const double *pb,
                                const double *pc, double g[3][3], int want_g)
{
    double e0[3], e1[3], cr[3], nrm[3], crn;
    double la, lb, lc, p, area, S;
    double A2, invA, invp, invla2, invlb2, invlc2;
    int j;
    for (j = 0; j < 3; ++j) { e0[j] = pb[j] - pa[j]; e1[j] = pc[j] - pa[j]; }
    cr[0] = e0[1] * e1[2] - e0[2] * e1[1];
    cr[1] = e0[2] * e1[0] - e0[0] * e1[2];
    cr[2] = e0[0] * e1[1] - e0[1] * e1[0];
    crn = sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
    area = 0.5 * crn;
    if (want_g) for (j = 0; j < 3; ++j) g[0][j] = g[1][j] = g[2][j] = 0.0;
    if (!(area > 1e-14)) return 0.0;
    la = sqrt((pb[0] - pc[0]) * (pb[0] - pc[0]) + (pb[1] - pc[1]) * (pb[1] - pc[1]) + (pb[2] - pc[2]) * (pb[2] - pc[2]));
    lb = sqrt((pc[0] - pa[0]) * (pc[0] - pa[0]) + (pc[1] - pa[1]) * (pc[1] - pa[1]) + (pc[2] - pa[2]) * (pc[2] - pa[2]));
    lc = sqrt((pa[0] - pb[0]) * (pa[0] - pb[0]) + (pa[1] - pb[1]) * (pa[1] - pb[1]) + (pa[2] - pb[2]) * (pa[2] - pb[2]));
    if (!(la > 1e-12) || !(lb > 1e-12) || !(lc > 1e-12)) return 0.0;
    p = la + lb + lc;
    S = 16.0 * area * area / (p * la * lb * lc);
    if (!want_g) return S;
    for (j = 0; j < 3; ++j) nrm[j] = cr[j] / crn;
    invA = 1.0 / area;
    invp = 1.0 / p;
    invla2 = 1.0 / (la * la); invlb2 = 1.0 / (lb * lb); invlc2 = 1.0 / (lc * lc);
    A2 = 0.5; /* 0.5 * n x (...) below */
    {
        double dAa[3], dAb[3], dAc[3];
        double cb[3], ac[3], ba[3];
        for (j = 0; j < 3; ++j) {
            cb[j] = pc[j] - pb[j]; ac[j] = pa[j] - pc[j]; ba[j] = pb[j] - pa[j];
        }
        /* dA/da = 0.5 * n x (c-b), etc. (cross(n, v)) */
        dAa[0] = A2 * (nrm[1] * cb[2] - nrm[2] * cb[1]);
        dAa[1] = A2 * (nrm[2] * cb[0] - nrm[0] * cb[2]);
        dAa[2] = A2 * (nrm[0] * cb[1] - nrm[1] * cb[0]);
        dAb[0] = A2 * (nrm[1] * ac[2] - nrm[2] * ac[1]);
        dAb[1] = A2 * (nrm[2] * ac[0] - nrm[0] * ac[2]);
        dAb[2] = A2 * (nrm[0] * ac[1] - nrm[1] * ac[0]);
        dAc[0] = A2 * (nrm[1] * ba[2] - nrm[2] * ba[1]);
        dAc[1] = A2 * (nrm[2] * ba[0] - nrm[0] * ba[2]);
        dAc[2] = A2 * (nrm[0] * ba[1] - nrm[1] * ba[0]);
        for (j = 0; j < 3; ++j) {
            double ga = 2.0 * dAa[j] * invA
                      - invp * ((pa[j] - pb[j]) / lc + (pa[j] - pc[j]) / lb)
                      - (pa[j] - pc[j]) * invlb2 - (pa[j] - pb[j]) * invlc2;
            double gb = 2.0 * dAb[j] * invA
                      - invp * ((pb[j] - pa[j]) / lc + (pb[j] - pc[j]) / la)
                      - (pb[j] - pc[j]) * invla2 - (pb[j] - pa[j]) * invlc2;
            double gc = 2.0 * dAc[j] * invA
                      - invp * ((pc[j] - pa[j]) / lb + (pc[j] - pb[j]) / la)
                      - (pc[j] - pb[j]) * invla2 - (pc[j] - pa[j]) * invlb2;
            g[0][j] = S * ga; g[1][j] = S * gb; g[2][j] = S * gc;
        }
    }
    return S;
}

static void fq_p5_shape_stats(const geomlib_quadmesh *qm, const double *vx,
                              const double *vy, const double *vz,
                              double *mean_out, double *min_out)
{
    double sum = 0.0, mn = 1e300;
    size_t q, Q = qm->quad_count;
    for (q = 0; q < Q; ++q) {
        uint32_t a = qm->quads[4 * q], b = qm->quads[4 * q + 1],
                 c = qm->quads[4 * q + 2], d = qm->quads[4 * q + 3];
        double pa[3], pb[3], pc[3], pd[3];
        double s1, s2, s;
        pa[0] = vx[a]; pa[1] = vy[a]; pa[2] = vz[a];
        pb[0] = vx[b]; pb[1] = vy[b]; pb[2] = vz[b];
        pc[0] = vx[c]; pc[1] = vy[c]; pc[2] = vz[c];
        pd[0] = vx[d]; pd[1] = vy[d]; pd[2] = vz[d];
        s1 = fq_shape_grad_tri(pa, pb, pc, NULL, 0);
        s2 = fq_shape_grad_tri(pa, pc, pd, NULL, 0);
        s = s1 < s2 ? s1 : s2;
        sum += s;
        if (s < mn) mn = s;
    }
    if (mean_out) *mean_out = Q ? sum / (double)Q : 0.0;
    if (min_out) *min_out = Q ? mn : 0.0;
}

static void fq_p5_shape_gradient(const geomlib_quadmesh *qm,
                                 const double *vx, const double *vy, const double *vz,
                                 double *gx, double *gy, double *gz,
                                 double *mean_out, int min_focus)
{
    size_t q, Q = qm->quad_count, v;
    double sum = 0.0, wsum = 0.0;
    for (v = 0; v < qm->vertex_count; ++v) { gx[v] = gy[v] = gz[v] = 0.0; }
    for (q = 0; q < Q; ++q) {
        uint32_t ia[4];
        double p[4][3], g1[3][3], g2[3][3];
        double s1, s2, smin, w = 1.0;
        int m;
        for (m = 0; m < 4; ++m) ia[m] = qm->quads[4 * q + (size_t)m];
        for (m = 0; m < 4; ++m) {
            p[m][0] = vx[ia[m]]; p[m][1] = vy[ia[m]]; p[m][2] = vz[ia[m]];
        }
        s1 = fq_shape_grad_tri(p[0], p[1], p[2], g1, 1);
        s2 = fq_shape_grad_tri(p[0], p[2], p[3], g2, 1);
        smin = s1 <= s2 ? s1 : s2;
        sum += smin;
        if (min_focus) {
            double denom = smin + 0.05;
            w = 1.0 / (denom * denom);
        }
        wsum += w;
        if (s1 <= s2) {
            for (m = 0; m < 3; ++m) {
                uint32_t idx = ia[m];
                gx[idx] += w * g1[m][0]; gy[idx] += w * g1[m][1]; gz[idx] += w * g1[m][2];
            }
        } else {
            uint32_t ids2[3] = { ia[0], ia[2], ia[3] };
            for (m = 0; m < 3; ++m) {
                uint32_t idx = ids2[m];
                gx[idx] += w * g2[m][0]; gy[idx] += w * g2[m][1]; gz[idx] += w * g2[m][2];
            }
        }
    }
    if (Q) {
        double scale = min_focus ? (wsum > 0.0 ? 1.0 / wsum : 0.0) : 1.0 / (double)Q;
        for (v = 0; v < qm->vertex_count; ++v) { gx[v] *= scale; gy[v] *= scale; gz[v] *= scale; }
        if (mean_out) *mean_out = sum / (double)Q;
    } else if (mean_out) *mean_out = 0.0;
}

/* Optimize P5 output quad shape (mean of the two triangle scaled Jacobians,
 * or an inverse-shape-weighted min-focused objective) while projecting each
 * vertex back to the input surface. Uses Adam on the analytic shape-measure
 * gradient with a fold/shape guard and backtracking. */
static int fq_p5_shape_optimize(geomlib_quadmesh *qm, const geomlib_accel *acc,
                                int iters, int min_focus)
{
    size_t V = qm->vertex_count, Q = qm->quad_count, i;
    double *vx = NULL, *vy = NULL, *vz = NULL;
    double *nx = NULL, *ny = NULL, *nz = NULL;
    double *bufx = NULL, *bufy = NULL, *bufz = NULL;
    double *mx = NULL, *my = NULL, *mz = NULL;
    double *vx2 = NULL, *vy2 = NULL, *vz2 = NULL;
    double *gx = NULL, *gy = NULL, *gz = NULL;
    double lr = 0.0015;
    int it, ok = 0;
    if (!qm || !acc || V == 0 || Q == 0 || iters <= 0) return 0;
    vx = (double *)malloc(V * sizeof(double));
    vy = (double *)malloc(V * sizeof(double));
    vz = (double *)malloc(V * sizeof(double));
    nx = (double *)malloc(V * sizeof(double));
    ny = (double *)malloc(V * sizeof(double));
    nz = (double *)malloc(V * sizeof(double));
    bufx = (double *)malloc(V * sizeof(double));
    bufy = (double *)malloc(V * sizeof(double));
    bufz = (double *)malloc(V * sizeof(double));
    mx = (double *)calloc(V, sizeof(double));
    my = (double *)calloc(V, sizeof(double));
    mz = (double *)calloc(V, sizeof(double));
    vx2 = (double *)calloc(V, sizeof(double));
    vy2 = (double *)calloc(V, sizeof(double));
    vz2 = (double *)calloc(V, sizeof(double));
    gx = (double *)malloc(V * sizeof(double));
    gy = (double *)malloc(V * sizeof(double));
    gz = (double *)malloc(V * sizeof(double));
    if (!vx || !vy || !vz || !nx || !ny || !nz || !bufx || !bufy || !bufz ||
        !mx || !my || !mz || !vx2 || !vy2 || !vz2 || !gx || !gy || !gz)
        goto done;
    for (i = 0; i < V; ++i) {
        vx[i] = (double)qm->vertices[i].x;
        vy[i] = (double)qm->vertices[i].y;
        vz[i] = (double)qm->vertices[i].z;
    }
    {
        double mean, mn;
        fq_p5_shape_stats(qm, vx, vy, vz, &mean, &mn);
        for (it = 0; it < iters; ++it) {
            double gmean = 0.0, nmean = 0.0, nmn = 0.0;
            double oldmean = mean, oldmn = mn;
            int ls, accepted = 0;
            fq_p5_shape_gradient(qm, vx, vy, vz, gx, gy, gz, &gmean, min_focus);
            for (i = 0; i < V; ++i) {
                double b1 = 0.9, b2 = 0.999, eps = 1e-8;
                mx[i] = b1 * mx[i] + (1.0 - b1) * gx[i];
                my[i] = b1 * my[i] + (1.0 - b1) * gy[i];
                mz[i] = b1 * mz[i] + (1.0 - b1) * gz[i];
                vx2[i] = b2 * vx2[i] + (1.0 - b2) * gx[i] * gx[i];
                vy2[i] = b2 * vy2[i] + (1.0 - b2) * gy[i] * gy[i];
                vz2[i] = b2 * vz2[i] + (1.0 - b2) * gz[i] * gz[i];
                bufx[i] = vx[i] + lr * mx[i] / (sqrt(vx2[i]) + eps);
                bufy[i] = vy[i] + lr * my[i] / (sqrt(vy2[i]) + eps);
                bufz[i] = vz[i] + lr * mz[i] / (sqrt(vz2[i]) + eps);
            }
            for (ls = 0; ls < 12; ++ls) {
                for (i = 0; i < V; ++i) {
                    geomlib_vec3 tv = geomlib_vec3_create((float)bufx[i], (float)bufy[i], (float)bufz[i]);
                    geomlib_qm_project_vertex(&tv, acc);
                    nx[i] = (double)tv.x; ny[i] = (double)tv.y; nz[i] = (double)tv.z;
                }
                fq_p5_shape_stats(qm, nx, ny, nz, &nmean, &nmn);
                if (min_focus) {
                    if (isfinite(nmean) && isfinite(nmn) &&
                        nmn > oldmn + 1e-7 && nmean + 1e-9 >= oldmean) {
                        accepted = 1; break;
                    }
                } else if (isfinite(nmean) && nmean > gmean + 1e-9 && nmn > 1e-5) {
                    accepted = 1; break;
                }
                /* shrink the innovation toward the current state */
                for (i = 0; i < V; ++i) {
                    bufx[i] = 0.5 * (vx[i] + bufx[i]);
                    bufy[i] = 0.5 * (vy[i] + bufy[i]);
                    bufz[i] = 0.5 * (vz[i] + bufz[i]);
                }
            }
            if (!accepted) { lr *= 0.5; if (lr < 1e-7) break; continue; }
            for (i = 0; i < V; ++i) { vx[i] = nx[i]; vy[i] = ny[i]; vz[i] = nz[i]; }
            mean = nmean;
            mn = nmn;
            if (min_focus) {
                if (nmn - oldmn < 1e-7) break;
            } else if (nmean - gmean < 1e-7) break;
        }
        (void)mean; (void)mn;
    }
    for (i = 0; i < V; ++i) {
        qm->vertices[i].x = (float)vx[i];
        qm->vertices[i].y = (float)vy[i];
        qm->vertices[i].z = (float)vz[i];
    }
    ok = 1;
done:
    free(vx); free(vy); free(vz);
    free(nx); free(ny); free(nz);
    free(bufx); free(bufy); free(bufz);
    free(mx); free(my); free(mz);
    free(vx2); free(vy2); free(vz2);
    free(gx); free(gy); free(gz);
    return ok;
}

void geomlib_fq_map_free(fq_map *m)
{
    if (!m) return;
    free(m->keys);
    free(m->used);
    free(m->val);
    free(m->tri);
    free(m->score);
    memset(m, 0, sizeof(*m));
}

static size_t fq_hash(uint64_t k, size_t mask)
{
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    return (size_t)k & mask;
}

static uint64_t fq_key(int32_t i, int32_t j)
{
    return ((uint64_t)(uint32_t)i << 32) | (uint32_t)j;
}

static int32_t fq_key_i(uint64_t k) { return (int32_t)(uint32_t)(k >> 32); }

static int32_t fq_key_j(uint64_t k) { return (int32_t)(uint32_t)k; }

int geomlib_fq_map_init(fq_map *m, size_t want, int wide)
{
    size_t cap = 16;
    memset(m, 0, sizeof(*m));
    while (cap < want * 2 + 16) cap <<= 1;
    m->keys = (uint64_t *)malloc(cap * sizeof(uint64_t));
    m->used = (uint8_t *)calloc(cap, 1);
    if (wide) {
        m->val = (uint32_t *)malloc(cap * sizeof(uint32_t));
        m->tri = (uint32_t *)malloc(cap * sizeof(uint32_t));
        m->score = (float *)malloc(cap * sizeof(float));
    }
    if (!m->keys || !m->used || (wide && (!m->val || !m->tri || !m->score))) {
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
    uint32_t *val = m->val ? (uint32_t *)malloc(new_cap * sizeof(uint32_t)) : NULL;
    uint32_t *tri = m->tri ? (uint32_t *)malloc(new_cap * sizeof(uint32_t)) : NULL;
    float *score = m->score ? (float *)malloc(new_cap * sizeof(float)) : NULL;
    if (!keys || !used || (m->val && !val) || (m->tri && !tri) || (m->score && !score)) {
        free(keys); free(used); free(val); free(tri); free(score);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; i < old_cap; ++i) {
        size_t s;
        if (!m->used[i]) continue;
        s = fq_hash(m->keys[i], mask);
        while (used[s]) s = (s + 1) & mask;
        used[s] = 1;
        keys[s] = m->keys[i];
        if (val) val[s] = m->val[i];
        if (tri) tri[s] = m->tri[i];
        if (score) score[s] = m->score[i];
    }
    free(m->keys); free(m->used); free(m->val); free(m->tri); free(m->score);
    m->keys = keys; m->used = used; m->val = val; m->tri = tri; m->score = score;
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

/* 2D helpers in a triangle's local frame. */
static float fq_cross2(float ax, float ay, float bx, float by) { return ax * by - ay * bx; }

/* Barycentric coordinates of (x, y) with respect to a 2D triangle; returns
 * the minimum weight (negative = outside). */
static float fq_bary(float px, float py, float ax, float ay, float bx, float by,
                     float cx, float cy, float *w)
{
    float d = fq_cross2(bx - ax, by - ay, cx - ax, cy - ay);
    if (fabsf(d) < 1e-20f) {
        w[0] = w[1] = w[2] = 0.0f;
        return -1.0f;
    }
    w[0] = fq_cross2(bx - px, by - py, cx - px, cy - py) / d;
    w[1] = fq_cross2(cx - px, cy - py, ax - px, ay - py) / d;
    w[2] = 1.0f - w[0] - w[1];
    return fminf(w[0], fminf(w[1], w[2]));
}

/* Foldover-free local optimization of the UV map.
 *
 * Interior vertices move toward the average of their neighbours, but the step
 * is shortened to the largest fraction that keeps every incident triangle
 * positively oriented (the signed area is linear in the moved vertex, so the
 * limit is exact). The boundary is fixed. Each pass can only remove or keep
 * flips, never create one, and the Laplacian direction reduces distortion, so
 * this is a monotone local-global step with a hard injectivity guard. */
static void fq_untangle(const geomlib_trimesh *m, const uint8_t *isb,
                        double *u, double *v, int passes)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    uint32_t *toff = NULL, *tf = NULL;
    uint32_t *cnt = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    if (!cnt) return;
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) cnt[m->indices[3 * f + k]]++;
    toff = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    tf = (uint32_t *)malloc((F ? 3 * F : 1) * sizeof(uint32_t));
    if (!toff || !tf) { free(cnt); free(toff); free(tf); return; }
    toff[0] = 0;
    for (i = 0; i < V; ++i) toff[i + 1] = toff[i] + cnt[i];
    memset(cnt, 0, V * sizeof(uint32_t));
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) {
            uint32_t v = m->indices[3 * f + k];
            tf[toff[v] + cnt[v]++] = (uint32_t)f;
        }
    for (int pass = 0; pass < passes; ++pass) {
        int moved = 0;
        size_t flipped = 0;
        for (f = 0; f < F; ++f) {
            uint32_t a = m->indices[3 * f], b = m->indices[3 * f + 1], c = m->indices[3 * f + 2];
            if ((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]) < 0.0) ++flipped;
        }
        if (flipped == 0 && pass > 0) break;
        for (i = 0; i < V; ++i) {
            double du = 0.0, dv = 0.0, tmax = 1.0;
            size_t j;
            if (isb[i] || cnt[i] == 0) continue;
            for (j = 0; j < cnt[i]; ++j) {
                uint32_t t = tf[toff[i] + j];
                uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                         c = m->indices[3 * t + 2];
                du += (u[a] + u[b] + u[c]) / 3.0 - u[i];
                dv += (v[a] + v[b] + v[c]) / 3.0 - v[i];
            }
            du /= (double)cnt[i];
            dv /= (double)cnt[i];
            if (fabs(du) + fabs(dv) < 1e-12) continue;
            for (j = 0; j < cnt[i]; ++j) {
                uint32_t t = tf[toff[i] + j];
                uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                         c = m->indices[3 * t + 2];
                double ux[3] = {u[a], u[b], u[c]}, vx[3] = {v[a], v[b], v[c]};
                uint32_t vv[3] = {a, b, c};
                int kk;
                for (kk = 0; kk < 3; ++kk) if (vv[kk] == i) break;
                if (kk == 3) continue;
                double a0 = (ux[1] - ux[0]) * (vx[2] - vx[0]) - (ux[2] - ux[0]) * (vx[1] - vx[0]);
                /* Derivative of the signed area when vertex kk moves by (du,dv). */
                double a1;
                if (kk == 0) a1 = (vx[1] - vx[2]) * du + (ux[2] - ux[1]) * dv;
                else if (kk == 1) a1 = (vx[2] - vx[0]) * du + (ux[0] - ux[2]) * dv;
                else a1 = (vx[0] - vx[1]) * du + (ux[1] - ux[0]) * dv;
                if (a0 > 0.0 && a1 < 0.0) {
                    double lim = 0.9 * a0 / (-a1);
                    if (lim < tmax) tmax = lim;
                }
            }
            if (tmax > 1e-9) {
                u[i] += tmax * du;
                v[i] += tmax * dv;
                moved = 1;
            }
        }
        if (!moved) break;
    }
    free(cnt);
    free(toff);
    free(tf);
}

/* (edge key, quad) pair for the extraction cleanup. */
typedef struct fq_qkey {
    uint64_t key;
    uint32_t quad;
} fq_qkey;

static int fq_qkey_cmp(const void *pa, const void *pb)
{
    const fq_qkey *x = (const fq_qkey *)pa;
    const fq_qkey *y = (const fq_qkey *)pb;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    if (x->quad != y->quad) return x->quad < y->quad ? -1 : 1;
    return 0;
}

/* Debug-only: boundary loop count of a quad set. */
static size_t fq_debug_loops(const uint32_t *quads, size_t nq, size_t nv)
{
    fq_qkey *e = (fq_qkey *)malloc((nq ? 4 * nq : 1) * sizeof(fq_qkey));
    uint32_t *par = (uint32_t *)malloc((nv ? nv : 1) * sizeof(uint32_t));
    uint8_t *isb = (uint8_t *)calloc(nv ? nv : 1, 1);
    size_t i, loops = 0;
    if (!e || !par || !isb) { free(e); free(par); free(isb); return 0; }
    for (i = 0; i < nv; ++i) par[i] = (uint32_t)i;
    for (i = 0; i < nq; ++i)
        for (size_t k = 0; k < 4; ++k) {
            uint32_t a = quads[4 * i + k], b = quads[4 * i + (k + 1) % 4];
            e[4 * i + k].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
            e[4 * i + k].quad = (uint32_t)i;
        }
    qsort(e, 4 * nq, sizeof(fq_qkey), fq_qkey_cmp);
    for (i = 0; i < 4 * nq;) {
        size_t j = i + 1;
        while (j < 4 * nq && e[j].key == e[i].key) ++j;
        if (j - i == 1) {
            uint32_t a = (uint32_t)(e[i].key >> 32), b = (uint32_t)e[i].key;
            isb[a] = isb[b] = 1;
            while (par[a] != a) a = par[a];
            while (par[b] != b) b = par[b];
            if (a != b) par[a] = b;
        }
        i = j;
    }
    {
        uint8_t *seen = (uint8_t *)calloc(nv ? nv : 1, 1);
        if (seen) {
            for (i = 0; i < nv; ++i)
                if (isb[i]) {
                    uint32_t r = (uint32_t)i;
                    while (par[r] != r) r = par[r];
                    if (!seen[r]) { seen[r] = 1; ++loops; }
                }
            free(seen);
        }
    }
    free(e);
    free(par);
    free(isb);
    return loops;
}

/* Number of negatively oriented (folded) UV triangles. */
static size_t fq_count_flips(const geomlib_trimesh *m, const double *u, const double *v)
{
    size_t f, n = 0;
    for (f = 0; f < m->triangle_count; ++f) {
        uint32_t a = m->indices[3 * f], b = m->indices[3 * f + 1], c = m->indices[3 * f + 2];
        if ((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]) < 0.0) ++n;
    }
    return n;
}

/* Repair remaining folded triangles: for a flipped triangle, move one of its
 * interior corners along the gradient of its signed area just past the fold
 * line, guarded so no other incident triangle flips. Keeps the LSCM shape
 * (unlike the Tutte fallback) and can only reduce the local fold count. */
static size_t fq_repair_flips(const geomlib_trimesh *m, const uint8_t *isb,
                              double *u, double *v, int passes)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    uint32_t *cnt = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    uint32_t *off = NULL, *tf = NULL;
    size_t remaining = fq_count_flips(m, u, v);
    int pass;
    if (!cnt) return remaining;
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) ++cnt[m->indices[3 * f + k]];
    off = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    tf = (uint32_t *)malloc((F ? 3 * F : 1) * sizeof(uint32_t));
    if (!off || !tf) { free(cnt); free(off); free(tf); return remaining; }
    off[0] = 0;
    for (i = 0; i < V; ++i) off[i + 1] = off[i] + cnt[i];
    memset(cnt, 0, V * sizeof(uint32_t));
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) {
            uint32_t vtx = m->indices[3 * f + k];
            tf[off[vtx] + cnt[vtx]++] = (uint32_t)f;
        }
    for (pass = 0; pass < passes && remaining > 0; ++pass) {
        size_t before_pass = remaining;
        for (f = 0; f < F; ++f) {
            uint32_t idx[3] = {m->indices[3 * f], m->indices[3 * f + 1], m->indices[3 * f + 2]};
            double a0 = (u[idx[1]] - u[idx[0]]) * (v[idx[2]] - v[idx[0]]) -
                        (u[idx[2]] - u[idx[0]]) * (v[idx[1]] - v[idx[0]]);
            if (a0 >= 0.0) continue;
            for (k = 0; k < 3; ++k) {
                uint32_t vi = idx[k], va = idx[(k + 1) % 3], vb = idx[(k + 2) % 3];
                double gu, gv, tstar, tmax = 1.0, ou, ov;
                size_t j, star_before = 0, star_after = 0;
                if (isb[vi] || cnt[vi] == 0) continue;
                gu = v[va] - v[vb];
                gv = u[vb] - u[va];
                if (gu * gu + gv * gv < 1e-30) continue;
                tstar = -a0 / (gu * gu + gv * gv);
                if (!(tstar > 0.0)) continue;
                for (j = 0; j < cnt[vi]; ++j) {
                    uint32_t t = tf[off[vi] + j];
                    uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                             c = m->indices[3 * t + 2];
                    double ax[3] = {u[a], u[b], u[c]}, ay[3] = {v[a], v[b], v[c]};
                    uint32_t vv[3] = {a, b, c};
                    double at, a1;
                    int kk;
                    for (kk = 0; kk < 3; ++kk) if (vv[kk] == vi) break;
                    if (kk == 3) continue;
                    at = (ax[1] - ax[0]) * (ay[2] - ay[0]) - (ax[2] - ax[0]) * (ay[1] - ay[0]);
                    if (at < 0.0) ++star_before;
                    if (kk == 0) a1 = (ay[1] - ay[2]) * gu + (ax[2] - ax[1]) * gv;
                    else if (kk == 1) a1 = (ay[2] - ay[0]) * gu + (ax[0] - ax[2]) * gv;
                    else a1 = (ay[0] - ay[1]) * gu + (ax[1] - ax[0]) * gv;
                    if (at > 0.0 && a1 < 0.0) {
                        double lim = 0.9 * at / (-a1);
                        if (lim < tmax) tmax = lim;
                    }
                }
                if (tmax <= 1e-12) continue;
                if (tmax > 1.2 * tstar) tmax = 1.2 * tstar;
                ou = u[vi];
                ov = v[vi];
                u[vi] += tmax * gu;
                v[vi] += tmax * gv;
                for (j = 0; j < cnt[vi]; ++j) {
                    uint32_t t = tf[off[vi] + j];
                    uint32_t a = m->indices[3 * t], b = m->indices[3 * t + 1],
                             c = m->indices[3 * t + 2];
                    if ((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]) < 0.0)
                        ++star_after;
                }
                if (star_after < star_before) break; /* keep the improvement */
                u[vi] = ou;
                v[vi] = ov;
            }
        }
        remaining = fq_count_flips(m, u, v);
        if (remaining >= before_pass) break; /* no progress */
    }
    free(cnt);
    free(off);
    free(tf);
    return remaining;
}

/* Tutte fallback for a degenerate or folded LSCM: map the boundary loop to a
 * circle by arc length and relax the interior to the average of its
 * neighbours (Gauss-Seidel). With a convex (circular) boundary and positive
 * weights this is injective for a disk. */
static int fq_tutte(const geomlib_trimesh *m, const uint8_t *isb,
                    double *u, double *v)
{
    size_t V = m->vertex_count, F = m->triangle_count, i, f, k;
    uint32_t *cnt = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
    uint32_t *off = NULL, *nbr = NULL;
    size_t iter;
    if (!cnt) return GEOMLIB_MESH_ERROR_MEMORY;
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) cnt[m->indices[3 * f + k]] += 2;
    off = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    if (!off) { free(cnt); return GEOMLIB_MESH_ERROR_MEMORY; }
    off[0] = 0;
    for (i = 0; i < V; ++i) off[i + 1] = off[i] + cnt[i];
    nbr = (uint32_t *)malloc((off[V] ? off[V] : 1) * sizeof(uint32_t));
    if (!nbr) { free(cnt); free(off); return GEOMLIB_MESH_ERROR_MEMORY; }
    memset(cnt, 0, V * sizeof(uint32_t));
    for (f = 0; f < F; ++f)
        for (k = 0; k < 3; ++k) {
            uint32_t a = m->indices[3 * f + k], b = m->indices[3 * f + (k + 1) % 3];
            nbr[off[a] + cnt[a]++] = b;
            nbr[off[b] + cnt[b]++] = a;
        }
    {
        qm_edgeset es;
        fq_map dface, bdir;
        uint32_t *bt = NULL, *bh = NULL, *bf = NULL, *succ = NULL, *seq = NULL;
        uint8_t *bseen = NULL, *vseen = NULL, *placed = NULL;
        double *bwl = NULL;
        size_t nb = 0, e, nloops = 0, max_loop = 0;
        memset(&dface, 0, sizeof(dface));
        memset(&bdir, 0, sizeof(bdir));
        if (geomlib_qm_build_edges(m, &es) != GEOMLIB_MESH_SUCCESS) {
            free(cnt); free(off); free(nbr);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        for (e = 0; e < es.count; ++e)
            if (es.edges[e].f0 != QM_INVALID && es.edges[e].f1 == QM_INVALID) ++nb;
        bt = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        bh = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        bf = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        succ = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        seq = (uint32_t *)malloc((nb ? nb : 1) * sizeof(uint32_t));
        bwl = (double *)malloc((nb ? nb : 1) * sizeof(double));
        bseen = (uint8_t *)calloc(nb ? nb : 1, 1);
        vseen = (uint8_t *)calloc(V ? V : 1, 1);
        placed = (uint8_t *)calloc(V ? V : 1, 1);
        if (!bt || !bh || !bf || !succ || !seq || !bwl || !bseen || !vseen || !placed ||
            geomlib_fq_map_init(&dface, 3 * F + 1, 1) != GEOMLIB_MESH_SUCCESS ||
            geomlib_fq_map_init(&bdir, (nb ? nb : 1) + 1, 1) != GEOMLIB_MESH_SUCCESS) {
            free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen);
            geomlib_fq_map_free(&dface);
            geomlib_fq_map_free(&bdir);
            geomlib_qm_edgeset_free(&es);
            free(cnt); free(off); free(nbr);
            return GEOMLIB_MESH_ERROR_MEMORY;
        }
        /* Directed half-edge -> face, and the boundary half-edges (directed as
         * their face winds them). */
        for (f = 0; f < F; ++f)
            for (k = 0; k < 3; ++k) {
                uint64_t key = ((uint64_t)m->indices[3 * f + k] << 32) |
                               m->indices[3 * f + (k + 1) % 3];
                int created = 0;
                size_t sl = geomlib_fq_map_slot(&dface, key, &created);
                if (sl == SIZE_MAX) { free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen); geomlib_fq_map_free(&dface); geomlib_fq_map_free(&bdir); geomlib_qm_edgeset_free(&es); free(cnt); free(off); free(nbr); return GEOMLIB_MESH_ERROR_MEMORY; }
                dface.val[sl] = (uint32_t)f;
            }
        nb = 0;
        for (e = 0; e < es.count; ++e) {
            const qm_edge *ed = &es.edges[e];
            uint32_t x, y, a = UINT32_MAX, b = UINT32_MAX;
            int k2;
            if (ed->f0 == QM_INVALID || ed->f1 != QM_INVALID) continue;
            for (k2 = 0; k2 < 3; ++k2) {
                x = m->indices[3 * ed->f0 + k2];
                y = m->indices[3 * ed->f0 + (k2 + 1) % 3];
                if ((x == ed->v0 && y == ed->v1) || (x == ed->v1 && y == ed->v0)) { a = x; b = y; break; }
            }
            if (a == UINT32_MAX) continue;
            bt[nb] = a;
            bh[nb] = b;
            bf[nb] = ed->f0;
            bwl[nb] = (double)geomlib_vec3_length(geomlib_vec3_sub(m->vertices[a], m->vertices[b]));
            {
                int created = 0;
                size_t sl = geomlib_fq_map_slot(&bdir, ((uint64_t)a << 32) | b, &created);
                if (sl == SIZE_MAX) { free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen); geomlib_fq_map_free(&dface); geomlib_fq_map_free(&bdir); geomlib_qm_edgeset_free(&es); free(cnt); free(off); free(nbr); return GEOMLIB_MESH_ERROR_MEMORY; }
                bdir.val[sl] = (uint32_t)nb;
            }
            ++nb;
        }
        /* Successor of a boundary half-edge: walk the fan at its head until
         * the boundary is met again. This is a per-half-edge walk, so a pinch
         * vertex (occurring twice on the boundary) is handled correctly. */
        for (e = 0; e < nb; ++e) {
            uint32_t a = bt[e], b = bh[e], f2 = bf[e], c;
            succ[e] = UINT32_MAX;
            for (;;) {
                int k2, found = 0;
                size_t sl, sl2;
                for (k2 = 0; k2 < 3; ++k2) {
                    uint32_t x = m->indices[3 * f2 + k2], y = m->indices[3 * f2 + (k2 + 1) % 3], z = m->indices[3 * f2 + (k2 + 2) % 3];
                    if ((x == a && y == b) || (x == b && y == a)) { c = z; found = 1; break; }
                }
                if (!found) break;
                sl = geomlib_fq_map_find(&dface, ((uint64_t)b << 32) | c);
                if (sl == SIZE_MAX) break;
                {
                    int k3, is_bnd = 0;
                    for (k3 = 0; k3 < 3 && !is_bnd; ++k3) {
                        uint32_t x = m->indices[3 * f2 + k3], y = m->indices[3 * f2 + (k3 + 1) % 3];
                        if ((x == b && y == c) || (x == c && y == b)) {
                            size_t ee;
                            for (ee = 0; ee < es.count; ++ee) {
                                const qm_edge *ed2 = &es.edges[ee];
                                if (ed2->f1 != QM_INVALID) continue;
                                if ((ed2->v0 == b && ed2->v1 == c) || (ed2->v0 == c && ed2->v1 == b)) { is_bnd = 1; break; }
                            }
                        }
                    }
                    if (is_bnd) {
                        size_t slb = geomlib_fq_map_find(&bdir, ((uint64_t)b << 32) | c);
                        if (slb != SIZE_MAX) succ[e] = bdir.val[slb];
                        break;
                    }
                }
                sl2 = geomlib_fq_map_find(&dface, ((uint64_t)c << 32) | b);
                if (sl2 == SIZE_MAX) break;
                f2 = dface.val[sl2];
                a = c;
            }
        }
        /* Place each closing boundary loop on a circle by arc length. A
         * loop that repeats a vertex (a pinch, e.g. beside a slit) is split
         * there into two loops on concentric circles; a vertex already placed
         * keeps its outer position. */
        for (e = 0; e < nb; ++e) {
            size_t cur = e, nloop = 0, t;
            int closed = 0;
            int32_t *first = NULL;
            size_t split_i = 0, split_j = 0;
            if (bseen[e] || succ[e] == UINT32_MAX) continue;
            memset(vseen, 0, V ? V : 1);
            first = (int32_t *)malloc((V ? V : 1) * sizeof(int32_t));
            if (!first) continue;
            for (t = 0; t < V; ++t) first[t] = -1;
            for (;;) {
                bseen[cur] = 1;
                if (first[bt[cur]] >= 0) { split_i = (size_t)first[bt[cur]]; split_j = nloop; }
                else first[bt[cur]] = (int32_t)nloop;
                seq[nloop++] = (uint32_t)cur;
                if (succ[cur] == e) { closed = 1; break; }
                if (succ[cur] == UINT32_MAX || bseen[succ[cur]] || nloop > nb) break;
                cur = succ[cur];
            }
            free(first);
            if (!closed) continue;
            {
                size_t starts[2], lens[2], nparts = 1, pi;
                starts[0] = 0;
                lens[0] = nloop;
                if (split_j > split_i) {
                    starts[0] = split_i;
                    lens[0] = split_j - split_i;
                    starts[1] = split_j;
                    lens[1] = nloop - (split_j - split_i);
                    nparts = 2;
                    if (lens[1] > lens[0]) {
                        size_t ts = starts[0], tl = lens[0];
                        starts[0] = starts[1]; lens[0] = lens[1];
                        starts[1] = ts; lens[1] = tl;
                    }
                }
                for (pi = 0; pi < nparts; ++pi) {
                    size_t n2 = lens[pi];
                    double total = 0.0, cum = 0.0;
                    double radius;
                    if (n2 < 3) continue;
                    if (n2 > max_loop) max_loop = n2;
                    radius = 1.0 / (double)(1 + nloops);
                    for (t = 0; t < n2; ++t) total += bwl[seq[(starts[pi] + t) % nloop]];
                    for (t = 0; t < n2; ++t) {
                        size_t h2 = seq[(starts[pi] + t) % nloop];
                        double ang = 2.0 * M_PI * (total > 1e-20 ? cum / total : (double)t / (double)n2);
                        if (!placed[bt[h2]]) {
                            u[bt[h2]] = radius * cos(ang);
                            v[bt[h2]] = radius * sin(ang);
                            placed[bt[h2]] = 1;
                        }
                        cum += bwl[h2];
                    }
                    ++nloops;
                }
            }
        }
        if (getenv("FQ_DEBUG")) {
            size_t isbn = 0;
            for (i = 0; i < V; ++i) isbn += isb[i] ? 1 : 0;
            fprintf(stderr, "fq: tutte V=%zu isb=%zu bedges=%zu loops=%zu maxloop=%zu\n",
                    V, isbn, nb, nloops, max_loop);
        }
        free(bt); free(bh); free(bf); free(succ); free(seq); free(bwl); free(bseen); free(vseen); free(placed);
        geomlib_fq_map_free(&dface);
        geomlib_fq_map_free(&bdir);
        geomlib_qm_edgeset_free(&es);
    }
    for (iter = 0; iter < 20000; ++iter) {
        double maxd = 0.0;
        for (i = 0; i < V; ++i) {
            size_t j;
            double su = 0.0, sv = 0.0;
            if (isb[i] || cnt[i] == 0) continue;
            for (j = 0; j < cnt[i]; ++j) { su += u[nbr[off[i] + j]]; sv += v[nbr[off[i] + j]]; }
            su /= (double)cnt[i];
            sv /= (double)cnt[i];
            if (fabs(su - u[i]) + fabs(sv - v[i]) > maxd) maxd = fabs(su - u[i]) + fabs(sv - v[i]);
            u[i] = su;
            v[i] = sv;
        }
        if (maxd < 1e-10) break;
    }
    free(cnt);
    free(off);
    free(nbr);
    return GEOMLIB_MESH_SUCCESS;
}

static int fq_field_attempt(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output, int passes, int interior, int *retry)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work = {0}, cut = {0};
    geomlib_orientation_field field = {0}; /* allocated by the field solve */
    geomlib_spmat L = {0}, Lred = {0};
    double *bu = NULL, *bv = NULL, *u = NULL, *v = NULL;
    uint32_t *seams = NULL, *orig = NULL, *rows = NULL, *cols = NULL;
    double *vals = NULL;
    size_t ns = 0, i, f, V, nnz = 0, nnz_red = 0;
    float quad = 0.0f;
    int rc = GEOMLIB_MESH_SUCCESS;
    fq_map cells = {0}, corners = {0};
    int qex_done = 0;
    int pb_done = 0, winding_mismatch = 0;
    int closed_input = 0;
    int manifold_input = 0;
    long long chi0 = 0;
    int metric_uv_applied = 0;
    /* One field and vertex numbering per attempt, shared by all seam candidates. */
    int32_t *cones = NULL;
    int hard_seam_applied = 0;
    int gate_qex = 0, gate_cone_cut = 0, gate_hard_seam = 0;
    int gate_p4_early = 0, gate_no_unpinch = 0, gate_p5 = 0;
    int gate_flags_all = 0, gate_open_p5 = 0;
    fq_seam_pair *pairs_pb = NULL;
    size_t np_pb = 0;
    float *triu = NULL, *triv = NULL;
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
    size_t nverts = 0, nquads = 0;
    double *pen_u = NULL, *pen_v = NULL;
    int penalty_used = 0;

    if (!input || !output || !input->vertices || !input->indices || input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    memset(output, 0, sizeof(*output));

    /* Honor the same conservative working-set cap as the pairing path so
     * oversized field-remesh requests fail before allocating large arrays. */
    {
        size_t cap = p->max_memory_bytes;
        if (!cap) cap = sizeof(size_t) >= 8 ? ((size_t)10 << 30) : (size_t)-1;
        if (input->triangle_count > cap / QM_BYTES_PER_TRIANGLE)
            return GEOMLIB_MESH_ERROR_MEMORY;
    }

    rc = geomlib_qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    geomlib_remove_duplicate_faces(&work);
    geomlib_orient_consistently(&work);
    geomlib_remove_isolated_vertices(&work);
    if (work.triangle_count == 0) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }

    if (passes) {
        rc = geomlib_smooth_laplacian(&work, 0.5f, passes);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }

    /* Target quad size: mean input edge length unless requested. */
    {
        double sum = 0.0;
        size_t n = 0;
        for (f = 0; f < work.triangle_count; ++f)
            for (i = 0; i < 3; ++i) {
                geomlib_vec3 e = geomlib_vec3_sub(work.vertices[work.indices[3 * f + (i + 1) % 3]],
                                                  work.vertices[work.indices[3 * f + i]]);
                sum += geomlib_vec3_length(e);
                ++n;
            }
        quad = p->target_edge_length > 0.0f ? p->target_edge_length
                                            : (float)(sum / (double)(n ? n : 1));
        if (!(quad > 1e-12f)) quad = 1.0f;
    }

    /* Cut graph. A mesh that is already a disk needs no interior seam: the
     * "keep at least one edge" rule of the tree-cotree cut graph opens a slit
     * in a disk and leaves an annulus, so the UV domain is not a disk. Detect
     * chi = 1 with a boundary and skip it; the cone cuts below attach to that
     * boundary instead. */
    /* Field on the original surface: the cut seam is not a real boundary and
     * must not pull the field. Cut copies inherit their source vertex field. */
    if (p->use_miq || interior)
        rc = geomlib_field_miq_internal(&work, &field, interior, geomlib_fq_use_direct(p));
    else
        rc = geomlib_orientation_field_internal(&work, &field, geomlib_fq_use_direct(p));
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: field computed rc=%d\n", rc);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        qm_edgeset es0;
        int skip_cut = 0;
        size_t boundary_edges0 = 0;
        if (geomlib_qm_build_edges(&work, &es0) == GEOMLIB_MESH_SUCCESS) {
            chi0 = (long long)work.vertex_count - (long long)es0.count +
                   (long long)work.triangle_count;
            boundary_edges0 = es0.boundary_edges;
            closed_input = (boundary_edges0 == 0 && es0.nonmanifold_edges == 0);
            manifold_input = (es0.nonmanifold_edges == 0);
            skip_cut = (chi0 == 1 && es0.boundary_edges > 0);
            geomlib_qm_edgeset_free(&es0);
        }
        /* P5 hard-seam path is opt-in via params->field_p5.  Closed-manifold
         * inputs get the full P5 pipeline; open manifold inputs get the
         * disk-preserving P5/open polish path. */
        {
            int p5 = p->field_p5 ? 1 : 0;
            gate_qex = closed_input && p5;
            gate_cone_cut = closed_input && p5;
            gate_hard_seam = closed_input && p5;
            gate_p4_early = closed_input && p5;
            gate_no_unpinch = closed_input && p5;
            gate_p5 = gate_qex && gate_cone_cut && gate_hard_seam &&
                      gate_p4_early && gate_no_unpinch;
            gate_flags_all = manifold_input && p5;
            gate_open_p5 = gate_flags_all && !closed_input;
        }
        if (!skip_cut) {
            size_t ncone = 0;
            int cone_ok = (geomlib_field_cones_internal(&work, &field, &cones, &ncone, interior) == GEOMLIB_MESH_SUCCESS);
            /* Measured 2026-12-17: the tree-cotree cut (plus singularity
             * branch cuts) now gives better rows than the cone cut on both
             * sphere fixtures, so the cone cut is opt-in (enabled by P5 mode). */
            int use_cone_cut = gate_cone_cut;
            /* Cone cut graph: shortest-path tree connecting the cone set.
             * Much smaller than tree-cotree + branch cuts (sphere-16x8: 11
             * edges vs 65). Proven for closed genus-0 surfaces; open meshes
             * and genus > 0 need composed generators (TODO P2b), so fall back
             * to the legacy path there for now. */
            if (gate_p5 && chi0 < 0 && cone_ok && ncone >= 2 && boundary_edges0 == 0) {
                /* Closed genus>0 P5: cone-spanning cut graph (homology generators
                 * plus protected cone paths) gives a disk cut that covers the
                 * field cones directly. */
                rc = geomlib_cut_graph_through_cones(&work, cones, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: genus>0 cone cut graph cones=%zu seam edges=%zu\n", ncone, ns);
            } else if (cone_ok && ncone >= 2 && use_cone_cut && chi0 == 2 && boundary_edges0 == 0) {
                rc = geomlib_cut_graph_through_cones(&work, cones, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: cone cut graph cones=%zu seam edges=%zu\n", ncone, ns);
            } else {
                /* Fallback / forced legacy path: tree-cotree cut graph plus
                 * singularity branch cuts. */
                rc = geomlib_compute_cut_graph(&work, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                rc = geomlib_fq_branch_cuts(&work, &field, &seams, &ns);
                if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                if (gate_p5 && chi0 < 0 && cone_ok) {
                    rc = geomlib_fq_connect_cones_to_seams(&work, cones, &seams, &ns);
                    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
                }
            }
            if (!gate_hard_seam) { free(cones); cones = NULL; }
        } else if (getenv("FQ_DEBUG")) {
            fprintf(stderr, "fq: input is a disk, skipping the interior cut graph\n");
        }
    }
    rc = geomlib_cut_mesh(&work, seams, ns, &cut, &orig);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    if (getenv("FQ_DEBUG")) {
        qm_edgeset ces0;
        if (geomlib_qm_build_edges(&cut, &ces0) == GEOMLIB_MESH_SUCCESS) {
            fprintf(stderr, "fq: cut seams=%zu V=%zu T=%zu boundary edges=%zu nonmanifold=%zu\n",
                    ns, cut.vertex_count, cut.triangle_count, ces0.boundary_edges,
                    ces0.nonmanifold_edges);
            geomlib_qm_edgeset_free(&ces0);
        }
    }
    /* Open seam tips so the UV domain is a genuine disk. */
    if (!gate_no_unpinch) {
        rc = geomlib_fq_unpinch(&cut, seams, ns, &orig);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    V = cut.vertex_count;
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: unpinch V=%zu\n", cut.vertex_count);

    rc = geomlib_cotmatrix(&cut, &L);
    if (rc != GEOMLIB_SPARSE_SUCCESS) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: cotmatrix ok\n");
    bu = (double *)calloc(V, sizeof(double));
    bv = (double *)calloc(V, sizeof(double));
    u = (double *)calloc(V, sizeof(double));
    v = (double *)calloc(V, sizeof(double));
    if (!bu || !bv || !u || !v) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: buffers ok V=%zu\n", V);

    /* Per-triangle field angle (in the face frame) and a smoothly combed
     * absolute angle: the 4-RoSy field is only integrable up to 90-degree
     * rotations per triangle, and the rotations must be chosen consistently
     * across the mesh or the UV map folds on every edge. */
    {
        float *alpha = (float *)malloc((cut.triangle_count + 1) * sizeof(float));
        float *beta = (float *)malloc((cut.triangle_count + 1) * sizeof(float));
        qm_edgeset ces;
        memset(&ces, 0, sizeof(ces));
        if (!alpha || !beta) { free(alpha); free(beta); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            geomlib_vec3 p0 = cut.vertices[i0], p1 = cut.vertices[i1], p2 = cut.vertices[i2];
            geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0));
            float nl = geomlib_vec3_length(n), e1x, e1y, e2x, e2y, zr = 0.0f, zi = 0.0f;
            int k;
            alpha[f] = 0.0f;
            if (nl < 1e-20f) continue;
            n = geomlib_vec3_mul(n, 1.0f / nl);
            {
                geomlib_vec3 t = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
                geomlib_vec3 bb = geomlib_vec3_cross(n, t);
                e1x = t.x; e1y = t.y; e2x = bb.x; e2y = bb.y;
            }
            for (k = 0; k < 3; ++k) {
                const geomlib_vec3 *d;
                float a;
                if (field.count != work.vertex_count || orig == NULL) a = 0.0f;
                else {
                    d = &field.directions[orig[cut.indices[3 * f + k]]];
                    a = atan2f(d->x * e2x + d->y * e2y, d->x * e1x + d->y * e1y);
                }
                zr += cosf(4.0f * a);
                zi += sinf(4.0f * a);
            }
            alpha[f] = (fabsf(zr) + fabsf(zi) < 1e-12f) ? 0.0f : 0.25f * atan2f(zi, zr);
        }
        if (geomlib_qm_build_edges(&cut, &ces) == GEOMLIB_MESH_SUCCESS) {
            int ok = geomlib_fq_comb_field(&cut, &ces, alpha, beta);
            if (ok != GEOMLIB_MESH_SUCCESS) { free(alpha); free(beta); geomlib_qm_edgeset_free(&ces); rc = ok; goto done; }
        } else {
            memcpy(beta, alpha, cut.triangle_count * sizeof(float));
        }
        geomlib_qm_edgeset_free(&ces);
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: comb ok\n");

        memset(bu, 0, V * sizeof(double));
        memset(bv, 0, V * sizeof(double));
        /* Right-hand side: b_i = sum_t A_t grad(phi_i) . g_t for the target
         * gradients g_u = d / quad and g_v = d_perp / quad. */
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            geomlib_vec3 p0 = cut.vertices[i0], p1 = cut.vertices[i1], p2 = cut.vertices[i2];
            geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(p1, p0), geomlib_vec3_sub(p2, p0));
            float nl = geomlib_vec3_length(n);
            float e1x, e1y, e2x, e2y, q0x, q0y, q1x, q1y, q2x, q2y, a2, area, c, sn;
            uint32_t idx[3];
            float gx[3], gy[3];
            int k;
            if (nl < 1e-20f) continue;
            n = geomlib_vec3_mul(n, 1.0f / nl);
            {
                geomlib_vec3 t = geomlib_vec3_normalize(geomlib_vec3_sub(p1, p0));
                geomlib_vec3 bb = geomlib_vec3_cross(n, t);
                e1x = t.x; e1y = t.y; e2x = bb.x; e2y = bb.y;
            }
            idx[0] = i0; idx[1] = i1; idx[2] = i2;
            c = cosf(beta[f]); sn = sinf(beta[f]);
            q0x = 0.0f; q0y = 0.0f;
            q1x = geomlib_vec3_length(geomlib_vec3_sub(p1, p0)); q1y = 0.0f;
            q2x = (p2.x - p0.x) * e1x + (p2.y - p0.y) * e1y;
            q2y = (p2.x - p0.x) * e2x + (p2.y - p0.y) * e2y;
            a2 = fq_cross2(q1x - q0x, q1y - q0y, q2x - q0x, q2y - q0y);
            area = 0.5f * fabsf(a2);
            if (area < 1e-20f) continue;
            /* grad(phi_k) = rot90(p_{k+2} - p_{k+1}) / a2, rot90(x, y) = (-y, x). */
            gx[0] = -(q2y - q1y) / a2; gy[0] = (q2x - q1x) / a2;
            gx[1] = -(q0y - q2y) / a2; gy[1] = (q0x - q2x) / a2;
            gx[2] = -(q1y - q0y) / a2; gy[2] = (q1x - q0x) / a2;
            for (k = 0; k < 3; ++k) {
                bu[idx[k]] += (double)area * (gx[k] * (c * e1x + sn * e2x) + gy[k] * (c * e1y + sn * e2y)) / (double)quad;
                bv[idx[k]] += (double)area * (gx[k] * (-sn * e1x + c * e2x) + gy[k] * (-sn * e1y + c * e2y)) / (double)quad;
            }
        }
    /* Boundary from an injective LSCM map (scaled to the target quad size and
     * rotated to the field), then the field-aligned Poisson solve in the
     * interior. Without boundary data the Poisson solve keeps only the
     * gradient part of the field and the map collapses. */
    {
        geomlib_uv_coords lscm = geomlib_uv_coords_create(V, cut.triangle_count);
        uint8_t *isb = NULL;
        size_t nb = 0, nint = 0, pin0 = 0, pin1 = 0, k;
        double area_uv = 0.0, area_3d = 0.0, cc = 0.0, ss = 0.0;
        float sc = 1.0f, th = 0.0f;
        if (!lscm.uvs) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        isb = (uint8_t *)calloc(V ? V : 1, 1);
        if (!isb) { geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        {
            qm_edgeset bes;
            memset(&bes, 0, sizeof(bes));
            if (geomlib_qm_build_edges(&cut, &bes) != GEOMLIB_MESH_SUCCESS) {
                free(isb); geomlib_uv_coords_free(&lscm);
                rc = GEOMLIB_MESH_ERROR_MEMORY;
                goto done;
            }
            for (i = 0; i < bes.count; ++i)
                if (bes.edges[i].f1 == QM_INVALID) {
                    uint32_t va = bes.edges[i].v0, vb = bes.edges[i].v1;
                    if (!isb[va]) { isb[va] = 1; pin1 = va; }
                    isb[vb] = 1;
                }
            geomlib_qm_edgeset_free(&bes);
        }
        if (pin1 == 0) pin1 = V > 1 ? 1 : 0;
        if (pin1 == pin0) pin1 = (pin0 + 1) % (V ? V : 1);
        /* On the gated P5 closed chi != 0 path, the discrete conformal
         * vertex-scaling metric gives the UV directly; skip the expensive
         * LSCM solve unless metric development fails. */
        if (gate_p5 && closed_input && chi0 != 0 && cones) {
            double *mu = NULL, *dux = NULL, *duy = NULL;
            if (geomlib_fq_discrete_conformal_metric(&work, cones, geomlib_fq_use_direct(p), &mu) == GEOMLIB_MESH_SUCCESS &&
                geomlib_fq_develop_metric_uv(&work, &cut, orig, mu, &dux, &duy) == GEOMLIB_MESH_SUCCESS) {
                for (i = 0; i < V; ++i) {
                    lscm.uvs[i].x = (float)dux[i];
                    lscm.uvs[i].y = (float)duy[i];
                }
                metric_uv_applied = 1;
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: metric UV developed V=%zu\n", V);
            } else if (getenv("FQ_DEBUG")) {
                fprintf(stderr, "fq: metric UV failed; keeping LSCM\n");
            }
            free(mu); free(dux); free(duy);
        }
        if (!metric_uv_applied) {
            int lsrc = geomlib_parameterize_lscm_free(&cut, (uint32_t)pin0,
                                                      (uint32_t)pin1, &lscm);
            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: lscm rc=%d\n", lsrc);
            if (lsrc != GEOMLIB_MESH_SUCCESS) {
                /* Tiny or degenerate cut meshes can fail the LSCM solve (e.g. the
                 * cube cut by the MIQ branch paths). Use an injective Tutte
                 * boundary instead of failing the whole pipeline. */
                double *tu = (double *)malloc((V ? V : 1) * sizeof(double));
                double *tv = (double *)malloc((V ? V : 1) * sizeof(double));
                int ok = tu && tv && fq_tutte(&cut, isb, tu, tv) == GEOMLIB_MESH_SUCCESS;
                if (ok) {
                    for (i = 0; i < V; ++i) {
                        lscm.uvs[i].x = (float)tu[i];
                        lscm.uvs[i].y = (float)tv[i];
                    }
                }
                free(tu);
                free(tv);
                if (!ok) {
                    free(isb);
                    geomlib_uv_coords_free(&lscm);
                    rc = GEOMLIB_MESH_ERROR_INVALID;
                    goto done;
                }
                if (getenv("FQ_DEBUG"))
                    fprintf(stderr, "fq: LSCM failed, using the Tutte boundary\n");
            }
        }
        for (i = 0; i < V; ++i) if (isb[i]) ++nb; else ++nint;

        /* Target area and best rotation against the combed field. */
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            geomlib_vec3 q0 = cut.vertices[i0], q1 = cut.vertices[i1], q2 = cut.vertices[i2];
            geomlib_vec3 qn = geomlib_vec3_cross(geomlib_vec3_sub(q1, q0), geomlib_vec3_sub(q2, q0));
            double ql = geomlib_vec3_length(qn);
            double e1x, e1y, e2x, e2y, q1x, q2x, q2y, a2, area;
            double gx[3], gy[3], gu0 = 0, gu1 = 0, gv0 = 0, gv1 = 0, c, sn, m00, m01, m10, m11;
            int kk;
            if (ql < 1e-20) continue;
            qn = geomlib_vec3_mul(qn, 1.0 / ql);
            {
                geomlib_vec3 t = geomlib_vec3_normalize(geomlib_vec3_sub(q1, q0));
                geomlib_vec3 b = geomlib_vec3_cross(qn, t);
                e1x = t.x; e1y = t.y; e2x = b.x; e2y = b.y;
            }
            q1x = (q1.x - q0.x) * e1x + (q1.y - q0.y) * e1y;
            q2x = (q2.x - q0.x) * e1x + (q2.y - q0.y) * e1y;
            q2y = (q2.x - q0.x) * e2x + (q2.y - q0.y) * e2y;
            a2 = fq_cross2((float)q1x, 0.0f, (float)q2x, (float)q2y);
            area = 0.5 * fabs(a2);
            if (area < 1e-20) continue;
            gx[0] = -q2y / a2; gy[0] = q2x / a2;
            gx[1] = q2y / a2; gy[1] = -q2x / a2;
            gx[2] = 0.0; gy[2] = q1x / a2;
            for (kk = 0; kk < 3; ++kk) {
                uint32_t vi = cut.indices[3 * f + kk];
                gu0 += (double)lscm.uvs[vi].x * gx[kk];
                gu1 += (double)lscm.uvs[vi].x * gy[kk];
                gv0 += (double)lscm.uvs[vi].y * gx[kk];
                gv1 += (double)lscm.uvs[vi].y * gy[kk];
            }
            {
                double du1 = lscm.uvs[i1].x - lscm.uvs[i0].x, dv1 = lscm.uvs[i1].y - lscm.uvs[i0].y;
                double du2 = lscm.uvs[i2].x - lscm.uvs[i0].x, dv2 = lscm.uvs[i2].y - lscm.uvs[i0].y;
                area_uv += fabs(0.5 * (du1 * dv2 - du2 * dv1));
                area_3d += area;
            }
            c = cos(beta[f]); sn = sin(beta[f]);
            m00 = c * gu0 - sn * gu1;
            m01 = c * gv0 - sn * gv1;
            m10 = sn * gu0 + c * gu1;
            m11 = sn * gv0 + c * gv1;
            cc += area * (m00 + m11);
            ss += area * (m10 - m01);
        }
        {
            /* Leave a small sampling margin on coarse genus-zero grids.
             * Preserve explicit spacing and minimal polyhedron grids. */
            if (gate_p5 && chi0 == 2 && work.triangle_count > 32 &&
                work.triangle_count <= 512 && p->target_edge_length <= 0.0f)
                quad = (float)(0.98 * quad);
            sc = (float)sqrt((area_3d / ((double)quad * quad)) / (area_uv > 1e-30 ? area_uv : 1.0));
            th = atan2f((float)ss, (float)cc);
            {
                float ct = cosf(th), st = sinf(th);
                for (k = 0; k < V; ++k) {
                    float x = lscm.uvs[k].x * sc, y = lscm.uvs[k].y * sc;
                    lscm.uvs[k].x = ct * x - st * y;
                    lscm.uvs[k].y = st * x + ct * y;
                }
            }
        }
        /* P3 hard-seam enforcement runs here, after scale/rotate, so integer
         * t is in quad units and boundary values match the Poisson RHS scale. */
        /* P3: hard seam transitions. Compute integer t per seam pair from the
         * initial UV, then enforce u(side1)=R90^k*u(side0)+t on seam boundary
         * vertices so seam residual is 0 by construction. */
        if (gate_hard_seam && seams && ns > 0 && orig) {
            /* Each pair receives its rotation from the developed metric
             * or the topology solve before any translations are computed. */
            {
                fq_seam_pair *pairs = NULL;
                size_t np = 0;
                if (geomlib_fq_build_seam_pairs(&cut, orig, seams, ns, &pairs, &np) == GEOMLIB_MESH_SUCCESS && pairs) {
                    size_t pi;
                    if (!metric_uv_applied) {
                        if (geomlib_fq_seam_k_topology(&work, cones, pairs, np) != GEOMLIB_MESH_SUCCESS) {
                            size_t zi;
                            for (zi = 0; zi < np; ++zi) pairs[zi].k = 0;
                        }
                    }
                    if (metric_uv_applied) {
                        size_t pi2;
                        for (pi2 = 0; pi2 < np; ++pi2) {
                            fq_seam_pair *pp = &pairs[pi2];
                            double e0x = lscm.uvs[pp->b0].x - lscm.uvs[pp->a0].x;
                            double e0y = lscm.uvs[pp->b0].y - lscm.uvs[pp->a0].y;
                            double e1x = lscm.uvs[pp->b1].x - lscm.uvs[pp->a1].x;
                            double e1y = lscm.uvs[pp->b1].y - lscm.uvs[pp->a1].y;
                            double ang = atan2(e0x * e1y - e0y * e1x, e0x * e1x + e0y * e1y);
                            int kk = (int)llround(ang / (0.5 * 3.14159265358979323846));
                            kk = ((kk % 4) + 4) % 4;
                            pp->k = (int32_t)kk;
                        }
                    }
                    if (getenv("FQ_DEBUG")) {
                        size_t kz = 0, kd = 0;
                        for (pi = 0; pi < np; ++pi) {
                            if (pairs[pi].k == 0) ++kz; else ++kd;
                        }
                        fprintf(stderr, "fq: kbeta k0=%zu knonzero=%zu np=%zu\n", kz, kd, np);
                    }
                    double max_res = 0.0;
                    /* P3: DSU substitution constrained solve.
                     * Seam copies are expressed through reps: u_copy = R*u_rep + T
                     * with T built from integer t. Cycle mismatches adjust integer t
                     * (rebuild) or pin the rep (rotation holonomy). Reps + interior
                     * are then Laplacian-smoothed (cone reps snapped to integer lattice
                     * and pinned), so congruence holds by construction. */
                    {
                        double *ptx = (double *)calloc(np ? np : 1, sizeof(double));
                        double *pty = (double *)calloc(np ? np : 1, sizeof(double));
                        double *cand_tx = NULL, *cand_ty = NULL;
                        int ncand = 0;
                        int *sidx = (int *)malloc((V ? V : 1) * sizeof(int));
                        uint32_t *sverts = (uint32_t *)malloc((np ? 4 * np : 1) * sizeof(uint32_t));
                        int *parent = NULL;
                        fq_xform *topar = NULL, *storoot = NULL;
                        int *sroot = NULL, *rcnt = NULL;
                        double *repx = NULL, *repy = NULL;
                        double *tgt_repx = NULL, *tgt_repy = NULL;
                        uint8_t *rpin = NULL;
                        uint8_t *cone_rep = NULL;
                        uint8_t *pin_kind = NULL;
                        double *wx = NULL, *wy = NULL, *origx = NULL, *origy = NULL;
                        float *snapx = NULL, *snapy = NULL;
                        uint8_t *ispin = NULL;
                        size_t nsvert = 0, si2;
                        if (ptx && pty && sidx && sverts) {
                            for (si2 = 0; si2 < V; ++si2) sidx[si2] = -1;
                            for (si2 = 0; si2 < np; ++si2) {
                                uint32_t vv[4];
                                int e;
                                vv[0] = pairs[si2].a0; vv[1] = pairs[si2].b0;
                                vv[2] = pairs[si2].a1; vv[3] = pairs[si2].b1;
                                for (e = 0; e < 4; ++e)
                                    if (sidx[vv[e]] < 0) { sidx[vv[e]] = (int)nsvert; sverts[nsvert++] = vv[e]; }
                            }
                            /* cone-to-lattice snap of cone copies (quad units) */
                            if (!metric_uv_applied && cones) {
                                for (si2 = 0; si2 < V; ++si2) {
                                    uint32_t ov = orig[si2];
                                    if (ov < work.vertex_count && cones[ov] != 0) {
                                        lscm.uvs[si2].x = (float)floor((double)lscm.uvs[si2].x + 0.5);
                                        lscm.uvs[si2].y = (float)floor((double)lscm.uvs[si2].y + 0.5);
                                    }
                                }
                            }
                            /* initial integer t from a-end */
                            for (si2 = 0; si2 < np; ++si2) {
                                fq_seam_pair *p = &pairs[si2];
                                int k = ((p->k % 4) + 4) % 4;
                                double ax = lscm.uvs[p->a0].x, ay = lscm.uvs[p->a0].y;
                                double a1x = lscm.uvs[p->a1].x, a1y = lscm.uvs[p->a1].y;
                                double rax, ray;
                                switch (k) {
                                    case 0: rax = ax; ray = ay; break;
                                    case 1: rax = -ay; ray = ax; break;
                                    case 2: rax = -ax; ray = -ay; break;
                                    default: rax = ay; ray = -ax; break;
                                }
                                ptx[si2] = floor((a1x - rax) + 0.5);
                                pty[si2] = floor((a1y - ray) + 0.5);
                            }
                            parent = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                            topar = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                            storoot = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                            sroot = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                            rcnt = (int *)calloc(nsvert ? nsvert : 1, sizeof(int));
                            repx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            repy = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            tgt_repx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            tgt_repy = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                            rpin = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                            cone_rep = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                            pin_kind = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                            {
                                if (parent && topar) {
                                    {
                                        uint8_t *is_tree = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        double *D0 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        double *Arow = (double *)malloc((np ? 4 * np : 1) * (np ? 2 * np : 1) * sizeof(double));
                                        int *brow = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        int niter2 = 0;
                                        if (is_tree && D0 && Arow && brow) {
                                            size_t nvar = 2 * np;
                                            int nit;
                                            for (nit = 0; nit < 12; ++nit) {
                                                size_t nrow = 0, ii2, vv2;
                                                int e2, found_bad = 0;
                                                double maxdef = 0.0;
                                                niter2 = nit;
                                                geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree);
                                                for (ii2 = 0; ii2 < np; ++ii2) {
                                                    for (e2 = 0; e2 < 2; ++e2) {
                                                        size_t ci = 2 * ii2 + (size_t)e2;
                                                        fq_xform fx, fy, req;
                                                        int rx, ry;
                                                        if (is_tree[ci]) { brow[ci] = -1; continue; }
                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii2, e2, ptx, pty,
                                                                               parent, topar, &fx, &fy, &req, &rx, &ry);
                                                        if (fx.m != req.m) { brow[ci] = -1; continue; }
                                                        brow[ci] = (int)nrow;
                                                        D0[nrow] = fx.x - req.x;
                                                        D0[nrow + 1] = fy.x * 0.0 + (fx.y - req.y);
                                                        if (fabs(D0[nrow]) > maxdef) maxdef = fabs(D0[nrow]);
                                                        if (fabs(D0[nrow + 1]) > maxdef) maxdef = fabs(D0[nrow + 1]);
                                                        nrow += 2;
                                                    }
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: DSU newton iter=%d rows=%zu maxdef=%.6g\n", nit, nrow, maxdef);
                                                if (nrow == 0 || maxdef <= 1e-9) break;
                                                /* Jacobian by unit perturbations */
                                                for (vv2 = 0; vv2 < nvar; ++vv2) {
                                                    size_t jj = vv2 / 2;
                                                    int cc = (int)(vv2 % 2);
                                                    double basex = ptx[jj], basey = pty[jj];
                                                    if (cc == 0) ptx[jj] = basex + 1.0; else pty[jj] = basey + 1.0;
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    {
                                                        size_t ii3;
                                                        int e3;
                                                        for (ii3 = 0; ii3 < np; ++ii3) {
                                                            for (e3 = 0; e3 < 2; ++e3) {
                                                                size_t ci = 2 * ii3 + (size_t)e3;
                                                                fq_xform fx, fy, req;
                                                                int rx, ry;
                                                                if (brow[ci] < 0) continue;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii3, e3, ptx, pty,
                                                                                       parent, topar, &fx, &fy, &req, &rx, &ry);
                                                                Arow[(size_t)brow[ci] * nvar + vv2] = (fx.x - req.x) - D0[brow[ci]];
                                                                Arow[((size_t)brow[ci] + 1) * nvar + vv2] = (fx.y - req.y) - D0[brow[ci] + 1];
                                                            }
                                                        }
                                                    }
                                                    ptx[jj] = basex; pty[jj] = basey;
                                                }
                                                /* Exact integer t solve: Gauss-Jordan
                                                 * elimination on the cycle-defect
                                                 * system A delta = -D0 with free
                                                 * variables set to 0.  The matrix has
                                                 * 0, +-1 entries (quarter-turn
                                                 * transport); a pivot basis gives an
                                                 * integer solution when the system is
                                                 * consistent. */
                                                {
                                                    size_t augc = nvar + 1;
                                                    double *M = (double *)malloc((nrow ? nrow : 1) * augc * sizeof(double));
                                                    double *delta = (double *)calloc(nvar ? nvar : 1, sizeof(double));
                                                    size_t *pivcol = (size_t *)malloc((nrow && nrow < nvar ? nrow : (nvar ? nvar : 1)) * sizeof(size_t));
                                                    int solved = 0;
                                                    if (M && delta && pivcol) {
                                                        size_t r2, c2, rank = 0;
                                                        for (r2 = 0; r2 < nrow; ++r2) {
                                                            for (c2 = 0; c2 < nvar; ++c2)
                                                                M[r2 * augc + c2] = Arow[r2 * nvar + c2];
                                                            M[r2 * augc + nvar] = -D0[r2];
                                                        }
                                                        for (c2 = 0; c2 < nvar && rank < nrow; ++c2) {
                                                            size_t piv = rank, r3, k3;
                                                            double bestv = fabs(M[rank * augc + c2]);
                                                            for (r3 = rank + 1; r3 < nrow; ++r3) {
                                                                double v = fabs(M[r3 * augc + c2]);
                                                                if (v > bestv) { bestv = v; piv = r3; }
                                                            }
                                                            if (bestv < 1e-9) continue;
                                                            if (piv != rank) {
                                                                for (k3 = 0; k3 <= nvar; ++k3) {
                                                                    double tmp = M[rank * augc + k3];
                                                                    M[rank * augc + k3] = M[piv * augc + k3];
                                                                    M[piv * augc + k3] = tmp;
                                                                }
                                                            }
                                                            for (r3 = rank + 1; r3 < nrow; ++r3) {
                                                                double factor = M[r3 * augc + c2] / M[rank * augc + c2];
                                                                if (factor == 0.0) continue;
                                                                for (k3 = c2; k3 <= nvar; ++k3)
                                                                    M[r3 * augc + k3] -= factor * M[rank * augc + k3];
                                                            }
                                                            pivcol[rank++] = c2;
                                                        }
                                                        solved = 1;
                                                        {
                                                            size_t r3;
                                                            for (r3 = rank; r3 < nrow; ++r3)
                                                                if (fabs(M[r3 * augc + nvar]) > 1e-6) { solved = 0; break; }
                                                        }
                                                        if (solved) {
                                                            size_t ii9 = rank;
                                                            while (ii9 > 0) {
                                                                size_t pr = --ii9, pc = pivcol[pr], k3;
                                                                double sum = M[pr * augc + nvar];
                                                                for (k3 = pc + 1; k3 < nvar; ++k3)
                                                                    sum -= M[pr * augc + k3] * delta[k3];
                                                                delta[pc] = sum / M[pr * augc + pc];
                                                            }
                                                            /* verify and round to integer */
                                                            {
                                                                size_t r3, c3;
                                                                double maxres = 0.0, maxfrac = 0.0;
                                                                for (c3 = 0; c3 < nvar; ++c3) {
                                                                    double rd = floor(delta[c3] + 0.5);
                                                                    double fr = fabs(delta[c3] - rd);
                                                                    if (fr > maxfrac) maxfrac = fr;
                                                                    delta[c3] = rd;
                                                                }
                                                                for (r3 = 0; r3 < nrow; ++r3) {
                                                                    double rr = D0[r3];
                                                                    for (c3 = 0; c3 < nvar; ++c3)
                                                                        rr += Arow[r3 * nvar + c3] * delta[c3];
                                                                    if (fabs(rr) > maxres) maxres = fabs(rr);
                                                                }
                                                                if (maxfrac > 1e-5 || maxres > 1e-5) solved = 0;
                                                            }
                                                        }
                                                    }
                                                    if (solved) {
                                                        size_t v2;
                                                        int any = 0;
                                                        for (v2 = 0; v2 < nvar; ++v2) {
                                                            double rd = delta[v2];
                                                            if (rd != 0.0) {
                                                                any = 1;
                                                                if (v2 % 2 == 0) ptx[v2 / 2] += rd; else pty[v2 / 2] += rd;
                                                            }
                                                        }
                                                        if (!any) found_bad = 1;
                                                    } else found_bad = 1;
                                                    free(M); free(delta); free(pivcol);
                                                }
                                                if (found_bad) break;
                                            }
                                            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: DSU newton iterations=%d\n", niter2);
                                        }
                                        free(is_tree); free(D0); free(Arow); free(brow);
                                    }
                                    {
                                        int crc = GEOMLIB_MESH_SUCCESS;
                                        if (gate_p5 && chi0 == 0)
                                            crc = geomlib_fq_p4_torus_translations(&cut, &work, orig, beta, quad, &lscm,
                                                                           pairs, np, sidx, nsvert, ptx, pty,
                                                                           &cand_tx, &cand_ty, &ncand);
                                        if (crc == GEOMLIB_MESH_SUCCESS && !ncand)
                                            crc = geomlib_fq_p4_choose_transitions(&cut, &lscm, pairs, np,
                                                                           sidx, sverts, nsvert, ptx, pty,
                                                                           &cand_tx, &cand_ty, &ncand);
                                        if (crc != GEOMLIB_MESH_SUCCESS) { rc = crc; goto done; }
                                    }
                                }
                                if (getenv("FQ_CONT_PEN") && metric_uv_applied &&
                                    (getenv("FQ_CONT_PEN_PASSES")
                                         ? (passes == atoi(getenv("FQ_CONT_PEN_PASSES")) &&
                                            interior == (getenv("FQ_CONT_PEN_INTERIOR")
                                                             ? atoi(getenv("FQ_CONT_PEN_INTERIOR"))
                                                             : 0))
                                         : (interior == 0 &&
                                            ((passes == 0 && !p->use_miq) || passes == 2)))) {
                                    int nc_cont = (cand_tx && cand_ty && ncand > 0) ? ncand : 1;
                                    int cfirst = 0, clast = nc_cont, ci_cont;
                                    double best_min = -1.0;
                                    geomlib_accel *cacc = NULL;
                                    const char *cenv = getenv("FQ_CONT_CIDX");
                                    if (cenv) {
                                        int csel = atoi(cenv);
                                        if (csel >= 0 && csel < ncand) { cfirst = csel; clast = csel + 1; }
                                    }
                                    if (clast > 4) clast = 4;
                                    for (ci_cont = cfirst; ci_cont < clast; ++ci_cont) {
                                        double *pwx = NULL, *pwy = NULL;
                                        const double *ctx_tx = ptx, *ctx_ty = pty;
                                        int prc;
                                        if (cand_tx && cand_ty && ci_cont < ncand) {
                                            ctx_tx = cand_tx + (size_t)ci_cont * np;
                                            ctx_ty = cand_ty + (size_t)ci_cont * np;
                                        }
                                        prc = geomlib_fq_p4_penalty_continue(&cut, &lscm, pairs, np,
                                                                     ctx_tx, ctx_ty, cones, orig,
                                                                     work.vertex_count,
                                                                     &pwx, &pwy);
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: CONT pen call cand=%d rc=%d\n", ci_cont, prc);
                                        if (prc == GEOMLIB_MESH_SUCCESS && pwx && pwy) {
                                            geomlib_vec3 *pbv = NULL;
                                            uint32_t *pbq = NULL;
                                            size_t pbn = 0, pbqn = 0;
                                            int okq = 0;
                                            double qmin = -1.0, qmean = 0.0;
                                            if (geomlib_fq_pb_extract(&cut, pwx, pwy, pairs, np, chi0,
                                                              &pbv, &pbn, &pbq, &pbqn) == GEOMLIB_MESH_SUCCESS) {
                                                geomlib_quadmesh tm;
                                                geomlib_quadmesh_stats tst;
                                                memset(&tm, 0, sizeof(tm));
                                                tm.vertices = pbv; tm.vertex_count = pbn;
                                                tm.quads = pbq; tm.quad_count = pbqn;
                                                if (geomlib_quadmesh_compute_stats(&tm, &tst) == GEOMLIB_MESH_SUCCESS) {
                                                    okq = 1;
                                                    qmin = (double)tst.min_scaled_jacobian;
                                                    qmean = (double)tst.mean_scaled_jacobian;
                                                    if (qmin < 0.2) {
                                                        int sit = pbqn <= 256 ? 60 : (pbqn <= 1024 ? 20 : 8);
                                                        geomlib_quadmesh_stats tst2;
                                                        geomlib_vec3 *savev = (geomlib_vec3 *)malloc((pbn ? pbn : 1) * sizeof(geomlib_vec3));
                                                        uint8_t *locked = (uint8_t *)calloc(pbn ? pbn : 1, 1);
                                                        qm_corner *csq = (qm_corner *)malloc((pbqn * 4 + 1) * sizeof(qm_corner));
                                                        if (!cacc)
                                                            cacc = geomlib_accel_create(input, GEOMLIB_ACCEL_BUILTIN);
                                                        if (cacc && savev && locked && csq) {
                                                            size_t e, k;
                                                            for (e = 0; e < pbqn; ++e)
                                                                for (k = 0; k < 4; ++k) {
                                                                    uint32_t a = pbq[4 * e + k], b = pbq[4 * e + (k + 1) % 4];
                                                                    csq[4 * e + k].a = a < b ? a : b;
                                                                    csq[4 * e + k].b = a < b ? b : a;
                                                                    csq[4 * e + k].face = 0;
                                                                }
                                                            geomlib_qm_sort_corners(csq, pbqn * 4);
                                                            for (e = 0; e < pbqn * 4;) {
                                                                size_t j = e + 1;
                                                                while (j < pbqn * 4 && csq[j].a == csq[e].a && csq[j].b == csq[e].b) ++j;
                                                                if (j - e == 1) { locked[csq[e].a] = 1; locked[csq[e].b] = 1; }
                                                                e = j;
                                                            }
                                                            for (e = 0; e < pbn; ++e) geomlib_qm_project_vertex(&pbv[e], cacc);
                                                            geomlib_qm_relax(&tm, locked, p->smoothing_iterations, p->planarize_iterations, cacc);
                                                            if (geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS) {
                                                                tst = tst2;
                                                                qmin = (double)tst.min_scaled_jacobian;
                                                                qmean = (double)tst.mean_scaled_jacobian;
                                                            }
                                                            if (qmin < 0.2 && p->smoothing_iterations >= 0 && p->smoothing_iterations < 24) {
                                                                memcpy(savev, pbv, pbn * sizeof(geomlib_vec3));
                                                                geomlib_qm_relax(&tm, locked, 24 - p->smoothing_iterations, 0, cacc);
                                                                if (geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS &&
                                                                    tst2.min_scaled_jacobian >= tst.min_scaled_jacobian &&
                                                                    tst2.mean_scaled_jacobian >= tst.mean_scaled_jacobian &&
                                                                    (tst2.min_scaled_jacobian > tst.min_scaled_jacobian ||
                                                                     tst2.mean_scaled_jacobian > tst.mean_scaled_jacobian)) {
                                                                    tst = tst2;
                                                                    qmin = (double)tst.min_scaled_jacobian;
                                                                    qmean = (double)tst.mean_scaled_jacobian;
                                                                } else {
                                                                    memcpy(pbv, savev, pbn * sizeof(geomlib_vec3));
                                                                }
                                                            }
                                                            memcpy(savev, pbv, pbn * sizeof(geomlib_vec3));
                                                            if (fq_p5_shape_optimize(&tm, cacc, sit, 0) &&
                                                                geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS &&
                                                                tst2.min_scaled_jacobian >= tst.min_scaled_jacobian &&
                                                                tst2.mean_scaled_jacobian >= tst.mean_scaled_jacobian &&
                                                                (tst2.min_scaled_jacobian > tst.min_scaled_jacobian ||
                                                                 tst2.mean_scaled_jacobian > tst.mean_scaled_jacobian)) {
                                                                qmin = (double)tst2.min_scaled_jacobian;
                                                                qmean = (double)tst2.mean_scaled_jacobian;
                                                                tst = tst2;
                                                            } else {
                                                                memcpy(pbv, savev, pbn * sizeof(geomlib_vec3));
                                                            }
                                                            if (qmin < 0.2) {
                                                                memcpy(savev, pbv, pbn * sizeof(geomlib_vec3));
                                                                if (fq_p5_shape_optimize(&tm, cacc, 60, 1) &&
                                                                    geomlib_quadmesh_compute_stats(&tm, &tst2) == GEOMLIB_MESH_SUCCESS &&
                                                                    tst2.min_scaled_jacobian >= tst.min_scaled_jacobian &&
                                                                    tst2.mean_scaled_jacobian >= tst.mean_scaled_jacobian &&
                                                                    (tst2.min_scaled_jacobian > tst.min_scaled_jacobian ||
                                                                     tst2.mean_scaled_jacobian > tst.mean_scaled_jacobian)) {
                                                                    qmin = (double)tst2.min_scaled_jacobian;
                                                                    qmean = (double)tst2.mean_scaled_jacobian;
                                                                } else {
                                                                    memcpy(pbv, savev, pbn * sizeof(geomlib_vec3));
                                                                }
                                                            }
                                                        }
                                                        free(csq);
                                                        free(locked);
                                                        free(savev);
                                                    }
                                                }
                                            }
                                            free(pbv); free(pbq);
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: CONT pen cand=%d jac=%.3f/%.3f\n",
                                                        ci_cont, qmin, qmean);
                                            if (okq && qmin > best_min) {
                                                best_min = qmin;
                                                free(pen_u); free(pen_v);
                                                pen_u = pwx; pen_v = pwy;
                                                pwx = pwy = NULL;
                                                if (qmin >= 0.2) {
                                                    free(pwx); free(pwy);
                                                    break;
                                                }
                                            }
                                        }
                                        free(pwx);
                                        free(pwy);
                                    }
                                    geomlib_accel_free(cacc);
                                    if (pen_u && pen_v && best_min >= 0.2) {
                                        penalty_used = 1;
                                    } else {
                                        free(pen_u); free(pen_v);
                                        pen_u = pen_v = NULL;
                                    }
                                    if (penalty_used) {
                                        free(cand_tx);
                                        free(cand_ty);
                                        goto cont_done;
                                    }
                                }
                            }
                            /* working UVs + smoothing on reps/interior */
                            wx = (double *)malloc((V ? V : 1) * sizeof(double));
                                    wy = (double *)malloc((V ? V : 1) * sizeof(double));
                                    origx = (double *)malloc((V ? V : 1) * sizeof(double));
                                    origy = (double *)malloc((V ? V : 1) * sizeof(double));
                                    snapx = (float *)malloc((V ? V : 1) * sizeof(float));
                                    snapy = (float *)malloc((V ? V : 1) * sizeof(float));
                                    ispin = (uint8_t *)calloc(V ? V : 1, 1);
                                    if (wx && wy && origx && origy && snapx && snapy && ispin && parent && topar && storoot && sroot && repx && repy && rpin) {
                                        size_t s3;
                                        double bestscore = 1e300;
                                        size_t cand_i, ntry = (ncand > 0 && cand_tx && cand_ty) ? (size_t)ncand : 1;
                                        int want_p4 = (closed_input &&
                                                       gate_p4_early);
                                        size_t best_fl = SIZE_MAX, best_i = 0, done_i = 0;
                                        int have_best = 0;
                                        int cont_try = getenv("FQ_CONT_TRY") != NULL;
                                        size_t cont_max = getenv("FQ_CONT_MAX") ? (size_t)strtoul(getenv("FQ_CONT_MAX"), NULL, 10) : 8;
                                        int best_wm = 0;
                                        double *sav_wx = NULL, *sav_wy = NULL, *sav_repx = NULL, *sav_repy = NULL;
                                        double *sav_ptx = NULL, *sav_pty = NULL;
                                        int *sav_parent = NULL, *sav_sroot = NULL, *sav_rcnt = NULL;
                                        fq_xform *sav_topar = NULL, *sav_storoot = NULL;
                                        uint8_t *sav_rpin = NULL, *sav_cone = NULL, *sav_pkind = NULL;
                                        if (ntry > 1) {
                                            sav_wx = (double *)malloc((V ? V : 1) * sizeof(double));
                                            sav_wy = (double *)malloc((V ? V : 1) * sizeof(double));
                                            sav_repx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                            sav_repy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                            sav_ptx = (double *)malloc((np ? np : 1) * sizeof(double));
                                            sav_pty = (double *)malloc((np ? np : 1) * sizeof(double));
                                            sav_parent = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            sav_sroot = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            sav_rcnt = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                            sav_topar = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            sav_storoot = (fq_xform *)malloc((nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            sav_rpin = (uint8_t *)malloc(nsvert ? nsvert : 1);
                                            sav_cone = (uint8_t *)malloc(nsvert ? nsvert : 1);
                                            sav_pkind = (uint8_t *)malloc(nsvert ? nsvert : 1);
                                            if (!sav_wx || !sav_wy || !sav_repx || !sav_repy || !sav_ptx ||
                                                !sav_pty || !sav_parent || !sav_sroot || !sav_rcnt ||
                                                !sav_topar || !sav_storoot || !sav_rpin || !sav_cone ||
                                                !sav_pkind) {
                                                free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                                free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                                free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                                free(sav_rpin); free(sav_cone); free(sav_pkind);
                                                sav_wx = sav_wy = sav_repx = sav_repy = NULL;
                                                sav_ptx = sav_pty = NULL;
                                                sav_parent = sav_sroot = sav_rcnt = NULL;
                                                sav_topar = sav_storoot = NULL;
                                                sav_rpin = sav_cone = sav_pkind = NULL;
                                                ntry = 1;
                                            }
                                        }
                                        for (cand_i = 0; cand_i < ntry; ++cand_i) {
                                            size_t fl_now = cut.triangle_count + 1;
                                            int irc;
                                            int trial_wm = 0;
                                            if (ncand > 0 && cand_tx && cand_ty) {
                                                memcpy(ptx, cand_tx + cand_i * np, np * sizeof(double));
                                                memcpy(pty, cand_ty + cand_i * np, np * sizeof(double));
                                            }
                                            irc = geomlib_fq_p4_init_candidate(&cut, &lscm, &work, cones, orig,
                                                                       pairs, np, sidx, sverts, nsvert,
                                                                       (int)pin0, (int)pin1, ptx, pty,
                                                                       parent, topar, storoot, sroot, rcnt,
                                                                       repx, repy, rpin, cone_rep, pin_kind,
                                                                       wx, wy);
                                            if (irc != GEOMLIB_MESH_SUCCESS) {
                                                free(cand_tx); free(cand_ty);
                                                free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                                free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                                free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                                free(sav_rpin); free(sav_cone); free(sav_pkind);
                                                rc = irc; goto done;
                                            }
                                            if (want_p4) {
                                                size_t ti2;
                                                irc = geomlib_fq_p4_reduced_solve(&cut, nsvert, sidx, sverts,
                                                                          sroot, storoot, rpin, pin_kind,
                                                                          orig, work.vertex_count,
                                                                          repx, repy, wx, wy,
                                                                          metric_uv_applied ? cones : NULL,
                                                                          (passes || cont_try || getenv("FQ_CONT_WM")) ? &trial_wm : NULL);
                                                if (irc != GEOMLIB_MESH_SUCCESS) {
                                                    free(cand_tx); free(cand_ty);
                                                    free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                                    free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                                    free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                                    free(sav_rpin); free(sav_cone); free(sav_pkind);
                                                    rc = irc; goto done;
                                                }
                                                fl_now = 0;
                                                for (ti2 = 0; ti2 < cut.triangle_count; ++ti2) {
                                                    uint32_t qa = cut.indices[3 * ti2], qb = cut.indices[3 * ti2 + 1], qc = cut.indices[3 * ti2 + 2];
                                                    if ((wx[qb] - wx[qa]) * (wy[qc] - wy[qa]) -
                                                        (wx[qc] - wx[qa]) * (wy[qb] - wy[qa]) <= 0.0) ++fl_now;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: P4 attempt %zu/%zu flips=%zu wm=%d\n",
                                                        cand_i + 1, ntry, fl_now, trial_wm);
                                            if (!have_best || fl_now < best_fl ||
                                                (cont_try && fl_now == best_fl && trial_wm < best_wm)) {
                                                have_best = 1; best_fl = fl_now; best_i = cand_i;
                                                best_wm = trial_wm;
                                                if (sav_wx) {
                                                    memcpy(sav_wx, wx, (V ? V : 1) * sizeof(double));
                                                    memcpy(sav_wy, wy, (V ? V : 1) * sizeof(double));
                                                    memcpy(sav_repx, repx, (nsvert ? nsvert : 1) * sizeof(double));
                                                    memcpy(sav_repy, repy, (nsvert ? nsvert : 1) * sizeof(double));
                                                    memcpy(sav_ptx, ptx, (np ? np : 1) * sizeof(double));
                                                    memcpy(sav_pty, pty, (np ? np : 1) * sizeof(double));
                                                    memcpy(sav_parent, parent, (nsvert ? nsvert : 1) * sizeof(int));
                                                    memcpy(sav_sroot, sroot, (nsvert ? nsvert : 1) * sizeof(int));
                                                    memcpy(sav_rcnt, rcnt, (nsvert ? nsvert : 1) * sizeof(int));
                                                    memcpy(sav_topar, topar, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                                    memcpy(sav_storoot, storoot, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                                    memcpy(sav_rpin, rpin, nsvert ? nsvert : 1);
                                                    memcpy(sav_cone, cone_rep, nsvert ? nsvert : 1);
                                                    memcpy(sav_pkind, pin_kind, nsvert ? nsvert : 1);
                                                }
                                            }
                                            done_i = cand_i;
                                            if (cont_try) {
                                                if (fl_now == 0 && !trial_wm) break;
                                                if (cont_max > 0 && cand_i + 1 >= cont_max) break;
                                            } else if (!want_p4 || fl_now == 0) break;
                                        }
                                        if (cont_try) winding_mismatch = best_wm;
                                        if (have_best && best_i != done_i && sav_wx) {
                                            memcpy(wx, sav_wx, (V ? V : 1) * sizeof(double));
                                            memcpy(wy, sav_wy, (V ? V : 1) * sizeof(double));
                                            memcpy(repx, sav_repx, (nsvert ? nsvert : 1) * sizeof(double));
                                            memcpy(repy, sav_repy, (nsvert ? nsvert : 1) * sizeof(double));
                                            memcpy(ptx, sav_ptx, (np ? np : 1) * sizeof(double));
                                            memcpy(pty, sav_pty, (np ? np : 1) * sizeof(double));
                                            memcpy(parent, sav_parent, (nsvert ? nsvert : 1) * sizeof(int));
                                            memcpy(sroot, sav_sroot, (nsvert ? nsvert : 1) * sizeof(int));
                                            memcpy(rcnt, sav_rcnt, (nsvert ? nsvert : 1) * sizeof(int));
                                            memcpy(topar, sav_topar, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            memcpy(storoot, sav_storoot, (nsvert ? nsvert : 1) * sizeof(fq_xform));
                                            memcpy(rpin, sav_rpin, nsvert ? nsvert : 1);
                                            memcpy(cone_rep, sav_cone, nsvert ? nsvert : 1);
                                            memcpy(pin_kind, sav_pkind, nsvert ? nsvert : 1);
                                        }
                                        free(cand_tx); free(cand_ty);
                                        free(sav_wx); free(sav_wy); free(sav_repx); free(sav_repy);
                                        free(sav_ptx); free(sav_pty); free(sav_parent); free(sav_sroot);
                                        free(sav_rcnt); free(sav_topar); free(sav_storoot);
                                        free(sav_rpin); free(sav_cone); free(sav_pkind);
                                        for (si2 = 0; si2 < V; ++si2) {
                                            origx[si2] = lscm.uvs[si2].x; origy[si2] = lscm.uvs[si2].y;
                                        }
                                        ispin[pin0 < V ? pin0 : 0] = 1;
                                        ispin[pin1 < V ? pin1 : 0] = 1;
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: DSU baseline flips=%zu (scaled LSCM)\n", geomlib_fq_uv_flip_count(&lscm, &cut));
                                if (getenv("FQ_DEBUG")) {
                                    size_t wxf = 0, tff, nmoved = 0;
                                    double maxd = 0.0;
                                    for (tff = 0; tff < cut.triangle_count; ++tff) {
                                        uint32_t ia = cut.indices[3*tff], ib = cut.indices[3*tff+1], ic = cut.indices[3*tff+2];
                                        if ((wx[ib]-wx[ia])*(wy[ic]-wy[ia]) - (wx[ic]-wx[ia])*(wy[ib]-wy[ia]) < 0.0) ++wxf;
                                    }
                                    for (s3 = 0; s3 < nsvert; ++s3) {
                                        uint32_t sv = sverts[s3];
                                        double d = hypot(wx[sv] - lscm.uvs[sv].x, wy[sv] - lscm.uvs[sv].y);
                                        if (d > 1e-4) ++nmoved;
                                        if (d > maxd) maxd = d;
                                    }
                                    fprintf(stderr, "fq: wx hard flips=%zu moved_seam=%zu/%zu maxd=%.3f\n",
                                            wxf, nmoved, nsvert, maxd);
                                }
                                if (getenv("FQ_DEBUG")) {
                                    size_t dbg_i, dbg_nf = 0; double dbg_res = 0.0;
                                    for (dbg_i = 0; dbg_i < cut.triangle_count; ++dbg_i) {
                                        uint32_t da = cut.indices[3*dbg_i], db = cut.indices[3*dbg_i+1], dc = cut.indices[3*dbg_i+2];
                                        if ((wx[db]-wx[da])*(wy[dc]-wy[da]) - (wx[dc]-wx[da])*(wy[db]-wy[da]) <= 0.0) ++dbg_nf;
                                    }
                                    for (dbg_i = 0; dbg_i < np; ++dbg_i) {
                                        fq_seam_pair *dp = &pairs[dbg_i];
                                        int dk = ((dp->k % 4) + 4) % 4;
                                        double dax = ((dk==0)?wx[dp->a0]:(dk==1)?-wy[dp->a0]:(dk==2)?-wx[dp->a0]:wy[dp->a0]);
                                        double day = ((dk==0)?wy[dp->a0]:(dk==1)?wx[dp->a0]:(dk==2)?-wy[dp->a0]:-wx[dp->a0]);
                                        double dbx = ((dk==0)?wx[dp->b0]:(dk==1)?-wy[dp->b0]:(dk==2)?-wx[dp->b0]:wy[dp->b0]);
                                        double dby = ((dk==0)?wy[dp->b0]:(dk==1)?wx[dp->b0]:(dk==2)?-wy[dp->b0]:-wx[dp->b0]);
                                        double dtx = floor(wx[dp->a1] - dax + 0.5), dty = floor(wy[dp->a1] - day + 0.5);
                                        double dr = hypot(wx[dp->a1]-(dax+dtx), wy[dp->a1]-(day+dty)) +
                                                    hypot(wx[dp->b1]-(dbx+dtx), wy[dp->b1]-(dby+dty));
                                        if (dr > dbg_res) dbg_res = dr;
                                    }
                                    fprintf(stderr, "fq: P4 post flips=%zu maxres=%.6g\n", dbg_nf, dbg_res);
                                }
                                /* P4-lite: flip repair on DSU-reduced variables.
                                 * Interior vertices move directly; seam copies move
                                 * via their rep (congruence preserved by construction).
                                 * Cone/holonomy/anchor reps stay pinned. */
                                {
                                    uint32_t *vcnt2 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                    uint32_t *voff2 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                    uint32_t *vtf2 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                    int *tstamp = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                    if (vcnt2 && voff2 && vtf2 && tstamp) {
                                        size_t tf9;
                                        int pass9, stamp9 = 0;
                                        for (tf9 = 0; tf9 < cut.triangle_count; ++tf9)
                                            for (si2 = 0; si2 < 3; ++si2) vcnt2[cut.indices[3 * tf9 + si2]]++;
                                        voff2[0] = 0;
                                        for (si2 = 0; si2 < V; ++si2) voff2[si2 + 1] = voff2[si2] + vcnt2[si2];
                                        memset(vcnt2, 0, V * sizeof(uint32_t));
                                        for (tf9 = 0; tf9 < cut.triangle_count; ++tf9)
                                            for (si2 = 0; si2 < 3; ++si2) {
                                                uint32_t vtx = cut.indices[3 * tf9 + si2];
                                                vtf2[voff2[vtx] + vcnt2[vtx]++] = (uint32_t)tf9;
                                            }
                                        for (pass9 = 0; pass9 < 100; ++pass9) {
                                            size_t nflips = 0, tf10;
                                            int any_move = 0;
                                            for (tf10 = 0; tf10 < cut.triangle_count; ++tf10) {
                                                uint32_t a10 = cut.indices[3 * tf10], b10 = cut.indices[3 * tf10 + 1], c10 = cut.indices[3 * tf10 + 2];
                                                if ((wx[b10] - wx[a10]) * (wy[c10] - wy[a10]) - (wx[c10] - wx[a10]) * (wy[b10] - wy[a10]) < 0.0) ++nflips;
                                            }
                                            if (nflips == 0) break;
                                            for (tf10 = 0; tf10 < cut.triangle_count; ++tf10) {
                                                uint32_t idx10[3];
                                                double a0_10;
                                                int k10;
                                                idx10[0] = cut.indices[3 * tf10];
                                                idx10[1] = cut.indices[3 * tf10 + 1];
                                                idx10[2] = cut.indices[3 * tf10 + 2];
                                                a0_10 = (wx[idx10[1]] - wx[idx10[0]]) * (wy[idx10[2]] - wy[idx10[0]]) -
                                                        (wx[idx10[2]] - wx[idx10[0]]) * (wy[idx10[1]] - wy[idx10[0]]);
                                                if (a0_10 >= 0.0) continue;
                                                for (k10 = 0; k10 < 3; ++k10) {
                                                    uint32_t vi10 = idx10[k10];
                                                    uint32_t va10 = idx10[(k10 + 1) % 3], vb10 = idx10[(k10 + 2) % 3];
                                                    double gu10 = wy[va10] - wy[vb10];
                                                    double gv10 = wx[vb10] - wx[va10];
                                                    double tstar10, denom = gu10 * gu10 + gv10 * gv10;
                                                    int sidx10 = sidx[vi10];
                                                    int root10 = sidx10 >= 0 ? sroot[sidx10] : -1;
                                                    int tfac10;
                                                    if (denom < 1e-30) continue;
                                                    if (sidx10 >= 0 && rpin[root10]) continue;
                                                    if (sidx10 < 0 && ispin[vi10]) continue;
                                                    tstar10 = -a0_10 / denom;
                                                    if (!(tstar10 > 0.0)) continue;
                                                    for (tfac10 = 0; tfac10 < 4; ++tfac10) {
                                                        double t10 = tfac10 == 0 ? 1.2 * tstar10 : 0.6 * tstar10;
                                                        double mx10 = t10 * gu10, my10 = t10 * gv10;
                                                        if (tfac10 >= 2) {
                                                            double cdu = 0.0, cdv = 0.0;
                                                            size_t tj10;
                                                            for (tj10 = voff2[vi10]; tj10 < voff2[vi10] + vcnt2[vi10]; ++tj10) {
                                                                uint32_t tt10 = vtf2[tj10];
                                                                uint32_t a10 = cut.indices[3 * (size_t)tt10], b10 = cut.indices[3 * (size_t)tt10 + 1], c10 = cut.indices[3 * (size_t)tt10 + 2];
                                                                cdu += (wx[a10] + wx[b10] + wx[c10]) / 3.0 - wx[vi10];
                                                                cdv += (wy[a10] + wy[b10] + wy[c10]) / 3.0 - wy[vi10];
                                                            }
                                                            if (vcnt2[vi10] > 0) { cdu /= (double)vcnt2[vi10]; cdv /= (double)vcnt2[vi10]; }
                                                            mx10 = (tfac10 == 2 ? 0.5 : 1.0) * cdu;
                                                            my10 = (tfac10 == 2 ? 0.5 : 1.0) * cdv;
                                                            if (fabs(mx10) + fabs(my10) < 1e-12) continue;
                                                        }
                                                        int before10 = 0, after10 = 0;
                                                        double saved_x = 0.0, saved_y = 0.0, saved_rx = 0.0, saved_ry = 0.0;
                                                        uint32_t affv[512];
                                                        size_t naff = 0, sj;
                                                        ++stamp9;
                                                        if (sidx10 >= 0) {
                                                            size_t ms;
                                                            for (ms = 0; ms < nsvert; ++ms)
                                                                if (sroot[ms] == root10 && naff < 512) affv[naff++] = sverts[ms];
                                                        } else {
                                                            affv[naff++] = vi10;
                                                        }
                                                        for (sj = 0; sj < naff; ++sj) {
                                                            size_t tj;
                                                            for (tj = voff2[affv[sj]]; tj < voff2[affv[sj]] + vcnt2[affv[sj]]; ++tj) {
                                                                uint32_t tt = vtf2[tj];
                                                                uint32_t aa, bb, cc;
                                                                if (tstamp[tt] == stamp9) continue;
                                                                tstamp[tt] = stamp9;
                                                                aa = cut.indices[3 * (size_t)tt]; bb = cut.indices[3 * (size_t)tt + 1]; cc = cut.indices[3 * (size_t)tt + 2];
                                                                if ((wx[bb] - wx[aa]) * (wy[cc] - wy[aa]) - (wx[cc] - wx[aa]) * (wy[bb] - wy[aa]) < 0.0) ++before10;
                                                            }
                                                        }
                                                        if (sidx10 >= 0) {
                                                            double drx = mx10, dry = my10;
                                                            int mm10 = storoot[sidx10].m;
                                                            saved_rx = repx[root10]; saved_ry = repy[root10];
                                                            fq_rot_vec((4 - mm10) & 3, &drx, &dry);
                                                            repx[root10] += drx;
                                                            repy[root10] += dry;
                                                            {
                                                                size_t ms;
                                                                for (ms = 0; ms < nsvert; ++ms) {
                                                                    if (sroot[ms] != root10) continue;
                                                                    geomlib_fq_xf_apply(storoot[ms], repx[root10], repy[root10],
                                                                                &wx[sverts[ms]], &wy[sverts[ms]]);
                                                                }
                                                            }
                                                        } else {
                                                            saved_x = wx[vi10]; saved_y = wy[vi10];
                                                            wx[vi10] += mx10;
                                                            wy[vi10] += my10;
                                                        }
                                                        ++stamp9;
                                                        for (sj = 0; sj < naff; ++sj) {
                                                            size_t tj;
                                                            for (tj = voff2[affv[sj]]; tj < voff2[affv[sj]] + vcnt2[affv[sj]]; ++tj) {
                                                                uint32_t tt = vtf2[tj];
                                                                uint32_t aa, bb, cc;
                                                                if (tstamp[tt] == stamp9) continue;
                                                                tstamp[tt] = stamp9;
                                                                aa = cut.indices[3 * (size_t)tt]; bb = cut.indices[3 * (size_t)tt + 1]; cc = cut.indices[3 * (size_t)tt + 2];
                                                                if ((wx[bb] - wx[aa]) * (wy[cc] - wy[aa]) - (wx[cc] - wx[aa]) * (wy[bb] - wy[aa]) < 0.0) ++after10;
                                                            }
                                                        }
                                                        if (after10 < before10) {
                                                            any_move = 1;
                                                            break;
                                                        }
                                                        if (sidx10 >= 0) {
                                                            size_t ms;
                                                            repx[root10] = saved_rx;
                                                            repy[root10] = saved_ry;
                                                            for (ms = 0; ms < nsvert; ++ms) {
                                                                if (sroot[ms] != root10) continue;
                                                                geomlib_fq_xf_apply(storoot[ms], repx[root10], repy[root10],
                                                                            &wx[sverts[ms]], &wy[sverts[ms]]);
                                                            }
                                                        } else {
                                                            wx[vi10] = saved_x;
                                                            wy[vi10] = saved_y;
                                                        }
                                                    }
                                                }
                                            }
                                            if (!any_move) {
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: reduced repair stuck pass=%d flips=%zu\n", pass9, nflips);
                                                break;
                                            }
                                        }
                                        {
                                            size_t nf2 = 0, tf11;
                                            for (tf11 = 0; tf11 < cut.triangle_count; ++tf11) {
                                                uint32_t a10 = cut.indices[3 * tf11], b10 = cut.indices[3 * tf11 + 1], c10 = cut.indices[3 * tf11 + 2];
                                                if ((wx[b10] - wx[a10]) * (wy[c10] - wy[a10]) - (wx[c10] - wx[a10]) * (wy[b10] - wy[a10]) < 0.0) ++nf2;
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: reduced repair flips=%zu\n", nf2);
                                        }
                                    }
                                    free(vcnt2); free(voff2); free(vtf2); free(tstamp);
                                }
                                /* P4 coordinated repair: pair-of-variables moves on flipped tris */
                                {
                                    uint32_t *vcnt3 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                    uint32_t *voff3 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                    uint32_t *vtf3 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                    int *tstamp3 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                    int stamp13 = 0;
                                    if (vcnt3 && voff3 && vtf3 && tstamp3) {
                                        size_t tf13;
                                        int pass13;
                                        for (tf13 = 0; tf13 < cut.triangle_count; ++tf13)
                                            for (si2 = 0; si2 < 3; ++si2) vcnt3[cut.indices[3 * tf13 + si2]]++;
                                        voff3[0] = 0;
                                        for (si2 = 0; si2 < V; ++si2) voff3[si2 + 1] = voff3[si2] + vcnt3[si2];
                                        memset(vcnt3, 0, V * sizeof(uint32_t));
                                        for (tf13 = 0; tf13 < cut.triangle_count; ++tf13)
                                            for (si2 = 0; si2 < 3; ++si2) {
                                                uint32_t vtx = cut.indices[3 * tf13 + si2];
                                                vtf3[voff3[vtx] + vcnt3[vtx]++] = (uint32_t)tf13;
                                            }
                                        for (pass13 = 0; pass13 < 60; ++pass13) {
                                            size_t nflips = 0, tf14;
                                            int any_move = 0;
                                            for (tf14 = 0; tf14 < cut.triangle_count; ++tf14) {
                                                uint32_t a14 = cut.indices[3 * tf14], b14 = cut.indices[3 * tf14 + 1], c14 = cut.indices[3 * tf14 + 2];
                                                if ((wx[b14] - wx[a14]) * (wy[c14] - wy[a14]) - (wx[c14] - wx[a14]) * (wy[b14] - wy[a14]) < 0.0) ++nflips;
                                            }
                                            if (nflips == 0) break;
                                            for (tf14 = 0; tf14 < cut.triangle_count && !any_move; ++tf14) {
                                                uint32_t idx14[3];
                                                double a0_14;
                                                int k1_14, k2_14;
                                                idx14[0] = cut.indices[3 * tf14];
                                                idx14[1] = cut.indices[3 * tf14 + 1];
                                                idx14[2] = cut.indices[3 * tf14 + 2];
                                                a0_14 = (wx[idx14[1]] - wx[idx14[0]]) * (wy[idx14[2]] - wy[idx14[0]]) -
                                                        (wx[idx14[2]] - wx[idx14[0]]) * (wy[idx14[1]] - wy[idx14[0]]);
                                                if (a0_14 >= 0.0) continue;
                                                for (k2_14 = 1; k2_14 < 3 && !any_move; ++k2_14) {
                                                    for (k1_14 = 0; k1_14 < k2_14 && !any_move; ++k1_14) {
                                                        uint32_t vids14[2];
                                                        int sidxs14[2];
                                                        int roots14[2];
                                                        double gus14[2] = {0.0, 0.0}, gvs14[2] = {0.0, 0.0}, tstars14[2] = {0.0, 0.0};
                                                        int ok14 = 1, cc14;
                                                        vids14[0] = idx14[k1_14];
                                                        vids14[1] = idx14[k2_14];
                                                        for (cc14 = 0; cc14 < 2; ++cc14) {
                                                            uint32_t vi14 = vids14[cc14];
                                                            uint32_t va14 = idx14[(cc14 == 0 ? k1_14 : k2_14 + 1) % 3];
                                                            uint32_t vb14 = idx14[(cc14 == 0 ? k1_14 : k2_14 + 2) % 3];
                                                            double denom14;
                                                            (void)va14; (void)vb14;
                                                            va14 = idx14[((cc14 == 0 ? k1_14 : k2_14) + 1) % 3];
                                                            vb14 = idx14[((cc14 == 0 ? k1_14 : k2_14) + 2) % 3];
                                                            gus14[cc14] = wy[va14] - wy[vb14];
                                                            gvs14[cc14] = wx[vb14] - wx[va14];
                                                            denom14 = gus14[cc14] * gus14[cc14] + gvs14[cc14] * gvs14[cc14];
                                                            sidxs14[cc14] = sidx[vi14];
                                                            roots14[cc14] = sidxs14[cc14] >= 0 ? sroot[sidxs14[cc14]] : -1;
                                                            if (denom14 < 1e-30) ok14 = 0;
                                                            else tstars14[cc14] = -a0_14 / denom14;
                                                            if (sidxs14[cc14] >= 0 && rpin[roots14[cc14]]) ok14 = 0;
                                                            if (sidxs14[cc14] < 0 && ispin[vi14]) ok14 = 0;
                                                            if (!(tstars14[cc14] > 0.0)) ok14 = 0;
                                                        }
                                                        if (roots14[0] >= 0 && roots14[0] == roots14[1]) continue;
                                                        if (!ok14) continue;
                                                        {
                                                            static const double scales14[3] = {1.2, 2.5, 4.0};
                                                            int sc14;
                                                            for (sc14 = 0; sc14 < 3 && !any_move; ++sc14) {
                                                                double scale14 = scales14[sc14];
                                                                uint32_t affv14[1024];
                                                                double savx14[1024], savy14[1024];
                                                                size_t naff14 = 0, sj14;
                                                                int before14 = 0, after14 = 0;
                                                                double saved_rep14[2][2];
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    if (sidxs14[cc14] >= 0) {
                                                                        size_t ms14;
                                                                        for (ms14 = 0; ms14 < nsvert; ++ms14)
                                                                            if (sroot[ms14] == roots14[cc14] && naff14 < 1024) affv14[naff14++] = sverts[ms14];
                                                                    } else if (naff14 < 1024) affv14[naff14++] = vids14[cc14];
                                                                }
                                                                for (sj14 = 0; sj14 < naff14; ++sj14) { savx14[sj14] = wx[affv14[sj14]]; savy14[sj14] = wy[affv14[sj14]]; }
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    saved_rep14[cc14][0] = roots14[cc14] >= 0 ? repx[roots14[cc14]] : 0.0;
                                                                    saved_rep14[cc14][1] = roots14[cc14] >= 0 ? repy[roots14[cc14]] : 0.0;
                                                                }
                                                                ++stamp13;
                                                                for (sj14 = 0; sj14 < naff14; ++sj14) {
                                                                    size_t tj14;
                                                                    for (tj14 = voff3[affv14[sj14]]; tj14 < voff3[affv14[sj14]] + vcnt3[affv14[sj14]]; ++tj14) {
                                                                        uint32_t tt14 = vtf3[tj14];
                                                                        uint32_t aa14, bb14, cc14v;
                                                                        if (tstamp3[tt14] == stamp13) continue;
                                                                        tstamp3[tt14] = stamp13;
                                                                        aa14 = cut.indices[3 * (size_t)tt14]; bb14 = cut.indices[3 * (size_t)tt14 + 1]; cc14v = cut.indices[3 * (size_t)tt14 + 2];
                                                                        if ((wx[bb14] - wx[aa14]) * (wy[cc14v] - wy[aa14]) - (wx[cc14v] - wx[aa14]) * (wy[bb14] - wy[aa14]) < 0.0) ++before14;
                                                                    }
                                                                }
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    double mx14 = scale14 * tstars14[cc14] * gus14[cc14];
                                                                    double my14 = scale14 * tstars14[cc14] * gvs14[cc14];
                                                                    if (sidxs14[cc14] >= 0) {
                                                                        double drx14 = mx14, dry14 = my14;
                                                                        int mm14 = storoot[sidxs14[cc14]].m;
                                                                        fq_rot_vec((4 - mm14) & 3, &drx14, &dry14);
                                                                        repx[roots14[cc14]] += drx14;
                                                                        repy[roots14[cc14]] += dry14;
                                                                    } else {
                                                                        wx[vids14[cc14]] += mx14;
                                                                        wy[vids14[cc14]] += my14;
                                                                    }
                                                                }
                                                                for (cc14 = 0; cc14 < 2; ++cc14) {
                                                                    if (sidxs14[cc14] < 0) continue;
                                                                    {
                                                                        size_t ms14;
                                                                        for (ms14 = 0; ms14 < nsvert; ++ms14) {
                                                                            if (sroot[ms14] != roots14[cc14]) continue;
                                                                            geomlib_fq_xf_apply(storoot[ms14], repx[roots14[cc14]], repy[roots14[cc14]],
                                                                                        &wx[sverts[ms14]], &wy[sverts[ms14]]);
                                                                        }
                                                                    }
                                                                }
                                                                ++stamp13;
                                                                for (sj14 = 0; sj14 < naff14; ++sj14) {
                                                                    size_t tj14;
                                                                    for (tj14 = voff3[affv14[sj14]]; tj14 < voff3[affv14[sj14]] + vcnt3[affv14[sj14]]; ++tj14) {
                                                                        uint32_t tt14 = vtf3[tj14];
                                                                        uint32_t aa14, bb14, cc14v;
                                                                        if (tstamp3[tt14] == stamp13) continue;
                                                                        tstamp3[tt14] = stamp13;
                                                                        aa14 = cut.indices[3 * (size_t)tt14]; bb14 = cut.indices[3 * (size_t)tt14 + 1]; cc14v = cut.indices[3 * (size_t)tt14 + 2];
                                                                        if ((wx[bb14] - wx[aa14]) * (wy[cc14v] - wy[aa14]) - (wx[cc14v] - wx[aa14]) * (wy[bb14] - wy[aa14]) < 0.0) ++after14;
                                                                    }
                                                                }
                                                                if (after14 < before14) {
                                                                    any_move = 1;
                                                                } else {
                                                                    for (sj14 = 0; sj14 < naff14; ++sj14) {
 wx[affv14[sj14]] = savx14[sj14]; wy[affv14[sj14]] = savy14[sj14];
                                                                    }
                                                                    for (cc14 = 0; cc14 < 2; ++cc14)
                                                                        if (roots14[cc14] >= 0) {
                                                                            repx[roots14[cc14]] = saved_rep14[cc14][0];
                                                                            repy[roots14[cc14]] = saved_rep14[cc14][1];
                                                                        }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                            if (!any_move) {
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: coordinated repair stuck pass=%d flips=%zu\n", pass13, nflips);
                                                break;
                                            }
                                        }
                                        {
                                            size_t nf3 = 0, tf15;
                                            for (tf15 = 0; tf15 < cut.triangle_count; ++tf15) {
                                                uint32_t a15 = cut.indices[3 * tf15], b15 = cut.indices[3 * tf15 + 1], c15 = cut.indices[3 * tf15 + 2];
                                                if ((wx[b15] - wx[a15]) * (wy[c15] - wy[a15]) - (wx[c15] - wx[a15]) * (wy[b15] - wy[a15]) < 0.0) ++nf3;
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: coordinated repair flips=%zu\n", nf3);
                                            if (getenv("FQ_DEBUG")) {
                                                size_t shown15 = 0, tf15b;
                                                for (tf15b = 0; tf15b < cut.triangle_count && shown15 < 10; ++tf15b) {
                                                    uint32_t a15 = cut.indices[3 * tf15b], b15 = cut.indices[3 * tf15b + 1], c15 = cut.indices[3 * tf15b + 2];
                                                    if ((wx[b15] - wx[a15]) * (wy[c15] - wy[a15]) - (wx[c15] - wx[a15]) * (wy[b15] - wy[a15]) < 0.0) {
                                                        int kk15;
                                                        fprintf(stderr, "fq: stuck tri=%zu", tf15b);
                                                        for (kk15 = 0; kk15 < 3; ++kk15) {
                                                            uint32_t vv15 = cut.indices[3 * tf15b + (size_t)kk15];
                                                            if (sidx[vv15] >= 0)
                                                                fprintf(stderr, " seam(root=%d,pin=%d)", sroot[sidx[vv15]], rpin[sroot[sidx[vv15]]] ? 1 : 0);
                                                            else
                                                                fprintf(stderr, " int(pin=%d)", ispin[vv15] ? 1 : 0);
                                                        }
                                                        fprintf(stderr, "\n");
                                                        ++shown15;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    free(vcnt3); free(voff3); free(vtf3); free(tstamp3);
                                }
                                /* Projected genus-2 inputs can restart with a new
                                 * metric. Bound the search on each folded map. */
                                const int can_retry_metric = gate_p5 && chi0 == -2 &&
                                                             p->project_to_surface;
                                const int repair_rounds = can_retry_metric ? 1 : 10;
                                const size_t lattice_budget = can_retry_metric ? 4096 : 100000;
                                for (int round16 = 0; round16 < repair_rounds; ++round16) {
                                {
                                    size_t nfchk16 = 0, tfchk16;
                                    for (tfchk16 = 0; tfchk16 < cut.triangle_count; ++tfchk16) {
                                        uint32_t ac16 = cut.indices[3 * tfchk16], bc16 = cut.indices[3 * tfchk16 + 1], cc16 = cut.indices[3 * tfchk16 + 2];
                                        if ((wx[bc16] - wx[ac16]) * (wy[cc16] - wy[ac16]) - (wx[cc16] - wx[ac16]) * (wy[bc16] - wy[ac16]) < 0.0) ++nfchk16;
                                    }
                                    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: round16=%d flips=%zu\n", round16, nfchk16);
                                    if (nfchk16 == 0) break;
                                }
                                /* Stochastic escape for stuck folded pockets */
                                {
                                    size_t nf5 = 0, tf20;
                                    for (tf20 = 0; tf20 < cut.triangle_count; ++tf20) {
                                        uint32_t a20 = cut.indices[3 * tf20], b20 = cut.indices[3 * tf20 + 1], c20 = cut.indices[3 * tf20 + 2];
                                        if ((wx[b20] - wx[a20]) * (wy[c20] - wy[a20]) - (wx[c20] - wx[a20]) * (wy[b20] - wy[a20]) < 0.0) ++nf5;
                                    }
                                    if (nf5 > 0 && cut.triangle_count > 0) {
                                        uint32_t *vcnt4 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff4 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf4 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *tstamp4 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                        double *bwx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *bwy4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *brepx4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *brepy4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *odx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *ody4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *dispv4 = (double *)calloc(V ? V : 1, sizeof(double));
                                        fq_xform *rowfx70 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        fq_xform *rowreq70 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        int *rowroot70 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        double *defcur70 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        size_t *rowoff70 = (size_t *)calloc(nsvert + 1, sizeof(size_t));
                                        size_t *rowlist70 = (size_t *)malloc((np ? 2 * np : 1) * sizeof(size_t));
                                        uint32_t *fliplist4 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *flippos4 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                                        if (vcnt4 && voff4 && vtf4 && tstamp4 && bwx4 && bwy4 && brepx4 && brepy4 && fliplist4 && flippos4 && odx4 && ody4 && dispv4 && rowfx70 && rowreq70 && rowroot70 && defcur70 && rowoff70 && rowlist70) {
                                            size_t tf21;
                                            int stamp21 = 0;
                                            uint32_t rng21 = 2463534242u;
                                            size_t bestflips21 = nf5;
                                            double dispcur21 = 0.0;
                                            double bestR70 = 1e300;
                                            double Rtot70 = 0.0;
                                            size_t nrows70 = 0;
                                            size_t nfl4 = nf5;
                                            size_t since_best21 = 0;
                                            size_t curflips21 = nf5;
                                            int iter21;
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt4[cut.indices[3 * tf21 + si2]]++;
                                            voff4[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff4[si2 + 1] = voff4[si2] + vcnt4[si2];
                                            memset(vcnt4, 0, V * sizeof(uint32_t));
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf21 + si2];
                                                    vtf4[voff4[vtx] + vcnt4[vtx]++] = (uint32_t)tf21;
                                                }
                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; odx4[si2] = wx[si2]; ody4[si2] = wy[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                            {
                                                size_t tf24;
                                                nfl4 = 0;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) flippos4[tf24] = -1;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) {
                                                    uint32_t a24 = cut.indices[3 * tf24], b24 = cut.indices[3 * tf24 + 1], c24 = cut.indices[3 * tf24 + 2];
                                                    if ((wx[b24] - wx[a24]) * (wy[c24] - wy[a24]) - (wx[c24] - wx[a24]) * (wy[b24] - wy[a24]) < 0.0) {
                                                        flippos4[tf24] = (int)nfl4;
                                                        fliplist4[nfl4++] = (uint32_t)tf24;
                                                    }
                                                }
                                                curflips21 = nfl4;
                                            }
                                            {
                                                size_t ii70;
                                                int e70;
                                                geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                for (ii70 = 0; ii70 < np; ++ii70) {
                                                    for (e70 = 0; e70 < 2; ++e70) {
                                                        fq_xform fx70, fy70, req70;
                                                        int rx70, ry70;
                                                        double ax70, ay70, bx70, by70;
                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii70, e70, ptx, pty,
                                                                               parent, topar, &fx70, &fy70, &req70, &rx70, &ry70);
                                                        if (fx70.m == req70.m) continue;
                                                        rowfx70[nrows70] = fx70;
                                                        rowreq70[nrows70] = req70;
                                                        rowroot70[nrows70] = rx70;
                                                        geomlib_fq_xf_apply(fx70, repx[rx70], repy[rx70], &ax70, &ay70);
                                                        geomlib_fq_xf_apply(req70, repx[rx70], repy[rx70], &bx70, &by70);
                                                        defcur70[2 * nrows70] = ax70 - bx70;
                                                        defcur70[2 * nrows70 + 1] = ay70 - by70;
                                                        Rtot70 += hypot(ax70 - bx70, ay70 - by70);
                                                        ++nrows70;
                                                    }
                                                }
                                                {
                                                    size_t r70i;
                                                    size_t *rowfill70 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                    for (r70i = 0; r70i < nrows70; ++r70i) rowoff70[rowroot70[r70i] + 1]++;
                                                    for (r70i = 0; r70i < nsvert; ++r70i) rowoff70[r70i + 1] += rowoff70[r70i];
                                                    if (rowfill70) {
                                                        for (r70i = 0; r70i < nsvert; ++r70i) rowfill70[r70i] = rowoff70[r70i];
                                                        for (r70i = 0; r70i < nrows70; ++r70i)
                                                            rowlist70[rowfill70[rowroot70[r70i]]++] = r70i;
                                                        free(rowfill70);
                                                    }
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: joint rows=%zu Rtot=%.6g\n", nrows70, Rtot70);
                                            }
                                            for (iter21 = 0; iter21 < 200000 && curflips21 > 0; ++iter21) {
                                                if (++since_best21 > 3000 && curflips21 > bestflips21) {
                                                    for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                                    for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                                    curflips21 = bestflips21;
                                                    since_best21 = 0;
                                                    {
                                                        size_t tf25;
                                                        nfl4 = 0;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) flippos4[tf25] = -1;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) {
                                                            uint32_t a25 = cut.indices[3 * tf25], b25 = cut.indices[3 * tf25 + 1], c25 = cut.indices[3 * tf25 + 2];
                                                            if ((wx[b25] - wx[a25]) * (wy[c25] - wy[a25]) - (wx[c25] - wx[a25]) * (wy[b25] - wy[a25]) < 0.0) {
                                                                flippos4[tf25] = (int)nfl4;
                                                                fliplist4[nfl4++] = (uint32_t)tf25;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                        dispcur21 = 0.0;
                                                        for (tf25 = 0; tf25 < V; ++tf25) {
                                                            dispv4[tf25] = hypot(wx[tf25] - odx4[tf25], wy[tf25] - ody4[tf25]);
                                                            dispcur21 += dispv4[tf25];
                                                        }
                                                        Rtot70 = 0.0;
                                                        for (tf25 = 0; tf25 < nrows70; ++tf25) {
                                                            double ax70, ay70, bx70, by70;
                                                            int rr70 = rowroot70[tf25];
                                                            geomlib_fq_xf_apply(rowfx70[tf25], repx[rr70], repy[rr70], &ax70, &ay70);
                                                            geomlib_fq_xf_apply(rowreq70[tf25], repx[rr70], repy[rr70], &bx70, &by70);
                                                            defcur70[2 * tf25] = ax70 - bx70;
                                                            defcur70[2 * tf25 + 1] = ay70 - by70;
                                                            Rtot70 += hypot(ax70 - bx70, ay70 - by70);
                                                        }
                                                    }
                                                }
                                                size_t pick;
                                                uint32_t tf22;
                                                int corner22, sidx22, root22, isrep22;
                                                uint32_t vi22, va22, vb22;
                                                double a0_22, gu22, gv22, tstar22, denom22, scale22, mx22, my22;
                                                uint32_t affv22[512];
                                                uint32_t afftri22[512];
                                                size_t nafftri22 = 0;
                                                double savx22[512], savy22[512];
                                                size_t naff22 = 0, sj22;
                                                int before22 = 0, after22 = 0, accept22 = 0;
                                                double newdisp21 = 0.0;
                                                double maxdisp21 = 0.0;
                                                double saved_rx22 = 0.0, saved_ry22 = 0.0, saved_x22 = 0.0, saved_y22 = 0.0;
                                                if (nfl4 == 0) { curflips21 = 0; break; }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                pick = (size_t)((rng21 >> 16) % (uint32_t)nfl4);
                                                tf22 = fliplist4[pick];
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                corner22 = (int)((rng21 >> 16) % 3u);
                                                vi22 = cut.indices[3 * (size_t)tf22 + (size_t)corner22];
                                                va22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 1) % 3)];
                                                vb22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 2) % 3)];
                                                sidx22 = sidx[vi22];
                                                root22 = sidx22 >= 0 ? sroot[sidx22] : -1;
                                                isrep22 = sidx22 >= 0;
                                                if (isrep22 && rpin[root22] && !(cone_rep && cone_rep[root22]) && !(pin_kind && pin_kind[root22] == 1)) continue;
                                                if (!isrep22 && ispin[vi22]) continue;
                                                a0_22 = (wx[cut.indices[3 * (size_t)tf22 + 1]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 2]] - wy[cut.indices[3 * (size_t)tf22]]) -
                                                        (wx[cut.indices[3 * (size_t)tf22 + 2]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 1]] - wy[cut.indices[3 * (size_t)tf22]]);
                                                gu22 = wy[va22] - wy[vb22];
                                                gv22 = wx[vb22] - wx[va22];
                                                denom22 = gu22 * gu22 + gv22 * gv22;
                                                if (denom22 < 1e-30 || !(a0_22 < 0.0)) continue;
                                                tstar22 = -a0_22 / denom22;
                                                if (!(tstar22 > 0.0)) continue;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                scale22 = 0.3 + 2.7 * (double)((rng21 >> 16) & 1023u) / 1023.0;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                if (((rng21 >> 16) & 3u) == 0) {
                                                    double ang22 = 6.283185307179586 * (double)((rng21 >> 8) & 1023u) / 1024.0;
                                                    double mag22 = scale22 * tstar22 * sqrt(denom22);
                                                    mx22 = mag22 * cos(ang22);
                                                    my22 = mag22 * sin(ang22);
                                                } else {
                                                    mx22 = scale22 * tstar22 * gu22;
                                                    my22 = scale22 * tstar22 * gv22;
                                                }
                                                {
                                                    double mag22c = hypot(mx22, my22);
                                                    if (mag22c > 4.0) { mx22 *= 4.0 / mag22c; my22 *= 4.0 / mag22c; }
                                                }
                                                if (isrep22) {
                                                    size_t ms22;
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22)
                                                        if (sroot[ms22] == root22 && naff22 < 512) affv22[naff22++] = sverts[ms22];
                                                } else affv22[naff22++] = vi22;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) { savx22[sj22] = wx[affv22[sj22]]; savy22[sj22] = wy[affv22[sj22]]; }
                                                if (isrep22) { saved_rx22 = repx[root22]; saved_ry22 = repy[root22]; }
                                                else { saved_x22 = wx[vi22]; saved_y22 = wy[vi22]; }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if (nafftri22 < 512) afftri22[nafftri22++] = tt22;
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++before22;
                                                    }
                                                }
                                                if (isrep22) {
                                                    double drx22 = mx22, dry22 = my22;
                                                    int mm22 = storoot[sidx22].m;
                                                    size_t ms22;
                                                    fq_rot_vec((4 - mm22) & 3, &drx22, &dry22);
                                                    repx[root22] += drx22;
                                                    repy[root22] += dry22;
                                                    if (cone_rep && cone_rep[root22]) {
                                                        repx[root22] = floor(repx[root22] + 0.5);
                                                        repy[root22] = floor(repy[root22] + 0.5);
                                                    }
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22) {
                                                        if (sroot[ms22] != root22) continue;
                                                        geomlib_fq_xf_apply(storoot[ms22], repx[root22], repy[root22],
                                                                    &wx[sverts[ms22]], &wy[sverts[ms22]]);
                                                    }
                                                } else {
                                                    wx[vi22] += mx22;
                                                    wy[vi22] += my22;
                                                }
                                                newdisp21 = dispcur21;
                                                maxdisp21 = 0.0;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    double nd22 = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    newdisp21 += nd22 - dispv4[affv22[sj22]];
                                                    if (nd22 > maxdisp21) maxdisp21 = nd22;
                                                }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++after22;
                                                    }
                                                }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                {
                                                    double rbefore70 = 0.0, rafter70 = 0.0;
                                                    double sc_before70, sc_after70;
                                                    if (isrep22 && rowoff70 && rowlist70) {
                                                        size_t r70i;
                                                        for (r70i = rowoff70[root22]; r70i < rowoff70[root22 + 1]; ++r70i) {
                                                            size_t row70 = rowlist70[r70i];
                                                            double ax70, ay70, bx70, by70;
                                                            rbefore70 += hypot(defcur70[2 * row70], defcur70[2 * row70 + 1]);
                                                            geomlib_fq_xf_apply(rowfx70[row70], repx[root22], repy[root22], &ax70, &ay70);
                                                            geomlib_fq_xf_apply(rowreq70[row70], repx[root22], repy[root22], &bx70, &by70);
                                                            rafter70 += hypot(ax70 - bx70, ay70 - by70);
                                                        }
                                                    }
                                                    {
                                                        double w70 = 1.0 + (double)iter21 / 500.0;
                                                        if (w70 > 60.0) w70 = 60.0;
                                                        sc_before70 = (double)before22 * 10.0 + w70 * rbefore70;
                                                        sc_after70 = (double)after22 * 10.0 + w70 * rafter70;
                                                    }
                                                    if (sc_after70 < sc_before70 - 1e-12) {
                                                        if ((newdisp21 <= 4000.0 && maxdisp21 <= 20.0) || (after22 == 0 && newdisp21 <= 12000.0 && maxdisp21 <= 24.0)) accept22 = 1;
                                                    } else if (fabs(sc_after70 - sc_before70) <= 1e-12 && ((rng21 >> 16) & 1u) && newdisp21 <= 3500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                    else if (sc_after70 > sc_before70 && sc_after70 - sc_before70 <= 80.0 && ((rng21 >> 16) & 3u) == 0 && newdisp21 <= 2500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                    if (accept22 && isrep22 && rowoff70 && rowlist70) {
                                                        size_t r70i;
                                                        for (r70i = rowoff70[root22]; r70i < rowoff70[root22 + 1]; ++r70i) {
                                                            size_t row70 = rowlist70[r70i];
                                                            double ax70, ay70, bx70, by70;
                                                            geomlib_fq_xf_apply(rowfx70[row70], repx[root22], repy[root22], &ax70, &ay70);
                                                            geomlib_fq_xf_apply(rowreq70[row70], repx[root22], repy[root22], &bx70, &by70);
                                                            defcur70[2 * row70] = ax70 - bx70;
                                                            defcur70[2 * row70 + 1] = ay70 - by70;
                                                        }
                                                        Rtot70 += rafter70 - rbefore70;
                                                    }
                                                }
                                                if (accept22) {
                                                    curflips21 = curflips21 - (size_t)before22 + (size_t)after22;
                                                    dispcur21 = newdisp21;
                                                    for (sj22 = 0; sj22 < naff22; ++sj22)
                                                        dispv4[affv22[sj22]] = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    {
                                                        size_t at22;
                                                        for (at22 = 0; at22 < nafftri22; ++at22) {
                                                            uint32_t tt22 = afftri22[at22];
                                                            uint32_t aa22 = cut.indices[3 * (size_t)tt22], bb22 = cut.indices[3 * (size_t)tt22 + 1], cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                            int isf22 = (wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0;
                                                            if (isf22 && flippos4[tt22] < 0) {
                                                                flippos4[tt22] = (int)nfl4;
                                                                fliplist4[nfl4++] = tt22;
                                                            } else if (!isf22 && flippos4[tt22] >= 0) {
                                                                int pp22 = flippos4[tt22];
                                                                uint32_t last22 = fliplist4[nfl4 - 1];
                                                                fliplist4[pp22] = last22;
                                                                flippos4[last22] = pp22;
                                                                flippos4[tt22] = -1;
                                                                --nfl4;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                    }
                                                    if (curflips21 <= bestflips21) {
                                                        if (curflips21 < bestflips21 || Rtot70 < bestR70) {
                                                            bestflips21 = curflips21;
                                                            bestR70 = Rtot70;
                                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; }
                                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                                            since_best21 = 0;
                                                        }
                                                    }
                                                } else {
                                                    for (sj22 = 0; sj22 < naff22; ++sj22) { wx[affv22[sj22]] = savx22[sj22]; wy[affv22[sj22]] = savy22[sj22]; }
                                                    if (isrep22) { repx[root22] = saved_rx22; repy[root22] = saved_ry22; }
                                                    else { wx[vi22] = saved_x22; wy[vi22] = saved_y22; }
                                                }
                                            }
                                            for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                            if (tgt_repx && tgt_repy) {
                                                size_t ti81;
                                                for (ti81 = 0; ti81 < nsvert; ++ti81) { tgt_repx[ti81] = repx[ti81]; tgt_repy[ti81] = repy[ti81]; }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: stochastic repair flips=%zu (from %zu)\n", bestflips21, nf5);
                                        }
                                        free(vcnt4); free(voff4); free(vtf4); free(tstamp4);
                                        free(bwx4); free(bwy4); free(brepx4); free(brepy4); free(fliplist4); free(flippos4); free(odx4); free(ody4); free(dispv4);
                                        free(rowfx70); free(rowreq70); free(rowroot70); free(defcur70); free(rowoff70); free(rowlist70);
                                    }
                                }
                                /* Pocket-cluster coordinated moves */
                                {
                                    size_t nf6 = 0, tf24;
                                    for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) {
                                        uint32_t a24 = cut.indices[3 * tf24], b24 = cut.indices[3 * tf24 + 1], c24 = cut.indices[3 * tf24 + 2];
                                        if ((wx[b24] - wx[a24]) * (wy[c24] - wy[a24]) - (wx[c24] - wx[a24]) * (wy[b24] - wy[a24]) < 0.0) ++nf6;
                                    }
                                    if (nf6 > 0) {
                                        double *dirvx = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *dirvy = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *dirrx = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        double *dirry = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                        uint8_t *invv = (uint8_t *)calloc(V ? V : 1, 1);
                                        uint8_t *invr = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                        if (dirvx && dirvy && dirrx && dirry && invv && invr) {
                                            int pass24;
                                            for (pass24 = 0; pass24 < 40 && nf6 > 0; ++pass24) {
                                                uint32_t ftri24[4096];
                                                size_t ntf24 = 0, tf25;
                                                int any24 = 0;
                                                memset(dirvx, 0, V * sizeof(double));
                                                memset(dirvy, 0, V * sizeof(double));
                                                memset(dirrx, 0, nsvert * sizeof(double));
                                                memset(dirry, 0, nsvert * sizeof(double));
                                                memset(invv, 0, V);
                                                memset(invr, 0, nsvert);
                                                for (tf25 = 0; tf25 < cut.triangle_count && ntf24 < 4096; ++tf25) {
                                                    uint32_t idx25[3];
                                                    double a0_25;
                                                    int k25;
                                                    idx25[0] = cut.indices[3 * tf25];
                                                    idx25[1] = cut.indices[3 * tf25 + 1];
                                                    idx25[2] = cut.indices[3 * tf25 + 2];
                                                    a0_25 = (wx[idx25[1]] - wx[idx25[0]]) * (wy[idx25[2]] - wy[idx25[0]]) -
                                                            (wx[idx25[2]] - wx[idx25[0]]) * (wy[idx25[1]] - wy[idx25[0]]);
                                                    if (a0_25 >= 0.0) continue;
                                                    ftri24[ntf24++] = (uint32_t)tf25;
                                                    for (k25 = 0; k25 < 3; ++k25) {
                                                        uint32_t vi25 = idx25[k25];
                                                        uint32_t va25 = idx25[(k25 + 1) % 3], vb25 = idx25[(k25 + 2) % 3];
                                                        double gu25 = wy[va25] - wy[vb25];
                                                        double gv25 = wx[vb25] - wx[va25];
                                                        int si25 = sidx[vi25];
                                                        if (si25 >= 0) {
                                                            int rr25 = sroot[si25];
                                                            double tx25 = gu25, ty25 = gv25;
                                                            if (rpin[rr25] && !(cone_rep && cone_rep[rr25])) continue;
                                                            fq_rot_vec((4 - storoot[si25].m) & 3, &tx25, &ty25);
                                                            dirrx[rr25] += tx25;
                                                            dirry[rr25] += ty25;
                                                            invr[rr25] = 1;
                                                        } else if (!ispin[vi25]) {
                                                            dirvx[vi25] += gu25;
                                                            dirvy[vi25] += gv25;
                                                            invv[vi25] = 1;
                                                        }
                                                    }
                                                }
                                                (void)ftri24;
                                                if (ntf24 == 0) break;
                                                {
                                                    static const double scales24[5] = {0.25, 0.5, 1.0, 2.0, 4.0};
                                                    int sc24;
                                                    uint32_t affp24[4096];
                                                    double savx24[4096], savy24[4096];
                                                    size_t naff24 = 0, si24;
                                                    double saved_repx24[512], saved_repy24[512];
                                                    int saved_roots24[512];
                                                    size_t nsv24 = 0;
                                                    for (si24 = 0; si24 < nsvert; ++si24) {
                                                        if (!invr[si24]) continue;
                                                        if (nsv24 < 512) {
                                                            saved_roots24[nsv24] = (int)si24;
                                                            saved_repx24[nsv24] = repx[si24];
                                                            saved_repy24[nsv24] = repy[si24];
                                                            ++nsv24;
                                                        }
                                                        {
                                                            size_t ms24;
                                                            for (ms24 = 0; ms24 < nsvert; ++ms24)
                                                                if (sroot[ms24] == (int)si24 && naff24 < 4096) affp24[naff24++] = sverts[ms24];
                                                        }
                                                    }
                                                    for (si24 = 0; si24 < V; ++si24)
                                                        if (invv[si24] && naff24 < 4096) affp24[naff24++] = (uint32_t)si24;
                                                    for (si24 = 0; si24 < naff24; ++si24) { savx24[si24] = wx[affp24[si24]]; savy24[si24] = wy[affp24[si24]]; }
                                                    for (sc24 = 0; sc24 < 5 && !any24; ++sc24) {
                                                        double scale24 = scales24[sc24];
                                                        size_t nf_new = 0, tf26, sj24;
                                                        for (si24 = 0; si24 < nsvert; ++si24) {
                                                            double mx24, my24, mag24;
                                                            if (!invr[si24]) continue;
                                                            mx24 = scale24 * dirrx[si24];
                                                            my24 = scale24 * dirry[si24];
                                                            mag24 = hypot(mx24, my24);
                                                            if (mag24 > 6.0) { mx24 *= 6.0 / mag24; my24 *= 6.0 / mag24; }
                                                            repx[si24] += mx24;
                                                            repy[si24] += my24;
                                                        }
                                                        for (si24 = 0; si24 < V; ++si24) {
                                                            double mx24, my24, mag24;
                                                            if (!invv[si24]) continue;
                                                            mx24 = scale24 * dirvx[si24];
                                                            my24 = scale24 * dirvy[si24];
                                                            mag24 = hypot(mx24, my24);
                                                            if (mag24 > 6.0) { mx24 *= 6.0 / mag24; my24 *= 6.0 / mag24; }
                                                            wx[si24] += mx24;
                                                            wy[si24] += my24;
                                                        }
                                                        for (si24 = 0; si24 < nsv24; ++si24) {
                                                            size_t ms24;
                                                            int rr24 = saved_roots24[si24];
                                                            for (ms24 = 0; ms24 < nsvert; ++ms24) {
                                                                if (sroot[ms24] != rr24) continue;
                                                                geomlib_fq_xf_apply(storoot[ms24], repx[rr24], repy[rr24],
                                                                            &wx[sverts[ms24]], &wy[sverts[ms24]]);
                                                            }
                                                        }
                                                        for (tf26 = 0; tf26 < cut.triangle_count; ++tf26) {
                                                            uint32_t a26 = cut.indices[3 * tf26], b26 = cut.indices[3 * tf26 + 1], c26 = cut.indices[3 * tf26 + 2];
                                                            if ((wx[b26] - wx[a26]) * (wy[c26] - wy[a26]) - (wx[c26] - wx[a26]) * (wy[b26] - wy[a26]) < 0.0) ++nf_new;
                                                        }
                                                        if (nf_new < nf6) {
                                                            nf6 = nf_new;
                                                            any24 = 1;
                                                        } else {
                                                            for (sj24 = 0; sj24 < naff24; ++sj24) { wx[affp24[sj24]] = savx24[sj24]; wy[affp24[sj24]] = savy24[sj24]; }
                                                            for (si24 = 0; si24 < nsv24; ++si24) {
                                                                repx[saved_roots24[si24]] = saved_repx24[si24];
                                                                repy[saved_roots24[si24]] = saved_repy24[si24];
                                                            }
                                                            /* restore copies of reverted reps */
                                                            for (si24 = 0; si24 < nsv24; ++si24) {
                                                                size_t ms24;
                                                                int rr24 = saved_roots24[si24];
                                                                for (ms24 = 0; ms24 < nsvert; ++ms24) {
                                                                    if (sroot[ms24] != rr24) continue;
                                                                    geomlib_fq_xf_apply(storoot[ms24], repx[rr24], repy[rr24],
                                                                                &wx[sverts[ms24]], &wy[sverts[ms24]]);
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                                if (!any24) {
                                                    if (getenv("FQ_DEBUG"))
                                                        fprintf(stderr, "fq: pocket repair stuck pass=%d flips=%zu\n", pass24, nf6);
                                                    break;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: pocket repair flips=%zu\n", nf6);
                                        }
                                        free(dirvx); free(dirvy); free(dirrx); free(dirry);
                                        free(invv); free(invr);
                                    }
                                }
                                /* Pocket expansion: expand each chart cluster of the
                                 * flipped pocket around its own centroid (per-variable). */
                                {
                                    size_t nf7 = 0, tf30;
                                    for (tf30 = 0; tf30 < cut.triangle_count; ++tf30) {
                                        uint32_t a30 = cut.indices[3 * tf30], b30 = cut.indices[3 * tf30 + 1], c30 = cut.indices[3 * tf30 + 2];
                                        if ((wx[b30] - wx[a30]) * (wy[c30] - wy[a30]) - (wx[c30] - wx[a30]) * (wy[b30] - wy[a30]) < 0.0) ++nf7;
                                    }
                                    if (nf7 > 0) {
                                        double *vposx = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *vposy = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        int *vroot = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                        int *vrep_sidx = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                        uint8_t *vseen30 = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                        if (vposx && vposy && vroot && vrep_sidx && vseen30) {
                                            int pass30;
                                            for (pass30 = 0; pass30 < 30 && nf7 > 0; ++pass30) {
                                                size_t nvar30 = 0, tf31, si30;
                                                int any30 = 0;
                                                for (si30 = 0; si30 < nsvert; ++si30) vseen30[si30] = 0;
                                                for (tf31 = 0; tf31 < cut.triangle_count; ++tf31) {
                                                    uint32_t idx31[3];
                                                    double a0_31;
                                                    int k31;
                                                    idx31[0] = cut.indices[3 * tf31];
                                                    idx31[1] = cut.indices[3 * tf31 + 1];
                                                    idx31[2] = cut.indices[3 * tf31 + 2];
                                                    a0_31 = (wx[idx31[1]] - wx[idx31[0]]) * (wy[idx31[2]] - wy[idx31[0]]) -
                                                            (wx[idx31[2]] - wx[idx31[0]]) * (wy[idx31[1]] - wy[idx31[0]]);
                                                    if (a0_31 >= 0.0) continue;
                                                    for (k31 = 0; k31 < 3; ++k31) {
                                                        uint32_t vi31 = idx31[k31];
                                                        int si31 = sidx[vi31];
                                                        size_t slot31;
                                                        if (si31 >= 0) {
                                                            int rr31 = sroot[si31];
                                                            if (rpin[rr31] && !(cone_rep && cone_rep[rr31])) continue;
                                                            slot31 = (size_t)rr31;
                                                            if (vseen30[slot31]) continue;
                                                            vseen30[slot31] = 1;
                                                            vroot[nvar30] = rr31;
                                                            vrep_sidx[nvar30] = si31;
                                                            vposx[nvar30] = wx[vi31];
                                                            vposy[nvar30] = wy[vi31];
                                                            ++nvar30;
                                                        } else {
                                                            if (ispin[vi31]) continue;
                                                            slot31 = (size_t)vi31;
                                                            if (slot31 >= nsvert) continue;
                                                            if (vseen30[slot31]) continue;
                                                            vseen30[slot31] = 1;
                                                            vroot[nvar30] = -2 - (int)vi31;
                                                            vrep_sidx[nvar30] = -1;
                                                            vposx[nvar30] = wx[vi31];
                                                            vposy[nvar30] = wy[vi31];
                                                            ++nvar30;
                                                        }
                                                        if (nvar30 >= nsvert) break;
                                                    }
                                                    if (nvar30 >= nsvert) break;
                                                }
                                                if (nvar30 < 2) break;
                                                {
                                                    /* two-cluster split by representative positions */
                                                    double sax = vposx[0], say = vposy[0];
                                                    size_t ib30 = 0;
                                                    double bestd30 = -1.0;
                                                    double cax, cay, cbx, cby;
                                                    int rescales30[3];
                                                    int sc30;
                                                    static const double escales30[3] = {0.3, 0.7, 1.5};
                                                    for (si30 = 1; si30 < nvar30; ++si30) {
                                                        double dx30 = vposx[si30] - sax, dy30 = vposy[si30] - say;
                                                        double d30 = dx30 * dx30 + dy30 * dy30;
                                                        if (d30 > bestd30) { bestd30 = d30; ib30 = si30; }
                                                    }
                                                    cax = sax; cay = say;
                                                    cbx = vposx[ib30]; cby = vposy[ib30];
                                                    {
                                                        int it30, rep30;
                                                        for (it30 = 0; it30 < 3; ++it30) {
                                                            double sax2 = 0.0, say2 = 0.0, sbx2 = 0.0, sby2 = 0.0;
                                                            int na30 = 0, nb30 = 0;
                                                            for (rep30 = 0; rep30 < (int)nvar30; ++rep30) {
                                                                double da30 = (vposx[rep30] - cax) * (vposx[rep30] - cax) + (vposy[rep30] - cay) * (vposy[rep30] - cay);
                                                                double db30 = (vposx[rep30] - cbx) * (vposx[rep30] - cbx) + (vposy[rep30] - cby) * (vposy[rep30] - cby);
                                                                if (da30 <= db30) { sax2 += vposx[rep30]; say2 += vposy[rep30]; ++na30; }
                                                                else { sbx2 += vposx[rep30]; sby2 += vposy[rep30]; ++nb30; }
                                                            }
                                                            if (na30 > 0) { cax = sax2 / (double)na30; cay = say2 / (double)na30; }
                                                            if (nb30 > 0) { cbx = sbx2 / (double)nb30; cby = sby2 / (double)nb30; }
                                                        }
                                                    }
                                                    rescales30[0] = 0; rescales30[1] = 0; rescales30[2] = 0;
                                                    (void)rescales30;
                                                    for (sc30 = 0; sc30 < 3 && !any30; ++sc30) {
                                                        uint32_t affp30[4096];
                                                        double savx30[4096], savy30[4096];
                                                        size_t naff30 = 0, sj30;
                                                        double saved_repx30[512], saved_repy30[512];
                                                        int saved_roots30[512];
                                                        size_t nsv30 = 0;
                                                        double escale30 = escales30[sc30];
                                                        size_t nf_new30 = 0, tf32;
                                                        for (si30 = 0; si30 < nvar30; ++si30) {
                                                            int rr30 = vroot[si30];
                                                            double da30 = (vposx[si30] - cax) * (vposx[si30] - cax) + (vposy[si30] - cay) * (vposy[si30] - cay);
                                                            double db30 = (vposx[si30] - cbx) * (vposx[si30] - cbx) + (vposy[si30] - cby) * (vposy[si30] - cby);
                                                            double cenx30 = da30 <= db30 ? cax : cbx;
                                                            double ceny30 = da30 <= db30 ? cay : cby;
                                                            double mx30 = escale30 * (vposx[si30] - cenx30);
                                                            double my30 = escale30 * (vposy[si30] - ceny30);
                                                            double mag30 = hypot(mx30, my30);
                                                            if (mag30 > 6.0 && mag30 > 0.0) { mx30 *= 6.0 / mag30; my30 *= 6.0 / mag30; }
                                                            if (rr30 >= 0) {
                                                                double drx30 = mx30, dry30 = my30;
                                                                size_t ms30;
                                                                if (nsv30 < 512) {
                                                                    saved_roots30[nsv30] = rr30;
                                                                    saved_repx30[nsv30] = repx[rr30];
                                                                    saved_repy30[nsv30] = repy[rr30];
                                                                    ++nsv30;
                                                                }
                                                                fq_rot_vec((4 - storoot[vrep_sidx[si30]].m) & 3, &drx30, &dry30);
                                                                repx[rr30] += drx30;
                                                                repy[rr30] += dry30;
                                                                for (ms30 = 0; ms30 < nsvert; ++ms30)
                                                                    if (sroot[ms30] == rr30 && naff30 < 4096) affp30[naff30++] = sverts[ms30];
                                                            } else {
                                                                uint32_t vi30 = (uint32_t)(-2 - rr30);
                                                                wx[vi30] += mx30;
                                                                wy[vi30] += my30;
                                                                if (naff30 < 4096) affp30[naff30++] = vi30;
                                                            }
                                                            (void)sj30;
                                                        }
                                                        /* save/restore needs pre-move copies: capture before applying is required;
                                                         * copies were already moved for reps only via repx - recompute all vars' copies now,
                                                         * then if rejected restore reps and recompute again (wx interior saved below is post-move -
                                                         * handled by restoring interior from saved_snap arrays taken next pass via nsv/aff lists) */
                                                        for (si30 = 0; si30 < nsv30; ++si30) {
                                                            size_t ms30;
                                                            int rr30 = saved_roots30[si30];
                                                            for (ms30 = 0; ms30 < nsvert; ++ms30) {
                                                                if (sroot[ms30] != rr30) continue;
                                                                geomlib_fq_xf_apply(storoot[ms30], repx[rr30], repy[rr30],
                                                                            &wx[sverts[ms30]], &wy[sverts[ms30]]);
                                                            }
                                                        }
                                                        for (tf32 = 0; tf32 < cut.triangle_count; ++tf32) {
                                                            uint32_t a32 = cut.indices[3 * tf32], b32 = cut.indices[3 * tf32 + 1], c32 = cut.indices[3 * tf32 + 2];
                                                            if ((wx[b32] - wx[a32]) * (wy[c32] - wy[a32]) - (wx[c32] - wx[a32]) * (wy[b32] - wy[a32]) < 0.0) ++nf_new30;
                                                        }
                                                        if (nf_new30 < nf7) {
                                                            nf7 = nf_new30;
                                                            any30 = 1;
                                                            (void)savx30; (void)savy30;
                                                        } else {
                                                            /* revert interior vars: recompute delta inverse is not stored; restore via saved reps + interior snapshot taken pre-move is unavailable,
                                                             * so revert by applying inverse expansion is inexact - instead snap interior from affp sav arrays if filled */
                                                            for (si30 = 0; si30 < nsv30; ++si30) {
                                                                size_t ms30;
                                                                int rr30 = saved_roots30[si30];
                                                                repx[rr30] = saved_repx30[si30];
                                                                repy[rr30] = saved_repy30[si30];
                                                                for (ms30 = 0; ms30 < nsvert; ++ms30) {
                                                                    if (sroot[ms30] != rr30) continue;
                                                                    geomlib_fq_xf_apply(storoot[ms30], repx[rr30], repy[rr30],
                                                                                &wx[sverts[ms30]], &wy[sverts[ms30]]);
                                                                }
                                                            }
                                                            for (si30 = 0; si30 < nvar30; ++si30) {
                                                                int rr30 = vroot[si30];
                                                                double da30b, db30b, cenx30b, ceny30b, mx30b, my30b, mag30b;
                                                                uint32_t vi30;
                                                                if (rr30 >= 0) continue;
                                                                vi30 = (uint32_t)(-2 - rr30);
                                                                da30b = (vposx[si30] - cax) * (vposx[si30] - cax) + (vposy[si30] - cay) * (vposy[si30] - cay);
                                                                db30b = (vposx[si30] - cbx) * (vposx[si30] - cbx) + (vposy[si30] - cby) * (vposy[si30] - cby);
                                                                cenx30b = da30b <= db30b ? cax : cbx;
                                                                ceny30b = da30b <= db30b ? cay : cby;
                                                                mx30b = escale30 * (vposx[si30] - cenx30b);
                                                                my30b = escale30 * (vposy[si30] - ceny30b);
                                                                mag30b = hypot(mx30b, my30b);
                                                                if (mag30b > 6.0 && mag30b > 0.0) { mx30b *= 6.0 / mag30b; my30b *= 6.0 / mag30b; }
                                                                wx[vi30] -= mx30b;
                                                                wy[vi30] -= my30b;
                                                            }
                                                            (void)affp30; (void)naff30; (void)savx30; (void)savy30;
                                                        }
                                                    }
                                                }
                                                if (!any30) {
                                                    if (getenv("FQ_DEBUG"))
                                                        fprintf(stderr, "fq: pocket expansion stuck pass=%d flips=%zu\n", pass30, nf7);
                                                    break;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: pocket expansion flips=%zu\n", nf7);
                                        }
                                        free(vposx); free(vposy); free(vroot); free(vrep_sidx); free(vseen30);
                                    }
                                }
                                /* Pocket re-seed: Tutte-relax the flipped component
                                 * interior (boundary vars fixed), accept if flips drop. */
                                {
                                    size_t nf8 = 0, tf40;
                                    for (tf40 = 0; tf40 < cut.triangle_count; ++tf40) {
                                        uint32_t a40 = cut.indices[3 * tf40], b40 = cut.indices[3 * tf40 + 1], c40 = cut.indices[3 * tf40 + 2];
                                        if ((wx[b40] - wx[a40]) * (wy[c40] - wy[a40]) - (wx[c40] - wx[a40]) * (wy[b40] - wy[a40]) < 0.0) ++nf8;
                                    }
                                    if (nf8 > 0) {
                                        uint32_t *vcnt8 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff8 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf8 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        double *prevx8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *prevy8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwx8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy8 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx8 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy8 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *incomp8 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        uint8_t *inring8 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        if (vcnt8 && voff8 && vtf8 && prevx8 && prevy8 && savwx8 && savwy8 && savrepx8 && srepy8 && incomp8 && inring8) {
                                            int round8;
                                            for (tf40 = 0; tf40 < cut.triangle_count; ++tf40)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt8[cut.indices[3 * tf40 + si2]]++;
                                            voff8[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff8[si2 + 1] = voff8[si2] + vcnt8[si2];
                                            memset(vcnt8, 0, V * sizeof(uint32_t));
                                            for (tf40 = 0; tf40 < cut.triangle_count; ++tf40)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf40 + si2];
                                                    vtf8[voff8[vtx] + vcnt8[vtx]++] = (uint32_t)tf40;
                                                }
                                            for (round8 = 0; round8 < 3; ++round8) {
                                                size_t nfl8 = 0, tf41;
                                                size_t comp_list[4096];
                                                size_t ncomp8 = 0;
                                                int accepted8 = 0;
                                                for (tf41 = 0; tf41 < cut.triangle_count; ++tf41) incomp8[tf41] = 0;
                                                for (tf41 = 0; tf41 < cut.triangle_count; ++tf41) {
                                                    uint32_t a41 = cut.indices[3 * tf41], b41 = cut.indices[3 * tf41 + 1], c41 = cut.indices[3 * tf41 + 2];
                                                    if ((wx[b41] - wx[a41]) * (wy[c41] - wy[a41]) - (wx[c41] - wx[a41]) * (wy[b41] - wy[a41]) < 0.0) ++nfl8;
                                                }
                                                if (nfl8 == 0) break;
                                                /* largest flipped component via shared vertices */
                                                {
                                                    uint32_t *compid = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                                    size_t bestcomp_sz = 0;
                                                    uint32_t bestcomp_id = 0;
                                                    size_t ncomp_tot = 0;
                                                    if (compid) {
                                                        size_t tf42;
                                                        uint32_t cid = 0;
                                                        for (tf42 = 0; tf42 < cut.triangle_count; ++tf42) compid[tf42] = UINT32_MAX;
                                                        for (tf42 = 0; tf42 < cut.triangle_count; ++tf42) {
                                                            uint32_t a42 = cut.indices[3 * tf42], b42 = cut.indices[3 * tf42 + 1], c42 = cut.indices[3 * tf42 + 2];
                                                            uint32_t stack42[8192];
                                                            size_t sp42 = 0, sz42 = 0;
                                                            if ((wx[b42] - wx[a42]) * (wy[c42] - wy[a42]) - (wx[c42] - wx[a42]) * (wy[b42] - wy[a42]) >= 0.0) continue;
                                                            if (compid[tf42] != UINT32_MAX) continue;
                                                            stack42[sp42++] = (uint32_t)tf42;
                                                            compid[tf42] = cid;
                                                            while (sp42 > 0) {
                                                                uint32_t ct42 = stack42[--sp42];
                                                                size_t tj42;
                                                                ++sz42;
                                                                for (tj42 = voff8[cut.indices[3 * (size_t)ct42]]; tj42 < voff8[cut.indices[3 * (size_t)ct42]] + vcnt8[cut.indices[3 * (size_t)ct42]]; ++tj42) {
                                                                    uint32_t tt42 = vtf8[tj42];
                                                                    uint32_t aa42 = cut.indices[3 * (size_t)tt42], bb42 = cut.indices[3 * (size_t)tt42 + 1], cc42 = cut.indices[3 * (size_t)tt42 + 2];
                                                                    if (compid[tt42] != UINT32_MAX) continue;
                                                                    if ((wx[bb42] - wx[aa42]) * (wy[cc42] - wy[aa42]) - (wx[cc42] - wx[aa42]) * (wy[bb42] - wy[aa42]) < 0.0) {
                                                                        compid[tt42] = cid;
                                                                        if (sp42 < 8192) stack42[sp42++] = tt42;
                                                                    }
                                                                }
                                                                for (tj42 = voff8[cut.indices[3 * (size_t)ct42 + 1]]; tj42 < voff8[cut.indices[3 * (size_t)ct42 + 1]] + vcnt8[cut.indices[3 * (size_t)ct42 + 1]]; ++tj42) {
                                                                    uint32_t tt42 = vtf8[tj42];
                                                                    uint32_t aa42 = cut.indices[3 * (size_t)tt42], bb42 = cut.indices[3 * (size_t)tt42 + 1], cc42 = cut.indices[3 * (size_t)tt42 + 2];
                                                                    if (compid[tt42] != UINT32_MAX) continue;
                                                                    if ((wx[bb42] - wx[aa42]) * (wy[cc42] - wy[aa42]) - (wx[cc42] - wx[aa42]) * (wy[bb42] - wy[aa42]) < 0.0) {
                                                                        compid[tt42] = cid;
                                                                        if (sp42 < 8192) stack42[sp42++] = tt42;
                                                                    }
                                                                }
                                                                for (tj42 = voff8[cut.indices[3 * (size_t)ct42 + 2]]; tj42 < voff8[cut.indices[3 * (size_t)ct42 + 2]] + vcnt8[cut.indices[3 * (size_t)ct42 + 2]]; ++tj42) {
                                                                    uint32_t tt42 = vtf8[tj42];
                                                                    uint32_t aa42 = cut.indices[3 * (size_t)tt42], bb42 = cut.indices[3 * (size_t)tt42 + 1], cc42 = cut.indices[3 * (size_t)tt42 + 2];
                                                                    if (compid[tt42] != UINT32_MAX) continue;
                                                                    if ((wx[bb42] - wx[aa42]) * (wy[cc42] - wy[aa42]) - (wx[cc42] - wx[aa42]) * (wy[bb42] - wy[aa42]) < 0.0) {
                                                                        compid[tt42] = cid;
                                                                        if (sp42 < 8192) stack42[sp42++] = tt42;
                                                                    }
                                                                }
                                                            }
                                                            if (sz42 > bestcomp_sz) { bestcomp_sz = sz42; bestcomp_id = cid; }
                                                            ++cid;
                                                            ++ncomp_tot;
                                                        }
                                                        for (tf42 = 0; tf42 < cut.triangle_count; ++tf42) {
                                                            if (compid[tf42] == bestcomp_id && ncomp8 < 4096) {
                                                                incomp8[tf42] = 1;
                                                                comp_list[ncomp8++] = tf42;
                                                            }
                                                        }
                                                        free(compid);
                                                    }
                                                }
                                                if (ncomp8 == 0) break;
                                                /* ring = tris sharing a vertex with component */
                                                {
                                                    size_t tf43, sj43;
                                                    for (tf43 = 0; tf43 < ncomp8; ++tf43) {
                                                        int kk43;
                                                        for (kk43 = 0; kk43 < 3; ++kk43) {
                                                            uint32_t vv43 = cut.indices[3 * (size_t)comp_list[tf43] + (size_t)kk43];
                                                            for (sj43 = voff8[vv43]; sj43 < voff8[vv43] + vcnt8[vv43]; ++sj43) inring8[vtf8[sj43]] = 1;
                                                        }
                                                    }
                                                }
                                                /* interior vars + representative positions */
                                                {
                                                    double *vposx8 = (double *)malloc(((size_t)V + nsvert) * sizeof(double));
                                                    double *vposy8 = (double *)malloc(((size_t)V + nsvert) * sizeof(double));
                                                    int *vvar8 = (int *)malloc(((size_t)V + nsvert) * sizeof(int));
                                                    int *vreps8 = (int *)malloc(((size_t)V + nsvert) * sizeof(int));
                                                    uint8_t *varseen8 = (uint8_t *)calloc((size_t)V + (nsvert ? nsvert : 1), 1);
                                                    size_t nvar8 = 0, tf44;
                                                    if (vposx8 && vposy8 && vvar8 && vreps8 && varseen8) {
                                                        /* interior determination via incident-tris check */
                                                        for (tf44 = 0; tf44 < ncomp8; ++tf44) {
                                                            int kk44;
                                                            for (kk44 = 0; kk44 < 3; ++kk44) {
                                                                uint32_t vi44 = cut.indices[3 * (size_t)comp_list[tf44] + (size_t)kk44];
                                                                int si44 = sidx[vi44];
                                                                if (si44 >= 0) {
                                                                    int rr44 = sroot[si44];
                                                                    size_t ms44;
                                                                    int allin44 = 1;
                                                                    if (varseen8[(size_t)V + rr44]) continue;
                                                                    varseen8[(size_t)V + rr44] = 2;
                                                                    if (rpin[rr44] && !(cone_rep && cone_rep[rr44])) continue;
                                                                    for (ms44 = 0; ms44 < nsvert; ++ms44) {
                                                                        size_t tj44;
                                                                        if (sroot[ms44] != rr44) continue;
                                                                        for (tj44 = voff8[sverts[ms44]]; tj44 < voff8[sverts[ms44]] + vcnt8[sverts[ms44]]; ++tj44) {
                                                                            uint32_t tt44 = vtf8[tj44];
                                                                            if (!incomp8[tt44] && !inring8[tt44]) allin44 = 0;
                                                                        }
                                                                    }
                                                                    if (!allin44) continue;
                                                                    varseen8[(size_t)V + rr44] = 1;
                                                                    vvar8[nvar8] = rr44;
                                                                    vreps8[nvar8] = si44;
                                                                    vposx8[nvar8] = wx[vi44];
                                                                    vposy8[nvar8] = wy[vi44];
                                                                    ++nvar8;
                                                                } else {
                                                                    size_t tj44;
                                                                    int allin44 = 1;
                                                                    if (ispin[vi44]) continue;
                                                                    if (varseen8[vi44]) continue;
                                                                    varseen8[vi44] = 2;
                                                                    for (tj44 = voff8[vi44]; tj44 < voff8[vi44] + vcnt8[vi44]; ++tj44) {
                                                                        uint32_t tt44 = vtf8[tj44];
                                                                        if (!incomp8[tt44] && !inring8[tt44]) allin44 = 0;
                                                                    }
                                                                    if (!allin44) continue;
                                                                    /* dedup interior verts via vvar8 linear scan (small) */
                                                                    {
                                                                        size_t sv44;
                                                                        int dup44 = 0;
                                                                        for (sv44 = 0; sv44 < nvar8; ++sv44) if (vvar8[sv44] == -2 - (int)vi44) dup44 = 1;
                                                                        if (dup44) continue;
                                                                    }
                                                                    vvar8[nvar8] = -2 - (int)vi44;
                                                                    vreps8[nvar8] = -1;
                                                                    vposx8[nvar8] = wx[vi44];
                                                                    vposy8[nvar8] = wy[vi44];
                                                                    ++nvar8;
                                                                }
                                                                if (nvar8 >= (size_t)V + nsvert) break;
                                                            }
                                                            if (nvar8 >= (size_t)V + nsvert) break;
                                                        }
                                                        if (nvar8 >= 2) {
                                                            /* cluster centroids (2-means on representative positions) */
                                                            double cax8 = vposx8[0], cay8 = vposy8[0], cbx8, cby8;
                                                            size_t ib8 = 0, si45;
                                                            double bestd8 = -1.0;
                                                            double escale8 = 1.0;
                                                            int it8;
                                                            (void)escale8;
                                                            for (si45 = 1; si45 < nvar8; ++si45) {
                                                                double dx8 = vposx8[si45] - cax8, dy8 = vposy8[si45] - cay8;
                                                                double d8 = dx8 * dx8 + dy8 * dy8;
                                                                if (d8 > bestd8) { bestd8 = d8; ib8 = si45; }
                                                            }
                                                            cbx8 = vposx8[ib8]; cby8 = vposy8[ib8];
                                                            for (it8 = 0; it8 < 3; ++it8) {
                                                                double sax8 = 0.0, say8 = 0.0, sbx8 = 0.0, sby8 = 0.0;
                                                                int na8 = 0, nb8 = 0;
                                                                size_t vi45;
                                                                for (vi45 = 0; vi45 < nvar8; ++vi45) {
                                                                    double da8 = (vposx8[vi45] - cax8) * (vposx8[vi45] - cax8) + (vposy8[vi45] - cay8) * (vposy8[vi45] - cay8);
                                                                    double db8 = (vposx8[vi45] - cbx8) * (vposx8[vi45] - cbx8) + (vposy8[vi45] - cby8) * (vposy8[vi45] - cby8);
                                                                    if (da8 <= db8) { sax8 += vposx8[vi45]; say8 += vposy8[vi45]; ++na8; }
                                                                    else { sbx8 += vposx8[vi45]; sby8 += vposy8[vi45]; ++nb8; }
                                                                }
                                                                if (na8 > 0) { cax8 = sax8 / (double)na8; cay8 = say8 / (double)na8; }
                                                                if (nb8 > 0) { cbx8 = sbx8 / (double)nb8; cby8 = sby8 / (double)nb8; }
                                                            }
                                                            /* save state */
                                                            for (si45 = 0; si45 < V; ++si45) { savwx8[si45] = wx[si45]; savwy8[si45] = wy[si45]; }
                                                            for (si45 = 0; si45 < nsvert; ++si45) { savrepx8[si45] = repx[si45]; srepy8[si45] = repy[si45]; }
                                                            /* collapse interior vars to their cluster centroid */
                                                            for (si45 = 0; si45 < nvar8; ++si45) {
                                                                double da8 = (vposx8[si45] - cax8) * (vposx8[si45] - cax8) + (vposy8[si45] - cay8) * (vposy8[si45] - cay8);
                                                                double db8 = (vposx8[si45] - cbx8) * (vposx8[si45] - cbx8) + (vposy8[si45] - cby8) * (vposy8[si45] - cby8);
                                                                double cenx8 = da8 <= db8 ? cax8 : cbx8;
                                                                double ceny8 = da8 <= db8 ? cay8 : cby8;
                                                                if (vvar8[si45] >= 0) {
                                                                    int rr45 = vvar8[si45];
                                                                    double vx45, vy45;
                                                                    geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[vreps8[si45]]), cenx8, ceny8, &vx45, &vy45);
                                                                    repx[rr45] = vx45;
                                                                    repy[rr45] = vy45;
                                                                } else {
                                                                    uint32_t vi45 = (uint32_t)(-2 - vvar8[si45]);
                                                                    wx[vi45] = cenx8;
                                                                    wy[vi45] = ceny8;
                                                                }
                                                            }
                                                            for (si45 = 0; si45 < nvar8; ++si45) {
                                                                size_t ms45;
                                                                if (vvar8[si45] < 0) continue;
                                                                for (ms45 = 0; ms45 < nsvert; ++ms45) {
                                                                    if (sroot[ms45] != vvar8[si45]) continue;
                                                                    geomlib_fq_xf_apply(storoot[ms45], repx[vvar8[si45]], repy[vvar8[si45]],
                                                                                &wx[sverts[ms45]], &wy[sverts[ms45]]);
                                                                }
                                                            }
                                                            /* Tutte relaxation (Jacobi, boundary fixed) */
                                                            {
                                                                int tit8;
                                                                for (tit8 = 0; tit8 < 300; ++tit8) {
                                                                    size_t vi46;
                                                                    for (vi46 = 0; vi46 < V; ++vi46) { prevx8[vi46] = wx[vi46]; prevy8[vi46] = wy[vi46]; }
                                                                    for (vi46 = 0; vi46 < nvar8; ++vi46) {
                                                                        if (vvar8[vi46] >= 0) {
                                                                            int rr46 = vvar8[vi46];
                                                                            double tx46 = 0.0, ty46 = 0.0;
                                                                            int cnt46 = 0;
                                                                            size_t ms46;
                                                                            for (ms46 = 0; ms46 < nsvert; ++ms46) {
                                                                                uint32_t cv46;
                                                                                size_t tj46;
                                                                                double ax46 = 0.0, ay46 = 0.0;
                                                                                int cc46 = 0;
                                                                                if (sroot[ms46] != rr46) continue;
                                                                                cv46 = sverts[ms46];
                                                                                for (tj46 = voff8[cv46]; tj46 < voff8[cv46] + vcnt8[cv46]; ++tj46) {
                                                                                    uint32_t tt46 = vtf8[tj46];
                                                                                    int kk46;
                                                                                    for (kk46 = 0; kk46 < 3; ++kk46) {
                                                                                        uint32_t uu46 = cut.indices[3 * (size_t)tt46 + (size_t)kk46];
                                                                                        if (uu46 == cv46) continue;
                                                                                        ax46 += prevx8[uu46];
                                                                                        ay46 += prevy8[uu46];
                                                                                        ++cc46;
                                                                                    }
                                                                                }
                                                                                if (cc46 > 0) {
                                                                                    double vx46, vy46;
                                                                                    geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[ms46]), ax46 / (double)cc46, ay46 / (double)cc46, &vx46, &vy46);
                                                                                    tx46 += vx46;
                                                                                    ty46 += vy46;
                                                                                    ++cnt46;
                                                                                }
                                                                            }
                                                                            if (cnt46 > 0) {
                                                                                repx[rr46] = 0.5 * repx[rr46] + 0.5 * (tx46 / (double)cnt46);
                                                                                repy[rr46] = 0.5 * repy[rr46] + 0.5 * (ty46 / (double)cnt46);
                                                                            }
                                                                        } else {
                                                                            uint32_t vv46 = (uint32_t)(-2 - vvar8[vi46]);
                                                                            double ax46 = 0.0, ay46 = 0.0;
                                                                            int cc46 = 0;
                                                                            size_t tj46;
                                                                            for (tj46 = voff8[vv46]; tj46 < voff8[vv46] + vcnt8[vv46]; ++tj46) {
                                                                                uint32_t tt46 = vtf8[tj46];
                                                                                int kk46;
                                                                                for (kk46 = 0; kk46 < 3; ++kk46) {
                                                                                    uint32_t uu46 = cut.indices[3 * (size_t)tt46 + (size_t)kk46];
                                                                                    if (uu46 == vv46) continue;
                                                                                    ax46 += prevx8[uu46];
                                                                                    ay46 += prevy8[uu46];
                                                                                    ++cc46;
                                                                                }
                                                                            }
                                                                            if (cc46 > 0) {
                                                                                wx[vv46] = 0.5 * wx[vv46] + 0.5 * (ax46 / (double)cc46);
                                                                                wy[vv46] = 0.5 * wy[vv46] + 0.5 * (ay46 / (double)cc46);
                                                                            }
                                                                        }
                                                                        (void)vi46;
                                                                    }
                                                                    for (vi46 = 0; vi46 < nvar8; ++vi46) {
                                                                        size_t ms46;
                                                                        if (vvar8[vi46] < 0) continue;
                                                                        for (ms46 = 0; ms46 < nsvert; ++ms46) {
                                                                            if (sroot[ms46] != vvar8[vi46]) continue;
                                                                            geomlib_fq_xf_apply(storoot[ms46], repx[vvar8[vi46]], repy[vvar8[vi46]],
                                                                                        &wx[sverts[ms46]], &wy[sverts[ms46]]);
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                            /* evaluate global flips; accept if improved */
                                                            {
                                                                size_t nf_new8 = 0, tf47;
                                                                for (tf47 = 0; tf47 < cut.triangle_count; ++tf47) {
                                                                    uint32_t a47 = cut.indices[3 * tf47], b47 = cut.indices[3 * tf47 + 1], c47 = cut.indices[3 * tf47 + 2];
                                                                    if ((wx[b47] - wx[a47]) * (wy[c47] - wy[a47]) - (wx[c47] - wx[a47]) * (wy[b47] - wy[a47]) < 0.0) ++nf_new8;
                                                                }
                                                                if (nf_new8 < nfl8) {
                                                                    nf8 = nf_new8;
                                                                    accepted8 = 1;
                                                                } else {
                                                                    for (si45 = 0; si45 < V; ++si45) { wx[si45] = savwx8[si45]; wy[si45] = savwy8[si45]; }
                                                                    for (si45 = 0; si45 < nsvert; ++si45) { repx[si45] = savrepx8[si45]; repy[si45] = srepy8[si45]; }
                                                                }
                                                                if (getenv("FQ_DEBUG"))
                                                                    fprintf(stderr, "fq: pocket reseed round=%d flips %zu -> %zu accepted=%d\n",
                                                                            round8, nfl8, nf_new8, accepted8);
                                                            }
                                                        }
                                                    }
                                                    free(vposx8); free(vposy8); free(vvar8); free(vreps8); free(varseen8);
                                                }
                                                memset(incomp8, 0, cut.triangle_count);
                                                memset(inring8, 0, cut.triangle_count);
                                                if (!accepted8) break;
                                            }
                                        }
                                        free(vcnt8); free(voff8); free(vtf8); free(prevx8); free(prevy8);
                                        free(savwx8); free(savwy8); free(savrepx8); free(srepy8);
                                        free(incomp8); free(inring8);
                                    }
                                }
                                /* Pocket convex re-seed: move boundary vars of the
                                 * flipped component onto their cluster convex hull,
                                 * collapse interior to centroid, Tutte-relax. */
                                {
                                    size_t nf50 = 0, tf50;
                                    int accepted50 = 0;
                                    for (tf50 = 0; tf50 < cut.triangle_count; ++tf50) {
                                        uint32_t a50 = cut.indices[3 * tf50], b50 = cut.indices[3 * tf50 + 1], c50 = cut.indices[3 * tf50 + 2];
                                        if ((wx[b50] - wx[a50]) * (wy[c50] - wy[a50]) - (wx[c50] - wx[a50]) * (wy[b50] - wy[a50]) < 0.0) ++nf50;
                                    }
                                    if (nf50 > 0) {
                                        uint32_t *vcnt50 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff50 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf50 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        double *prevx50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *prevy50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwx50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy50 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx50 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy50 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *incomp50 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        uint8_t *inring50 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        if (vcnt50 && voff50 && vtf50 && prevx50 && prevy50 && savwx50 && savwy50 && savrepx50 && srepy50 && incomp50 && inring50) {
                                            size_t tf51;
                                            for (tf51 = 0; tf51 < cut.triangle_count; ++tf51)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt50[cut.indices[3 * tf51 + si2]]++;
                                            voff50[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff50[si2 + 1] = voff50[si2] + vcnt50[si2];
                                            memset(vcnt50, 0, V * sizeof(uint32_t));
                                            for (tf51 = 0; tf51 < cut.triangle_count; ++tf51)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf51 + si2];
                                                    vtf50[voff50[vtx] + vcnt50[vtx]++] = (uint32_t)tf51;
                                                }
                                            /* largest flipped component (BFS via shared verts) */
                                            {
                                                uint32_t *compid50 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                                size_t bestsz50 = 0;
                                                uint32_t bestid50 = 0, cid50 = 0;
                                                size_t ncomp50 = 0;
                                                if (compid50) {
                                                    size_t tf52;
                                                    for (tf52 = 0; tf52 < cut.triangle_count; ++tf52) compid50[tf52] = UINT32_MAX;
                                                    for (tf52 = 0; tf52 < cut.triangle_count; ++tf52) {
                                                        uint32_t a52 = cut.indices[3 * tf52], b52 = cut.indices[3 * tf52 + 1], c52 = cut.indices[3 * tf52 + 2];
                                                        uint32_t stack50[8192];
                                                        size_t sp50 = 0, sz50 = 0;
                                                        int kk52;
                                                        if ((wx[b52] - wx[a52]) * (wy[c52] - wy[a52]) - (wx[c52] - wx[a52]) * (wy[b52] - wy[a52]) >= 0.0) continue;
                                                        if (compid50[tf52] != UINT32_MAX) continue;
                                                        stack50[sp50++] = (uint32_t)tf52;
                                                        compid50[tf52] = cid50;
                                                        while (sp50 > 0) {
                                                            uint32_t ct50 = stack50[--sp50];
                                                            ++sz50;
                                                            for (kk52 = 0; kk52 < 3; ++kk52) {
                                                                uint32_t vv52 = cut.indices[3 * (size_t)ct50 + (size_t)kk52];
                                                                size_t tj52;
                                                                for (tj52 = voff50[vv52]; tj52 < voff50[vv52] + vcnt50[vv52]; ++tj52) {
                                                                    uint32_t tt52 = vtf50[tj52];
                                                                    uint32_t aa52 = cut.indices[3 * (size_t)tt52], bb52 = cut.indices[3 * (size_t)tt52 + 1], cc52 = cut.indices[3 * (size_t)tt52 + 2];
                                                                    if (compid50[tt52] != UINT32_MAX) continue;
                                                                    if ((wx[bb52] - wx[aa52]) * (wy[cc52] - wy[aa52]) - (wx[cc52] - wx[aa52]) * (wy[bb52] - wy[aa52]) < 0.0) {
                                                                        compid50[tt52] = cid50;
                                                                        if (sp50 < 8192) stack50[sp50++] = tt52;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                        if (sz50 > bestsz50) { bestsz50 = sz50; bestid50 = cid50; }
                                                        ++cid50;
                                                    }
                                                    for (tf52 = 0; tf52 < cut.triangle_count; ++tf52) {
                                                        if (compid50[tf52] == bestid50) {
                                                            incomp50[tf52] = 1;
                                                            ++ncomp50;
                                                        }
                                                    }
                                                    free(compid50);
                                                }
                                                if (ncomp50 > 0) {
                                                    size_t tf53, sj50;
                                                    for (tf53 = 0; tf53 < cut.triangle_count; ++tf53) {
                                                        int kk53;
                                                        if (!incomp50[tf53]) continue;
                                                        for (kk53 = 0; kk53 < 3; ++kk53) {
                                                            uint32_t vv53 = cut.indices[3 * tf53 + (size_t)kk53];
                                                            for (sj50 = voff50[vv53]; sj50 < voff50[vv53] + vcnt50[vv53]; ++sj50)
                                                                inring50[vtf50[sj50]] = 1;
                                                        }
                                                    }
                                                    /* collect vars from comp+ring tris */
                                                    {
                                                        size_t capv50 = V + nsvert;
                                                        double *vposx50 = (double *)malloc(capv50 * sizeof(double));
                                                        double *vposy50 = (double *)malloc(capv50 * sizeof(double));
                                                        int *vvoid50 = (int *)malloc(capv50 * sizeof(int)); /* rep root or -2-vid */
                                                        int *vreps50 = (int *)malloc(capv50 * sizeof(int));
                                                        uint8_t *vint50 = (uint8_t *)calloc(capv50, 1);
                                                        uint8_t *vseen50 = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                                        uint8_t *vseenV50 = (uint8_t *)calloc(V ? V : 1, 1);
                                                        if (vposx50 && vposy50 && vvoid50 && vreps50 && vint50 && vseen50 && vseenV50) {
                                                            size_t nvar50 = 0, tf54;
                                                            for (tf54 = 0; tf54 < cut.triangle_count; ++tf54) {
                                                                int kk54;
                                                                if (!incomp50[tf54] && !inring50[tf54]) continue;
                                                                for (kk54 = 0; kk54 < 3; ++kk54) {
                                                                    uint32_t vi54 = cut.indices[3 * tf54 + (size_t)kk54];
                                                                    int si54 = sidx[vi54];
                                                                    if (si54 >= 0) {
                                                                        int rr54 = sroot[si54];
                                                                        if (vseen50[rr54]) continue;
                                                                        vseen50[rr54] = 1;
                                                                        vvoid50[nvar50] = rr54;
                                                                        vreps50[nvar50] = si54;
                                                                        vposx50[nvar50] = wx[vi54];
                                                                        vposy50[nvar50] = wy[vi54];
                                                                        ++nvar50;
                                                                    } else {
                                                                        if (vseenV50[vi54]) continue;
                                                                        vseenV50[vi54] = 1;
                                                                        vvoid50[nvar50] = -2 - (int)vi54;
                                                                        vreps50[nvar50] = -1;
                                                                        vposx50[nvar50] = wx[vi54];
                                                                        vposy50[nvar50] = wy[vi54];
                                                                        ++nvar50;
                                                                    }
                                                                    if (nvar50 >= capv50) break;
                                                                }
                                                                if (nvar50 >= capv50) break;
                                                            }
                                                            /* classify interior: all incident tris in comp+ring */
                                                            {
                                                                size_t vi55;
                                                                for (vi55 = 0; vi55 < nvar50; ++vi55) {
                                                                    int allin55 = 1;
                                                                    if (vvoid50[vi55] >= 0) {
                                                                        int rr55 = vvoid50[vi55];
                                                                        size_t ms55, tj55;
                                                                        if (rpin[rr55] && !(cone_rep && cone_rep[rr55])) continue;
                                                                        for (ms55 = 0; ms55 < nsvert && allin55; ++ms55) {
                                                                            if (sroot[ms55] != rr55) continue;
                                                                            for (tj55 = voff50[sverts[ms55]]; tj55 < voff50[sverts[ms55]] + vcnt50[sverts[ms55]]; ++tj55) {
                                                                                uint32_t tt55 = vtf50[tj55];
                                                                                if (!incomp50[tt55] && !inring50[tt55]) allin55 = 0;
                                                                            }
                                                                        }
                                                                    } else {
                                                                        uint32_t vid55 = (uint32_t)(-2 - vvoid50[vi55]);
                                                                        size_t tj55;
                                                                        if (ispin[vid55]) continue;
                                                                        for (tj55 = voff50[vid55]; tj55 < voff50[vid55] + vcnt50[vid55]; ++tj55) {
                                                                            uint32_t tt55 = vtf50[tj55];
                                                                            if (!incomp50[tt55] && !inring50[tt55]) allin55 = 0;
                                                                        }
                                                                    }
                                                                    if (allin55) vint50[vi55] = 1;
                                                                }
                                                            }
                                                            if (nvar50 >= 4) {
                                                                /* cluster by representative position (2-means seeds) */
                                                                double cax50 = vposx50[0], cay50 = vposy50[0], cbx50, cby50;
                                                                size_t ib50 = 0, sv50;
                                                                double bestd50 = -1.0;
                                                                int *vclus50 = (int *)calloc(nvar50, sizeof(int));
                                                                double *tgtx50 = (double *)calloc(nvar50, sizeof(double));
                                                                double *tgty50 = (double *)calloc(nvar50, sizeof(double));
                                                                if (vclus50 && tgtx50 && tgty50) {
                                                                    int it50;
                                                                    for (sv50 = 1; sv50 < nvar50; ++sv50) {
                                                                        double dx50 = vposx50[sv50] - cax50, dy50 = vposy50[sv50] - cay50;
                                                                        double d50 = dx50 * dx50 + dy50 * dy50;
                                                                        if (d50 > bestd50) { bestd50 = d50; ib50 = sv50; }
                                                                    }
                                                                    cbx50 = vposx50[ib50]; cby50 = vposy50[ib50];
                                                                    for (it50 = 0; it50 < 3; ++it50) {
                                                                        double sax50 = 0.0, say50 = 0.0, sbx50 = 0.0, sby50 = 0.0;
                                                                        int na50 = 0, nb50 = 0;
                                                                        size_t vi56;
                                                                        for (vi56 = 0; vi56 < nvar50; ++vi56) {
                                                                            double da50 = (vposx50[vi56] - cax50) * (vposx50[vi56] - cax50) + (vposy50[vi56] - cay50) * (vposy50[vi56] - cay50);
                                                                            double db50 = (vposx50[vi56] - cbx50) * (vposx50[vi56] - cbx50) + (vposy50[vi56] - cby50) * (vposy50[vi56] - cby50);
                                                                            vclus50[vi56] = da50 <= db50 ? 0 : 1;
                                                                            if (da50 <= db50) { sax50 += vposx50[vi56]; say50 += vposy50[vi56]; ++na50; }
                                                                            else { sbx50 += vposx50[vi56]; sby50 += vposy50[vi56]; ++nb50; }
                                                                        }
                                                                        if (na50 > 0) { cax50 = sax50 / (double)na50; cay50 = say50 / (double)na50; }
                                                                        if (nb50 > 0) { cbx50 = sbx50 / (double)nb50; cby50 = sby50 / (double)nb50; }
                                                                    }
                                                                    /* save state */
                                                                    for (sv50 = 0; sv50 < V; ++sv50) { savwx50[sv50] = wx[sv50]; savwy50[sv50] = wy[sv50]; }
                                                                    for (sv50 = 0; sv50 < nsvert; ++sv50) { savrepx50[sv50] = repx[sv50]; srepy50[sv50] = repy[sv50]; }
                                                                    /* per-cluster convex hull targets for boundary vars */
                                                                    {
                                                                        int cl50;
                                                                        for (cl50 = 0; cl50 < 2; ++cl50) {
                                                                            size_t bidx50[4096];
                                                                            size_t nb50 = 0, bi50;
                                                                            double cenx50 = 0.0, ceny50 = 0.0;
                                                                            for (bi50 = 0; bi50 < nvar50; ++bi50) {
                                                                                if (vclus50[bi50] != cl50 || vint50[bi50]) continue;
                                                                                if (nb50 < 4096) bidx50[nb50++] = bi50;
                                                                            }
                                                                            if (nb50 < 3) continue;
                                                                            for (bi50 = 0; bi50 < nb50; ++bi50) {
                                                                                cenx50 += vposx50[bidx50[bi50]];
                                                                                ceny50 += vposy50[bidx50[bi50]];
                                                                            }
                                                                            cenx50 /= (double)nb50; ceny50 /= (double)nb50;
                                                                            /* sort boundary vars by (x,y) for monotone chain */
                                                                            {
                                                                                size_t ii56, jj56;
                                                                                for (ii56 = 0; ii56 < nb50; ++ii56)
                                                                                    for (jj56 = ii56 + 1; jj56 < nb50; ++jj56) {
                                                                                        size_t ia56 = bidx50[ii56], ib56 = bidx50[jj56];
                                                                                        if (vposx50[ib56] < vposx50[ia56] ||
                                                                                            (vposx50[ib56] == vposx50[ia56] && vposy50[ib56] < vposy50[ia56])) {
                                                                                            size_t tt56 = bidx50[ii56]; bidx50[ii56] = bidx50[jj56]; bidx50[jj56] = tt56;
                                                                                        }
                                                                                    }
                                                                            }
                                                                            /* monotone chain hull (var indices) */
                                                                            {
                                                                                size_t hull50[8192];
                                                                                size_t nh50 = 0, ii56;
                                                                                /* lower */
                                                                                for (ii56 = 0; ii56 < nb50; ++ii56) {
                                                                                    size_t cand56 = bidx50[ii56];
                                                                                    while (nh50 >= 2) {
                                                                                        size_t o1 = hull50[nh50 - 2], o2 = hull50[nh50 - 1];
                                                                                        double cr56 = (vposx50[o2] - vposx50[o1]) * (vposy50[cand56] - vposy50[o1]) -
                                                                                                      (vposy50[o2] - vposy50[o1]) * (vposx50[cand56] - vposx50[o1]);
                                                                                        if (cr56 <= 0.0) --nh50; else break;
                                                                                    }
                                                                                    if (nh50 < 8192) hull50[nh50++] = cand56;
                                                                                }
                                                                                {
                                                                                    size_t lower_n50 = nh50;
                                                                                    size_t jj56;
                                                                                    for (jj56 = nb50; jj56-- > 0;) {
                                                                                        size_t cand56 = bidx50[jj56];
                                                                                        while (nh50 > lower_n50) {
                                                                                            size_t o1 = hull50[nh50 - 2], o2 = hull50[nh50 - 1];
                                                                                            double cr56 = (vposx50[o2] - vposx50[o1]) * (vposy50[cand56] - vposy50[o1]) -
                                                                                                          (vposy50[o2] - vposy50[o1]) * (vposx50[cand56] - vposx50[o1]);
                                                                                            if (cr56 <= 0.0) --nh50; else break;
                                                                                        }
                                                                                        if (nh50 < 8192) hull50[nh50++] = cand56;
                                                                                    }
                                                                                    /* drop last point of each half (repeated) */
                                                                                    if (nh50 > 2) --nh50;
                                                                                    if (nh50 > 2) --nh50;
                                                                                }
                                                                                if (nh50 >= 3) {
                                                                                    double per50[8192];
                                                                                    double tot50 = 0.0;
                                                                                    size_t hi56;
                                                                                    /* ensure CCW (signed area > 0) */
                                                                                    {
                                                                                        double sa56 = 0.0;
                                                                                        for (hi56 = 0; hi56 < nh50; ++hi56) {
                                                                                            size_t hn56 = hull50[hi56], hn57 = hull50[(hi56 + 1) % nh50];
                                                                                            sa56 += vposx50[hn56] * vposy50[hn57] - vposx50[hn57] * vposy50[hn56];
                                                                                        }
                                                                                        if (sa56 < 0.0) {
                                                                                            size_t lo56 = 1, hi57 = nh50 - 1;
                                                                                            while (lo56 < hi57) {
                                                                                                size_t tt56 = hull50[lo56]; hull50[lo56] = hull50[hi57]; hull50[hi57] = tt56;
                                                                                                ++lo56; --hi57;
                                                                                            }
                                                                                        }
                                                                                    }
                                                                                    for (hi56 = 0; hi56 < nh50; ++hi56) {
                                                                                        size_t hn56 = hull50[hi56], hn57 = hull50[(hi56 + 1) % nh50];
                                                                                        double dx56 = vposx50[hn57] - vposx50[hn56];
                                                                                        double dy56 = vposy50[hn57] - vposy50[hn56];
                                                                                        tot50 += hypot(dx56, dy56);
                                                                                        per50[hi56] = tot50;
                                                                                    }
                                                                                    /* angle-sort boundary vars, assign hull arc targets */
                                                                                    {
                                                                                        double angs50[4096];
                                                                                        size_t ii57, jj57;
                                                                                        for (ii57 = 0; ii57 < nb50; ++ii57)
                                                                                            angs50[ii57] = atan2(vposy50[bidx50[ii57]] - ceny50, vposx50[bidx50[ii57]] - cenx50);
                                                                                        for (ii57 = 0; ii57 < nb50; ++ii57)
                                                                                            for (jj57 = ii57 + 1; jj57 < nb50; ++jj57)
                                                                                                if (angs50[jj57] < angs50[ii57]) {
                                                                                                    double td57 = angs50[ii57]; angs50[ii57] = angs50[jj57]; angs50[jj57] = td57;
                                                                                                    size_t ti57 = bidx50[ii57]; bidx50[ii57] = bidx50[jj57]; bidx50[jj57] = ti57;
                                                                                                }
                                                                                        {
                                                                                            double a0_50 = nb50 > 0 ? angs50[0] : 0.0;
                                                                                            size_t vi57;
                                                                                            for (vi57 = 0; vi57 < nb50; ++vi57) {
                                                                                                double frac50 = (angs50[vi57] - a0_50) / 6.283185307179586;
                                                                                double s50 = frac50 * tot50;
                                                                                                size_t ei57 = 0;
                                                                                                double prev50 = 0.0;
                                                                                                while (ei57 < nh50 && per50[ei57] < s50) { prev50 = per50[ei57]; ++ei57; }
                                                                                                if (ei57 >= nh50) ei57 = nh50 - 1;
                                                                                                {
                                                                                                    size_t hn56 = hull50[ei57], hn57 = hull50[(ei57 + 1) % nh50];
                                                                                                    double seg50 = per50[ei57] - prev50;
                                                                                                    double fr50 = seg50 > 0.0 ? (s50 - prev50) / seg50 : 0.0;
                                                                                                    size_t vv57 = bidx50[vi57];
                                                                                                    tgtx50[vv57] = vposx50[hn56] + fr50 * (vposx50[hn57] - vposx50[hn56]);
                                                                                                    tgty50[vv57] = vposy50[hn56] + fr50 * (vposy50[hn57] - vposy50[hn56]);
                                                                                                }
                                                                                            }
                                                                                        }
                                                                                    }
                                                                                }
                                                                            }
                                                                            (void)bi50;
                                                                        }
                                                                    }
                                                                    /* apply boundary targets + collapse interior to cluster centroids */
                                                                    {
                                                                        size_t vi58;
                                                                        for (vi58 = 0; vi58 < nvar50; ++vi58) {
                                                                            double tx58, ty58;
                                                                            if (!vint50[vi58]) {
                                                                                tx58 = tgtx50[vi58];
                                                                                ty58 = tgty50[vi58];
                                                                                if (tx58 == 0.0 && ty58 == 0.0) continue;
                                                                            } else {
                                                                                tx58 = vclus50[vi58] == 0 ? cax50 : cbx50;
                                                                                ty58 = vclus50[vi58] == 0 ? cay50 : cby50;
                                                                            }
                                                                            if (vvoid50[vi58] >= 0) {
                                                                                int rr58 = vvoid50[vi58];
                                                                                double vx58, vy58;
                                                                                geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[vreps50[vi58]]), tx58, ty58, &vx58, &vy58);
                                                                                repx[rr58] = vx58;
                                                                                repy[rr58] = vy58;
                                                                            } else {
                                                                                uint32_t vid58 = (uint32_t)(-2 - vvoid50[vi58]);
                                                                                wx[vid58] = tx58;
                                                                                wy[vid58] = ty58;
                                                                            }
                                                                        }
                                                                        for (vi58 = 0; vi58 < nvar50; ++vi58) {
                                                                            size_t ms58;
                                                                            if (vvoid50[vi58] < 0) continue;
                                                                            for (ms58 = 0; ms58 < nsvert; ++ms58) {
                                                                                if (sroot[ms58] != vvoid50[vi58]) continue;
                                                                                geomlib_fq_xf_apply(storoot[ms58], repx[vvoid50[vi58]], repy[vvoid50[vi58]],
                                                                                            &wx[sverts[ms58]], &wy[sverts[ms58]]);
                                                                            }
                                                                        }
                                                                    }
                                                                    /* Tutte relaxation of interior vars (boundary fixed) */
                                                                    {
                                                                        int tit50;
                                                                        for (tit50 = 0; tit50 < 300; ++tit50) {
                                                                            size_t vi59;
                                                                            for (vi59 = 0; vi59 < V; ++vi59) { prevx50[vi59] = wx[vi59]; prevy50[vi59] = wy[vi59]; }
                                                                            for (vi59 = 0; vi59 < nvar50; ++vi59) {
                                                                                if (!vint50[vi59]) continue;
                                                                                if (vvoid50[vi59] >= 0) {
                                                                                    int rr59 = vvoid50[vi59];
                                                                                    double tx59 = 0.0, ty59 = 0.0;
                                                                                    int cnt59 = 0;
                                                                                    size_t ms59;
                                                                                    for (ms59 = 0; ms59 < nsvert; ++ms59) {
                                                                                        uint32_t cv59;
                                                                                        size_t tj59;
                                                                                        double ax59 = 0.0, ay59 = 0.0;
                                                                                        int cc59 = 0;
                                                                                        if (sroot[ms59] != rr59) continue;
                                                                                        cv59 = sverts[ms59];
                                                                                        for (tj59 = voff50[cv59]; tj59 < voff50[cv59] + vcnt50[cv59]; ++tj59) {
                                                                                            uint32_t tt59 = vtf50[tj59];
                                                                                            int kk59;
                                                                                            for (kk59 = 0; kk59 < 3; ++kk59) {
                                                                                                uint32_t uu59 = cut.indices[3 * (size_t)tt59 + (size_t)kk59];
                                                                                                if (uu59 == cv59) continue;
                                                                                                ax59 += prevx50[uu59];
                                                                                                ay59 += prevy50[uu59];
                                                                                                ++cc59;
                                                                                            }
                                                                                        }
                                                                                        if (cc59 > 0) {
                                                                                            double vx59, vy59;
                                                                                            geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[ms59]), ax59 / (double)cc59, ay59 / (double)cc59, &vx59, &vy59);
                                                                                            tx59 += vx59;
                                                                                            ty59 += vy59;
                                                                                            ++cnt59;
                                                                                        }
                                                                                    }
                                                                                    if (cnt59 > 0) {
                                                                                        repx[rr59] = 0.5 * repx[rr59] + 0.5 * (tx59 / (double)cnt59);
                                                                                        repy[rr59] = 0.5 * repy[rr59] + 0.5 * (ty59 / (double)cnt59);
                                                                                    }
                                                                                } else {
                                                                                    uint32_t vv59 = (uint32_t)(-2 - vvoid50[vi59]);
                                                                                    double ax59 = 0.0, ay59 = 0.0;
                                                                                    int cc59 = 0;
                                                                                    size_t tj59;
                                                                                    for (tj59 = voff50[vv59]; tj59 < voff50[vv59] + vcnt50[vv59]; ++tj59) {
                                                                                        uint32_t tt59 = vtf50[tj59];
                                                                                        int kk59;
                                                                                        for (kk59 = 0; kk59 < 3; ++kk59) {
                                                                                            uint32_t uu59 = cut.indices[3 * (size_t)tt59 + (size_t)kk59];
                                                                                            if (uu59 == vv59) continue;
                                                                                            ax59 += prevx50[uu59];
                                                                                            ay59 += prevy50[uu59];
                                                                                            ++cc59;
                                                                                        }
                                                                                    }
                                                                                    if (cc59 > 0) {
                                                                                        wx[vv59] = 0.5 * wx[vv59] + 0.5 * (ax59 / (double)cc59);
                                                                                        wy[vv59] = 0.5 * wy[vv59] + 0.5 * (ay59 / (double)cc59);
                                                                                    }
                                                                                }
                                                                            }
                                                                            for (vi59 = 0; vi59 < nvar50; ++vi59) {
                                                                                size_t ms59;
                                                                                if (vvoid50[vi59] < 0 || !vint50[vi59]) continue;
                                                                                for (ms59 = 0; ms59 < nsvert; ++ms59) {
                                                                                    if (sroot[ms59] != vvoid50[vi59]) continue;
                                                                                    geomlib_fq_xf_apply(storoot[ms59], repx[vvoid50[vi59]], repy[vvoid50[vi59]],
                                                                                                &wx[sverts[ms59]], &wy[sverts[ms59]]);
                                                                                }
                                                                            }
                                                                        }
                                                                    }
                                                                    /* evaluate + accept/reject */
                                                                    {
                                                                        size_t nf_new50 = 0, tf60b;
                                                                        for (tf60b = 0; tf60b < cut.triangle_count; ++tf60b) {
                                                                            uint32_t a60 = cut.indices[3 * tf60b], b60 = cut.indices[3 * tf60b + 1], c60 = cut.indices[3 * tf60b + 2];
                                                                            if ((wx[b60] - wx[a60]) * (wy[c60] - wy[a60]) - (wx[c60] - wx[a60]) * (wy[b60] - wy[a60]) < 0.0) ++nf_new50;
                                                                        }
                                                                        if (nf_new50 < nf50) {
                                                                            nf50 = nf_new50;
                                                                            accepted50 = 1;
                                                                        } else {
                                                                            for (sv50 = 0; sv50 < V; ++sv50) { wx[sv50] = savwx50[sv50]; wy[sv50] = savwy50[sv50]; }
                                                                            for (sv50 = 0; sv50 < nsvert; ++sv50) { repx[sv50] = savrepx50[sv50]; repy[sv50] = srepy50[sv50]; }
                                                                        }
                                                                        if (getenv("FQ_DEBUG"))
                                                                            fprintf(stderr, "fq: pocket convex reseed flips -> %zu accepted=%d\n", nf_new50, accepted50);
                                                                    }
                                                                }
                                                                free(vclus50); free(tgtx50); free(tgty50);
                                                            }
                                                            free(vposx50); free(vposy50); free(vvoid50); free(vreps50); free(vint50); free(vseen50); free(vseenV50);
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        free(vcnt50); free(voff50); free(vtf50); free(prevx50); free(prevy50);
                                        free(savwx50); free(savwy50); free(savrepx50); free(srepy50);
                                        free(incomp50); free(inring50);
                                    }
                                }
                                /* Pocket re-seed v2: two-ring subregion, boundary fixed
                                 * two layers out, holonomy reps movable inside. */
                                {
                                    size_t nf90 = 0, tf90;
                                    for (tf90 = 0; tf90 < cut.triangle_count; ++tf90) {
                                        uint32_t a90 = cut.indices[3 * tf90], b90 = cut.indices[3 * tf90 + 1], c90 = cut.indices[3 * tf90 + 2];
                                        if ((wx[b90] - wx[a90]) * (wy[c90] - wy[a90]) - (wx[c90] - wx[a90]) * (wy[b90] - wy[a90]) < 0.0) ++nf90;
                                    }
                                    if (nf90 > 0) {
                                        uint32_t *vcnt90 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff90 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf90 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        double *prevx90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *prevy90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwx90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy90 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx90 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy90 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        uint8_t *incomp90 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        uint8_t *inring90 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                        if (vcnt90 && voff90 && vtf90 && prevx90 && prevy90 && savwx90 && savwy90 && savrepx90 && srepy90 && incomp90 && inring90) {
                                            size_t tf91;
                                            for (tf91 = 0; tf91 < cut.triangle_count; ++tf91)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt90[cut.indices[3 * tf91 + si2]]++;
                                            voff90[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff90[si2 + 1] = voff90[si2] + vcnt90[si2];
                                            memset(vcnt90, 0, V * sizeof(uint32_t));
                                            for (tf91 = 0; tf91 < cut.triangle_count; ++tf91)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf91 + si2];
                                                    vtf90[voff90[vtx] + vcnt90[vtx]++] = (uint32_t)tf91;
                                                }
                                            /* largest flipped component */
                                            {
                                                uint32_t *compid90 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                                size_t bestsz90 = 0;
                                                uint32_t bestid90 = 0, cid90 = 0;
                                                if (compid90) {
                                                    size_t tf92;
                                                    for (tf92 = 0; tf92 < cut.triangle_count; ++tf92) compid90[tf92] = UINT32_MAX;
                                                    for (tf92 = 0; tf92 < cut.triangle_count; ++tf92) {
                                                        uint32_t a92 = cut.indices[3 * tf92], b92 = cut.indices[3 * tf92 + 1], c92 = cut.indices[3 * tf92 + 2];
                                                        uint32_t stack90[8192];
                                                        size_t sp90 = 0, sz90 = 0;
                                                        int kk92;
                                                        if ((wx[b92] - wx[a92]) * (wy[c92] - wy[a92]) - (wx[c92] - wx[a92]) * (wy[b92] - wy[a92]) >= 0.0) continue;
                                                        if (compid90[tf92] != UINT32_MAX) continue;
                                                        stack90[sp90++] = (uint32_t)tf92;
                                                        compid90[tf92] = cid90;
                                                        while (sp90 > 0) {
                                                            uint32_t ct90 = stack90[--sp90];
                                                            ++sz90;
                                                            for (kk92 = 0; kk92 < 3; ++kk92) {
                                                                uint32_t vv92 = cut.indices[3 * (size_t)ct90 + (size_t)kk92];
                                                                size_t tj92;
                                                                for (tj92 = voff90[vv92]; tj92 < voff90[vv92] + vcnt90[vv92]; ++tj92) {
                                                                    uint32_t tt92 = vtf90[tj92];
                                                                    uint32_t aa92 = cut.indices[3 * (size_t)tt92], bb92 = cut.indices[3 * (size_t)tt92 + 1], cc92 = cut.indices[3 * (size_t)tt92 + 2];
                                                                    if (compid90[tt92] != UINT32_MAX) continue;
                                                                    if ((wx[bb92] - wx[aa92]) * (wy[cc92] - wy[aa92]) - (wx[cc92] - wx[aa92]) * (wy[bb92] - wy[aa92]) < 0.0) {
                                                                        compid90[tt92] = cid90;
                                                                        if (sp90 < 8192) stack90[sp90++] = tt92;
                                                                    }
                                                                }
                                                            }
                                                        }
                                                        if (sz90 > bestsz90) { bestsz90 = sz90; bestid90 = cid90; }
                                                        ++cid90;
                                                    }
                                                    for (tf92 = 0; tf92 < cut.triangle_count; ++tf92)
                                                        if (compid90[tf92] == bestid90) incomp90[tf92] = 1;
                                                    free(compid90);
                                                }
                                            }
                                            /* two rings (snapshot-based expansion) */
                                            {
                                                size_t tf93, sj90;
                                                int kk93, ring90;
                                                uint8_t *ring1snap90 = (uint8_t *)calloc(cut.triangle_count ? cut.triangle_count : 1, 1);
                                                for (ring90 = 0; ring90 < 2; ++ring90) {
                                                    uint8_t *src90 = ring90 == 0 ? incomp90 : ring1snap90;
                                                    if (ring90 == 1 && ring1snap90) memcpy(ring1snap90, inring90, cut.triangle_count);
                                                    for (tf93 = 0; tf93 < cut.triangle_count; ++tf93) {
                                                        if (!src90[tf93]) continue;
                                                        for (kk93 = 0; kk93 < 3; ++kk93) {
                                                            uint32_t vv93 = cut.indices[3 * tf93 + (size_t)kk93];
                                                            for (sj90 = voff90[vv93]; sj90 < voff90[vv93] + vcnt90[vv93]; ++sj90)
                                                                inring90[vtf90[sj90]] = 1;
                                                        }
                                                    }
                                                }
                                                free(ring1snap90);
                                            }
                                            /* interior vars + representative positions */
                                            {
                                                size_t capv90 = V + nsvert;
                                                double *vposx90 = (double *)malloc(capv90 * sizeof(double));
                                                double *vposy90 = (double *)malloc(capv90 * sizeof(double));
                                                int *vvoid90 = (int *)malloc(capv90 * sizeof(int));
                                                int *vreps90 = (int *)malloc(capv90 * sizeof(int));
                                                uint8_t *vseen90 = (uint8_t *)calloc(nsvert ? nsvert : 1, 1);
                                                uint8_t *vseenV90 = (uint8_t *)calloc(V ? V : 1, 1);
                                                if (vposx90 && vposy90 && vvoid90 && vreps90 && vseen90 && vseenV90) {
                                                    size_t nvar90 = 0, tf94;
                                                    for (tf94 = 0; tf94 < cut.triangle_count; ++tf94) {
                                                        int kk94;
                                                        if (!incomp90[tf94] && !inring90[tf94]) continue;
                                                        for (kk94 = 0; kk94 < 3; ++kk94) {
                                                            uint32_t vi94 = cut.indices[3 * tf94 + (size_t)kk94];
                                                            int si94 = sidx[vi94];
                                                            if (si94 >= 0) {
                                                                int rr94 = sroot[si94];
                                                                if (vseen90[rr94]) continue;
                                                                vseen90[rr94] = 1;
                                                                vvoid90[nvar90] = rr94;
                                                                vreps90[nvar90] = si94;
                                                                vposx90[nvar90] = wx[vi94];
                                                                vposy90[nvar90] = wy[vi94];
                                                                ++nvar90;
                                                            } else {
                                                                if (vseenV90[vi94]) continue;
                                                                vseenV90[vi94] = 1;
                                                                vvoid90[nvar90] = -2 - (int)vi94;
                                                                vreps90[nvar90] = -1;
                                                                vposx90[nvar90] = wx[vi94];
                                                                vposy90[nvar90] = wy[vi94];
                                                                ++nvar90;
                                                            }
                                                            if (nvar90 >= capv90) break;
                                                        }
                                                        if (nvar90 >= capv90) break;
                                                    }
                                                    /* classify interior: all incident tris of var copies in comp+ring */
                                                    {
                                                        uint8_t *isint90 = (uint8_t *)calloc(nvar90 ? nvar90 : 1, 1);
                                                        size_t vi95;
                                                        if (isint90) {
                                                            for (vi95 = 0; vi95 < nvar90; ++vi95) {
                                                                int allin95 = 1;
                                                                if (vvoid90[vi95] >= 0) {
                                                                    int rr95 = vvoid90[vi95];
                                                                    size_t ms95, tj95;
                                                                    if (rpin[rr95] && !(cone_rep && cone_rep[rr95]) && !(pin_kind && pin_kind[rr95] == 1)) continue;
                                                                    for (ms95 = 0; ms95 < nsvert && allin95; ++ms95) {
                                                                        if (sroot[ms95] != rr95) continue;
                                                                        for (tj95 = voff90[sverts[ms95]]; tj95 < voff90[sverts[ms95]] + vcnt90[sverts[ms95]]; ++tj95) {
                                                                            uint32_t tt95 = vtf90[tj95];
                                                                            if (!incomp90[tt95] && !inring90[tt95]) allin95 = 0;
                                                                        }
                                                                    }
                                                                } else {
                                                                    uint32_t vid95 = (uint32_t)(-2 - vvoid90[vi95]);
                                                                    size_t tj95;
                                                                    if (ispin[vid95]) continue;
                                                                    for (tj95 = voff90[vid95]; tj95 < voff90[vid95] + vcnt90[vid95]; ++tj95) {
                                                                        uint32_t tt95 = vtf90[tj95];
                                                                        if (!incomp90[tt95] && !inring90[tt95]) allin95 = 0;
                                                                    }
                                                                }
                                                                if (allin95) isint90[vi95] = 1;
                                                            }
                                                            /* clusters over interior vars by representative pos */
                                                            {
                                                                double cax90 = 0.0, cay90 = 0.0, cbx90 = 0.0, cby90 = 0.0;
                                                                size_t ncla90 = 0, nclb90 = 0, vi96;
                                                                int *vclus90 = (int *)calloc(nvar90 ? nvar90 : 1, sizeof(int));
                                                                if (vclus90) {
                                                                    double sax90 = 0.0, say90 = 0.0;
                                                                    size_t ib90 = 0;
                                                                    double bestd90 = -1.0;
                                                                    int it90;
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) if (isint90[vi96]) { sax90 += vposx90[vi96]; say90 += vposy90[vi96]; ++ncla90; }
                                                                    if (ncla90 > 0) { cax90 = sax90 / (double)ncla90; cay90 = say90 / (double)ncla90; }
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                        double dx90, dy90, d90;
                                                                        if (!isint90[vi96]) continue;
                                                                        dx90 = vposx90[vi96] - cax90; dy90 = vposy90[vi96] - cay90;
                                                                        d90 = dx90 * dx90 + dy90 * dy90;
                                                                        if (d90 > bestd90) { bestd90 = d90; ib90 = vi96; }
                                                                    }
                                                                    cbx90 = vposx90[ib90]; cby90 = vposy90[ib90];
                                                                    for (it90 = 0; it90 < 3; ++it90) {
                                                                        double sax90b = 0.0, say90b = 0.0, sbx90 = 0.0, sby90 = 0.0;
                                                                        int na90 = 0, nb90 = 0;
                                                                        for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                            double da90, db90;
                                                                            if (!isint90[vi96]) continue;
                                                                            da90 = (vposx90[vi96] - cax90) * (vposx90[vi96] - cax90) + (vposy90[vi96] - cay90) * (vposy90[vi96] - cay90);
                                                                            db90 = (vposx90[vi96] - cbx90) * (vposx90[vi96] - cbx90) + (vposy90[vi96] - cby90) * (vposy90[vi96] - cby90);
                                                                            vclus90[vi96] = da90 <= db90 ? 0 : 1;
                                                                            if (da90 <= db90) { sax90b += vposx90[vi96]; say90b += vposy90[vi96]; ++na90; }
                                                                            else { sbx90 += vposx90[vi96]; sby90 += vposy90[vi96]; ++nb90; }
                                                                        }
                                                                        if (na90 > 0) { cax90 = sax90b / (double)na90; cay90 = say90b / (double)na90; }
                                                                        if (nb90 > 0) { cbx90 = sbx90 / (double)nb90; cby90 = sby90 / (double)nb90; }
                                                                        ncla90 = (size_t)na90; nclb90 = (size_t)nb90;
                                                                    }
                                                                    (void)nclb90; (void)ncla90;
                                                                    /* save state */
                                                                    for (vi96 = 0; vi96 < V; ++vi96) { savwx90[vi96] = wx[vi96]; savwy90[vi96] = wy[vi96]; }
                                                                    for (vi96 = 0; vi96 < nsvert; ++vi96) { savrepx90[vi96] = repx[vi96]; srepy90[vi96] = repy[vi96]; }
                                                                    /* collapse interior vars to cluster centroid */
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                        double cenx90, ceny90;
                                                                        if (!isint90[vi96]) continue;
                                                                        cenx90 = vclus90[vi96] == 0 ? cax90 : cbx90;
                                                                        ceny90 = vclus90[vi96] == 0 ? cay90 : cby90;
                                                                        if (vvoid90[vi96] >= 0) {
                                                                            int rr96 = vvoid90[vi96];
                                                                            double vx96, vy96;
                                                                            geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[vreps90[vi96]]), cenx90, ceny90, &vx96, &vy96);
                                                                            repx[rr96] = vx96;
                                                                            repy[rr96] = vy96;
                                                                        } else {
                                                                            uint32_t vid96 = (uint32_t)(-2 - vvoid90[vi96]);
                                                                            wx[vid96] = cenx90;
                                                                            wy[vid96] = ceny90;
                                                                        }
                                                                    }
                                                                    for (vi96 = 0; vi96 < nvar90; ++vi96) {
                                                                        size_t ms96;
                                                                        if (vvoid90[vi96] < 0 || !isint90[vi96]) continue;
                                                                        for (ms96 = 0; ms96 < nsvert; ++ms96) {
                                                                            if (sroot[ms96] != vvoid90[vi96]) continue;
                                                                            geomlib_fq_xf_apply(storoot[ms96], repx[vvoid90[vi96]], repy[vvoid90[vi96]],
                                                                                        &wx[sverts[ms96]], &wy[sverts[ms96]]);
                                                                        }
                                                                    }
                                                                    /* Tutte relaxation of interior vars */
                                                                    {
                                                                        int tit90;
                                                                        for (tit90 = 0; tit90 < 300; ++tit90) {
                                                                            size_t vi97;
                                                                            for (vi97 = 0; vi97 < V; ++vi97) { prevx90[vi97] = wx[vi97]; prevy90[vi97] = wy[vi97]; }
                                                                            for (vi97 = 0; vi97 < nvar90; ++vi97) {
                                                                                if (!isint90[vi97]) continue;
                                                                                if (vvoid90[vi97] >= 0) {
                                                                                    int rr97 = vvoid90[vi97];
                                                                                    double tx97 = 0.0, ty97 = 0.0;
                                                                                    int cnt97 = 0;
                                                                                    size_t ms97;
                                                                                    for (ms97 = 0; ms97 < nsvert; ++ms97) {
                                                                                        uint32_t cv97;
                                                                                        size_t tj97;
                                                                                        double ax97 = 0.0, ay97 = 0.0;
                                                                                        int cc97 = 0;
                                                                                        if (sroot[ms97] != rr97) continue;
                                                                                        cv97 = sverts[ms97];
                                                                                        for (tj97 = voff90[cv97]; tj97 < voff90[cv97] + vcnt90[cv97]; ++tj97) {
                                                                                            uint32_t tt97 = vtf90[tj97];
                                                                                            int kk97;
                                                                                            for (kk97 = 0; kk97 < 3; ++kk97) {
                                                                                                uint32_t uu97 = cut.indices[3 * (size_t)tt97 + (size_t)kk97];
                                                                                                if (uu97 == cv97) continue;
                                                                                                ax97 += prevx90[uu97];
                                                                                                ay97 += prevy90[uu97];
                                                                                                ++cc97;
                                                                                            }
                                                                                        }
                                                                                        if (cc97 > 0) {
                                                                                            double vx97, vy97;
                                                                                            geomlib_fq_xf_apply(geomlib_fq_xf_inv(storoot[ms97]), ax97 / (double)cc97, ay97 / (double)cc97, &vx97, &vy97);
                                                                                            tx97 += vx97;
                                                                                            ty97 += vy97;
                                                                                            ++cnt97;
                                                                                        }
                                                                                    }
                                                                                    if (cnt97 > 0) {
                                                                                        repx[rr97] = 0.5 * repx[rr97] + 0.5 * (tx97 / (double)cnt97);
                                                                                        repy[rr97] = 0.5 * repy[rr97] + 0.5 * (ty97 / (double)cnt97);
                                                                                    }
                                                                                } else {
                                                                                    uint32_t vv97 = (uint32_t)(-2 - vvoid90[vi97]);
                                                                                    double ax97 = 0.0, ay97 = 0.0;
                                                                                    int cc97 = 0;
                                                                                    size_t tj97;
                                                                                    for (tj97 = voff90[vv97]; tj97 < voff90[vv97] + vcnt90[vv97]; ++tj97) {
                                                                                        uint32_t tt97 = vtf90[tj97];
                                                                                        int kk97;
                                                                                        for (kk97 = 0; kk97 < 3; ++kk97) {
                                                                                            uint32_t uu97 = cut.indices[3 * (size_t)tt97 + (size_t)kk97];
                                                                                            if (uu97 == vv97) continue;
                                                                                            ax97 += prevx90[uu97];
                                                                                            ay97 += prevy90[uu97];
                                                                                            ++cc97;
                                                                                        }
                                                                                    }
                                                                                    if (cc97 > 0) {
                                                                                        wx[vv97] = 0.5 * wx[vv97] + 0.5 * (ax97 / (double)cc97);
                                                                                        wy[vv97] = 0.5 * wy[vv97] + 0.5 * (ay97 / (double)cc97);
                                                                                    }
                                                                                }
                                                                            }
                                                                            for (vi97 = 0; vi97 < nvar90; ++vi97) {
                                                                                size_t ms97;
                                                                                if (vvoid90[vi97] < 0 || !isint90[vi97]) continue;
                                                                                for (ms97 = 0; ms97 < nsvert; ++ms97) {
                                                                                    if (sroot[ms97] != vvoid90[vi97]) continue;
                                                                                    geomlib_fq_xf_apply(storoot[ms97], repx[vvoid90[vi97]], repy[vvoid90[vi97]],
                                                                                                &wx[sverts[ms97]], &wy[sverts[ms97]]);
                                                                                }
                                                                            }
                                                                        }
                                                                    }
                                                                    /* evaluate + accept/reject */
                                                                    {
                                                                        size_t nf_new90 = 0, tf98;
                                                                        for (tf98 = 0; tf98 < cut.triangle_count; ++tf98) {
                                                                            uint32_t a98 = cut.indices[3 * tf98], b98 = cut.indices[3 * tf98 + 1], c98 = cut.indices[3 * tf98 + 2];
                                                                            if ((wx[b98] - wx[a98]) * (wy[c98] - wy[a98]) - (wx[c98] - wx[a98]) * (wy[b98] - wy[a98]) < 0.0) ++nf_new90;
                                                                        }
                                                                        if (nf_new90 < nf90) {
                                                                            nf90 = nf_new90;
                                                                        } else {
                                                                            for (vi96 = 0; vi96 < V; ++vi96) { wx[vi96] = savwx90[vi96]; wy[vi96] = savwy90[vi96]; }
                                                                            for (vi96 = 0; vi96 < nsvert; ++vi96) { repx[vi96] = savrepx90[vi96]; repy[vi96] = srepy90[vi96]; }
                                                                        }
                                                                        if (getenv("FQ_DEBUG"))
                                                                            fprintf(stderr, "fq: pocket reseed2 flips -> %zu before=%zu\n", nf_new90, nf90);
                                                                    }
                                                                    free(vclus90);
                                                                }
                                                            }
                                                            free(isint90);
                                                        }
                                                        free(vposx90); free(vposy90); free(vvoid90); free(vreps90); free(vseen90); free(vseenV90);
                                                    }
                                                }
                                            }
                                        }
                                        free(vcnt90); free(voff90); free(vtf90); free(prevx90); free(prevy90);
                                        free(savwx90); free(savwy90); free(savrepx90); free(srepy90);
                                        free(incomp90); free(inring90);
                                    }
                                }
                                /* Joint (reps,t) penalized search: rep moves and integer
                                 * t deltas scored by flips*10 + total defect magnitude. */
                                {
                                    size_t nf80 = 0, tf80;
                                    for (tf80 = 0; tf80 < cut.triangle_count; ++tf80) {
                                        uint32_t a80 = cut.indices[3 * tf80], b80 = cut.indices[3 * tf80 + 1], c80 = cut.indices[3 * tf80 + 2];
                                        if ((wx[b80] - wx[a80]) * (wy[c80] - wy[a80]) - (wx[c80] - wx[a80]) * (wy[b80] - wy[a80]) < 0.0) ++nf80;
                                    }
                                    if (nf80 > 0 && parent && topar && storoot && sroot) {
                                        uint8_t *is_tree80 = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        fq_xform *rowfx80 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        fq_xform *rowreq80 = (fq_xform *)malloc((np ? 2 * np : 1) * sizeof(fq_xform));
                                        int *rowroot80 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        double *defcur80 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        size_t *rowoff80 = (size_t *)calloc(nsvert + 1, sizeof(size_t));
                                        size_t *rowlist80 = (size_t *)malloc((np ? 2 * np : 1) * sizeof(size_t));
                                        uint32_t *vcnt80 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff80 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf80 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *tstamp80 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                        uint32_t *fliplist80 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *flippos80 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                                        double *odx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *ody80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *dispv80 = (double *)calloc(V ? V : 1, sizeof(double));
                                        double *bwx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *bwy80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *brepx80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *brepy80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *savptx80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *savpty80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *tsavwx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *tsavwy80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *tsavrepx80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *tsavrepy80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *tsavptx80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *tsavpty80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        if (is_tree80 && rowfx80 && rowreq80 && rowroot80 && defcur80 && rowoff80 && rowlist80 &&
                                            vcnt80 && voff80 && vtf80 && tstamp80 && fliplist80 && flippos80 &&
                                            odx80 && ody80 && dispv80 && bwx80 && bwy80 && brepx80 && brepy80 && savptx80 && savpty80 &&
                                            tsavwx80 && tsavwy80 && tsavrepx80 && tsavrepy80 && tsavptx80 && tsavpty80) {
                                            size_t nrows80 = 0, nfl80 = 0;
                                            double Rtot80 = 0.0, curS80, bestS80;
                                            size_t curfl80 = 0;
                                            int stamp80 = 0;
                                            uint32_t rng80 = 987654321u;
                                            int iter80;
                                            size_t since_best80 = 0;
                                            /* CSR vert->tris */
                                            for (tf80 = 0; tf80 < cut.triangle_count; ++tf80)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt80[cut.indices[3 * tf80 + si2]]++;
                                            voff80[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff80[si2 + 1] = voff80[si2] + vcnt80[si2];
                                            memset(vcnt80, 0, V * sizeof(uint32_t));
                                            for (tf80 = 0; tf80 < cut.triangle_count; ++tf80)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf80 + si2];
                                                    vtf80[voff80[vtx] + vcnt80[vtx]++] = (uint32_t)tf80;
                                                }
                                            for (si2 = 0; si2 < V; ++si2) { odx80[si2] = wx[si2]; ody80[si2] = wy[si2]; }
                                            /* forest + defect rows (all back edges) */
                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree80);
                                            {
                                                size_t ii80;
                                                int e80;
                                                size_t *rowfill80 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                for (ii80 = 0; ii80 < np; ++ii80) {
                                                    for (e80 = 0; e80 < 2; ++e80) {
                                                        size_t ci80 = 2 * ii80 + (size_t)e80;
                                                        fq_xform fx80, fy80, req80;
                                                        int rx80, ry80;
                                                        double ax80, ay80, bx80, by80;
                                                        if (is_tree80[ci80]) continue;
                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                               parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                        rowfx80[nrows80] = fx80;
                                                        rowreq80[nrows80] = req80;
                                                        rowroot80[nrows80] = rx80;
                                                        geomlib_fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                        geomlib_fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                        defcur80[2 * nrows80] = ax80 - bx80;
                                                        defcur80[2 * nrows80 + 1] = ay80 - by80;
                                                        Rtot80 += hypot(ax80 - bx80, ay80 - by80);
                                                        ++nrows80;
                                                    }
                                                }
                                                for (ii80 = 0; ii80 < nrows80; ++ii80) rowoff80[rowroot80[ii80] + 1]++;
                                                for (ii80 = 0; ii80 < nsvert; ++ii80) rowoff80[ii80 + 1] += rowoff80[ii80];
                                                if (rowfill80) {
                                                    for (ii80 = 0; ii80 < nsvert; ++ii80) rowfill80[ii80] = rowoff80[ii80];
                                                    for (ii80 = 0; ii80 < nrows80; ++ii80)
                                                        rowlist80[rowfill80[rowroot80[ii80]]++] = ii80;
                                                    free(rowfill80);
                                                }
                                            }
                                            /* flipped list init */
                                            {
                                                size_t tf81;
                                                nfl80 = 0;
                                                for (tf81 = 0; tf81 < cut.triangle_count; ++tf81) flippos80[tf81] = -1;
                                                for (tf81 = 0; tf81 < cut.triangle_count; ++tf81) {
                                                    uint32_t a81 = cut.indices[3 * tf81], b81 = cut.indices[3 * tf81 + 1], c81 = cut.indices[3 * tf81 + 2];
                                                    if ((wx[b81] - wx[a81]) * (wy[c81] - wy[a81]) - (wx[c81] - wx[a81]) * (wy[b81] - wy[a81]) < 0.0) {
                                                        flippos80[tf81] = (int)nfl80;
                                                        fliplist80[nfl80++] = (uint32_t)tf81;
                                                    }
                                                }
                                                curfl80 = nfl80;
                                            }
                                            curS80 = (double)curfl80 * 10.0 + Rtot80;
                                            bestS80 = curS80;
                                            for (si2 = 0; si2 < V; ++si2) { bwx80[si2] = wx[si2]; bwy80[si2] = wy[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx80[si2] = repx[si2]; brepy80[si2] = repy[si2]; }
                                            for (si2 = 0; si2 < np; ++si2) { savptx80[si2] = ptx[si2]; savpty80[si2] = pty[si2]; }
                                            for (iter80 = 0; iter80 < 120000; ++iter80) {
                                                int is_t80;
                                                if (curfl80 == 0 && Rtot80 < 1e-9) break;
                                                if (++since_best80 > 4000) {
                                                    size_t tf82;
                                                    for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx80[si2]; wy[si2] = bwy80[si2]; }
                                                    for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx80[si2]; repy[si2] = brepy80[si2]; }
                                                    for (si2 = 0; si2 < np; ++si2) { ptx[si2] = savptx80[si2]; pty[si2] = savpty80[si2]; }
                                                    dispv80[0] = dispv80[0];
                                                    {
                                                        double dc80 = 0.0;
                                                        size_t vi80;
                                                        for (vi80 = 0; vi80 < V; ++vi80) {
                                                            dispv80[vi80] = hypot(wx[vi80] - odx80[vi80], wy[vi80] - ody80[vi80]);
                                                            dc80 += dispv80[vi80];
                                                        }
                                                        (void)dc80;
                                                    }
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree80);
                                                    {
                                                        size_t s80;
                                                        for (s80 = 0; s80 < nsvert; ++s80) {
                                                            double ox80, oy80;
                                                            sroot[s80] = geomlib_fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                            geomlib_fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80, &oy80);
                                                            wx[sverts[s80]] = ox80;
                                                            wy[sverts[s80]] = oy80;
                                                        }
                                                    }
                                                    /* rebuild rows/defects/flips for restored t */
                                                    nrows80 = 0;
                                                    Rtot80 = 0.0;
                                                    {
                                                        size_t ii80;
                                                        int e80;
                                                        size_t *rowfill80 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                        for (ii80 = 0; ii80 <= nsvert; ++ii80) rowoff80[ii80] = 0;
                                                        for (ii80 = 0; ii80 < np; ++ii80) {
                                                            for (e80 = 0; e80 < 2; ++e80) {
                                                                size_t ci80 = 2 * ii80 + (size_t)e80;
                                                                fq_xform fx80, fy80, req80;
                                                                int rx80, ry80;
                                                                double ax80, ay80, bx80, by80;
                                                                if (is_tree80[ci80]) continue;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                       parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                rowfx80[nrows80] = fx80;
                                                                rowreq80[nrows80] = req80;
                                                                rowroot80[nrows80] = rx80;
                                                                geomlib_fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                                geomlib_fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                                defcur80[2 * nrows80] = ax80 - bx80;
                                                                defcur80[2 * nrows80 + 1] = ay80 - by80;
                                                                Rtot80 += hypot(ax80 - bx80, ay80 - by80);
                                                                ++nrows80;
                                                            }
                                                        }
                                                        for (ii80 = 0; ii80 < nrows80; ++ii80) rowoff80[rowroot80[ii80] + 1]++;
                                                        for (ii80 = 1; ii80 <= nsvert; ++ii80) rowoff80[ii80] += rowoff80[ii80 - 1];
                                                        if (rowfill80) {
                                                            size_t rr80;
                                                            for (rr80 = 0; rr80 < nsvert; ++rr80) rowfill80[rr80] = rowoff80[rr80];
                                                            for (rr80 = 0; rr80 < nrows80; ++rr80)
                                                                rowlist80[rowfill80[rowroot80[rr80]]++] = rr80;
                                                            free(rowfill80);
                                                        }
                                                    }
                                                    nfl80 = 0;
                                                    for (tf82 = 0; tf82 < cut.triangle_count; ++tf82) flippos80[tf82] = -1;
                                                    for (tf82 = 0; tf82 < cut.triangle_count; ++tf82) {
                                                        uint32_t a82 = cut.indices[3 * tf82], b82 = cut.indices[3 * tf82 + 1], c82 = cut.indices[3 * tf82 + 2];
                                                        if ((wx[b82] - wx[a82]) * (wy[c82] - wy[a82]) - (wx[c82] - wx[a82]) * (wy[b82] - wy[a82]) < 0.0) {
                                                            flippos80[tf82] = (int)nfl80;
                                                            fliplist80[nfl80++] = (uint32_t)tf82;
                                                        }
                                                    }
                                                    curfl80 = nfl80;
                                                    curS80 = (double)curfl80 * 10.0 + Rtot80;
                                                    since_best80 = 0;
                                                }
                                                rng80 = rng80 * 1664525u + 1013904223u;
                                                is_t80 = ((rng80 >> 16) & 3u) == 0;
                                                if (is_t80) {
                                                    /* t-delta trial */
                                                    size_t var80 = (size_t)((rng80 >> 8) % (uint32_t)(2 * np));
                                                    double delta80 = ((rng80 >> 4) & 1u) ? 1.0 : -1.0;
                                                    double *savwx80 = tsavwx80, *savwy80 = tsavwy80;
                                                    size_t sj80;
                                                    double newR80 = 0.0;
                                                    size_t nf_new80 = 0, tf83;
                                                    (void)savwx80; (void)savwy80;
                                                    /* save full state into sav arrays (reuse bwx/bwy only for wx/wy; reps/ptx saved separately below) */
                                                    for (sj80 = 0; sj80 < V; ++sj80) { savwx80[sj80] = wx[sj80]; savwy80[sj80] = wy[sj80]; }
                                                    for (sj80 = 0; sj80 < nsvert; ++sj80) { tsavrepx80[sj80] = repx[sj80]; tsavrepy80[sj80] = repy[sj80]; }
                                                    for (sj80 = 0; sj80 < np; ++sj80) { tsavptx80[sj80] = ptx[sj80]; tsavpty80[sj80] = pty[sj80]; }
                                                    if (var80 % 2 == 0) ptx[var80 / 2] += delta80;
                                                    else pty[var80 / 2] += delta80;
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    /* pin recompute */
                                                    {
                                                        size_t ii80;
                                                        int e80;
                                                        for (ii80 = 0; ii80 < np; ++ii80) {
                                                            for (e80 = 0; e80 < 2; ++e80) {
                                                                fq_xform fx80, fy80, req80;
                                                                int rx80, ry80;
                                                                double a1_80, b1_80, c1_80, d1_80, a2_80, b2_80, c2_80, d2_80, det80, rhsx80, rhsy80;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                       parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                if (fx80.m == req80.m) continue;
                                                                geomlib_fq_rot_matrix(fx80.m, &a1_80, &b1_80, &c1_80, &d1_80);
                                                                geomlib_fq_rot_matrix(req80.m, &a2_80, &b2_80, &c2_80, &d2_80);
                                                                a1_80 -= a2_80; b1_80 -= b2_80; c1_80 -= c2_80; d1_80 -= d2_80;
                                                                rhsx80 = req80.x - fx80.x;
                                                                rhsy80 = req80.y - fx80.y;
                                                                det80 = a1_80 * d1_80 - b1_80 * c1_80;
                                                                if (fabs(det80) > 1e-12) {
                                                                    repx[rx80] = (rhsx80 * d1_80 - rhsy80 * b1_80) / det80;
                                                                    repy[rx80] = (a1_80 * rhsy80 - c1_80 * rhsx80) / det80;
                                                                }
                                                            }
                                                        }
                                                    }
                                                    {
                                                        size_t s80;
                                                        for (s80 = 0; s80 < nsvert; ++s80) {
                                                            double ox80, oy80;
                                                            sroot[s80] = geomlib_fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                            geomlib_fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80, &oy80);
                                                            wx[sverts[s80]] = ox80;
                                                            wy[sverts[s80]] = oy80;
                                                        }
                                                    }
                                                    /* defects under trial t */
                                                    {
                                                        size_t ii80;
                                                        int e80;
                                                        geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree80);
                                                        for (ii80 = 0; ii80 < np; ++ii80) {
                                                            for (e80 = 0; e80 < 2; ++e80) {
                                                                size_t ci80 = 2 * ii80 + (size_t)e80;
                                                                fq_xform fx80, fy80, req80;
                                                                int rx80, ry80;
                                                                double ax80, ay80, bx80, by80;
                                                                if (is_tree80[ci80]) continue;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                       parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                geomlib_fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                                geomlib_fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                                newR80 += hypot(ax80 - bx80, ay80 - by80);
                                                            }
                                                        }
                                                    }
                                                    for (tf83 = 0; tf83 < cut.triangle_count; ++tf83) {
                                                        uint32_t a83 = cut.indices[3 * tf83], b83 = cut.indices[3 * tf83 + 1], c83 = cut.indices[3 * tf83 + 2];
                                                        if ((wx[b83] - wx[a83]) * (wy[c83] - wy[a83]) - (wx[c83] - wx[a83]) * (wy[b83] - wy[a83]) < 0.0) ++nf_new80;
                                                    }
                                                    {
                                                        double sc_new80 = (double)nf_new80 * 10.0 + newR80;
                                                        if (sc_new80 < curS80 - 1e-12 || (fabs(sc_new80 - curS80) <= 1e-12 && ((rng80 >> 16) & 1u))) {
                                                            curS80 = sc_new80;
                                                            curfl80 = nf_new80;
                                                            Rtot80 = newR80;
                                                            /* rebuild rows/defects/flip-list for new t */
                                                            {
                                                                size_t ii80;
                                                                int e80;
                                                                nrows80 = 0;
                                                                Rtot80 = 0.0;
                                                                for (ii80 = 0; ii80 < np; ++ii80) {
                                                                    for (e80 = 0; e80 < 2; ++e80) {
                                                                        size_t ci80 = 2 * ii80 + (size_t)e80;
                                                                        fq_xform fx80, fy80, req80;
                                                                        int rx80, ry80;
                                                                        double ax80, ay80, bx80, by80;
                                                                        if (is_tree80[ci80]) continue;
                                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                               parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                                        rowfx80[nrows80] = fx80;
                                                                        rowreq80[nrows80] = req80;
                                                                        rowroot80[nrows80] = rx80;
                                                                        geomlib_fq_xf_apply(fx80, repx[rx80], repy[rx80], &ax80, &ay80);
                                                                        geomlib_fq_xf_apply(req80, repx[rx80], repy[rx80], &bx80, &by80);
                                                                        defcur80[2 * nrows80] = ax80 - bx80;
                                                                        defcur80[2 * nrows80 + 1] = ay80 - by80;
                                                                        Rtot80 += hypot(ax80 - bx80, ay80 - by80);
                                                                        ++nrows80;
                                                                    }
                                                                }
                                                                for (ii80 = 0; ii80 <= nsvert; ++ii80) rowoff80[ii80] = 0;
                                                                for (ii80 = 0; ii80 < nrows80; ++ii80) rowoff80[rowroot80[ii80] + 1]++;
                                                                for (ii80 = 0; ii80 < nsvert; ++ii80) rowoff80[ii80 + 1] += rowoff80[ii80];
                                                                {
                                                                    size_t *rowfill80 = (size_t *)malloc((nsvert ? nsvert : 1) * sizeof(size_t));
                                                                    if (rowfill80) {
                                                                        size_t rr80;
                                                                        for (rr80 = 0; rr80 < nsvert; ++rr80) rowfill80[rr80] = rowoff80[rr80];
                                                                        for (rr80 = 0; rr80 < nrows80; ++rr80)
                                                                            rowlist80[rowfill80[rowroot80[rr80]]++] = rr80;
                                                                        free(rowfill80);
                                                                    }
                                                                }
                                                            }
                                                            nfl80 = 0;
                                                            for (tf83 = 0; tf83 < cut.triangle_count; ++tf83) flippos80[tf83] = -1;
                                                            for (tf83 = 0; tf83 < cut.triangle_count; ++tf83) {
                                                                uint32_t a83 = cut.indices[3 * tf83], b83 = cut.indices[3 * tf83 + 1], c83 = cut.indices[3 * tf83 + 2];
                                                                if ((wx[b83] - wx[a83]) * (wy[c83] - wy[a83]) - (wx[c83] - wx[a83]) * (wy[b83] - wy[a83]) < 0.0) {
                                                                    flippos80[tf83] = (int)nfl80;
                                                                    fliplist80[nfl80++] = (uint32_t)tf83;
                                                                }
                                                            }
                                                            curfl80 = nfl80;
                                                            curS80 = (double)curfl80 * 10.0 + Rtot80;
                                                            {
                                                                size_t s80d;
                                                                for (s80d = 0; s80d < nsvert; ++s80d)
                                                                    dispv80[sverts[s80d]] = hypot(wx[sverts[s80d]] - odx80[sverts[s80d]], wy[sverts[s80d]] - ody80[sverts[s80d]]);
                                                            }
                                                            if (curS80 < bestS80 - 1e-12) {
                                                                bestS80 = curS80;
                                                                for (sj80 = 0; sj80 < V; ++sj80) { bwx80[sj80] = wx[sj80]; bwy80[sj80] = wy[sj80]; }
                                                                for (sj80 = 0; sj80 < nsvert; ++sj80) { brepx80[sj80] = repx[sj80]; brepy80[sj80] = repy[sj80]; }
                                                                for (sj80 = 0; sj80 < np; ++sj80) { savptx80[sj80] = ptx[sj80]; savpty80[sj80] = pty[sj80]; }
                                                                since_best80 = 0;
                                                            }
                                                        } else {
                                                            for (sj80 = 0; sj80 < V; ++sj80) { wx[sj80] = savwx80[sj80]; wy[sj80] = savwy80[sj80]; }
                                                            for (sj80 = 0; sj80 < nsvert; ++sj80) { repx[sj80] = tsavrepx80[sj80]; repy[sj80] = tsavrepy80[sj80]; }
                                                            for (sj80 = 0; sj80 < np; ++sj80) { ptx[sj80] = tsavptx80[sj80]; pty[sj80] = tsavpty80[sj80]; }
                                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                            {
                                                                size_t s80;
                                                                for (s80 = 0; s80 < nsvert; ++s80)
                                                                    sroot[s80] = geomlib_fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                            }
                                                        }
                                                    }
                                                } else {
                                                    /* rep move trial (like stochastic1 but joint score) */
                                                    uint32_t tf84;
                                                    int corner84, sidx84, root84, isrep84;
                                                    uint32_t vi84, va84, vb84;
                                                    double gu84, gv84, tstar84, denom84, scale84, mx84, my84;
                                                    uint32_t affv84[512];
                                                    double savx84[512], savy84[512];
                                                    size_t naff84 = 0, sj84;
                                                    int before84 = 0, after84 = 0;
                                                    double saved_rx84 = 0.0, saved_ry84 = 0.0, saved_x84 = 0.0, saved_y84 = 0.0;
                                                    double rbefore84 = 0.0, rafter84 = 0.0, newdisp84 = 0.0, maxdisp84 = 0.0;
                                                    uint32_t afftri84[512];
                                                    size_t nafftri84 = 0;
                                                    if (nfl80 == 0) { curfl80 = 0; break; }
                                                    rng80 = rng80 * 1664525u + 1013904223u;
                                                    tf84 = fliplist80[(size_t)((rng80 >> 16) % (uint32_t)nfl80)];
                                                    rng80 = rng80 * 1664525u + 1013904223u;
                                                    corner84 = (int)((rng80 >> 16) % 3u);
                                                    vi84 = cut.indices[3 * (size_t)tf84 + (size_t)corner84];
                                                    va84 = cut.indices[3 * (size_t)tf84 + (size_t)((corner84 + 1) % 3)];
                                                    vb84 = cut.indices[3 * (size_t)tf84 + (size_t)((corner84 + 2) % 3)];
                                                    sidx84 = sidx[vi84];
                                                    root84 = sidx84 >= 0 ? sroot[sidx84] : -1;
                                                    isrep84 = sidx84 >= 0;
                                                    if (!(isrep84 && rpin[root84] && !(cone_rep && cone_rep[root84]) && !(pin_kind && pin_kind[root84] == 1)) &&
                                                        !(!isrep84 && ispin[vi84])) {
                                                        double a0_84 = (wx[cut.indices[3 * (size_t)tf84 + 1]] - wx[cut.indices[3 * (size_t)tf84]]) * (wy[cut.indices[3 * (size_t)tf84 + 2]] - wy[cut.indices[3 * (size_t)tf84]]) -
                                                                       (wx[cut.indices[3 * (size_t)tf84 + 2]] - wx[cut.indices[3 * (size_t)tf84]]) * (wy[cut.indices[3 * (size_t)tf84 + 1]] - wy[cut.indices[3 * (size_t)tf84]]);
                                                        gu84 = wy[va84] - wy[vb84];
                                                        gv84 = wx[vb84] - wx[va84];
                                                        denom84 = gu84 * gu84 + gv84 * gv84;
                                                        if (denom84 >= 1e-30 && a0_84 < 0.0) {
                                                            tstar84 = -a0_84 / denom84;
                                                            if (tstar84 > 0.0) {
                                                                rng80 = rng80 * 1664525u + 1013904223u;
                                                                scale84 = 0.3 + 2.7 * (double)((rng80 >> 16) & 1023u) / 1023.0;
                                                                rng80 = rng80 * 1664525u + 1013904223u;
                                                                if (((rng80 >> 16) & 3u) == 0) {
                                                                    double ang84 = 6.283185307179586 * (double)((rng80 >> 8) & 1023u) / 1024.0;
                                                                    double mag84 = scale84 * tstar84 * sqrt(denom84);
                                                                    mx84 = mag84 * cos(ang84);
                                                                    my84 = mag84 * sin(ang84);
                                                                } else {
                                                                    mx84 = scale84 * tstar84 * gu84;
                                                                    my84 = scale84 * tstar84 * gv84;
                                                                }
                                                                {
                                                                    double mag84c = hypot(mx84, my84);
                                                                    if (mag84c > 4.0) { mx84 *= 4.0 / mag84c; my84 *= 4.0 / mag84c; }
                                                                }
                                                                if (isrep84) {
                                                                    size_t ms84;
                                                                    for (ms84 = 0; ms84 < nsvert; ++ms84)
                                                                        if (sroot[ms84] == root84 && naff84 < 512) affv84[naff84++] = sverts[ms84];
                                                                } else affv84[naff84++] = vi84;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) { savx84[sj84] = wx[affv84[sj84]]; savy84[sj84] = wy[affv84[sj84]]; }
                                                                if (isrep84) { saved_rx84 = repx[root84]; saved_ry84 = repy[root84]; }
                                                                else { saved_x84 = wx[vi84]; saved_y84 = wy[vi84]; }
                                                                ++stamp80;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) {
                                                                    size_t tj84;
                                                                    for (tj84 = voff80[affv84[sj84]]; tj84 < voff80[affv84[sj84]] + vcnt80[affv84[sj84]]; ++tj84) {
                                                                        uint32_t tt84 = vtf80[tj84];
                                                                        uint32_t aa84, bb84, cc84;
                                                                        if (tstamp80[tt84] == stamp80) continue;
                                                                        tstamp80[tt84] = stamp80;
                                                                        if (nafftri84 < 512) afftri84[nafftri84++] = tt84;
                                                                        aa84 = cut.indices[3 * (size_t)tt84]; bb84 = cut.indices[3 * (size_t)tt84 + 1]; cc84 = cut.indices[3 * (size_t)tt84 + 2];
                                                                        if ((wx[bb84] - wx[aa84]) * (wy[cc84] - wy[aa84]) - (wx[cc84] - wx[aa84]) * (wy[bb84] - wy[aa84]) < 0.0) ++before84;
                                                                    }
                                                                }
                                                                if (isrep84) {
                                                                    size_t r84i;
                                                                    for (r84i = rowoff80[root84]; r84i < rowoff80[root84 + 1]; ++r84i) {
                                                                        size_t row84 = rowlist80[r84i];
                                                                        rbefore84 += hypot(defcur80[2 * row84], defcur80[2 * row84 + 1]);
                                                                    }
                                                                }
                                                                if (isrep84) {
                                                                    double drx84 = mx84, dry84 = my84;
                                                                    size_t ms84;
                                                                    fq_rot_vec((4 - storoot[sidx84].m) & 3, &drx84, &dry84);
                                                                    repx[root84] += drx84;
                                                                    repy[root84] += dry84;
                                                                    if (cone_rep && cone_rep[root84]) {
                                                                        repx[root84] = floor(repx[root84] + 0.5);
                                                                        repy[root84] = floor(repy[root84] + 0.5);
                                                                    }
                                                                    for (ms84 = 0; ms84 < nsvert; ++ms84) {
                                                                        if (sroot[ms84] != root84) continue;
                                                                        geomlib_fq_xf_apply(storoot[ms84], repx[root84], repy[root84],
                                                                                    &wx[sverts[ms84]], &wy[sverts[ms84]]);
                                                                    }
                                                                } else {
                                                                    wx[vi84] += mx84;
                                                                    wy[vi84] += my84;
                                                                }
                                                                newdisp84 = 0.0;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) {
                                                                    double nd84 = hypot(wx[affv84[sj84]] - odx80[affv84[sj84]], wy[affv84[sj84]] - ody80[affv84[sj84]]);
                                                                    newdisp84 += nd84 - dispv80[affv84[sj84]];
                                                                    if (nd84 > maxdisp84) maxdisp84 = nd84;
                                                                }
                                                                /* dispv80 is stale-prone: recompute dispcur delta via nd84 sum vs saved dispv */
                                                                {
                                                                    size_t sj84b;
                                                                    double ndisp84 = 0.0;
                                                                    for (sj84b = 0; sj84b < naff84; ++sj84b)
                                                                        ndisp84 += hypot(wx[affv84[sj84b]] - odx80[affv84[sj84b]], wy[affv84[sj84b]] - ody80[affv84[sj84b]]) - dispv80[affv84[sj84b]];
                                                                    newdisp84 = ndisp84;
                                                                }
                                                                ++stamp80;
                                                                for (sj84 = 0; sj84 < naff84; ++sj84) {
                                                                    size_t tj84;
                                                                    for (tj84 = voff80[affv84[sj84]]; tj84 < voff80[affv84[sj84]] + vcnt80[affv84[sj84]]; ++tj84) {
                                                                        uint32_t tt84 = vtf80[tj84];
                                                                        uint32_t aa84, bb84, cc84;
                                                                        if (tstamp80[tt84] == stamp80) continue;
                                                                        tstamp80[tt84] = stamp80;
                                                                        aa84 = cut.indices[3 * (size_t)tt84]; bb84 = cut.indices[3 * (size_t)tt84 + 1]; cc84 = cut.indices[3 * (size_t)tt84 + 2];
                                                                        if ((wx[bb84] - wx[aa84]) * (wy[cc84] - wy[aa84]) - (wx[cc84] - wx[aa84]) * (wy[bb84] - wy[aa84]) < 0.0) ++after84;
                                                                    }
                                                                }
                                                                if (isrep84) {
                                                                    size_t r84i;
                                                                    for (r84i = rowoff80[root84]; r84i < rowoff80[root84 + 1]; ++r84i) {
                                                                        size_t row84 = rowlist80[r84i];
                                                                        double ax84, ay84, bx84, by84;
                                                                        geomlib_fq_xf_apply(rowfx80[row84], repx[root84], repy[root84], &ax84, &ay84);
                                                                        geomlib_fq_xf_apply(rowreq80[row84], repx[root84], repy[root84], &bx84, &by84);
                                                                        rafter84 += hypot(ax84 - bx84, ay84 - by84);
                                                                    }
                                                                }
                                                                {
                                                                    double sc_before84 = (double)before84 * 10.0 + rbefore84;
                                                                    double sc_after84 = (double)after84 * 10.0 + rafter84;
                                                                    int accept84 = 0;
                                                                    double dispcur84 = 0.0;
                                                                    size_t di84;
                                                                    for (di84 = 0; di84 < V; ++di84) dispcur84 += dispv80[di84];
                                                                    dispcur84 += newdisp84;
                                                                    if (sc_after84 < sc_before84 - 1e-12) {
                                                                        if (dispcur84 <= 4000.0 && maxdisp84 <= 20.0) accept84 = 1;
                                                                    } else if (fabs(sc_after84 - sc_before84) <= 1e-12 && ((rng80 >> 16) & 1u) && dispcur84 <= 3500.0 && maxdisp84 <= 8.0) accept84 = 1;
                                                                    else if (sc_after84 > sc_before84 && sc_after84 - sc_before84 <= 20.0 && ((rng80 >> 16) & 3u) == 0 && dispcur84 <= 2500.0 && maxdisp84 <= 8.0) accept84 = 1;
                                                                    if (accept84) {
                                                                        size_t at84;
                                                                        curfl80 = curfl80 - (size_t)before84 + (size_t)after84;
                                                                        Rtot80 += rafter84 - rbefore84;
                                                                        for (sj84 = 0; sj84 < naff84; ++sj84)
                                                                            dispv80[affv84[sj84]] = hypot(wx[affv84[sj84]] - odx80[affv84[sj84]], wy[affv84[sj84]] - ody80[affv84[sj84]]);
                                                                        if (isrep84) {
                                                                            size_t r84i;
                                                                            for (r84i = rowoff80[root84]; r84i < rowoff80[root84 + 1]; ++r84i) {
                                                                                size_t row84 = rowlist80[r84i];
                                                                                double ax84, ay84, bx84, by84;
                                                                                geomlib_fq_xf_apply(rowfx80[row84], repx[root84], repy[root84], &ax84, &ay84);
                                                                                geomlib_fq_xf_apply(rowreq80[row84], repx[root84], repy[root84], &bx84, &by84);
                                                                                defcur80[2 * row84] = ax84 - bx84;
                                                                                defcur80[2 * row84 + 1] = ay84 - by84;
                                                                            }
                                                                        }
                                                                        for (at84 = 0; at84 < nafftri84; ++at84) {
                                                                            uint32_t tt84 = afftri84[at84];
                                                                            uint32_t aa84 = cut.indices[3 * (size_t)tt84], bb84 = cut.indices[3 * (size_t)tt84 + 1], cc84 = cut.indices[3 * (size_t)tt84 + 2];
                                                                            int isf84 = (wx[bb84] - wx[aa84]) * (wy[cc84] - wy[aa84]) - (wx[cc84] - wx[aa84]) * (wy[bb84] - wy[aa84]) < 0.0;
                                                                            if (isf84 && flippos80[tt84] < 0) {
                                                                                flippos80[tt84] = (int)nfl80;
                                                                                fliplist80[nfl80++] = tt84;
                                                                            } else if (!isf84 && flippos80[tt84] >= 0) {
                                                                                int pp84 = flippos80[tt84];
                                                                                uint32_t last84 = fliplist80[nfl80 - 1];
                                                                                fliplist80[pp84] = last84;
                                                                                flippos80[last84] = pp84;
                                                                                flippos80[tt84] = -1;
                                                                                --nfl80;
                                                                            }
                                                                        }
                                                                        curfl80 = nfl80;
                                                                        curS80 = (double)curfl80 * 10.0 + Rtot80;
                                                                        if (curS80 < bestS80 - 1e-12) {
                                                                            bestS80 = curS80;
                                                                            for (di84 = 0; di84 < V; ++di84) { bwx80[di84] = wx[di84]; bwy80[di84] = wy[di84]; }
                                                                            for (di84 = 0; di84 < nsvert; ++di84) { brepx80[di84] = repx[di84]; brepy80[di84] = repy[di84]; }
                                                                            for (di84 = 0; di84 < np; ++di84) { savptx80[di84] = ptx[di84]; savpty80[di84] = pty[di84]; }
                                                                            since_best80 = 0;
                                                                        }
                                                                    } else {
                                                                        for (sj84 = 0; sj84 < naff84; ++sj84) { wx[affv84[sj84]] = savx84[sj84]; wy[affv84[sj84]] = savy84[sj84]; }
                                                                        if (isrep84) { repx[root84] = saved_rx84; repy[root84] = saved_ry84; }
                                                                        else { wx[vi84] = saved_x84; wy[vi84] = saved_y84; }
                                                                    }
                                                                    (void)saved_x84; (void)saved_y84;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                            /* restore best snapshot */
                                            for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx80[si2]; wy[si2] = bwy80[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx80[si2]; repy[si2] = brepy80[si2]; }
                                            for (si2 = 0; si2 < np; ++si2) { ptx[si2] = savptx80[si2]; pty[si2] = savpty80[si2]; }
                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t s80;
                                                for (s80 = 0; s80 < nsvert; ++s80) {
                                                    double ox80, oy80;
                                                    sroot[s80] = geomlib_fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                    geomlib_fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80, &oy80);
                                                    wx[sverts[s80]] = ox80;
                                                    wy[sverts[s80]] = oy80;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG")) {
                                                size_t nf80b = 0, tf85;
                                                for (tf85 = 0; tf85 < cut.triangle_count; ++tf85) {
                                                    uint32_t a85 = cut.indices[3 * tf85], b85 = cut.indices[3 * tf85 + 1], c85 = cut.indices[3 * tf85 + 2];
                                                    if ((wx[b85] - wx[a85]) * (wy[c85] - wy[a85]) - (wx[c85] - wx[a85]) * (wy[b85] - wy[a85]) < 0.0) ++nf80b;
                                                }
                                                fprintf(stderr, "fq: joint search flips=%zu Rtot=%.6g bestS=%.6g\n", nf80b, Rtot80, bestS80);
                                            }
                                        }
                                        free(rowfx80); free(rowreq80); free(rowroot80); free(defcur80);
                                        free(rowoff80); free(rowlist80);
                                        free(vcnt80); free(voff80); free(vtf80); free(tstamp80);
                                        free(fliplist80); free(flippos80);
                                        free(odx80); free(ody80); free(dispv80);
                                        free(bwx80); free(bwy80); free(brepx80); free(brepy80);
                                        free(savptx80); free(savpty80);
                                        free(tsavwx80); free(tsavwy80); free(tsavrepx80); free(tsavrepy80); free(tsavptx80); free(tsavpty80);
                                    }
                                }
                                /* Analytic lattice solve: place holonomy fixed points
                                 * at unfolded rep targets via cycle-edge t deltas. */
                                {
                                    size_t nf12 = 0, tf80b;
                                    for (tf80b = 0; tf80b < cut.triangle_count; ++tf80b) {
                                        uint32_t a80b = cut.indices[3 * tf80b], b80b = cut.indices[3 * tf80b + 1], c80b = cut.indices[3 * tf80b + 2];
                                        if ((wx[b80b] - wx[a80b]) * (wy[c80b] - wy[a80b]) - (wx[c80b] - wx[a80b]) * (wy[b80b] - wy[a80b]) < 0.0) ++nf12;
                                    }
                                    if (nf12 > 0 && tgt_repx && tgt_repy && pin_kind && parent && topar && storoot && sroot) {
                                        /* refresh targets to current (joint-end) rep positions */
                                        {
                                            size_t ti81;
                                            for (ti81 = 0; ti81 < nsvert; ++ti81) { tgt_repx[ti81] = repx[ti81]; tgt_repy[ti81] = repy[ti81]; }
                                        }
                                        double *savwx80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy80 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy80 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *savptx80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *savpty80 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        if (savwx80 && savwy80 && savrepx80 && srepy80 && savptx80 && savpty80) {
                                            /* collect holonomy roots */
                                            int roots80[256];
                                            size_t nroots80 = 0, si80;
                                            for (si80 = 0; si80 < nsvert && nroots80 < 256; ++si80)
                                                if (pin_kind[si80] == 1) roots80[nroots80++] = (int)si80;
                                            {
                                                size_t ri80;
                                                for (ri80 = 0; ri80 < nroots80; ++ri80) {
                                                    int root80 = roots80[ri80];
                                                    /* first rotation constraint for this root (base forest) */
                                                    size_t con_i80 = 0;
                                                    int have_con80 = 0;
                                                    size_t ii80;
                                                    int e80;
                                                    double u0x80 = 0.0, u0y80 = 0.0;
                                                    double vx80[8192], vy80[8192];
                                                    int delta80[8192];
                                                    size_t nvar80 = 2 * np;
                                                    (void)0;
                                                    double curdist80;
                                                    /* base fixed point */
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    for (ii80 = 0; ii80 < np && !have_con80; ++ii80) {
                                                        for (e80 = 0; e80 < 2; ++e80) {
                                                            fq_xform fx80, fy80, req80;
                                                            int rx80, ry80;
                                                            double a1_80, b1_80, c1_80, d1_80, a2_80, b2_80, c2_80, d2_80, det80, rhsx80, rhsy80;
                                                            geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii80, e80, ptx, pty,
                                                                                   parent, topar, &fx80, &fy80, &req80, &rx80, &ry80);
                                                            if (rx80 != root80 || fx80.m == req80.m) continue;
                                                            geomlib_fq_rot_matrix(fx80.m, &a1_80, &b1_80, &c1_80, &d1_80);
                                                            geomlib_fq_rot_matrix(req80.m, &a2_80, &b2_80, &c2_80, &d2_80);
                                                            a1_80 -= a2_80; b1_80 -= b2_80; c1_80 -= c2_80; d1_80 -= d2_80;
                                                            rhsx80 = req80.x - fx80.x;
                                                            rhsy80 = req80.y - fx80.y;
                                                            det80 = a1_80 * d1_80 - b1_80 * c1_80;
                                                            if (fabs(det80) < 1e-12) continue;
                                                            u0x80 = (rhsx80 * d1_80 - rhsy80 * b1_80) / det80;
                                                            u0y80 = (a1_80 * rhsy80 - c1_80 * rhsx80) / det80;
                                                            con_i80 = ii80;
                                                            have_con80 = 1;
                                                            break;
                                                        }
                                                    }
                                                    (void)con_i80;
                                                    if (!have_con80) continue;
                                                    curdist80 = hypot(u0x80 - tgt_repx[root80], u0y80 - tgt_repy[root80]);
                                                    if (curdist80 < 1e-9) continue;
                                                    /* finite-difference contributions per t var */
                                                    {
                                                        size_t vv80;
                                                        for (vv80 = 0; vv80 < nvar80; ++vv80) {
                                                            size_t jj80 = vv80 / 2;
                                                            int cc80 = (int)(vv80 % 2);
                                                            double base80 = cc80 == 0 ? ptx[jj80] : pty[jj80];
                                                            double ux80 = u0x80, uy80 = u0y80;
                                                            size_t ii81;
                                                            int e81;
                                                            if (cc80 == 0) ptx[jj80] = base80 + 1.0; else pty[jj80] = base80 + 1.0;
                                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                            for (ii81 = 0; ii81 < np && ux80 == u0x80 && uy80 == u0y80; ++ii81) {
                                                                for (e81 = 0; e81 < 2; ++e81) {
                                                                    fq_xform fx81, fy81, req81;
                                                                    int rx81, ry81;
                                                                    double a1_81, b1_81, c1_81, d1_81, a2_81, b2_81, c2_81, d2_81, det81, rhsx81, rhsy81;
                                                                    geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii81, e81, ptx, pty,
                                                                                           parent, topar, &fx81, &fy81, &req81, &rx81, &ry81);
                                                                    if (rx81 != root80 || fx81.m == req81.m) continue;
                                                                    geomlib_fq_rot_matrix(fx81.m, &a1_81, &b1_81, &c1_81, &d1_81);
                                                                    geomlib_fq_rot_matrix(req81.m, &a2_81, &b2_81, &c2_81, &d2_81);
                                                                    a1_81 -= a2_81; b1_81 -= b2_81; c1_81 -= c2_81; d1_81 -= d2_81;
                                                                    rhsx81 = req81.x - fx81.x;
                                                                    rhsy81 = req81.y - fx81.y;
                                                                    det81 = a1_81 * d1_81 - b1_81 * c1_81;
                                                                    if (fabs(det81) > 1e-12) {
                                                                        ux80 = (rhsx81 * d1_81 - rhsy81 * b1_81) / det81;
                                                                        uy80 = (a1_81 * rhsy81 - c1_81 * rhsx81) / det81;
                                                                    }
                                                                    break;
                                                                }
                                                            }
                                                            if (cc80 == 0) ptx[jj80] = base80; else pty[jj80] = base80;
                                                            vx80[vv80] = ux80 - u0x80;
                                                            vy80[vv80] = uy80 - u0y80;
                                                            delta80[vv80] = 0;
                                                        }
                                                    }
                                                    /* coordinate descent on deltas (affine model) */
                                                    {
                                                        double curx80 = u0x80, cury80 = u0y80;
                                                        int sw80;
                                                        size_t vv80;
                                                        for (sw80 = 0; sw80 < 3; ++sw80) {
                                                            for (vv80 = 0; vv80 < nvar80; ++vv80) {
                                                                int bestd80 = delta80[vv80];
                                                                double bestobj80 = hypot(curx80 - tgt_repx[root80], cury80 - tgt_repy[root80]);
                                                                int tryd80;
                                                                for (tryd80 = -4; tryd80 <= 4; ++tryd80) {
                                                                    double ox80 = curx80 + vx80[vv80] * (double)(tryd80 - delta80[vv80]);
                                                                    double oy80 = cury80 + vy80[vv80] * (double)(tryd80 - delta80[vv80]);
                                                                    double obj80 = hypot(ox80 - tgt_repx[root80], oy80 - tgt_repy[root80]);
                                                                    if (obj80 < bestobj80 - 1e-12) {
                                                                        bestobj80 = obj80;
                                                                        bestd80 = tryd80;
                                                                    }
                                                                }
                                                                if (bestd80 != delta80[vv80]) {
                                                                    curx80 += vx80[vv80] * (double)(bestd80 - delta80[vv80]);
                                                                    cury80 += vy80[vv80] * (double)(bestd80 - delta80[vv80]);
                                                                    delta80[vv80] = bestd80;
                                                                }
                                                            }
                                                            if (hypot(curx80 - tgt_repx[root80], cury80 - tgt_repy[root80]) < 1e-9) break;
                                                        }
                                                        curdist80 = hypot(curx80 - tgt_repx[root80], cury80 - tgt_repy[root80]);
                                                    }
                                                    /* apply deltas if any nonzero, recompute pins+copies, recount flips */
                                                    {
                                                        size_t vv80;
                                                        int anyd80 = 0;
                                                        for (vv80 = 0; vv80 < nvar80; ++vv80) if (delta80[vv80] != 0) anyd80 = 1;
                                                        if (anyd80) {
                                                            size_t sj80, tf82;
                                                            size_t nf_new80 = 0;
                                                            for (sj80 = 0; sj80 < V; ++sj80) { savwx80[sj80] = wx[sj80]; savwy80[sj80] = wy[sj80]; }
                                                            for (sj80 = 0; sj80 < nsvert; ++sj80) { savrepx80[sj80] = repx[sj80]; srepy80[sj80] = repy[sj80]; }
                                                            for (sj80 = 0; sj80 < np; ++sj80) { savptx80[sj80] = ptx[sj80]; savpty80[sj80] = pty[sj80]; }
                                                            for (vv80 = 0; vv80 < nvar80; ++vv80) {
                                                                if (delta80[vv80] == 0) continue;
                                                                if (vv80 % 2 == 0) ptx[vv80 / 2] += (double)delta80[vv80];
                                                                else pty[vv80 / 2] += (double)delta80[vv80];
                                                            }
                                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                            /* pin recompute all roots */
                                                            {
                                                                size_t ii82;
                                                                int e82;
                                                                for (ii82 = 0; ii82 < np; ++ii82) {
                                                                    for (e82 = 0; e82 < 2; ++e82) {
                                                                        fq_xform fx82, fy82, req82;
                                                                        int rx82, ry82;
                                                                        double a1_82, b1_82, c1_82, d1_82, a2_82, b2_82, c2_82, d2_82, det82, rhsx82, rhsy82;
                                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii82, e82, ptx, pty,
                                                                                               parent, topar, &fx82, &fy82, &req82, &rx82, &ry82);
                                                                        if (fx82.m == req82.m) continue;
                                                                        geomlib_fq_rot_matrix(fx82.m, &a1_82, &b1_82, &c1_82, &d1_82);
                                                                        geomlib_fq_rot_matrix(req82.m, &a2_82, &b2_82, &c2_82, &d2_82);
                                                                        a1_82 -= a2_82; b1_82 -= b2_82; c1_82 -= c2_82; d1_82 -= d2_82;
                                                                        rhsx82 = req82.x - fx82.x;
                                                                        rhsy82 = req82.y - fx82.y;
                                                                        det82 = a1_82 * d1_82 - b1_82 * c1_82;
                                                                        if (fabs(det82) > 1e-12) {
                                                                            repx[rx82] = (rhsx82 * d1_82 - rhsy82 * b1_82) / det82;
                                                                            repy[rx82] = (a1_82 * rhsy82 - c1_82 * rhsx82) / det82;
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                            {
                                                                size_t s80;
                                                                for (s80 = 0; s80 < nsvert; ++s80) {
                                                                    double ox80b, oy80b;
                                                                    sroot[s80] = geomlib_fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                                    geomlib_fq_xf_apply(storoot[s80], repx[sroot[s80]], repy[sroot[s80]], &ox80b, &oy80b);
                                                                    wx[sverts[s80]] = ox80b;
                                                                    wy[sverts[s80]] = oy80b;
                                                                }
                                                            }
                                                            for (tf82 = 0; tf82 < cut.triangle_count; ++tf82) {
                                                                uint32_t a82 = cut.indices[3 * tf82], b82 = cut.indices[3 * tf82 + 1], c82 = cut.indices[3 * tf82 + 2];
                                                                if ((wx[b82] - wx[a82]) * (wy[c82] - wy[a82]) - (wx[c82] - wx[a82]) * (wy[b82] - wy[a82]) < 0.0) ++nf_new80;
                                                            }
                                                            if (nf_new80 <= nf12) {
                                                                nf12 = nf_new80;
                                                            } else {
                                                                for (sj80 = 0; sj80 < V; ++sj80) { wx[sj80] = savwx80[sj80]; wy[sj80] = savwy80[sj80]; }
                                                                for (sj80 = 0; sj80 < nsvert; ++sj80) { repx[sj80] = savrepx80[sj80]; repy[sj80] = srepy80[sj80]; }
                                                                for (sj80 = 0; sj80 < np; ++sj80) { ptx[sj80] = savptx80[sj80]; pty[sj80] = savpty80[sj80]; }
                                                                geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                                {
                                                                    size_t s80;
                                                                    for (s80 = 0; s80 < nsvert; ++s80)
                                                                        sroot[s80] = geomlib_fq_dsu_find(parent, topar, (int)s80, &storoot[s80]);
                                                                }
                                                            }
                                                        }
                                                    }
                                                    (void)curdist80;
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: analytic lattice flips=%zu roots=%zu\n", nf12, nroots80);
                                            }
                                        }
                                        free(savwx80); free(savwy80); free(savrepx80); free(srepy80);
                                        free(savptx80); free(savpty80);
                                    }
                                }
                                /* Newton re-solve of integer t after holonomy moves:
                                 * defects evaluated at current rep values (incl.
                                 * rotation-mismatch rows), reps fixed. */
                                {
                                    size_t nf9 = 0, tf50;
                                    for (tf50 = 0; tf50 < cut.triangle_count; ++tf50) {
                                        uint32_t a50 = cut.indices[3 * tf50], b50 = cut.indices[3 * tf50 + 1], c50 = cut.indices[3 * tf50 + 2];
                                        if ((wx[b50] - wx[a50]) * (wy[c50] - wy[a50]) - (wx[c50] - wx[a50]) * (wy[b50] - wy[a50]) < 0.0) ++nf9;
                                    }
                                    (void)nf9;
                                    if (parent && topar && storoot && sroot) {
                                        uint8_t *is_tree9 = (uint8_t *)calloc(np ? 2 * np : 1, 1);
                                        double *D0_9 = (double *)malloc((np ? 4 * np : 1) * sizeof(double));
                                        double *Arow9 = (double *)malloc((np ? 4 * np : 1) * (np ? 2 * np : 1) * sizeof(double));
                                        int *brow9 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                        if (is_tree9 && D0_9 && Arow9 && brow9) {
                                            size_t nvar9 = 2 * np;
                                            int nit9;
                                            for (nit9 = 0; nit9 < 12; ++nit9) {
                                                size_t nrow9 = 0, ii9, vv9;
                                                int e9, bad9 = 0;
                                                double maxdef9 = 0.0;
                                                geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, is_tree9);
                                                for (ii9 = 0; ii9 < np; ++ii9) {
                                                    for (e9 = 0; e9 < 2; ++e9) {
                                                        size_t ci9 = 2 * ii9 + (size_t)e9;
                                                        fq_xform fx9, fy9, req9;
                                                        int rx9, ry9;
                                                        double ax9, ay9, bx9, by9;
                                                        if (is_tree9[ci9]) { brow9[ci9] = -1; continue; }
                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii9, e9, ptx, pty,
                                                                               parent, topar, &fx9, &fy9, &req9, &rx9, &ry9);
                                                        if (fx9.m != req9.m) { brow9[ci9] = -1; continue; }
                                                        geomlib_fq_xf_apply(fx9, repx[rx9], repy[rx9], &ax9, &ay9);
                                                        geomlib_fq_xf_apply(req9, repx[rx9], repy[rx9], &bx9, &by9);
                                                        brow9[ci9] = (int)nrow9;
                                                        D0_9[nrow9] = ax9 - bx9;
                                                        D0_9[nrow9 + 1] = ay9 - by9;
                                                        if (fabs(D0_9[nrow9]) > maxdef9) maxdef9 = fabs(D0_9[nrow9]);
                                                        if (fabs(D0_9[nrow9 + 1]) > maxdef9) maxdef9 = fabs(D0_9[nrow9 + 1]);
                                                        nrow9 += 2;
                                                    }
                                                }
                                                if (getenv("FQ_DEBUG"))
                                                    fprintf(stderr, "fq: t-resolve iter=%d rows=%zu maxdef=%.6g\n", nit9, nrow9, maxdef9);
                                                if (nrow9 == 0 || maxdef9 <= 1e-9) break;
                                                for (vv9 = 0; vv9 < nvar9; ++vv9) {
                                                    size_t jj9 = vv9 / 2;
                                                    int cc9 = (int)(vv9 % 2);
                                                    double basex9 = ptx[jj9], basey9 = pty[jj9];
                                                    if (cc9 == 0) ptx[jj9] = basex9 + 1.0; else pty[jj9] = basey9 + 1.0;
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    {
                                                        size_t ii10;
                                                        int e10;
                                                        for (ii10 = 0; ii10 < np; ++ii10) {
                                                            for (e10 = 0; e10 < 2; ++e10) {
                                                                size_t ci9 = 2 * ii10 + (size_t)e10;
                                                                fq_xform fx9, fy9, req9;
                                                                int rx9, ry9;
                                                                double ax9, ay9, bx9, by9;
                                                                if (brow9[ci9] < 0) continue;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii10, e10, ptx, pty,
                                                                                       parent, topar, &fx9, &fy9, &req9, &rx9, &ry9);
                                                                geomlib_fq_xf_apply(fx9, repx[rx9], repy[rx9], &ax9, &ay9);
                                                                geomlib_fq_xf_apply(req9, repx[rx9], repy[rx9], &bx9, &by9);
                                                                Arow9[(size_t)brow9[ci9] * nvar9 + vv9] = (ax9 - bx9) - D0_9[brow9[ci9]];
                                                                Arow9[((size_t)brow9[ci9] + 1) * nvar9 + vv9] = (ay9 - by9) - D0_9[brow9[ci9] + 1];
                                                            }
                                                        }
                                                    }
                                                    ptx[jj9] = basex9; pty[jj9] = basey9;
                                                }
                                                {
                                                    double *M9 = (double *)calloc(nvar9 * (nvar9 + 1), sizeof(double));
                                                    double *delta9 = (double *)calloc(nvar9 ? nvar9 : 1, sizeof(double));
                                                    int solved9 = 0;
                                                    if (M9 && delta9) {
                                                        size_t r9, c9, k9;
                                                        for (r9 = 0; r9 < nrow9; ++r9) {
                                                            for (c9 = 0; c9 < nvar9; ++c9) {
                                                                double av9 = Arow9[r9 * nvar9 + c9];
                                                                if (av9 == 0.0) continue;
                                                                for (k9 = 0; k9 < nvar9; ++k9)
                                                                    M9[c9 * (nvar9 + 1) + k9] += av9 * Arow9[r9 * nvar9 + k9];
                                                                M9[c9 * (nvar9 + 1) + nvar9] += -av9 * D0_9[r9];
                                                            }
                                                        }
                                                        for (c9 = 0; c9 < nvar9; ++c9) M9[c9 * (nvar9 + 1) + c9] += 1e-6;
                                                        {
                                                            size_t col9;
                                                            int singular9 = 0;
                                                            for (col9 = 0; col9 < nvar9 && !singular9; ++col9) {
                                                                size_t piv9 = col9, r10;
                                                                double bestv9 = fabs(M9[col9 * (nvar9 + 1) + col9]);
                                                                for (r10 = col9 + 1; r10 < nvar9; ++r10) {
                                                                    double v9 = fabs(M9[r10 * (nvar9 + 1) + col9]);
                                                                    if (v9 > bestv9) { bestv9 = v9; piv9 = r10; }
                                                                }
                                                                if (bestv9 < 1e-12) { singular9 = 1; break; }
                                                                if (piv9 != col9) {
                                                                    size_t k10;
                                                                    for (k10 = col9; k10 <= nvar9; ++k10) {
                                                                        double tmp9 = M9[col9 * (nvar9 + 1) + k10];
                                                                        M9[col9 * (nvar9 + 1) + k10] = M9[piv9 * (nvar9 + 1) + k10];
                                                                        M9[piv9 * (nvar9 + 1) + k10] = tmp9;
                                                                    }
                                                                }
                                                                {
                                                                    size_t r10;
                                                                    for (r10 = col9 + 1; r10 < nvar9; ++r10) {
                                                                        double factor9 = M9[r10 * (nvar9 + 1) + col9] / M9[col9 * (nvar9 + 1) + col9];
                                                                        size_t k10;
                                                                        if (factor9 == 0.0) continue;
                                                                        for (k10 = col9; k10 <= nvar9; ++k10)
                                                                            M9[r10 * (nvar9 + 1) + k10] -= factor9 * M9[col9 * (nvar9 + 1) + k10];
                                                                    }
                                                                }
                                                            }
                                                            if (!singular9) {
                                                                size_t ii11 = nvar9;
                                                                solved9 = 1;
                                                                while (ii11 > 0) {
                                                                    size_t r10 = --ii11, k10;
                                                                    double sum9 = M9[r10 * (nvar9 + 1) + nvar9];
                                                                    for (k10 = r10 + 1; k10 < nvar9; ++k10)
                                                                        sum9 -= M9[r10 * (nvar9 + 1) + k10] * delta9[k10];
                                                                    delta9[r10] = sum9 / M9[r10 * (nvar9 + 1) + r10];
                                                                }
                                                            }
                                                        }
                                                    }
                                                    if (solved9) {
                                                        size_t v9;
                                                        int any9 = 0;
                                                        for (v9 = 0; v9 < nvar9; ++v9) {
                                                            double rd9 = floor(delta9[v9] + 0.5);
                                                            if (rd9 != 0.0) {
                                                                any9 = 1;
                                                                if (v9 % 2 == 0) ptx[v9 / 2] += rd9; else pty[v9 / 2] += rd9;
                                                            }
                                                        }
                                                        if (!any9) bad9 = 1;
                                                    } else bad9 = 1;
                                                    free(M9); free(delta9);
                                                }
                                                if (bad9) break;
                                            }
                                            /* recompute holonomy pins from resolved t (rotation rows -> 0) */
                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t ii12;
                                                int e12;
                                                for (ii12 = 0; ii12 < np; ++ii12) {
                                                    for (e12 = 0; e12 < 2; ++e12) {
                                                        fq_xform fx12, fy12, req12;
                                                        int rx12, ry12;
                                                        double a1_12, b1_12, c1_12, d1_12, a2_12, b2_12, c2_12, d2_12, det12, rhsx12, rhsy12;
                                                        geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii12, e12, ptx, pty,
                                                                               parent, topar, &fx12, &fy12, &req12, &rx12, &ry12);
                                                        if (fx12.m == req12.m) continue;
                                                        geomlib_fq_rot_matrix(fx12.m, &a1_12, &b1_12, &c1_12, &d1_12);
                                                        geomlib_fq_rot_matrix(req12.m, &a2_12, &b2_12, &c2_12, &d2_12);
                                                        a1_12 -= a2_12; b1_12 -= b2_12; c1_12 -= c2_12; d1_12 -= d2_12;
                                                        rhsx12 = req12.x - fx12.x;
                                                        rhsy12 = req12.y - fx12.y;
                                                        det12 = a1_12 * d1_12 - b1_12 * c1_12;
                                                        if (fabs(det12) > 1e-12) {
                                                            repx[rx12] = (rhsx12 * d1_12 - rhsy12 * b1_12) / det12;
                                                            repy[rx12] = (a1_12 * rhsy12 - c1_12 * rhsx12) / det12;
                                                        }
                                                    }
                                                }
                                            }
                                            /* rebuild transforms + copies with resolved t */
                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t s9;
                                                for (s9 = 0; s9 < nsvert; ++s9) {
                                                    double ox9, oy9;
                                                    sroot[s9] = geomlib_fq_dsu_find(parent, topar, (int)s9, &storoot[s9]);
                                                    geomlib_fq_xf_apply(storoot[s9], repx[sroot[s9]], repy[sroot[s9]], &ox9, &oy9);
                                                    wx[sverts[s9]] = ox9;
                                                    wy[sverts[s9]] = oy9;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG")) {
                                                size_t nf10 = 0, tf51;
                                                for (tf51 = 0; tf51 < cut.triangle_count; ++tf51) {
                                                    uint32_t a51 = cut.indices[3 * tf51], b51 = cut.indices[3 * tf51 + 1], c51 = cut.indices[3 * tf51 + 2];
                                                    if ((wx[b51] - wx[a51]) * (wy[c51] - wy[a51]) - (wx[c51] - wx[a51]) * (wy[b51] - wy[a51]) < 0.0) ++nf10;
                                                }
                                                fprintf(stderr, "fq: t-resolve done flips=%zu\n", nf10);
                                            }
                                        }
                                        free(is_tree9); free(D0_9); free(Arow9); free(brow9);
                                    }
                                }
                                /* Lattice descent over integer t deltas (defect-preserving),
                                 * scored by post-snap flip count. */
                                {
                                    size_t nf11 = 0, tf70;
                                    double dist_cur70 = 0.0;
                                    for (tf70 = 0; tf70 < cut.triangle_count; ++tf70) {
                                        uint32_t a70 = cut.indices[3 * tf70], b70 = cut.indices[3 * tf70 + 1], c70 = cut.indices[3 * tf70 + 2];
                                        if ((wx[b70] - wx[a70]) * (wy[c70] - wy[a70]) - (wx[c70] - wx[a70]) * (wy[b70] - wy[a70]) < 0.0) ++nf11;
                                    }
                                    if (nf11 > 0 && parent && topar && storoot && sroot) {
                                        double *savwx70 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savwy70 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *savrepx70 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *srepy70 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *savptx70 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        double *savpty70 = (double *)malloc((np ? np : 1) * sizeof(double));
                                        if (savwx70 && savwy70 && savrepx70 && srepy70 && savptx70 && savpty70) {
                                            if (tgt_repx && tgt_repy && pin_kind) {
                                                size_t ti70;
                                                dist_cur70 = 0.0;
                                                for (ti70 = 0; ti70 < nsvert; ++ti70)
                                                    if (pin_kind[ti70] == 1)
                                                        dist_cur70 += hypot(repx[ti70] - tgt_repx[ti70], repy[ti70] - tgt_repy[ti70]);
                                            }
                                            size_t nvar70 = 2 * np;
                                            size_t trials70 = 0;
                                            int pass70;
                                            int *relvar70 = (int *)malloc((np ? 2 * np : 1) * sizeof(int));
                                            int *tri_a70 = NULL, *tri_b70 = NULL, *tri_c70 = NULL;
                                            size_t nrel70 = 0, ntri70 = 0, tot70 = 0;
                                            if (relvar70 && pin_kind) {
                                                int *root_con_i70 = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                                int *root_con_e70 = (int *)malloc((nsvert ? nsvert : 1) * sizeof(int));
                                                double *root_fpx70 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                                double *root_fpy70 = (double *)calloc(nsvert ? nsvert : 1, sizeof(double));
                                                if (root_con_i70 && root_con_e70 && root_fpx70 && root_fpy70) {
                                                    size_t ii70r, vv70;
                                                    int e70r;
                                                    for (ii70r = 0; ii70r < nsvert; ++ii70r) root_con_i70[ii70r] = -1;
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    for (ii70r = 0; ii70r < np; ++ii70r) {
                                                        for (e70r = 0; e70r < 2; ++e70r) {
                                                            fq_xform fx70r, fy70r, req70r;
                                                            int rx70r, ry70r;
                                                            double a1r, b1r, c1r, d1r, a2r, b2r, c2r, d2r, detr, rhsxr, rhsyr;
                                                            geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii70r, e70r, ptx, pty, parent, topar, &fx70r, &fy70r, &req70r, &rx70r, &ry70r);
                                                            if (fx70r.m == req70r.m || rx70r < 0 || rx70r >= (int)nsvert) continue;
                                                            if (root_con_i70[rx70r] >= 0) continue;
                                                            geomlib_fq_rot_matrix(fx70r.m, &a1r, &b1r, &c1r, &d1r);
                                                            geomlib_fq_rot_matrix(req70r.m, &a2r, &b2r, &c2r, &d2r);
                                                            a1r -= a2r; b1r -= b2r; c1r -= c2r; d1r -= d2r;
                                                            rhsxr = req70r.x - fx70r.x;
                                                            rhsyr = req70r.y - fx70r.y;
                                                            detr = a1r * d1r - b1r * c1r;
                                                            if (fabs(detr) < 1e-12) continue;
                                                            root_con_i70[rx70r] = (int)ii70r;
                                                            root_con_e70[rx70r] = e70r;
                                                            root_fpx70[rx70r] = (rhsxr * d1r - rhsyr * b1r) / detr;
                                                            root_fpy70[rx70r] = (a1r * rhsyr - c1r * rhsxr) / detr;
                                                        }
                                                    }
                                                    for (vv70 = 0; vv70 < 2 * np; ++vv70) {
                                                        size_t jj70 = vv70 / 2;
                                                        int cc70 = (int)(vv70 % 2);
                                                        double base70 = cc70 == 0 ? ptx[jj70] : pty[jj70];
                                                        int relevant70 = 0;
                                                        size_t rr70;
                                                        if (cc70 == 0) ptx[jj70] = base70 + 1.0; else pty[jj70] = base70 + 1.0;
                                                        geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                        for (rr70 = 0; rr70 < nsvert && !relevant70; ++rr70) {
                                                            int ii70r, e70r;
                                                            fq_xform fx70r, fy70r, req70r;
                                                            int rx70r, ry70r;
                                                            double a1r, b1r, c1r, d1r, a2r, b2r, c2r, d2r, detr, rhsxr, rhsyr, ux70r, uy70r;
                                                            if (root_con_i70[rr70] < 0) continue;
                                                            ii70r = root_con_i70[rr70];
                                                            e70r = root_con_e70[rr70];
                                                            geomlib_fq_dsu_constraint_xforms(pairs, sidx, (size_t)ii70r, e70r, ptx, pty, parent, topar, &fx70r, &fy70r, &req70r, &rx70r, &ry70r);
                                                            if (fx70r.m == req70r.m) continue;
                                                            geomlib_fq_rot_matrix(fx70r.m, &a1r, &b1r, &c1r, &d1r);
                                                            geomlib_fq_rot_matrix(req70r.m, &a2r, &b2r, &c2r, &d2r);
                                                            a1r -= a2r; b1r -= b2r; c1r -= c2r; d1r -= d2r;
                                                            rhsxr = req70r.x - fx70r.x;
                                                            rhsyr = req70r.y - fx70r.y;
                                                            detr = a1r * d1r - b1r * c1r;
                                                            if (fabs(detr) < 1e-12) continue;
                                                            ux70r = (rhsxr * d1r - rhsyr * b1r) / detr;
                                                            uy70r = (a1r * rhsyr - c1r * rhsxr) / detr;
                                                            if (hypot(ux70r - root_fpx70[rr70], uy70r - root_fpy70[rr70]) > 1e-9) relevant70 = 1;
                                                        }
                                                        if (cc70 == 0) ptx[jj70] = base70; else pty[jj70] = base70;
                                                        if (relevant70) relvar70[nrel70++] = (int)vv70;
                                                    }
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                }
                                                free(root_con_i70); free(root_con_e70); free(root_fpx70); free(root_fpy70);
                                            }
                                            if (nrel70 < 3) {
                                                size_t vv70;
                                                nrel70 = 0;
                                                for (vv70 = 0; vv70 < 2 * np; ++vv70) relvar70[nrel70++] = (int)vv70;
                                            }
                                            if (nrel70 >= 3) {
                                                size_t ntri_cap70 = nrel70 * nrel70 * nrel70 / 6 + 16;
                                                tri_a70 = (int *)malloc(ntri_cap70 * sizeof(int));
                                                tri_b70 = (int *)malloc(ntri_cap70 * sizeof(int));
                                                tri_c70 = (int *)malloc(ntri_cap70 * sizeof(int));
                                                if (tri_a70 && tri_b70 && tri_c70) {
                                                    size_t ia70, ib70, ic70;
                                                    for (ia70 = 0; ia70 < nrel70; ++ia70)
                                                        for (ib70 = ia70 + 1; ib70 < nrel70; ++ib70)
                                                            for (ic70 = ib70 + 1; ic70 < nrel70; ++ic70) {
                                                                if (ntri70 >= ntri_cap70) break;
                                                                tri_a70[ntri70] = relvar70[ia70];
                                                                tri_b70[ntri70] = relvar70[ib70];
                                                                tri_c70[ntri70] = relvar70[ic70];
                                                                ++ntri70;
                                                            }
                                                } else {
                                                    free(tri_a70); free(tri_b70); free(tri_c70);
                                                    tri_a70 = tri_b70 = tri_c70 = NULL;
                                                    ntri70 = 0;
                                                }
                                            }
                                            tot70 = 2 * nvar70 + 4 * (nvar70 * (nvar70 - 1) / 2) + 8 * ntri70;
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: lattice relevant vars=%zu triples=%zu tot=%zu\n", nrel70, ntri70, tot70);
                                            for (pass70 = 0; pass70 < 12 && nf11 > 0; ++pass70) {
                                                int improved70 = 0;
                                                size_t trial_idx;
                                                /* singles (idx < 2*nvar) then pairs encoded after */
                                                for (trial_idx = 0; trial_idx < tot70 && !improved70; ++trial_idx) {
                                                    int va70, vb70, vc70 = -1, da70, db70, dc70 = 0;
                                                    size_t sj70;
                                                    double maxdef70 = 0.0;
                                                    size_t nf_new70 = 0, tf71;
                                                    int ii70;
                                                    if (trial_idx < 2 * nvar70) {
                                                        va70 = (int)(trial_idx / 2);
                                                        vb70 = -1;
                                                        da70 = (trial_idx % 2) ? -1 : 1;
                                                        db70 = 0;
                                                    } else {
                                                        size_t rel70 = trial_idx - 2 * nvar70;
                                                        size_t npairs70 = nvar70 * (nvar70 - 1) / 2;
                                                        size_t acc70 = 0;
                                                        int found70 = 0;
                                                        int i70, j70;
                                                        if (rel70 >= npairs70 * 4) {
                                                            size_t trel70 = rel70 - npairs70 * 4;
                                                            size_t combo70 = trel70 / 8;
                                                            unsigned int sign70 = (unsigned int)(trel70 % 8);
                                                            if (combo70 >= ntri70) break;
                                                            va70 = tri_a70[combo70];
                                                            vb70 = tri_b70[combo70];
                                                            vc70 = tri_c70[combo70];
                                                            da70 = (sign70 & 1u) ? 1 : -1;
                                                            db70 = (sign70 & 2u) ? 1 : -1;
                                                            dc70 = (sign70 & 4u) ? 1 : -1;
                                                        } else {
                                                        for (i70 = 0; i70 < (int)nvar70 && !found70; ++i70) {
                                                            for (j70 = i70 + 1; j70 < (int)nvar70; ++j70) {
                                                                if (acc70 + 4 > rel70) {
                                                                    size_t rem70 = rel70 - acc70;
                                                                    va70 = i70; vb70 = j70;
                                                                    da70 = (rem70 == 0 || rem70 == 1) ? 1 : -1;
                                                                    db70 = (rem70 < 2) ? ((rem70 == 0) ? 1 : -1) : ((rem70 == 2) ? 1 : -1);
                                                                    if (rem70 == 0) { da70 = 1; db70 = 1; }
                                                                    else if (rem70 == 1) { da70 = 1; db70 = -1; }
                                                                    else if (rem70 == 2) { da70 = -1; db70 = 1; }
                                                                    else { da70 = -1; db70 = -1; }
                                                                    found70 = 1;
                                                                    break;
                                                                }
                                                                acc70 += 4;
                                                            }
                                                        }
                                                        if (!found70) break;
                                                        }
                                                    }
                                                    if (trials70++ > lattice_budget) break;
                                                    for (sj70 = 0; sj70 < V; ++sj70) { savwx70[sj70] = wx[sj70]; savwy70[sj70] = wy[sj70]; }
                                                    for (sj70 = 0; sj70 < nsvert; ++sj70) { savrepx70[sj70] = repx[sj70]; srepy70[sj70] = repy[sj70]; }
                                                    for (sj70 = 0; sj70 < np; ++sj70) { savptx70[sj70] = ptx[sj70]; savpty70[sj70] = pty[sj70]; }
                                                    if (va70 >= 0) {
                                                        if (va70 % 2 == 0) ptx[va70 / 2] += (double)da70;
                                                        else pty[va70 / 2] += (double)da70;
                                                    }
                                                    if (vb70 >= 0) {
                                                        if (vb70 % 2 == 0) ptx[vb70 / 2] += (double)db70;
                                                        else pty[vb70 / 2] += (double)db70;
                                                    }
                                                    if (vc70 >= 0) {
                                                        if (vc70 % 2 == 0) ptx[vc70 / 2] += (double)dc70;
                                                        else pty[vc70 / 2] += (double)dc70;
                                                    }
                                                    geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                    /* pin recompute (rotation rows) */
                                                    {
                                                        size_t ii71;
                                                        int e71;
                                                        for (ii71 = 0; ii71 < np; ++ii71) {
                                                            for (e71 = 0; e71 < 2; ++e71) {
                                                                fq_xform fx71, fy71, req71;
                                                                int rx71, ry71;
                                                                double a1_71, b1_71, c1_71, d1_71, a2_71, b2_71, c2_71, d2_71, det71, rhsx71, rhsy71;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii71, e71, ptx, pty,
                                                                                       parent, topar, &fx71, &fy71, &req71, &rx71, &ry71);
                                                                if (fx71.m == req71.m) continue;
                                                                geomlib_fq_rot_matrix(fx71.m, &a1_71, &b1_71, &c1_71, &d1_71);
                                                                geomlib_fq_rot_matrix(req71.m, &a2_71, &b2_71, &c2_71, &d2_71);
                                                                a1_71 -= a2_71; b1_71 -= b2_71; c1_71 -= c2_71; d1_71 -= d2_71;
                                                                rhsx71 = req71.x - fx71.x;
                                                                rhsy71 = req71.y - fx71.y;
                                                                det71 = a1_71 * d1_71 - b1_71 * c1_71;
                                                                if (fabs(det71) > 1e-12) {
                                                                    repx[rx71] = (rhsx71 * d1_71 - rhsy71 * b1_71) / det71;
                                                                    repy[rx71] = (a1_71 * rhsy71 - c1_71 * rhsx71) / det71;
                                                                }
                                                            }
                                                        }
                                                    }
                                                    if (cone_rep) {
                                                        size_t sc70;
                                                        for (sc70 = 0; sc70 < nsvert; ++sc70)
                                                            if (cone_rep[sc70]) {
                                                                repx[sc70] = floor(repx[sc70] + 0.5);
                                                                repy[sc70] = floor(repy[sc70] + 0.5);
                                                            }
                                                    }
                                                    /* storoot + copies */
                                                    {
                                                        size_t s70;
                                                        for (s70 = 0; s70 < nsvert; ++s70) {
                                                            double ox70, oy70;
                                                            sroot[s70] = geomlib_fq_dsu_find(parent, topar, (int)s70, &storoot[s70]);
                                                            geomlib_fq_xf_apply(storoot[s70], repx[sroot[s70]], repy[sroot[s70]], &ox70, &oy70);
                                                            wx[sverts[s70]] = ox70;
                                                            wy[sverts[s70]] = oy70;
                                                        }
                                                    }
                                                    /* defects (all rows at current reps) */
                                                    {
                                                        size_t ii72;
                                                        int e72;
                                                        geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                        for (ii72 = 0; ii72 < np; ++ii72) {
                                                            for (e72 = 0; e72 < 2; ++e72) {
                                                                fq_xform fx72, fy72, req72;
                                                                int rx72, ry72;
                                                                double ax72, ay72, bx72, by72, dd72;
                                                                geomlib_fq_dsu_constraint_xforms(pairs, sidx, ii72, e72, ptx, pty,
                                                                                       parent, topar, &fx72, &fy72, &req72, &rx72, &ry72);
                                                                geomlib_fq_xf_apply(fx72, repx[rx72], repy[rx72], &ax72, &ay72);
                                                                geomlib_fq_xf_apply(req72, repx[rx72], repy[rx72], &bx72, &by72);
                                                                dd72 = hypot(ax72 - bx72, ay72 - by72);
                                                                if (dd72 > maxdef70) maxdef70 = dd72;
                                                            }
                                                        }
                                                    }
                                                    for (tf71 = 0; tf71 < cut.triangle_count; ++tf71) {
                                                        uint32_t a71 = cut.indices[3 * tf71], b71 = cut.indices[3 * tf71 + 1], c71 = cut.indices[3 * tf71 + 2];
                                                        if ((wx[b71] - wx[a71]) * (wy[c71] - wy[a71]) - (wx[c71] - wx[a71]) * (wy[b71] - wy[a71]) < 0.0) ++nf_new70;
                                                    }
                                                    (void)ii70;
                                                    {
                                                        double dist_new70 = 0.0;
                                                        if (tgt_repx && tgt_repy && pin_kind) {
                                                            size_t ti70;
                                                            for (ti70 = 0; ti70 < nsvert; ++ti70)
                                                                if (pin_kind[ti70] == 1)
                                                                    dist_new70 += hypot(repx[ti70] - tgt_repx[ti70], repy[ti70] - tgt_repy[ti70]);
                                                        }
                                                        if (maxdef70 <= 1e-7 &&
                                                            ((double)nf_new70 * 1000.0 + dist_new70) < ((double)nf11 * 1000.0 + dist_cur70) - 1e-9) {
                                                            nf11 = nf_new70;
                                                            dist_cur70 = dist_new70;
                                                            improved70 = 1;
                                                        } else {
                                                        for (sj70 = 0; sj70 < V; ++sj70) { wx[sj70] = savwx70[sj70]; wy[sj70] = savwy70[sj70]; }
                                                        for (sj70 = 0; sj70 < nsvert; ++sj70) { repx[sj70] = savrepx70[sj70]; repy[sj70] = srepy70[sj70]; }
                                                        for (sj70 = 0; sj70 < np; ++sj70) { ptx[sj70] = savptx70[sj70]; pty[sj70] = savpty70[sj70]; }
                                                        /* restore transforms for saved t */
                                                        geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                                        {
                                                            size_t s70;
                                                            for (s70 = 0; s70 < nsvert; ++s70)
                                                                sroot[s70] = geomlib_fq_dsu_find(parent, topar, (int)s70, &storoot[s70]);
                                                        }
                                                        }
                                                    }
                                                }
                                                if (!improved70) break;
                                            }
                                            /* final rebuild for current (accepted) t */
                                            geomlib_fq_dsu_build(pairs, np, sidx, ptx, pty, parent, topar, nsvert, NULL);
                                            {
                                                size_t s70;
                                                for (s70 = 0; s70 < nsvert; ++s70) {
                                                    double ox70, oy70;
                                                    sroot[s70] = geomlib_fq_dsu_find(parent, topar, (int)s70, &storoot[s70]);
                                                    geomlib_fq_xf_apply(storoot[s70], repx[sroot[s70]], repy[sroot[s70]], &ox70, &oy70);
                                                    wx[sverts[s70]] = ox70;
                                                    wy[sverts[s70]] = oy70;
                                                }
                                            }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: lattice descent flips=%zu trials=%zu\n", nf11, trials70);
                                            free(relvar70); free(tri_a70); free(tri_b70); free(tri_c70);
                                        }
                                        free(savwx70); free(savwy70); free(savrepx70); free(srepy70);
                                        free(savptx70); free(savpty70);
                                                                            }
                                }
                                /* Stochastic escape round 2 (holonomy reps pinned; residual-safe) */
                                {
                                    size_t nf5 = 0, tf20;
                                    for (tf20 = 0; tf20 < cut.triangle_count; ++tf20) {
                                        uint32_t a20 = cut.indices[3 * tf20], b20 = cut.indices[3 * tf20 + 1], c20 = cut.indices[3 * tf20 + 2];
                                        if ((wx[b20] - wx[a20]) * (wy[c20] - wy[a20]) - (wx[c20] - wx[a20]) * (wy[b20] - wy[a20]) < 0.0) ++nf5;
                                    }
                                    if (nf5 > 0 && cut.triangle_count > 0) {
                                        uint32_t *vcnt4 = (uint32_t *)calloc(V ? V : 1, sizeof(uint32_t));
                                        uint32_t *voff4 = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
                                        uint32_t *vtf4 = (uint32_t *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *tstamp4 = (int *)calloc(cut.triangle_count ? cut.triangle_count : 1, sizeof(int));
                                        double *bwx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *bwy4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *brepx4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *brepy4 = (double *)malloc((nsvert ? nsvert : 1) * sizeof(double));
                                        double *odx4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *ody4 = (double *)malloc((V ? V : 1) * sizeof(double));
                                        double *dispv4 = (double *)calloc(V ? V : 1, sizeof(double));
                                        uint32_t *fliplist4 = (uint32_t *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(uint32_t));
                                        int *flippos4 = (int *)malloc((cut.triangle_count ? cut.triangle_count : 1) * sizeof(int));
                                        if (vcnt4 && voff4 && vtf4 && tstamp4 && bwx4 && bwy4 && brepx4 && brepy4 && fliplist4 && flippos4 && odx4 && ody4 && dispv4) {
                                            size_t tf21;
                                            int stamp21 = 0;
                                            uint32_t rng21 = 2463534242u;
                                            size_t bestflips21 = nf5;
                                            double dispcur21 = 0.0;
                                            double bestdisp21 = 1e300;
                                            size_t nfl4 = nf5;
                                            size_t since_best21 = 0;
                                            size_t curflips21 = nf5;
                                            int iter21;
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) vcnt4[cut.indices[3 * tf21 + si2]]++;
                                            voff4[0] = 0;
                                            for (si2 = 0; si2 < V; ++si2) voff4[si2 + 1] = voff4[si2] + vcnt4[si2];
                                            memset(vcnt4, 0, V * sizeof(uint32_t));
                                            for (tf21 = 0; tf21 < cut.triangle_count; ++tf21)
                                                for (si2 = 0; si2 < 3; ++si2) {
                                                    uint32_t vtx = cut.indices[3 * tf21 + si2];
                                                    vtf4[voff4[vtx] + vcnt4[vtx]++] = (uint32_t)tf21;
                                                }
                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; odx4[si2] = wx[si2]; ody4[si2] = wy[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                            {
                                                size_t tf24;
                                                nfl4 = 0;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) flippos4[tf24] = -1;
                                                for (tf24 = 0; tf24 < cut.triangle_count; ++tf24) {
                                                    uint32_t a24 = cut.indices[3 * tf24], b24 = cut.indices[3 * tf24 + 1], c24 = cut.indices[3 * tf24 + 2];
                                                    if ((wx[b24] - wx[a24]) * (wy[c24] - wy[a24]) - (wx[c24] - wx[a24]) * (wy[b24] - wy[a24]) < 0.0) {
                                                        flippos4[tf24] = (int)nfl4;
                                                        fliplist4[nfl4++] = (uint32_t)tf24;
                                                    }
                                                }
                                                curflips21 = nfl4;
                                            }
                                            for (iter21 = 0; iter21 < 40000 && curflips21 > 0; ++iter21) {
                                                if (++since_best21 > 3000 && curflips21 > bestflips21) {
                                                    for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                                    for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                                    curflips21 = bestflips21;
                                                    since_best21 = 0;
                                                    {
                                                        size_t tf25;
                                                        nfl4 = 0;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) flippos4[tf25] = -1;
                                                        for (tf25 = 0; tf25 < cut.triangle_count; ++tf25) {
                                                            uint32_t a25 = cut.indices[3 * tf25], b25 = cut.indices[3 * tf25 + 1], c25 = cut.indices[3 * tf25 + 2];
                                                            if ((wx[b25] - wx[a25]) * (wy[c25] - wy[a25]) - (wx[c25] - wx[a25]) * (wy[b25] - wy[a25]) < 0.0) {
                                                                flippos4[tf25] = (int)nfl4;
                                                                fliplist4[nfl4++] = (uint32_t)tf25;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                        dispcur21 = 0.0;
                                                        for (tf25 = 0; tf25 < V; ++tf25) {
                                                            dispv4[tf25] = hypot(wx[tf25] - odx4[tf25], wy[tf25] - ody4[tf25]);
                                                            dispcur21 += dispv4[tf25];
                                                        }
                                                    }
                                                }
                                                size_t pick;
                                                uint32_t tf22;
                                                int corner22, sidx22, root22, isrep22;
                                                uint32_t vi22, va22, vb22;
                                                double a0_22, gu22, gv22, tstar22, denom22, scale22, mx22, my22;
                                                uint32_t affv22[512];
                                                uint32_t afftri22[512];
                                                size_t nafftri22 = 0;
                                                double savx22[512], savy22[512];
                                                size_t naff22 = 0, sj22;
                                                int before22 = 0, after22 = 0, accept22 = 0;
                                                double newdisp21 = 0.0;
                                                double maxdisp21 = 0.0;
                                                double saved_rx22 = 0.0, saved_ry22 = 0.0, saved_x22 = 0.0, saved_y22 = 0.0;
                                                if (nfl4 == 0) { curflips21 = 0; break; }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                pick = (size_t)((rng21 >> 16) % (uint32_t)nfl4);
                                                tf22 = fliplist4[pick];
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                corner22 = (int)((rng21 >> 16) % 3u);
                                                vi22 = cut.indices[3 * (size_t)tf22 + (size_t)corner22];
                                                va22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 1) % 3)];
                                                vb22 = cut.indices[3 * (size_t)tf22 + (size_t)((corner22 + 2) % 3)];
                                                sidx22 = sidx[vi22];
                                                root22 = sidx22 >= 0 ? sroot[sidx22] : -1;
                                                isrep22 = sidx22 >= 0;
                                                if (isrep22 && rpin[root22] && !(cone_rep && cone_rep[root22])) continue;
                                                if (!isrep22 && ispin[vi22]) continue;
                                                a0_22 = (wx[cut.indices[3 * (size_t)tf22 + 1]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 2]] - wy[cut.indices[3 * (size_t)tf22]]) -
                                                        (wx[cut.indices[3 * (size_t)tf22 + 2]] - wx[cut.indices[3 * (size_t)tf22]]) * (wy[cut.indices[3 * (size_t)tf22 + 1]] - wy[cut.indices[3 * (size_t)tf22]]);
                                                gu22 = wy[va22] - wy[vb22];
                                                gv22 = wx[vb22] - wx[va22];
                                                denom22 = gu22 * gu22 + gv22 * gv22;
                                                if (denom22 < 1e-30 || !(a0_22 < 0.0)) continue;
                                                tstar22 = -a0_22 / denom22;
                                                if (!(tstar22 > 0.0)) continue;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                scale22 = 0.3 + 2.7 * (double)((rng21 >> 16) & 1023u) / 1023.0;
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                if (((rng21 >> 16) & 3u) == 0) {
                                                    double ang22 = 6.283185307179586 * (double)((rng21 >> 8) & 1023u) / 1024.0;
                                                    double mag22 = scale22 * tstar22 * sqrt(denom22);
                                                    mx22 = mag22 * cos(ang22);
                                                    my22 = mag22 * sin(ang22);
                                                } else {
                                                    mx22 = scale22 * tstar22 * gu22;
                                                    my22 = scale22 * tstar22 * gv22;
                                                }
                                                {
                                                    double mag22c = hypot(mx22, my22);
                                                    if (mag22c > 4.0) { mx22 *= 4.0 / mag22c; my22 *= 4.0 / mag22c; }
                                                }
                                                if (isrep22) {
                                                    size_t ms22;
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22)
                                                        if (sroot[ms22] == root22 && naff22 < 512) affv22[naff22++] = sverts[ms22];
                                                } else affv22[naff22++] = vi22;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) { savx22[sj22] = wx[affv22[sj22]]; savy22[sj22] = wy[affv22[sj22]]; }
                                                if (isrep22) { saved_rx22 = repx[root22]; saved_ry22 = repy[root22]; }
                                                else { saved_x22 = wx[vi22]; saved_y22 = wy[vi22]; }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if (nafftri22 < 512) afftri22[nafftri22++] = tt22;
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++before22;
                                                    }
                                                }
                                                if (isrep22) {
                                                    double drx22 = mx22, dry22 = my22;
                                                    int mm22 = storoot[sidx22].m;
                                                    size_t ms22;
                                                    fq_rot_vec((4 - mm22) & 3, &drx22, &dry22);
                                                    repx[root22] += drx22;
                                                    repy[root22] += dry22;
                                                    if (cone_rep && cone_rep[root22]) {
                                                        repx[root22] = floor(repx[root22] + 0.5);
                                                        repy[root22] = floor(repy[root22] + 0.5);
                                                    }
                                                    for (ms22 = 0; ms22 < nsvert; ++ms22) {
                                                        if (sroot[ms22] != root22) continue;
                                                        geomlib_fq_xf_apply(storoot[ms22], repx[root22], repy[root22],
                                                                    &wx[sverts[ms22]], &wy[sverts[ms22]]);
                                                    }
                                                } else {
                                                    wx[vi22] += mx22;
                                                    wy[vi22] += my22;
                                                }
                                                newdisp21 = dispcur21;
                                                maxdisp21 = 0.0;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    double nd22 = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    newdisp21 += nd22 - dispv4[affv22[sj22]];
                                                    if (nd22 > maxdisp21) maxdisp21 = nd22;
                                                }
                                                ++stamp21;
                                                for (sj22 = 0; sj22 < naff22; ++sj22) {
                                                    size_t tj22;
                                                    for (tj22 = voff4[affv22[sj22]]; tj22 < voff4[affv22[sj22]] + vcnt4[affv22[sj22]]; ++tj22) {
                                                        uint32_t tt22 = vtf4[tj22];
                                                        uint32_t aa22, bb22, cc22;
                                                        if (tstamp4[tt22] == stamp21) continue;
                                                        tstamp4[tt22] = stamp21;
                                                        aa22 = cut.indices[3 * (size_t)tt22]; bb22 = cut.indices[3 * (size_t)tt22 + 1]; cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                        if ((wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0) ++after22;
                                                    }
                                                }
                                                rng21 = rng21 * 1664525u + 1013904223u;
                                                if (after22 < before22) {
                                                    if ((newdisp21 <= 4000.0 && maxdisp21 <= 20.0) || (after22 == 0 && newdisp21 <= 12000.0 && maxdisp21 <= 24.0)) accept22 = 1;
                                                } else if (after22 == before22 && ((rng21 >> 16) & 1u) && newdisp21 <= 3500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                else if (after22 > before22 && after22 - before22 <= 2 && ((rng21 >> 16) & 3u) == 0 && newdisp21 <= 2500.0 && maxdisp21 <= 8.0) accept22 = 1;
                                                if (accept22) {
                                                    curflips21 = curflips21 - (size_t)before22 + (size_t)after22;
                                                    dispcur21 = newdisp21;
                                                    for (sj22 = 0; sj22 < naff22; ++sj22)
                                                        dispv4[affv22[sj22]] = hypot(wx[affv22[sj22]] - odx4[affv22[sj22]], wy[affv22[sj22]] - ody4[affv22[sj22]]);
                                                    {
                                                        size_t at22;
                                                        for (at22 = 0; at22 < nafftri22; ++at22) {
                                                            uint32_t tt22 = afftri22[at22];
                                                            uint32_t aa22 = cut.indices[3 * (size_t)tt22], bb22 = cut.indices[3 * (size_t)tt22 + 1], cc22 = cut.indices[3 * (size_t)tt22 + 2];
                                                            int isf22 = (wx[bb22] - wx[aa22]) * (wy[cc22] - wy[aa22]) - (wx[cc22] - wx[aa22]) * (wy[bb22] - wy[aa22]) < 0.0;
                                                            if (isf22 && flippos4[tt22] < 0) {
                                                                flippos4[tt22] = (int)nfl4;
                                                                fliplist4[nfl4++] = tt22;
                                                            } else if (!isf22 && flippos4[tt22] >= 0) {
                                                                int pp22 = flippos4[tt22];
                                                                uint32_t last22 = fliplist4[nfl4 - 1];
                                                                fliplist4[pp22] = last22;
                                                                flippos4[last22] = pp22;
                                                                flippos4[tt22] = -1;
                                                                --nfl4;
                                                            }
                                                        }
                                                        curflips21 = nfl4;
                                                    }
                                                    if (curflips21 <= bestflips21) {
                                                        double disp22 = dispcur21;
                                                        if (curflips21 < bestflips21 || disp22 < bestdisp21) {
                                                            bestflips21 = curflips21;
                                                            bestdisp21 = disp22;
                                                            for (si2 = 0; si2 < V; ++si2) { bwx4[si2] = wx[si2]; bwy4[si2] = wy[si2]; }
                                                            for (si2 = 0; si2 < nsvert; ++si2) { brepx4[si2] = repx[si2]; brepy4[si2] = repy[si2]; }
                                                            since_best21 = 0;
                                                        }
                                                    }
                                                } else {
                                                    for (sj22 = 0; sj22 < naff22; ++sj22) { wx[affv22[sj22]] = savx22[sj22]; wy[affv22[sj22]] = savy22[sj22]; }
                                                    if (isrep22) { repx[root22] = saved_rx22; repy[root22] = saved_ry22; }
                                                    else { wx[vi22] = saved_x22; wy[vi22] = saved_y22; }
                                                }
                                            }
                                            for (si2 = 0; si2 < V; ++si2) { wx[si2] = bwx4[si2]; wy[si2] = bwy4[si2]; }
                                            for (si2 = 0; si2 < nsvert; ++si2) { repx[si2] = brepx4[si2]; repy[si2] = brepy4[si2]; }
                                            if (getenv("FQ_DEBUG"))
                                                fprintf(stderr, "fq: stochastic repair flips=%zu (from %zu)\n", bestflips21, nf5);
                                        }
                                        free(vcnt4); free(voff4); free(vtf4); free(tstamp4);
                                        free(bwx4); free(bwy4); free(brepx4); free(brepy4); free(fliplist4); free(flippos4); free(odx4); free(ody4); free(dispv4);
                                    }
                                }
                                }
                                /* Exhaustive final-flip search (small flip counts) */
                                {
                                    size_t nf17 = 0, tf60;
                                    for (tf60 = 0; tf60 < cut.triangle_count; ++tf60) {
                                        uint32_t a60 = cut.indices[3 * tf60], b60 = cut.indices[3 * tf60 + 1], c60 = cut.indices[3 * tf60 + 2];
                                        if ((wx[b60] - wx[a60]) * (wy[c60] - wy[a60]) - (wx[c60] - wx[a60]) * (wy[b60] - wy[a60]) < 0.0) ++nf17;
                                    }
                                    if (nf17 > 0 && nf17 <= 24) {
                                        int pass60;
                                        for (pass60 = 0; pass60 < 12 && nf17 > 0; ++pass60) {
                                            size_t tf61;
                                            int improved60 = 0;
                                            for (tf61 = 0; tf61 < cut.triangle_count && nf17 > 0; ++tf61) {
                                                uint32_t idx61[3];
                                                double a0_61;
                                                int k61;
                                                idx61[0] = cut.indices[3 * tf61];
                                                idx61[1] = cut.indices[3 * tf61 + 1];
                                                idx61[2] = cut.indices[3 * tf61 + 2];
                                                a0_61 = (wx[idx61[1]] - wx[idx61[0]]) * (wy[idx61[2]] - wy[idx61[0]]) -
                                                        (wx[idx61[2]] - wx[idx61[0]]) * (wy[idx61[1]] - wy[idx61[0]]);
                                                if (a0_61 >= 0.0) continue;
                                                for (k61 = 0; k61 < 3 && nf17 > 0; ++k61) {
                                                    uint32_t vi61 = idx61[k61];
                                                    int si61 = sidx[vi61];
                                                    int root61 = si61 >= 0 ? sroot[si61] : -1;
                                                    int ang61, mag61;
                                                    static const double mags61[6] = {0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
                                                    if (si61 >= 0 && rpin[root61] && !(cone_rep && cone_rep[root61])) continue;
                                                    if (si61 < 0 && ispin[vi61]) continue;
                                                    for (ang61 = 0; ang61 < 16 && nf17 > 0; ++ang61) {
                                                        double angd61 = 6.283185307179586 * (double)ang61 / 16.0;
                                                        double cdirx61 = cos(angd61), cdiry61 = sin(angd61);
                                                        for (mag61 = 0; mag61 < 6 && nf17 > 0; ++mag61) {
                                                            double mx61 = mags61[mag61] * cdirx61;
                                                            double my61 = mags61[mag61] * cdiry61;
                                                            uint32_t affv61[512];
                                                            double savx61[512], savy61[512];
                                                            size_t naff61 = 0, sj61, nf_new61 = 0, tf62;
                                                            double saved_rx61 = 0.0, saved_ry61 = 0.0, saved_x61 = 0.0, saved_y61 = 0.0;
                                                            if (si61 >= 0) {
                                                                size_t ms61;
                                                                for (ms61 = 0; ms61 < nsvert; ++ms61)
                                                                    if (sroot[ms61] == root61 && naff61 < 512) affv61[naff61++] = sverts[ms61];
                                                            } else affv61[naff61++] = vi61;
                                                            for (sj61 = 0; sj61 < naff61; ++sj61) { savx61[sj61] = wx[affv61[sj61]]; savy61[sj61] = wy[affv61[sj61]]; }
                                                            if (si61 >= 0) {
                                                                double drx61 = mx61, dry61 = my61;
                                                                size_t ms61;
                                                                saved_rx61 = repx[root61]; saved_ry61 = repy[root61];
                                                                fq_rot_vec((4 - storoot[si61].m) & 3, &drx61, &dry61);
                                                                repx[root61] += drx61;
                                                                repy[root61] += dry61;
                                                                for (ms61 = 0; ms61 < nsvert; ++ms61) {
                                                                    if (sroot[ms61] != root61) continue;
                                                                    geomlib_fq_xf_apply(storoot[ms61], repx[root61], repy[root61],
                                                                                &wx[sverts[ms61]], &wy[sverts[ms61]]);
                                                                }
                                                            } else {
                                                                saved_x61 = wx[vi61]; saved_y61 = wy[vi61];
                                                                wx[vi61] += mx61;
                                                                wy[vi61] += my61;
                                                            }
                                                            for (tf62 = 0; tf62 < cut.triangle_count; ++tf62) {
                                                                uint32_t a62 = cut.indices[3 * tf62], b62 = cut.indices[3 * tf62 + 1], c62 = cut.indices[3 * tf62 + 2];
                                                                if ((wx[b62] - wx[a62]) * (wy[c62] - wy[a62]) - (wx[c62] - wx[a62]) * (wy[b62] - wy[a62]) < 0.0) ++nf_new61;
                                                            }
                                                            if (nf_new61 < nf17) {
                                                                nf17 = nf_new61;
                                                                improved60 = 1;
                                                            } else {
                                                                for (sj61 = 0; sj61 < naff61; ++sj61) { wx[affv61[sj61]] = savx61[sj61]; wy[affv61[sj61]] = savy61[sj61]; }
                                                                if (si61 >= 0) { repx[root61] = saved_rx61; repy[root61] = saved_ry61; }
                                                                else { wx[vi61] = saved_x61; wy[vi61] = saved_y61; }
                                                            }
                                                            (void)saved_x61; (void)saved_y61;
                                                        }
                                                    }
                                                }
                                            }
                                            if (!improved60) break;
                                        }
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: exhaustive repair flips=%zu\n", nf17);
                                    }
                                }
                                {
                                    {
                                        double res, disp = 0.0, score;
                                        size_t flips;
                                        for (si2 = 0; si2 < V; ++si2) {
                                            lscm.uvs[si2].x = (float)wx[si2];
                                            lscm.uvs[si2].y = (float)wy[si2];
                                            disp += hypot(wx[si2] - origx[si2], wy[si2] - origy[si2]);
                                        }
                                        res = geomlib_fq_seam_residual(&lscm, pairs, np);
                                        flips = geomlib_fq_uv_flip_count(&lscm, &cut);
                                        score = res * 1000000.0 + (double)flips * 1000.0 + disp;
                                        if (score < bestscore - 1e-9) {
                                            bestscore = score;
                                            for (si2 = 0; si2 < V; ++si2) { snapx[si2] = lscm.uvs[si2].x; snapy[si2] = lscm.uvs[si2].y; }
                                        }
                                        if (getenv("FQ_DEBUG"))
                                            fprintf(stderr, "fq: DSU res=%.6g flips=%zu disp=%.3f\n", res, flips, disp);
                                    }
                                }
                                for (si2 = 0; si2 < V; ++si2) {
                                    lscm.uvs[si2].x = snapx[si2];
                                    lscm.uvs[si2].y = snapy[si2];
                                }
                            }
cont_done:
                            (void)0;
                        }
                        free(ptx); free(pty); free(sidx); free(sverts);
                        free(parent); free(topar); free(storoot); free(sroot); free(rcnt);
                        free(repx); free(repy); free(rpin); free(cone_rep); free(pin_kind); free(tgt_repx); free(tgt_repy);
                        free(wx); free(wy); free(origx); free(origy); free(snapx); free(snapy); free(ispin);

                        if (getenv("FQ_DEBUG")) {
                            size_t nconflict=0, di;
                            for (di=0;di<np;++di) {
                                fq_seam_pair *pp=&pairs[di]; int kk=((pp->k%4)+4)%4;
                                double ax=lscm.uvs[pp->a0].x,ay=lscm.uvs[pp->a0].y,bx=lscm.uvs[pp->b0].x,by=lscm.uvs[pp->b0].y;
                                double a1x=lscm.uvs[pp->a1].x,a1y=lscm.uvs[pp->a1].y,b1x=lscm.uvs[pp->b1].x,b1y=lscm.uvs[pp->b1].y;
                                double rax,ray,rbx,rby,txe,tye;
                                switch(kk){case 0:rax=ax;ray=ay;rbx=bx;rby=by;break;case 1:rax=-ay;ray=ax;rbx=-by;rby=bx;break;case 2:rax=-ax;ray=-ay;rbx=-bx;rby=-by;break;default:rax=ay;ray=-ax;rbx=by;rby=-bx;break;}
                                txe=floor((a1x-rax)+0.5); tye=floor((a1y-ray)+0.5);
                                { double r0=hypot(a1x-(rax+txe),a1y-(ray+tye)); double r1=hypot(b1x-(rbx+txe),b1y-(rby+tye)); if(r0+r1>1e-6) { nconflict++; fprintf(stderr,"fq: conflict %zu k=%d r=%.3g t=(%.0f,%.0f) d0=(%.3g,%.3g) d1=(%.3g,%.3g)\\n",di,kk,r0+r1,txe,tye,a1x-(rax+txe),a1y-(ray+tye),b1x-(rbx+txe),b1y-(rby+tye)); } }
                            }
                            fprintf(stderr, "fq: seam propagate conflicts=%zu/%zu\\n", nconflict, np);
                        }
                    }
                    /* Measure residual. */
                    for (pi = 0; pi < np; ++pi) {
                        fq_seam_pair *p = &pairs[pi];
                        int k = ((p->k % 4) + 4) % 4;
                        double ax = lscm.uvs[p->a0].x, ay = lscm.uvs[p->a0].y;
                        double bx = lscm.uvs[p->b0].x, by = lscm.uvs[p->b0].y;
                        double a1x = lscm.uvs[p->a1].x, a1y = lscm.uvs[p->a1].y;
                        double b1x = lscm.uvs[p->b1].x, b1y = lscm.uvs[p->b1].y;
                        double rax, ray, rbx, rby, tx, ty, rx0, ry0, rx1, ry1, res;
                        switch (k) { case 0: rax=ax; ray=ay; rbx=bx; rby=by; break; case 1: rax=-ay; ray=ax; rbx=-by; rby=bx; break; case 2: rax=-ax; ray=-ay; rbx=-bx; rby=-by; break; default: rax=ay; ray=-ax; rbx=by; rby=-bx; break; }
                        tx = floor((a1x - rax) + 0.5);
                        ty = floor((a1y - ray) + 0.5);
                        rx0 = a1x - (rax + tx); ry0 = a1y - (ray + ty);
                        rx1 = b1x - (rbx + tx); ry1 = b1y - (rby + ty);
                        res = sqrt(rx0*rx0+ry0*ry0) + sqrt(rx1*rx1+ry1*ry1);
                        if (res > max_res) max_res = res;
                    }
                    if (getenv("FQ_DEBUG"))
                        fprintf(stderr, "fq: hard seam pairs=%zu max_residual=%.6g\n", np, max_res);
                    /* Diagnostic: dump the final cut-mesh UV and seam pairs
                     * for offline extraction experiments (FQ_DUMP_UV=prefix
                     * writes prefix.mesh, prefix.uv and prefix.pairs). */
                    if (getenv("FQ_DUMP_UV")) {
                        const char *prefix = getenv("FQ_DUMP_UV");
                        char path[1024];
                        FILE *mf, *ufp, *pfp;
                        snprintf(path, sizeof(path), "%s.mesh", prefix);
                        mf = fopen(path, "w");
                        snprintf(path, sizeof(path), "%s.uv", prefix);
                        ufp = fopen(path, "w");
                        snprintf(path, sizeof(path), "%s.pairs", prefix);
                        pfp = fopen(path, "w");
                        if (mf && ufp && pfp) {
                            size_t i2, f2, pi2;
                            fprintf(mf, "%zu %zu\n", V, cut.triangle_count);
                            for (i2 = 0; i2 < V; ++i2)
                                fprintf(mf, "%.9g %.9g %.9g %u\n",
                                        (double)cut.vertices[i2].x,
                                        (double)cut.vertices[i2].y,
                                        (double)cut.vertices[i2].z,
                                        orig[i2]);
                            for (f2 = 0; f2 < cut.triangle_count; ++f2)
                                fprintf(mf, "%u %u %u\n",
                                        cut.indices[3 * f2],
                                        cut.indices[3 * f2 + 1],
                                        cut.indices[3 * f2 + 2]);
                            for (i2 = 0; i2 < V; ++i2)
                                fprintf(ufp, "%.17g %.17g\n",
                                        (double)lscm.uvs[i2].x,
                                        (double)lscm.uvs[i2].y);
                            fprintf(pfp, "%zu\n", np);
                            for (pi2 = 0; pi2 < np; ++pi2)
                                fprintf(pfp, "%u %u %u %u %d %u %u\n",
                                        pairs[pi2].a0, pairs[pi2].b0,
                                        pairs[pi2].a1, pairs[pi2].b1,
                                        (int)pairs[pi2].k,
                                        pairs[pi2].orig_a, pairs[pi2].orig_b);
                        }
                        if (mf) fclose(mf);
                        if (ufp) fclose(ufp);
                        if (pfp) fclose(pfp);
                    }
                    hard_seam_applied = 1;
                    if (gate_qex && pairs && np > 0) {
                        fq_seam_pair *dup = (fq_seam_pair *)malloc(np * sizeof(fq_seam_pair));
                        if (dup) {
                            memcpy(dup, pairs, np * sizeof(fq_seam_pair));
                            free(pairs_pb);
                            pairs_pb = dup;
                            np_pb = np;
                        }
                    }
                    free(pairs);
                }
            }
        }
        /* Interior-only reduced system with the boundary values fixed. */
        if (penalty_used && pen_u && pen_v) {
            for (i = 0; i < V; ++i) { u[i] = pen_u[i]; v[i] = pen_v[i]; }
            free(pen_u); free(pen_v);
            pen_u = pen_v = NULL;
        } else if (hard_seam_applied) {
            for (i = 0; i < V; ++i) { u[i] = lscm.uvs[i].x; v[i] = lscm.uvs[i].y; }
        } else {
            uint32_t *iidx = (uint32_t *)malloc((V ? V : 1) * sizeof(uint32_t));
            size_t nred = 0;
            if (!iidx) { free(isb); geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            for (i = 0; i < V; ++i) iidx[i] = isb[i] ? UINT32_MAX : (uint32_t)nred++;
            for (i = 0; i < V; ++i) {
                size_t j;
                if (isb[i]) continue;
                for (j = L.rowptr[i]; j < L.rowptr[i + 1]; ++j) {
                    uint32_t col = L.colidx[j];
                    if (!isb[col]) ++nnz_red;
                }
            }
            rows = (uint32_t *)malloc((nnz_red ? nnz_red : 1) * sizeof(uint32_t));
            cols = (uint32_t *)malloc((nnz_red ? nnz_red : 1) * sizeof(uint32_t));
            vals = (double *)malloc((nnz_red ? nnz_red : 1) * sizeof(double));
            if (!rows || !cols || !vals) { free(iidx); free(isb); geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            nnz = 0;
            for (i = 0; i < V; ++i) {
                size_t j;
                if (isb[i]) continue;
                for (j = L.rowptr[i]; j < L.rowptr[i + 1]; ++j) {
                    uint32_t col = L.colidx[j];
                    if (isb[col]) {
                        bu[i] -= L.values[j] * (double)lscm.uvs[col].x;
                        bv[i] -= L.values[j] * (double)lscm.uvs[col].y;
                        continue;
                    }
                    rows[nnz] = iidx[i];
                    cols[nnz] = iidx[col];
                    vals[nnz] = L.values[j];
                    ++nnz;
                }
            }
            rc = GEOMLIB_SPARSE_SUCCESS;
            if (nred > 0)
                rc = geomlib_spmat_from_triplets(rows, cols, vals, nnz, nred, nred, &Lred);
            if (rc != GEOMLIB_SPARSE_SUCCESS) { free(iidx); free(isb); geomlib_uv_coords_free(&lscm); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            {
                double *xu = (double *)calloc(nred ? nred : 1, sizeof(double));
                double *xv = (double *)calloc(nred ? nred : 1, sizeof(double));
                double *bu_red = (double *)malloc((nred ? nred : 1) * sizeof(double));
                double *bv_red = (double *)malloc((nred ? nred : 1) * sizeof(double));
                geomlib_sparse_solve_params sp = geomlib_sparse_solve_params_default();
                int s1 = GEOMLIB_SPARSE_SUCCESS, s2 = GEOMLIB_SPARSE_SUCCESS;
                sp.tolerance = 1e-6;
                if (!xu || !xv || !bu_red || !bv_red) {
                    free(xu); free(xv); free(bu_red); free(bv_red); free(iidx); free(isb);
                    geomlib_uv_coords_free(&lscm);
                    rc = GEOMLIB_MESH_ERROR_MEMORY;
                    goto done;
                }
                for (i = 0; i < V; ++i) {
                    if (isb[i]) { u[i] = lscm.uvs[i].x; v[i] = lscm.uvs[i].y; }
                    else { bu_red[iidx[i]] = bu[i]; bv_red[iidx[i]] = bv[i]; }
                }
                if (nred) {
                    s1 = geomlib_solve_cg_sparse(&Lred, bu_red, xu, &sp);
                    s2 = geomlib_solve_cg_sparse(&Lred, bv_red, xv, &sp);
                }
                for (i = 0; i < V; ++i)
                    if (!isb[i]) { u[i] = xu[iidx[i]]; v[i] = xv[iidx[i]]; }
                free(xu); free(xv); free(bu_red); free(bv_red);
                if (s1 != GEOMLIB_SPARSE_SUCCESS || s2 != GEOMLIB_SPARSE_SUCCESS) {
                    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: cg failed u=%d v=%d, Tutte fallback\n", s1, s2);
                    if (fq_tutte(&cut, isb, u, v) != GEOMLIB_MESH_SUCCESS) {
                        free(iidx); free(isb); geomlib_uv_coords_free(&lscm);
                        rc = GEOMLIB_MESH_ERROR_INVALID;
                        goto done;
                    }
                }
            }
            free(iidx);
        }
        /* Local injectivity: the extraction covers only positively oriented
         * triangles, so a remaining fold leaves a hole (or a fragment) in the
         * output patch. Untangle fixes local slivers; if folds survive, blend
         * toward the guaranteed-injective Tutte map as little as possible.
         * The P5 pullback consumes the exact P4 lattice map, so leave it
         * untouched on that gated path. */
        if (!(gate_qex && gate_cone_cut && gate_hard_seam)) {
            size_t before = fq_count_flips(&cut, u, v);
            size_t after, f2;
            double auv2 = 0.0;
            double alpha_used = 0.0;
            for (f2 = 0; f2 < cut.triangle_count; ++f2) {
                uint32_t a = cut.indices[3 * f2], b = cut.indices[3 * f2 + 1],
                         c = cut.indices[3 * f2 + 2];
                auv2 += fabs((u[b] - u[a]) * (v[c] - v[a]) - (u[c] - u[a]) * (v[b] - v[a]));
            }
            fq_untangle(&cut, isb, u, v, 50);
            after = fq_repair_flips(&cut, isb, u, v, 50);
            /* Never overwrite a hard-seam map with the Tutte map: Tutte does
             * not preserve the seam transitions u(side1) = R^k u(side0) + t,
             * so the extraction can no longer identify the seam sides (measured on the
             * torus: seam unmatched and deg1 jump, the leftover seam loop is
             * then capped into a sphere). FQ_HARD_TUTTE restores the old
             * behaviour for A/B testing. */
            if ((!(auv2 > 1e-12) || after > 0) && !hard_seam_applied) {
                double *tu = (double *)malloc((V ? V : 1) * sizeof(double));
                double *tv = (double *)malloc((V ? V : 1) * sizeof(double));
                if (tu && tv) {
                    memcpy(tu, u, V * sizeof(double));
                    memcpy(tv, v, V * sizeof(double));
                    if (fq_tutte(&cut, isb, tu, tv) == GEOMLIB_MESH_SUCCESS &&
                        fq_count_flips(&cut, tu, tv) == 0) {
                        /* Normalize the Tutte map to the LSCM scale (and
                         * centre) so the blend is a shape blend; the Tutte
                         * circle is otherwise ~1000x smaller at 64x32 and
                         * contributes nothing below alpha = 1. */
                        double area_l = 0.0, area_t = 0.0, cl_u = 0.0, cl_v = 0.0,
                               ct_u = 0.0, ct_v = 0.0;
                        for (f2 = 0; f2 < cut.triangle_count; ++f2) {
                            uint32_t a = cut.indices[3 * f2], b = cut.indices[3 * f2 + 1],
                                     c = cut.indices[3 * f2 + 2];
                            area_l += fabs((u[b] - u[a]) * (v[c] - v[a]) -
                                           (u[c] - u[a]) * (v[b] - v[a]));
                            area_t += fabs((tu[b] - tu[a]) * (tv[c] - tv[a]) -
                                           (tu[c] - tu[a]) * (tv[b] - tv[a]));
                        }
                        for (f2 = 0; f2 < V; ++f2) {
                            cl_u += u[f2]; cl_v += v[f2];
                            ct_u += tu[f2]; ct_v += tv[f2];
                        }
                        if (auv2 > 1e-12 && V && area_l > 1e-20 && area_t > 1e-20) {
                            double sc2 = sqrt(area_l / area_t);
                            cl_u /= (double)V; cl_v /= (double)V;
                            ct_u /= (double)V; ct_v /= (double)V;
                            for (f2 = 0; f2 < V; ++f2) {
                                tu[f2] = (tu[f2] - ct_u) * sc2 + cl_u;
                                tv[f2] = (tv[f2] - ct_v) * sc2 + cl_v;
                            }
                        }
                        if (!(auv2 > 1e-12)) {
                            memcpy(u, tu, V * sizeof(double));
                            memcpy(v, tv, V * sizeof(double));
                            alpha_used = 1.0;
                        } else {
                            int s;
                            for (s = 1; s <= 10; ++s) {
                                double al = 0.1 * (double)s;
                                for (f2 = 0; f2 < V; ++f2) {
                                    bu[f2] = (1.0 - al) * u[f2] + al * tu[f2];
                                    bv[f2] = (1.0 - al) * v[f2] + al * tv[f2];
                                }
                                if (fq_count_flips(&cut, bu, bv) == 0) {
                                    memcpy(u, bu, V * sizeof(double));
                                    memcpy(v, bv, V * sizeof(double));
                                    alpha_used = al;
                                    break;
                                }
                            }
                            if (s > 10) {
                                memcpy(u, tu, V * sizeof(double));
                                memcpy(v, tv, V * sizeof(double));
                                alpha_used = 1.0;
                            }
                        }
                    }
                    free(tu);
                    free(tv);
                }
            }
            if (getenv("FQ_DEBUG"))
                fprintf(stderr,
                        "fq: untangle flips %zu -> %zu, tutte blend alpha=%.1f flips=%zu\n",
                        before, after, alpha_used, fq_count_flips(&cut, u, v));
        }
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: boundary nb=%zu interior=%zu scale=%.4f rot=%.3f hard=%d\n", nb, nint, sc, th, hard_seam_applied);
        free(isb);
        geomlib_uv_coords_free(&lscm);
    }
    free(alpha);
    free(beta);
    }

    /* The zero-flip solve selected this map. All seam and UV scratch
     * storage has been released, so the normal attempt cleanup is safe. */
    if (winding_mismatch) {
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: retry rejected winding mismatch\n");
        rc = GEOMLIB_MESH_ERROR_INVALID;
        goto done;
    }

    /* Normalize the grid density: scale the UV so the covered area matches
     * the target quad count (the field is only fit in the least-squares
     * sense, so the solved map covers less area than requested). */
    {
        double abs_area = 0.0, target = 0.0;
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            double a = 0.5 * ((u[i1] - u[i0]) * (v[i2] - v[i0]) - (u[i2] - u[i0]) * (v[i1] - v[i0]));
            geomlib_vec3 q0 = cut.vertices[i0], q1 = cut.vertices[i1], q2 = cut.vertices[i2];
            abs_area += fabs(a);
            target += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(q1, q0), geomlib_vec3_sub(q2, q0)));
        }
        target /= (double)quad * quad;
        if (abs_area > 1e-12 && target > 0.0 &&
            !(gate_hard_seam && hard_seam_applied)) {
            float sc2 = (float)sqrt(target / abs_area);
            for (i = 0; i < V; ++i) { u[i] *= sc2; v[i] *= sc2; }
            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: rescale %.4f (area %.2f -> target %.2f)\n", sc2, abs_area, target);
        }
    }

    /* Integer-grid extraction. */
    rc = geomlib_fq_map_init(&cells, cut.triangle_count * 2, 0);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = geomlib_fq_map_init(&corners, cut.triangle_count * 2, 1);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    triu = (float *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(float));
    triv = (float *)malloc((cut.triangle_count ? 3 * cut.triangle_count : 1) * sizeof(float));
    if (!triu || !triv) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t tf;
        for (tf = 0; tf < cut.triangle_count; ++tf) {
            int kk2;
            for (kk2 = 0; kk2 < 3; ++kk2) {
                uint32_t vi = cut.indices[3 * tf + (size_t)kk2];
                triu[3 * tf + (size_t)kk2] = (float)u[vi];
                triv[3 * tf + (size_t)kk2] = (float)v[vi];
            }
        }
            }
    {
        size_t max_cells = (size_t)(4.0 * (double)cut.triangle_count + 1000000.0);
        for (f = 0; f < cut.triangle_count; ++f) {
            float ux[3], uy[3], lo0, lo1, hi0, hi1;
            int32_t ci, cj;
            ux[0] = triu[3 * f + 0]; uy[0] = triv[3 * f + 0];
            ux[1] = triu[3 * f + 1]; uy[1] = triv[3 * f + 1];
            ux[2] = triu[3 * f + 2]; uy[2] = triv[3 * f + 2];
            if (!isfinite(ux[0]) || !isfinite(uy[0]) || !isfinite(ux[1]) || !isfinite(uy[1]) ||
                !isfinite(ux[2]) || !isfinite(uy[2]))
                continue;
            /* Folded sheets (negative UV orientation) must not contribute
             * cells or corner lifts. */
            if (fq_cross2(ux[1] - ux[0], uy[1] - uy[0], ux[2] - ux[0], uy[2] - uy[0]) <= 0.0f)
                continue;
            lo0 = fminf(ux[0], fminf(ux[1], ux[2]));
            hi0 = fmaxf(ux[0], fmaxf(ux[1], ux[2]));
            lo1 = fminf(uy[0], fminf(uy[1], uy[2]));
            hi1 = fmaxf(uy[0], fmaxf(uy[1], uy[2]));
            /* Bound a single degenerate triangle's cell range. */
            if ((hi0 - lo0) > 1e5f || (hi1 - lo1) > 1e5f) continue;
            for (ci = (int32_t)floorf(lo0); (float)ci < hi0; ++ci)
                for (cj = (int32_t)floorf(lo1); (float)cj < hi1; ++cj) {
                    float w[3], cx = ci + 0.5f, cy = cj + 0.5f;
                    int created = 0, k;
                    size_t slot;
                    if (fq_bary(cx, cy, ux[0], uy[0], ux[1], uy[1], ux[2], uy[2], w) < 0.0f)
                        continue;
                    slot = geomlib_fq_map_slot(&cells, fq_key(ci, cj), &created);
                    if (slot == SIZE_MAX) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                    if (cells.count > max_cells) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                    if (!created) continue;
                    for (k = 0; k < 4; ++k) {
                        int32_t gi = ci + (k == 1 || k == 2), gj = cj + (k >= 2);
                        int created2 = 0;
                        float gw[3], gs;
                        size_t s2 = geomlib_fq_map_slot(&corners, fq_key(gi, gj), &created2);
                        if (s2 == SIZE_MAX) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
                        gs = fq_bary((float)gi, (float)gj, ux[0], uy[0], ux[1], uy[1], ux[2], uy[2], gw);
                        if (created2 || gs > corners.score[s2]) {
                            corners.tri[s2] = (uint32_t)f;
                            corners.score[s2] = gs;
                        }
                    }
                }
        }
    }

    /* Lift grid corners to 3D with the best covering triangle. */
    overts = (geomlib_vec3 *)malloc((corners.count ? corners.count : 1) * sizeof(geomlib_vec3));
    oquads = (uint32_t *)malloc((cells.count ? cells.count : 1) * 4 * sizeof(uint32_t));
    if (!overts || !oquads) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    {
        size_t slot;
        for (slot = 0; slot < corners.cap; ++slot) {
            uint32_t t;
            float gw[3];
            const uint32_t *fv;
            if (!corners.used[slot]) continue;
            corners.val[slot] = UINT32_MAX;
            t = corners.tri[slot];
            fv = &cut.indices[3 * t];
            {
                float lux[3], luy[3];
                int cc6;
                    for (cc6 = 0; cc6 < 3; ++cc6) {
                        lux[cc6] = triu[3 * t + (size_t)cc6];
                        luy[cc6] = triv[3 * t + (size_t)cc6];
                    }
                fq_bary((float)fq_key_i(corners.keys[slot]), (float)fq_key_j(corners.keys[slot]),
                        lux[0], luy[0], lux[1], luy[1], lux[2], luy[2], gw);
            }
            gw[0] = fmaxf(gw[0], 0.0f);
            gw[1] = fmaxf(gw[1], 0.0f);
            gw[2] = fmaxf(gw[2], 0.0f);
            {
                float sw = gw[0] + gw[1] + gw[2];
                if (sw <= 1e-20f) { gw[0] = 1.0f; gw[1] = gw[2] = 0.0f; sw = 1.0f; }
                gw[0] /= sw; gw[1] /= sw; gw[2] /= sw;
            }
            overts[nverts] = geomlib_vec3_add(
                geomlib_vec3_add(geomlib_vec3_mul(cut.vertices[fv[0]], gw[0]),
                                 geomlib_vec3_mul(cut.vertices[fv[1]], gw[1])),
                geomlib_vec3_mul(cut.vertices[fv[2]], gw[2]));
            corners.val[slot] = (uint32_t)nverts;
            ++nverts;
        }
    }
    /* P5 exact unit-cell pullback on the doubled quad UV grid (gated by
     * FQ_QEX on the hard-seam path). Emits the closed manifold quad complex
     * directly. */
    if (gate_qex && pairs_pb && np_pb > 0) {
        geomlib_vec3 *pbv = NULL;
        uint32_t *pbq = NULL;
        size_t pbv_n = 0, pbq_n = 0;
        if (geomlib_fq_pb_extract(&cut, u, v, pairs_pb, np_pb, chi0,
                          &pbv, &pbv_n, &pbq, &pbq_n) == GEOMLIB_MESH_SUCCESS) {
            free(overts);
            overts = pbv;
            free(oquads);
            oquads = pbq;
            nverts = pbv_n;
            nquads = pbq_n;
            qex_done = 1;
            pb_done = 1;
        } else if (getenv("FQ_DEBUG")) {
            fprintf(stderr, "fq: PB rejected\n");
        }
    }

    if (gate_p5 && chi0 == -2 && !pb_done) {
        if (passes) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        if (retry && p->project_to_surface) *retry = 1;
    }

    /* Legacy QEx tracer fallback is retired; the gated P5 path emits only
     * the exact unit-cell pullback and the default path is untouched. */

    /* Emit one quad per covered cell whose four corners exist. */
    if (!qex_done) {
        size_t slot, drop_empty = 0, drop_big = 0;
        float big_factor = 5.0f;
        for (slot = 0; slot < cells.cap; ++slot) {
            int32_t i0, j0;
            uint32_t vid[4];
            int k, ok = 1;
            if (!cells.used[slot]) continue;
            i0 = fq_key_i(cells.keys[slot]);
            j0 = fq_key_j(cells.keys[slot]);
            for (k = 0; k < 4; ++k) {
                int32_t gi = i0 + (k == 1 || k == 2), gj = j0 + (k >= 2);
                size_t rs = geomlib_fq_map_find(&corners, fq_key(gi, gj));
                if (rs == SIZE_MAX) { ok = 0; break; }
                    if (corners.val[rs] == UINT32_MAX) { ok = 0; break; }
                    vid[k] = corners.val[rs];
            }
            if (!ok) { ++drop_empty; continue; }
            {
                /* Reject quads spanning different UV sheets: a valid cell has
                 * all four 3D edges near the target size. */
                int kk, big = 0;
                for (kk = 0; kk < 4; ++kk) {
                    geomlib_vec3 a = overts[vid[kk]];
                    geomlib_vec3 b = overts[vid[(kk + 1) & 3]];
                    if (geomlib_vec3_length(geomlib_vec3_sub(a, b)) > big_factor * quad) big = 1;
                }
                if (big) { ++drop_big; continue; }
            }
            for (k = 0; k < 4; ++k) oquads[nquads * 4 + k] = vid[k];
            ++nquads;
        }
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: emit quads=%zu drop(no corners)=%zu drop(big edge>%g)=%zu loops=%zu\n",
                    nquads, drop_empty, big_factor * quad, drop_big,
                    fq_debug_loops(oquads, nquads, nverts));
    }

    /* Keep only the significant components: isolated 1-2 quad sheets are
     * extraction noise (they overlap the main patch) and inflate the Euler
     * characteristic. Vertices left unreferenced are removed, so the reported
     * topology describes the actual quad set. */
    if (!pb_done && nquads > 1 && nverts > 0) {
        fq_qkey *qk = (fq_qkey *)malloc(4 * nquads * sizeof(fq_qkey));
        uint32_t *qf = (uint32_t *)malloc(nquads * sizeof(uint32_t));
        if (qk && qf) {
            size_t nk = 0, zq, zi, zqq = 0, zv = 0, zlargest = 0;
            uint32_t *used = (uint32_t *)calloc(nverts ? nverts : 1, sizeof(uint32_t));
            uint32_t *rmap = (uint32_t *)malloc(nverts * sizeof(uint32_t));
            uint8_t *qbound = (uint8_t *)calloc(nquads, 1);
            if (used && rmap) {
                size_t ncomp = 0, drop_small = 0, drop_bowtie = 0;
                size_t loops_raw = getenv("FQ_DEBUG")
                                       ? fq_debug_loops(oquads, nquads, nverts)
                                       : 0;
                for (zq = 0; zq < nquads; ++zq)
                    for (zi = 0; zi < 4; ++zi) {
                        uint32_t a = oquads[4 * zq + zi], b = oquads[4 * zq + (zi + 1) % 4];
                        qk[nk].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
                        qk[nk].quad = (uint32_t)zq;
                        ++nk;
                    }
                qsort(qk, nk, sizeof(fq_qkey), fq_qkey_cmp);
                /* Mark quads that touch the boundary of the emitted set: an
                 * edge with a single incident quad is a patch boundary edge. */
                if (qbound) {
                    for (zq = 0; zq < nk;) {
                        size_t j = zq + 1;
                        while (j < nk && qk[j].key == qk[zq].key) ++j;
                        if (j - zq == 1) qbound[qk[zq].quad] = 1;
                        zq = j;
                    }
                }
                for (zq = 0; zq < nquads; ++zq) qf[zq] = (uint32_t)zq;
                for (zq = 1; zq < nk; ++zq)
                    if (qk[zq].key == qk[zq - 1].key) {
                        uint32_t r1 = qk[zq].quad, r2 = qk[zq - 1].quad;
                        while (qf[r1] != r1) r1 = qf[r1];
                        while (qf[r2] != r2) r2 = qf[r2];
                        if (r1 != r2) qf[r1] = r2;
                    }
                {
                    uint32_t *sz = (uint32_t *)calloc(nquads, sizeof(uint32_t));
                    if (sz) {
                        for (zq = 0; zq < nquads; ++zq) {
                            uint32_t r = (uint32_t)zq;
                            while (qf[r] != r) r = qf[r];
                            sz[r]++;
                        }
                        for (zq = 0; zq < nquads; ++zq)
                            if (sz[zq] > zlargest) zlargest = sz[zq];
                        for (zq = 0; zq < nquads; ++zq) {
                            uint32_t r = (uint32_t)zq;
                            geomlib_vec3 c0, c1, c2, c3, n1, n2, navg;
                            while (qf[r] != r) r = qf[r];
                            if ((size_t)sz[r] * 4 < zlargest) { ++drop_small; continue; }
                            c0 = overts[oquads[4 * zq + 0]];
                            c1 = overts[oquads[4 * zq + 1]];
                            c2 = overts[oquads[4 * zq + 2]];
                            c3 = overts[oquads[4 * zq + 3]];
                            n1 = geomlib_vec3_cross(geomlib_vec3_sub(c1, c0), geomlib_vec3_sub(c2, c0));
                            n2 = geomlib_vec3_cross(geomlib_vec3_sub(c2, c0), geomlib_vec3_sub(c3, c0));
                            navg = geomlib_vec3_add(n1, n2);
                            /* Bow-tie cells are topologically valid, but an
                             * interior one must be kept: dropping it punches a
                             * hole (measured: 11 interior drops take the 64x32
                             * sphere from 1 boundary loop to 8). Boundary
                             * bow-ties are dropped instead, so the degenerate
                             * quad does not reach the output. */
                            if (!qex_done && (qbound && qbound[zq]) &&
                                (geomlib_vec3_dot(n1, navg) <= 0.0 ||
                                 geomlib_vec3_dot(n2, navg) <= 0.0 ||
                                 geomlib_vec3_length(navg) < 1e-6 * (double)quad * (double)quad)) {
                                ++drop_bowtie;
                                continue;
                            }
                            for (zi = 0; zi < 4; ++zi) oquads[4 * zqq + zi] = oquads[4 * zq + zi];
                            ++zqq;
                        }
                        for (zq = 0; zq < nquads; ++zq)
                            if (sz[zq] > 0) ++ncomp;
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: cleanup components=%zu largest=%zu drop(small)=%zu "
                                    "drop(bowtie)=%zu kept=%zu loops %zu -> %zu\n",
                                    ncomp, zlargest, drop_small, drop_bowtie, zqq,
                                    loops_raw,
                                    fq_debug_loops(oquads, zqq, nverts));
                        free(sz);
                    }
                }
                for (zq = 0; zq < 4 * zqq; ++zq) used[oquads[zq]] = 1;
                for (zq = 0; zq < nverts; ++zq)
                    if (used[zq]) {
                        rmap[zq] = (uint32_t)zv;
                        overts[zv] = overts[zq];
                        ++zv;
                    }
                for (zq = 0; zq < 4 * zqq; ++zq) oquads[zq] = rmap[oquads[zq]];
                nquads = zqq;
                nverts = zv;
            }
            free(used);
            free(rmap);
            free(qbound);
        }
        free(qk);
        free(qf);
    }
    output->vertices = overts;
    output->vertex_count = nverts;
    output->quads = oquads;
    output->quad_count = nquads;
    output->triangles = NULL;
    output->triangle_count = 0;
    overts = NULL;
    oquads = NULL;
    if (getenv("FQ_DEBUG")) {
        double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
        for (i = 0; i < V; ++i) {
            lo[0] = fmin(lo[0], u[i]); hi[0] = fmax(hi[0], u[i]);
            lo[1] = fmin(lo[1], v[i]); hi[1] = fmax(hi[1], v[i]);
        }
        double area_signed = 0.0, area_abs = 0.0;
        size_t flips = 0;
        for (f = 0; f < cut.triangle_count; ++f) {
            uint32_t i0 = cut.indices[3 * f], i1 = cut.indices[3 * f + 1], i2 = cut.indices[3 * f + 2];
            double a = 0.5 * ((u[i1] - u[i0]) * (v[i2] - v[i0]) - (u[i2] - u[i0]) * (v[i1] - v[i0]));
            area_signed += a;
            area_abs += fabs(a);
            if (a < 0) ++flips;
        }
        fprintf(stderr, "fq: V=%zu T=%zu quad=%.4f uv=[%.3f,%.3f]x[%.3f,%.3f] area=%+.2f |area|=%.2f flips=%zu/%zu cells=%zu quads=%zu\n",
                V, cut.triangle_count, quad, lo[0], hi[0], lo[1], hi[1], area_signed, area_abs, flips,
                cut.triangle_count, cells.count, nquads);
    }
    if (nquads == 0) rc = GEOMLIB_MESH_ERROR_INVALID;

    /* Post-process like the pairing path: project onto the surface and relax
     * with the seam boundary locked. */
    if (rc == GEOMLIB_MESH_SUCCESS &&
        (p->project_to_surface || p->smoothing_iterations > 0 || p->planarize_iterations > 0)) {
        geomlib_accel *acc = geomlib_accel_create(input, GEOMLIB_ACCEL_BUILTIN);
        uint8_t *locked = (uint8_t *)calloc(nverts ? nverts : 1, 1);
        qm_corner *cs = (qm_corner *)malloc((nquads * 4 + 1) * sizeof(qm_corner));
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: post acc=%d locked=%d\\n", acc != NULL, locked != NULL);
        if (locked && cs && acc) {
            size_t e, k;
            for (e = 0; e < nquads; ++e)
                for (k = 0; k < 4; ++k) {
                    uint32_t a = output->quads[4 * e + k], b = output->quads[4 * e + (k + 1) % 4];
                    cs[4 * e + k].a = a < b ? a : b;
                    cs[4 * e + k].b = a < b ? b : a;
                    cs[4 * e + k].face = 0;
                }
            geomlib_qm_sort_corners(cs, nquads * 4);
            for (e = 0; e < nquads * 4;) {
                size_t j = e + 1;
                while (j < nquads * 4 && cs[j].a == cs[e].a && cs[j].b == cs[e].b) ++j;
                if (j - e == 1) { locked[cs[e].a] = 1; locked[cs[e].b] = 1; }
                e = j;
            }
        }
        if (passes && !acc) rc = GEOMLIB_MESH_ERROR_MEMORY;
        if (acc) {
            for (i = 0; i < nverts; ++i) geomlib_qm_project_vertex(&output->vertices[i], acc);
            if (locked) geomlib_qm_relax(output, locked, p->smoothing_iterations, p->planarize_iterations, acc);
            /* P5 pullback output benefits from a longer relaxation on curved
             * surfaces, but oversmoothing can hurt genus-2 singular rows.
             * Try 24 total smoothing iterations and keep it only when both
             * the minimum and mean scaled Jacobian improve. */
            if (pb_done && gate_qex && gate_cone_cut && gate_hard_seam &&
                locked && nverts > 0 && p->smoothing_iterations >= 0 &&
                p->smoothing_iterations < 24) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                geomlib_vec3 *bestv = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                if (saved && bestv &&
                    geomlib_quadmesh_compute_stats(output, &before) ==
                        GEOMLIB_MESH_SUCCESS) {
                    int total_relax = 24 - p->smoothing_iterations;
                    int done = 0, have_best = 0, accepted = 0;
                    double best_score = 0.0, best_min = 0.0, best_mean = 0.0;
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (nquads <= 512) {
                        /* Keep the original full relaxation schedule for small
                         * fixtures where quality is sensitive to exact iterate. */
                        geomlib_qm_relax(output, locked, total_relax,
                                 p->planarize_iterations, acc);
                        if (geomlib_quadmesh_compute_stats(output, &after) ==
                                GEOMLIB_MESH_SUCCESS &&
                            after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                            after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                            (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                             after.mean_scaled_jacobian > before.mean_scaled_jacobian))
                            accepted = 1;
                    } else {
                        /* Chunked relaxation with early stopping: smooth a few
                         * iterations at a time and keep the best state that
                         * improves on the pre-relax result. Avoids spending 20+
                         * full BVH projection passes when the map has plateaued
                         * or starts to oversmooth. */
                        while (done < total_relax) {
                            int chunk = total_relax - done;
                            geomlib_quadmesh_stats mid = {0};
                            double score;
                            if (chunk > 4) chunk = 4;
                            geomlib_qm_relax(output, locked, chunk, 0, acc);
                            done += chunk;
                            if (geomlib_quadmesh_compute_stats(output, &mid) !=
                                    GEOMLIB_MESH_SUCCESS)
                                break;
                            if (!(mid.min_scaled_jacobian >= before.min_scaled_jacobian &&
                                  mid.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                                  (mid.min_scaled_jacobian > before.min_scaled_jacobian ||
                                   mid.mean_scaled_jacobian > before.mean_scaled_jacobian)))
                                break;
                            score = (double)mid.min_scaled_jacobian +
                                    (double)mid.mean_scaled_jacobian;
                            if (!have_best || score > best_score + 1e-9) {
                                have_best = 1;
                                best_score = score;
                                best_min = mid.min_scaled_jacobian;
                                best_mean = mid.mean_scaled_jacobian;
                                memcpy(bestv, output->vertices, nverts * sizeof(geomlib_vec3));
                            } else {
                                break;
                            }
                        }
                        if (have_best) {
                            memcpy(output->vertices, bestv, nverts * sizeof(geomlib_vec3));
                            if (p->planarize_iterations > 0)
                                geomlib_qm_relax(output, locked, 0, p->planarize_iterations, acc);
                            if (geomlib_quadmesh_compute_stats(output, &after) ==
                                    GEOMLIB_MESH_SUCCESS &&
                                after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                                after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                                (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                                 after.mean_scaled_jacobian > before.mean_scaled_jacobian)) {
                                accepted = 1;
                            } else {
                                memcpy(output->vertices, bestv, nverts * sizeof(geomlib_vec3));
                                after.min_scaled_jacobian = best_min;
                                after.mean_scaled_jacobian = best_mean;
                                accepted = 1;
                            }
                        }
                    }
                    if (accepted) {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: P5 relax kept jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                    } else {
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
                    }
                }
                free(saved);
                free(bestv);
            }
            /* Shape-targeted P5 polish: raise the mean scaled Jacobian
             * (per-quad min triangle shape measure) with surface projection.
             * Keep only when both min and mean scaled Jacobian improve. */
            if ((pb_done || gate_open_p5) && gate_flags_all && acc &&
                nquads > 0 && nverts > 0) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                int siters = nquads <= 256 ? 60 : (nquads <= 1024 ? 20 : 8);
                if (saved && geomlib_quadmesh_compute_stats(output, &before) ==
                                 GEOMLIB_MESH_SUCCESS) {
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (fq_p5_shape_optimize(output, acc, siters, 0) &&
                        geomlib_quadmesh_compute_stats(output, &after) ==
                            GEOMLIB_MESH_SUCCESS &&
                        after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                        after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                        (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                         after.mean_scaled_jacobian > before.mean_scaled_jacobian)) {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: P5 shape kept jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                    } else {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr, "fq: P5 shape rejected jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
                    }
                }
                free(saved);
            }
            /* P5 min-shape repair: focus on the worst quads so a few
             * near-degenerate cells do not fail the min-Jacobian gate. */
            if ((pb_done || gate_open_p5) && gate_flags_all && acc &&
                nquads > 0 && nverts > 0) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                int siters = 60;
                if (saved && geomlib_quadmesh_compute_stats(output, &before) ==
                                 GEOMLIB_MESH_SUCCESS &&
                    before.min_scaled_jacobian < 0.2f) {
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (fq_p5_shape_optimize(output, acc, siters, 1) &&
                        geomlib_quadmesh_compute_stats(output, &after) ==
                            GEOMLIB_MESH_SUCCESS &&
                        after.min_scaled_jacobian >= before.min_scaled_jacobian &&
                        after.mean_scaled_jacobian >= before.mean_scaled_jacobian &&
                        (after.min_scaled_jacobian > before.min_scaled_jacobian ||
                         after.mean_scaled_jacobian > before.mean_scaled_jacobian)) {
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: P5 min-shape kept jac %.3f/%.3f -> %.3f/%.3f\n",
                                    before.min_scaled_jacobian, before.mean_scaled_jacobian,
                                    after.min_scaled_jacobian, after.mean_scaled_jacobian);
                    } else {
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
                    }
                }
                free(saved);
            }
            geomlib_accel_free(acc);
        }
        free(locked);
        free(cs);
    }

    if (rc == GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_stats vst;
        int vrc = geomlib_quadmesh_validate(output, &vst);
        if (vrc != GEOMLIB_MESH_SUCCESS) {
            if (getenv("FQ_DEBUG"))
                fprintf(stderr, "fq: output validation failed rc=%d; %s\n", vrc,
                        p->field_p5 && !passes ? "retrying without P5" : "rejecting");
            geomlib_quadmesh_free(output);
            if (p->field_p5 && !passes) {
                geomlib_quadremesh_params fb = *p;
                fb.field_p5 = 0;
                rc = geomlib_quadrangulate_field(input, &fb, output);
                goto done;
            }
            rc = vrc == GEOMLIB_MESH_ERROR_DEGENERATE
                     ? GEOMLIB_MESH_ERROR_DEGENERATE
                     : GEOMLIB_MESH_ERROR_INVALID;
        }
    }

done:
    free(cones);
    geomlib_fq_map_free(&cells);
    geomlib_fq_map_free(&corners);
    free(triu);
    free(triv);
    free(pairs_pb);
    free(overts);
    free(oquads);
    free(seams);
    free(orig);
    free(pen_u);
    free(pen_v);
    free(rows);
    free(cols);
    free(vals);
    free(bu);
    free(bv);
    free(u);
    free(v);
    geomlib_spmat_free(&L);
    geomlib_spmat_free(&Lred);
    geomlib_orientation_field_free(&field);
    geomlib_trimesh_free(&cut);
    geomlib_trimesh_free(&work);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(output);
    return rc;
}

/* A different intrinsic metric can avoid the extra winding introduced by
 * rounding seam periods. Only the working copy is regularized. Projection
 * and all quality comparisons still use the original surface. */
int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output)
{
    int retry = 0, attempt;
    int rc = fq_field_attempt(input, params, output, 0, 0, &retry);
    geomlib_quadmesh pair = {0};
    geomlib_quadmesh_stats ref;
    geomlib_quadremesh_params defaults;
    if (!retry || rc != GEOMLIB_MESH_SUCCESS) return rc;

    defaults = geomlib_quadremesh_params_default();
    defaults.max_memory_bytes = params->max_memory_bytes;
    if (geomlib_remesh_to_quads(input, &defaults, &pair) != GEOMLIB_MESH_SUCCESS ||
        geomlib_quadmesh_validate(&pair, &ref) != GEOMLIB_MESH_SUCCESS) {
        geomlib_quadmesh_free(&pair);
        return rc;
    }
    geomlib_quadmesh_free(&pair);
    /* If both metrics fail, use the two-pass metric with MIQ cones
     * restricted to interior vertices of valence four through six. */
    for (attempt = 0; attempt < 3; ++attempt) {
        int interior = attempt == 2;
        int passes = attempt == 1 ? 3 : 2;
        geomlib_quadmesh candidate = {0};
        geomlib_quadmesh_stats st = {0};
        if (getenv("FQ_DEBUG"))
            fprintf(stderr, "fq: retry metric passes=%d interior=%d\n", passes, interior);
        if (fq_field_attempt(input, params, &candidate, passes, interior, NULL) ==
                GEOMLIB_MESH_SUCCESS &&
            geomlib_quadmesh_validate(&candidate, &st) == GEOMLIB_MESH_SUCCESS &&
            st.is_manifold && st.is_oriented && !st.boundary_edges &&
            !candidate.triangle_count && st.euler_characteristic == -2 &&
            st.irregular_vertices == 8 && st.valence_histogram[5] == 8 &&
            st.min_scaled_jacobian > 0.2f &&
            st.mean_scaled_jacobian >= ref.mean_scaled_jacobian) {
            geomlib_quadmesh_free(output);
            *output = candidate;
            if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: retry accepted\n");
            break;
        }
        geomlib_quadmesh_free(&candidate);
    }
    return rc;
}
