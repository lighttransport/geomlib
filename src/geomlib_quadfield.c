/*
 * geomlib - Field-aligned quadrangulation, driver.
 *
 * Splits the input into connected parts. Closed parts go to
 * geomlib_quadfield_closed.c one by one. The open parts are handled here together:
 * cut to a disk, build a 4-RoSy orientation field, solve a Poisson system for UV
 * coordinates whose gradient follows the field, then extract the integer grid: a
 * quad per unit UV cell covered by the surface, with corners lifted to 3D by
 * barycentric interpolation.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_accel.h"
#include "geomlib/geomlib_parameterization.h"
#include "geomlib/geomlib_sparse.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_cross_field_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

/* Drop twisted or collapsed quads from the rim of the patch until the rim has
 * none. Inside the patch they stay, since dropping them would punch holes. */
static int fq_peel_rim(uint32_t *quads, size_t *count, const geomlib_vec3 *v, double min_area)
{
    size_t n = *count, i, j, k, kept = 0;
    fq_qkey *key = (fq_qkey *)malloc((4 * n + 1) * sizeof(fq_qkey));
    uint8_t *state = (uint8_t *)calloc(n + 1, 1); /* 1: bad, 2: dropped */
    int changed = 1;
    if (!key || !state) { free(key); free(state); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (i = 0; i < n; ++i) {
        const uint32_t *f = &quads[4 * i];
        geomlib_vec3 d = geomlib_vec3_sub(v[f[2]], v[f[0]]);
        geomlib_vec3 n1 = geomlib_vec3_cross(geomlib_vec3_sub(v[f[1]], v[f[0]]), d);
        geomlib_vec3 n2 = geomlib_vec3_cross(d, geomlib_vec3_sub(v[f[3]], v[f[0]]));
        geomlib_vec3 sum = geomlib_vec3_add(n1, n2);
        state[i] = geomlib_vec3_dot(n1, sum) <= 0.0f || geomlib_vec3_dot(n2, sum) <= 0.0f ||
                   (double)geomlib_vec3_length(sum) < min_area;
        for (k = 0; k < 4; ++k) {
            uint32_t a = f[k], b = f[(k + 1) & 3];
            key[4 * i + k].key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
            key[4 * i + k].quad = (uint32_t)i;
        }
    }
    qsort(key, 4 * n, sizeof(fq_qkey), fq_qkey_cmp);
    while (changed) {
        changed = 0;
        for (i = 0; i < 4 * n; i = j) {
            size_t alive = 0;
            uint32_t last = 0;
            for (j = i; j < 4 * n && key[j].key == key[i].key; ++j)
                if (state[key[j].quad] != 2) { ++alive; last = key[j].quad; }
            if (alive == 1 && state[last] == 1) { state[last] = 2; changed = 1; }
        }
    }
    for (i = 0; i < n; ++i) {
        if (state[i] == 2) continue;
        memmove(&quads[4 * kept], &quads[4 * i], 4 * sizeof(uint32_t));
        ++kept;
    }
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: peeled %zu quads from the rim\n", n - kept);
    *count = kept;
    free(key); free(state);
    return GEOMLIB_MESH_SUCCESS;
}

static int fq_open_patch(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output, float quad)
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
    int rc = GEOMLIB_MESH_SUCCESS;
    fq_map cells = {0}, corners = {0};
    int manifold_input = 0;
    float *triu = NULL, *triv = NULL;
    geomlib_vec3 *overts = NULL;
    uint32_t *oquads = NULL;
    size_t nverts = 0, nquads = 0;
    memset(output, 0, sizeof(*output));
    rc = geomlib_qm_copy_trimesh(input, &work);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;

    /* Cut graph. A mesh that is already a disk needs no interior seam: the
     * "keep at least one edge" rule of the tree-cotree cut graph opens a slit
     * in a disk and leaves an annulus, so the UV domain is not a disk. Detect
     * chi = 1 with a boundary and skip it; the cone cuts below attach to that
     * boundary instead. */
    /* Field on the original surface: the cut seam is not a real boundary and
     * must not pull the field. Cut copies inherit their source vertex field. */
    if (p->use_miq)
        rc = geomlib_field_miq_internal(&work, &field, 0, p->field_p5);
    else
        rc = geomlib_orientation_field_internal(&work, &field, p->field_p5);
    if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: field computed rc=%d\n", rc);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    {
        qm_edgeset es0;
        int skip_cut = 0;
        if (geomlib_qm_build_edges(&work, &es0) == GEOMLIB_MESH_SUCCESS) {
            long long chi0 = (long long)work.vertex_count - (long long)es0.count +
                   (long long)work.triangle_count;
            manifold_input = (es0.nonmanifold_edges == 0);
            skip_cut = (chi0 == 1 && es0.boundary_edges > 0);
            geomlib_qm_edgeset_free(&es0);
        }
        if (!skip_cut) {
            rc = geomlib_compute_cut_graph(&work, &seams, &ns);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
            rc = geomlib_fq_branch_cuts(&work, &field, &seams, &ns);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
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
    rc = geomlib_fq_unpinch(&cut, seams, ns, &orig);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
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
        if (field.count == work.vertex_count) {
            geomlib_fq_field_angles(&cut, orig, field.directions, alpha);
        } else {
            memset(alpha, 0, cut.triangle_count * sizeof(float));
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
            const uint32_t *t = &cut.indices[3 * f];
            double fr[4], gx[3], gy[3], area, c, sn;
            int k;
            if (!geomlib_fq_triangle_frame(&cut, f, fr, &area)) continue;
            c = cos((double)beta[f]);
            sn = sin((double)beta[f]);
            gx[1] = fr[0]; gy[1] = fr[1];
            gx[2] = 0.0;   gy[2] = fr[3];
            gx[0] = -gx[1]; gy[0] = -gy[1] - gy[2];
            for (k = 0; k < 3; ++k) {
                bu[t[k]] += area * (gx[k] * c + gy[k] * sn) / (double)quad;
                bv[t[k]] += area * (gy[k] * c - gx[k] * sn) / (double)quad;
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
        {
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
            const uint32_t *t = &cut.indices[3 * f];
            double du1 = lscm.uvs[t[1]].x - lscm.uvs[t[0]].x, dv1 = lscm.uvs[t[1]].y - lscm.uvs[t[0]].y;
            double du2 = lscm.uvs[t[2]].x - lscm.uvs[t[0]].x, dv2 = lscm.uvs[t[2]].y - lscm.uvs[t[0]].y;
            double fr[4], area, c, sn, ux, uy, vx, vy;
            if (!geomlib_fq_triangle_frame(&cut, f, fr, &area)) continue;
            ux = du1 * fr[0]; uy = du1 * fr[1] + du2 * fr[3];
            vx = dv1 * fr[0]; vy = dv1 * fr[1] + dv2 * fr[3];
            area_uv += fabs(0.5 * (du1 * dv2 - du2 * dv1));
            area_3d += area;
            /* The gradients of a map turned by th against the field directions. */
            c = cos((double)beta[f]);
            sn = sin((double)beta[f]);
            cc += area * (c * ux + sn * uy + c * vy - sn * vx);
            ss += area * (c * vx + sn * vy + sn * ux - c * uy);
        }
        {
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
        /* Interior-only reduced system with the boundary values fixed. */
        {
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
         * toward the guaranteed-injective Tutte map as little as possible. */
        {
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
            if (!(auv2 > 1e-12) || after > 0) {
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
        if (getenv("FQ_DEBUG")) fprintf(stderr, "fq: boundary nb=%zu interior=%zu scale=%.4f rot=%.3f\n", nb, nint, sc, th);
        free(isb);
        geomlib_uv_coords_free(&lscm);
    }
    free(alpha);
    free(beta);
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
        if (abs_area > 1e-12 && target > 0.0) {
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
    /* Emit one quad per covered cell whose four corners exist. */
    {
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

    rc = fq_peel_rim(oquads, &nquads, overts, 1e-6 * (double)quad * (double)quad);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;

    /* Keep only the significant components: isolated 1-2 quad sheets are
     * extraction noise (they overlap the main patch) and inflate the Euler
     * characteristic. Vertices left unreferenced are removed, so the reported
     * topology describes the actual quad set. */
    if (nquads > 1 && nverts > 0) {
        fq_qkey *qk = (fq_qkey *)malloc(4 * nquads * sizeof(fq_qkey));
        uint32_t *qf = (uint32_t *)malloc(nquads * sizeof(uint32_t));
        if (qk && qf) {
            size_t nk = 0, zq, zi, zqq = 0, zv = 0, zlargest = 0;
            uint32_t *used = (uint32_t *)calloc(nverts ? nverts : 1, sizeof(uint32_t));
            uint32_t *rmap = (uint32_t *)malloc(nverts * sizeof(uint32_t));
            if (used && rmap) {
                size_t ncomp = 0, drop_small = 0;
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
                            while (qf[r] != r) r = qf[r];
                            if ((size_t)sz[r] * 4 < zlargest) { ++drop_small; continue; }
                            for (zi = 0; zi < 4; ++zi) oquads[4 * zqq + zi] = oquads[4 * zq + zi];
                            ++zqq;
                        }
                        for (zq = 0; zq < nquads; ++zq)
                            if (sz[zq] > 0) ++ncomp;
                        if (getenv("FQ_DEBUG"))
                            fprintf(stderr,
                                    "fq: cleanup components=%zu largest=%zu drop(small)=%zu "
                                    "kept=%zu loops %zu -> %zu\n",
                                    ncomp, zlargest, drop_small, zqq,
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
        if (acc) {
            for (i = 0; i < nverts; ++i) geomlib_qm_project_vertex(&output->vertices[i], acc);
            if (locked) geomlib_qm_relax(output, locked, p->smoothing_iterations, p->planarize_iterations, acc);
            /* Kept only when neither the minimum nor the mean gets worse. */
            if (p->field_p5 && manifold_input && nquads > 0 && nverts > 0) {
                geomlib_quadmesh_stats before = {0}, after = {0};
                geomlib_vec3 *saved = (geomlib_vec3 *)malloc(nverts * sizeof(geomlib_vec3));
                if (saved && geomlib_quadmesh_compute_stats(output, &before) == GEOMLIB_MESH_SUCCESS) {
                    memcpy(saved, output->vertices, nverts * sizeof(geomlib_vec3));
                    if (geomlib_fq_fit_best(output, acc, NULL) != GEOMLIB_MESH_SUCCESS ||
                        geomlib_quadmesh_compute_stats(output, &after) != GEOMLIB_MESH_SUCCESS ||
                        after.min_scaled_jacobian < before.min_scaled_jacobian ||
                        after.mean_scaled_jacobian < before.mean_scaled_jacobian)
                        memcpy(output->vertices, saved, nverts * sizeof(geomlib_vec3));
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
                fprintf(stderr, "fq: output validation failed rc=%d\n", vrc);
            geomlib_quadmesh_free(output);
            rc = vrc == GEOMLIB_MESH_ERROR_DEGENERATE
                     ? GEOMLIB_MESH_ERROR_DEGENERATE
                     : GEOMLIB_MESH_ERROR_INVALID;
        }
    }

done:
    geomlib_fq_map_free(&cells);
    geomlib_fq_map_free(&corners);
    free(triu);
    free(triv);
    free(overts);
    free(oquads);
    free(seams);
    free(orig);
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

/* Copy the triangles of `m` whose label is `c`, with their own vertices. */
static int fq_extract_part(const geomlib_trimesh *m, const uint32_t *label, uint32_t c,
                           geomlib_trimesh *out)
{
    size_t t, nt = 0, nv = 0, i;
    uint32_t *map = (uint32_t *)malloc((m->vertex_count + 1) * sizeof(uint32_t));
    geomlib_trimesh src = {0};
    int rc;
    if (!map) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(map, 0xff, m->vertex_count * sizeof(uint32_t));
    for (t = 0; t < m->triangle_count; ++t) nt += label[t] == c;
    src.indices = (uint32_t *)malloc((3 * nt + 1) * sizeof(uint32_t));
    src.vertices = (geomlib_vec3 *)malloc((3 * nt + 1) * sizeof(geomlib_vec3));
    if (!src.indices || !src.vertices) {
        free(map); free(src.indices); free(src.vertices);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (t = 0, i = 0; t < m->triangle_count; ++t) {
        int k;
        if (label[t] != c) continue;
        for (k = 0; k < 3; ++k) {
            uint32_t v = m->indices[3 * t + (size_t)k];
            if (map[v] == UINT32_MAX) { map[v] = (uint32_t)nv; src.vertices[nv++] = m->vertices[v]; }
            src.indices[i++] = map[v];
        }
    }
    src.vertex_count = nv;
    src.triangle_count = nt;
    rc = geomlib_qm_copy_trimesh(&src, out);
    free(map); free(src.indices); free(src.vertices);
    return rc;
}

/* Label the triangles by parts connected through edges; closed[c] tells whether
 * every edge of part c has two triangles. */
static int fq_label_parts(const geomlib_trimesh *m, uint32_t **label_out,
                          uint8_t **closed_out, uint32_t *count_out)
{
    size_t T = m->triangle_count, t, i, n = 0;
    qm_corner *cs = (qm_corner *)malloc((3 * T + 1) * sizeof(qm_corner));
    uint32_t *up = (uint32_t *)malloc((T + 1) * sizeof(uint32_t));
    uint32_t *label = (uint32_t *)malloc((T + 1) * sizeof(uint32_t));
    uint8_t *closed = (uint8_t *)malloc(T + 1);
    if (!cs || !up || !label || !closed) {
        free(cs); free(up); free(label); free(closed);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (t = 0; t < T; ++t) up[t] = (uint32_t)t;
    for (i = 0; i < 3 * T; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        cs[i].a = a < b ? a : b;
        cs[i].b = a < b ? b : a;
        cs[i].face = (uint32_t)(i / 3);
    }
    geomlib_qm_sort_corners(cs, 3 * T);
    for (i = 1; i < 3 * T; ++i) {
        uint32_t a = cs[i - 1].face, b = cs[i].face;
        if (cs[i].a != cs[i - 1].a || cs[i].b != cs[i - 1].b) continue;
        while (up[a] != a) a = up[a] = up[up[a]];
        while (up[b] != b) b = up[b] = up[up[b]];
        if (a < b) up[b] = a; else up[a] = b;
    }
    /* A root is the smallest triangle of its part, so it is labelled first. */
    for (t = 0; t < T; ++t) {
        uint32_t r = (uint32_t)t;
        while (up[r] != r) r = up[r];
        if (r == t) { closed[n] = 1; label[t] = (uint32_t)n++; }
        else label[t] = label[r];
    }
    for (i = 0; i < 3 * T;) {
        size_t j = i + 1;
        while (j < 3 * T && cs[j].a == cs[i].a && cs[j].b == cs[i].b) ++j;
        if (j - i != 2) closed[label[cs[i].face]] = 0;
        i = j;
    }
    free(cs); free(up);
    *label_out = label;
    *closed_out = closed;
    *count_out = (uint32_t)n;
    return GEOMLIB_MESH_SUCCESS;
}

/* Append b to a and free b. */
static int fq_append(geomlib_quadmesh *a, geomlib_quadmesh *b)
{
    geomlib_vec3 *v;
    uint32_t *q;
    size_t i;
    if (a->quad_count == 0) { geomlib_quadmesh_free(a); *a = *b; memset(b, 0, sizeof(*b)); return GEOMLIB_MESH_SUCCESS; }
    v = (geomlib_vec3 *)realloc(a->vertices, (a->vertex_count + b->vertex_count) * sizeof(geomlib_vec3));
    if (v) a->vertices = v;
    q = (uint32_t *)realloc(a->quads, 4 * (a->quad_count + b->quad_count) * sizeof(uint32_t));
    if (q) a->quads = q;
    if (!v || !q) { geomlib_quadmesh_free(b); return GEOMLIB_MESH_ERROR_MEMORY; }
    memcpy(v + a->vertex_count, b->vertices, b->vertex_count * sizeof(geomlib_vec3));
    for (i = 0; i < 4 * b->quad_count; ++i)
        q[4 * a->quad_count + i] = b->quads[i] + (uint32_t)a->vertex_count;
    a->vertex_count += b->vertex_count;
    a->quad_count += b->quad_count;
    geomlib_quadmesh_free(b);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output)
{
    geomlib_quadremesh_params def = geomlib_quadremesh_params_default();
    const geomlib_quadremesh_params *p = params ? params : &def;
    geomlib_trimesh work = {0}, part = {0};
    geomlib_quadmesh q = {0};
    uint32_t *label = NULL, count = 0, c;
    uint8_t *closed = NULL;
    float quad = p->target_edge_length;
    int rc, open = 0;
    size_t t, i;

    if (!output) return GEOMLIB_MESH_ERROR_INVALID;
    memset(output, 0, sizeof(*output));
    if (!input || !input->vertices || !input->indices || input->triangle_count == 0)
        return GEOMLIB_MESH_ERROR_INVALID;
    /* The same working set limit as the pairing method, checked before any large
     * allocation. */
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

    /* Quad size: the mean edge length of the input unless requested. */
    if (!(quad > 0.0f)) {
        double sum = 0.0;
        for (i = 0; i < 3 * work.triangle_count; ++i)
            sum += (double)geomlib_vec3_length(geomlib_vec3_sub(
                work.vertices[work.indices[i % 3 == 2 ? i - 2 : i + 1]], work.vertices[work.indices[i]]));
        quad = (float)(sum / (3.0 * (double)work.triangle_count));
        if (!(quad > 1e-12f)) quad = 1.0f;
    }

    rc = fq_label_parts(&work, &label, &closed, &count);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (c = 0; c < count; ++c) {
        if (!closed[c] && getenv("FQ_OLD")) { open = 1; continue; }
        rc = fq_extract_part(&work, label, c, &part);
        if (rc == GEOMLIB_MESH_SUCCESS)
            rc = closed[c] ? geomlib_fq_closed_part(&part, (double)quad, p, &q)
                           : geomlib_fq_open_part(&part, (double)quad, p, &q);
        geomlib_trimesh_free(&part);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = fq_append(output, &q);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    /* The parts with a boundary stay together. */
    if (open) {
        for (t = 0; t < work.triangle_count; ++t) label[t] = closed[label[t]];
        rc = fq_extract_part(&work, label, 0, &part);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = fq_open_patch(&part, p, &q, quad);
        geomlib_trimesh_free(&part);
        if (rc == GEOMLIB_MESH_SUCCESS) rc = fq_append(output, &q);
    }
done:
    free(label); free(closed);
    geomlib_trimesh_free(&work);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_quadmesh_free(output);
    return rc;
}
