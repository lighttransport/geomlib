/*
 * geomlib - Field-aligned quadrangulation: seams and the direct solve of the
 * cotangent system.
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
    rc = geomlib_chol_factor(&A, &chol, NULL);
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
