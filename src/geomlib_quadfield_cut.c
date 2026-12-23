/*
 * geomlib - Field-aligned quadrangulation: cones, cut graph, seams and the
 * direct solve of the cotangent system.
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
    /* Without a split the map stays as it is. */
    if (neworig) {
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
