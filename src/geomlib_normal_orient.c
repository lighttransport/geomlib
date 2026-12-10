/*
 * geomlib - Consistent point-cloud normal orientation (see geomlib_normal_orient.h)
 *
 * Clean-room implementation from Hoppe et al. 1992 (Riemannian graph + MST
 * propagation) and the dipole / generalized winding-number field description.
 * C11, no external dependencies.
 */

#include "geomlib/geomlib_normal_orient.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_mst.h"
#include "geomlib/geomlib_pca.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

geomlib_normal_orient_params geomlib_normal_orient_params_default(void)
{
    geomlib_normal_orient_params p;
    p.k = 10;
    p.use_emst = true;
    p.global_refine = true;
    p.vote_samples = 512;
    return p;
}

static float vdot(geomlib_vec3 a, geomlib_vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static float vlen(geomlib_vec3 a) { return sqrtf(vdot(a, a)); }
static geomlib_vec3 vneg(geomlib_vec3 a) { a.x = -a.x; a.y = -a.y; a.z = -a.z; return a; }
static float vdist(geomlib_vec3 a, geomlib_vec3 b)
{
    float dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
    return sqrtf(dx * dx + dy * dy + dz * dz);
}

typedef struct { float w; uint32_t node, parent; } hitem;

static void hpush(hitem *h, size_t *n, hitem it)
{
    size_t i = (*n)++;
    while (i > 0) {
        size_t p = (i - 1) / 2;
        if (h[p].w <= it.w) break;
        h[i] = h[p]; i = p;
    }
    h[i] = it;
}

static hitem hpop(hitem *h, size_t *n)
{
    hitem top = h[0], last = h[--(*n)];
    size_t i = 0;
    for (;;) {
        size_t l = 2 * i + 1, r = l + 1, m = i;
        float wm = last.w;
        if (l < *n && h[l].w < wm) { m = l; wm = h[l].w; }
        if (r < *n && h[r].w < wm) m = r;
        if (m == i) break;
        h[i] = h[m]; i = m;
    }
    if (*n) h[i] = last;
    return top;
}

typedef struct { float z; uint32_t i; } zkey;
static int cmp_z_desc(const void *a, const void *b)
{
    const zkey *x = (const zkey *)a, *y = (const zkey *)b;
    if (x->z != y->z) return x->z > y->z ? -1 : 1;
    return x->i < y->i ? -1 : (x->i > y->i ? 1 : 0);
}

/* Dipole field of component `comp` at q. */
static float dipole(const geomlib_vec3 *P, const geomlib_vec3 *N, const float *area,
                    const uint32_t *members, size_t nm, geomlib_vec3 q)
{
    size_t j;
    double w = 0.0;
    for (j = 0; j < nm; ++j) {
        uint32_t i = members[j];
        float dx = P[i].x - q.x, dy = P[i].y - q.y, dz = P[i].z - q.z;
        float r2 = dx * dx + dy * dy + dz * dz, ln = vlen(N[i]);
        if (r2 < 1e-20f || ln <= 0) continue;
        w += (double)area[i] * (dx * N[i].x + dy * N[i].y + dz * N[i].z) / (ln * r2 * sqrtf(r2));
    }
    return (float)(w / (4.0 * 3.14159265358979));
}

int geomlib_normal_orient(const geomlib_vec3 *points, geomlib_vec3 *normals, size_t count,
                          const geomlib_normal_orient_params *params, size_t *component_count)
{
    geomlib_normal_orient_params P = params ? *params : geomlib_normal_orient_params_default();
    geomlib_kdtree *tree = NULL;
    uint32_t *knn = NULL, *adj_off = NULL, *adj = NULL, *order = NULL, *comp = NULL, *members = NULL;
    uint32_t *ea = NULL, *eb = NULL;
    float *kdist = NULL, *area = NULL;
    geomlib_vec3 *ref = NULL;
    unsigned char *visited = NULL;
    hitem *heap = NULL;
    size_t ne = 0, ecap, i, k, ncomp = 0, nh = 0;
    double mean_len = 0;
    int rc = GEOMLIB_NORMAL_ORIENT_ERROR_MEMORY;
    geomlib_mst_result mst = geomlib_mst_result_create();

    if (component_count) *component_count = 0;
    if (!points || !normals) return GEOMLIB_NORMAL_ORIENT_ERROR_INVALID;
    if (count == 0) return GEOMLIB_NORMAL_ORIENT_SUCCESS;
    if (P.k == 0) P.k = 10;
    k = P.k + 1 < count ? P.k + 1 : count;

    knn = (uint32_t *)malloc(count * k * sizeof(uint32_t));
    kdist = (float *)malloc(count * k * sizeof(float));
    area = (float *)malloc(count * sizeof(float));
    if (!knn || !kdist || !area) goto done;
    tree = geomlib_kdtree_build(points, count);
    if (!tree) goto done;
    ecap = count * k + count;
    ea = (uint32_t *)malloc(ecap * sizeof(uint32_t));
    eb = (uint32_t *)malloc(ecap * sizeof(uint32_t));
    if (!ea || !eb) goto done;
    for (i = 0; i < count; ++i) {
        size_t got = geomlib_kdtree_knn(tree, points[i], k, knn + i * k, kdist + i * k), j;
        float rmax = 0;
        for (j = 0; j < got; ++j) {
            uint32_t nb = knn[i * k + j];
            float d = vdist(points[i], points[nb]);
            if (nb == i) continue;
            if (d > rmax) rmax = d;
            ea[ne] = (uint32_t)i; eb[ne] = nb; ne++;
            mean_len += d;
        }
        area[i] = 3.14159265f * rmax * rmax / (float)(got > 1 ? got - 1 : 1) * 2.0f;
    }
    geomlib_kdtree_free(tree); tree = NULL;
    if (P.use_emst && count > 1) {
        double *pd = (double *)malloc(count * 3 * sizeof(double));
        if (!pd) goto done;
        for (i = 0; i < count; ++i) { pd[i * 3] = points[i].x; pd[i * 3 + 1] = points[i].y; pd[i * 3 + 2] = points[i].z; }
        if (geomlib_compute_mst(pd, count, 3, &mst) == 0) {
            uint32_t *na = (uint32_t *)realloc(ea, (ne + mst.edge_count) * sizeof(uint32_t));
            uint32_t *nb;
            if (!na) { free(pd); goto done; }
            ea = na;
            nb = (uint32_t *)realloc(eb, (ne + mst.edge_count) * sizeof(uint32_t));
            if (!nb) { free(pd); goto done; }
            eb = nb;
            for (i = 0; i < mst.edge_count; ++i) { ea[ne] = mst.edges[i * 2]; eb[ne] = mst.edges[i * 2 + 1]; ne++; }
        }
        free(pd);
    }
    mean_len = ne ? mean_len / (double)ne : 1.0;
    if (mean_len <= 0) mean_len = 1.0;

    /* symmetric CSR adjacency */
    adj_off = (uint32_t *)calloc(count + 1, sizeof(uint32_t));
    adj = (uint32_t *)malloc((2 * ne + 1) * sizeof(uint32_t));
    if (!adj_off || !adj) goto done;
    for (i = 0; i < ne; ++i) { adj_off[ea[i] + 1]++; adj_off[eb[i] + 1]++; }
    for (i = 0; i < count; ++i) adj_off[i + 1] += adj_off[i];
    {
        uint32_t *fill = (uint32_t *)malloc(count * sizeof(uint32_t));
        if (!fill) goto done;
        memcpy(fill, adj_off, count * sizeof(uint32_t));
        for (i = 0; i < ne; ++i) { adj[fill[ea[i]]++] = eb[i]; adj[fill[eb[i]]++] = ea[i]; }
        free(fill);
    }

    /* Prim propagation per component, seeds in decreasing z */
    order = (uint32_t *)malloc(count * sizeof(uint32_t));
    comp = (uint32_t *)malloc(count * sizeof(uint32_t));
    visited = (unsigned char *)calloc(count, 1);
    ref = (geomlib_vec3 *)malloc(count * sizeof(geomlib_vec3));
    heap = (hitem *)malloc((2 * ne + 2) * sizeof(hitem));
    if (!order || !comp || !visited || !ref || !heap) goto done;
    {
        zkey *keys = (zkey *)malloc(count * sizeof(zkey));
        if (!keys) goto done;
        for (i = 0; i < count; ++i) { keys[i].z = points[i].z; keys[i].i = (uint32_t)i; }
        qsort(keys, count, sizeof(zkey), cmp_z_desc);
        for (i = 0; i < count; ++i) order[i] = keys[i].i;
        free(keys);
    }
    for (i = 0; i < count; ++i) {
        uint32_t seed = order[i];
        hitem it;
        if (visited[seed]) continue;
        if (normals[seed].z < 0) normals[seed] = vneg(normals[seed]);
        it.w = 0; it.node = seed; it.parent = UINT32_MAX;
        nh = 0;
        hpush(heap, &nh, it);
        while (nh) {
            hitem c = hpop(heap, &nh);
            uint32_t u = c.node, e;
            if (visited[u]) continue;
            visited[u] = 1;
            comp[u] = (uint32_t)ncomp;
            if (c.parent != UINT32_MAX) {
                geomlib_vec3 r = ref[c.parent];
                if (vdot(r, normals[u]) < 0) normals[u] = vneg(normals[u]);
            }
            ref[u] = vlen(normals[u]) > 0 ? normals[u] : (c.parent != UINT32_MAX ? ref[c.parent] : normals[u]);
            for (e = adj_off[u]; e < adj_off[u + 1]; ++e) {
                uint32_t v = adj[e];
                float lu, lv, w;
                if (visited[v]) continue;
                lu = vlen(normals[u]); lv = vlen(normals[v]);
                w = (lu > 0 && lv > 0) ? 1.0f - fabsf(vdot(normals[u], normals[v])) / (lu * lv) : 1.0f;
                w += 1e-4f * (float)(vdist(points[u], points[v]) / mean_len);
                it.w = w; it.node = v; it.parent = u;
                if (nh < 2 * ne + 2) hpush(heap, &nh, it);
            }
        }
        ncomp++;
    }

    /* global winding-number vote per component */
    if (P.global_refine) {
        size_t c;
        uint32_t *start = (uint32_t *)calloc(ncomp + 1, sizeof(uint32_t));
        members = (uint32_t *)malloc(count * sizeof(uint32_t));
        if (!start || !members) { free(start); goto done; }
        for (i = 0; i < count; ++i) start[comp[i] + 1]++;
        for (c = 0; c < ncomp; ++c) start[c + 1] += start[c];
        {
            uint32_t *fill = (uint32_t *)malloc((ncomp + 1) * sizeof(uint32_t));
            if (!fill) { free(start); goto done; }
            memcpy(fill, start, (ncomp + 1) * sizeof(uint32_t));
            for (i = 0; i < count; ++i) members[fill[comp[i]]++] = (uint32_t)i;
            free(fill);
        }
        for (c = 0; c < ncomp; ++c) {
            const uint32_t *mem = members + start[c];
            size_t nmem = start[c + 1] - start[c], stride, s;
            double vote = 0;
            if (nmem < 4) continue;
            stride = P.vote_samples && nmem > P.vote_samples ? nmem / P.vote_samples : 1;
            for (s = 0; s < nmem; s += stride) {
                uint32_t pi = mem[s];
                geomlib_vec3 n = normals[pi], qi, qo;
                float ln = vlen(n), eps;
                if (ln <= 0) continue;
                eps = sqrtf(area[pi] / 3.14159265f);
                qi.x = points[pi].x - eps * n.x / ln; qi.y = points[pi].y - eps * n.y / ln; qi.z = points[pi].z - eps * n.z / ln;
                qo.x = points[pi].x + eps * n.x / ln; qo.y = points[pi].y + eps * n.y / ln; qo.z = points[pi].z + eps * n.z / ln;
                vote += dipole(points, normals, area, mem, nmem, qi) - dipole(points, normals, area, mem, nmem, qo);
            }
            if (vote < 0)
                for (s = 0; s < nmem; ++s) normals[mem[s]] = vneg(normals[mem[s]]);
        }
        free(start);
    }

    if (component_count) *component_count = ncomp;
    rc = GEOMLIB_NORMAL_ORIENT_SUCCESS;
done:
    geomlib_kdtree_free(tree);
    geomlib_mst_result_free(&mst);
    free(knn); free(kdist); free(area); free(ea); free(eb); free(adj_off); free(adj);
    free(order); free(comp); free(visited); free(ref); free(heap); free(members);
    return rc;
}

int geomlib_normal_estimate_orient(const geomlib_vec3 *points, size_t count,
                                   const geomlib_normal_orient_params *params,
                                   geomlib_vec3 *normals_out, size_t *component_count)
{
    geomlib_normal_orient_params P = params ? *params : geomlib_normal_orient_params_default();
    geomlib_kdtree *tree;
    uint32_t *idx;
    float *dist;
    geomlib_vec3 *nb;
    size_t i, k;
    if (!points || !normals_out) return GEOMLIB_NORMAL_ORIENT_ERROR_INVALID;
    if (count == 0) return GEOMLIB_NORMAL_ORIENT_SUCCESS;
    if (P.k == 0) P.k = 10;
    k = P.k + 1 < count ? P.k + 1 : count;
    tree = geomlib_kdtree_build(points, count);
    idx = (uint32_t *)malloc(k * sizeof(uint32_t));
    dist = (float *)malloc(k * sizeof(float));
    nb = (geomlib_vec3 *)malloc(k * sizeof(geomlib_vec3));
    if (!tree || !idx || !dist || !nb) {
        geomlib_kdtree_free(tree); free(idx); free(dist); free(nb);
        return GEOMLIB_NORMAL_ORIENT_ERROR_MEMORY;
    }
    for (i = 0; i < count; ++i) {
        size_t got = geomlib_kdtree_knn(tree, points[i], k, idx, dist), j;
        geomlib_pca_result pr;
        geomlib_vec3 z;
        z.x = z.y = z.z = 0;
        normals_out[i] = z;
        for (j = 0; j < got; ++j) nb[j] = points[idx[j]];
        if (got >= 3 && geomlib_compute_pca(nb, got, &pr) == 0 && pr.eigenvalues[1] > 0) {
            geomlib_vec3 n = pr.eigenvectors[2];
            float l = vlen(n);
            if (l > 0) { n.x /= l; n.y /= l; n.z /= l; normals_out[i] = n; }
        }
    }
    geomlib_kdtree_free(tree); free(idx); free(dist); free(nb);
    return geomlib_normal_orient(points, normals_out, count, &P, component_count);
}
