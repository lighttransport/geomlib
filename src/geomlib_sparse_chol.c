/*
 * geomlib - Internal sparse Cholesky factorization (see geomlib_sparse_chol.h)
 *
 * Textbook components: nested dissection with breadth-first level-set
 * separators (George 1973), the elimination tree with path compression
 * (Liu 1990) and an up-looking numeric factorization. Clean-room; C11, no
 * external dependencies, wasm32 safe.
 */

#include "geomlib_sparse_chol.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define CHOL_NONE UINT32_MAX
#define CHOL_LEAF 32

/* Breadth-first search from `start` over vertices labelled `lab`, appending to
 * `queue`. Marks visited vertices with their level. Returns the count. */
static size_t chol_bfs(const geomlib_spmat *a, const uint32_t *label, uint32_t lab,
                       uint32_t *level, uint32_t start, uint32_t *queue, const uint32_t *twin)
{
    size_t head = 0, tail = 0, k;
    queue[tail++] = start;
    level[start] = 0;
    while (head < tail) {
        uint32_t v = queue[head++];
        /* Both rows are already discovered. The first scanned all their
         * common neighbors, so the second cannot add a queue entry. */
        if (head > 1 && twin[v] == queue[head - 2]) continue;
        for (k = a->rowptr[v]; k < a->rowptr[v + 1]; ++k) {
            uint32_t w = a->colidx[k];
            if (label[w] != lab || level[w] != CHOL_NONE) continue;
            level[w] = level[v] + 1;
            queue[tail++] = w;
        }
    }
    return tail;
}

/* Nested dissection. perm[lo, hi) holds the vertices of a pending block; its
 * separator moves to the end of the range and the two halves are pushed. */
static int chol_order(const geomlib_spmat *a, uint32_t *perm, uint32_t *twin, size_t leaf)
{
    size_t n = a->nrows, i, sp = 0;
    uint32_t *label = (uint32_t *)malloc(n * sizeof(uint32_t));
    uint32_t *level = (uint32_t *)malloc(n * sizeof(uint32_t));
    uint32_t *queue = (uint32_t *)malloc(n * sizeof(uint32_t));
    size_t *lcount = (size_t *)malloc((n + 1) * sizeof(size_t));
    /* Pending blocks are disjoint and non-empty, so at most n are stacked. */
    size_t *stack = (size_t *)malloc(2 * (n + 1) * sizeof(size_t));
    uint32_t next_label = 1;
    int rc = GEOMLIB_SPARSE_ERROR_MEMORY;

    if (!label || !level || !queue || !lcount || !stack) goto done;
    for (i = 0; i < n; ++i) {
        perm[i] = (uint32_t)i;
        twin[i] = CHOL_NONE;
        /* Two coordinates per vertex often have identical neighbors
         * except for the diagonal. Reuse the future inverse permutation. */
        if (i & 1) {
            size_t p = a->rowptr[i - 1], q = a->rowptr[i], end = a->rowptr[i + 1];
            while (p < a->rowptr[i] && q < end) {
                uint32_t u = a->colidx[p], v = a->colidx[q];
                if (u != v && !(u == i - 1 && v == i)) break;
                ++p;
                ++q;
            }
            if (p == a->rowptr[i] && q == end) {
                twin[i] = (uint32_t)(i - 1);
                twin[i - 1] = (uint32_t)i;
            }
        }
        level[i] = CHOL_NONE;
    }
    stack[0] = 0;
    stack[1] = n;
    sp = 1;
    while (sp > 0) {
        size_t lo, hi, m, count, nlev, cut, best, cum, na, nb, ns;
        uint32_t lab;
        int pass;
        --sp;
        lo = stack[2 * sp];
        hi = stack[2 * sp + 1];
        m = hi - lo;
        if (m <= leaf) continue;
        lab = next_label++;
        for (i = lo; i < hi; ++i) label[perm[i]] = lab;

        count = chol_bfs(a, label, lab, level, perm[lo], queue, twin);
        if (count < m) {
            /* Disconnected: lay the components out contiguously. */
            size_t begin = 0;
            stack[2 * sp] = lo;
            stack[2 * sp + 1] = lo + count;
            ++sp;
            begin = count;
            for (i = lo; i < hi; ++i) {
                size_t got;
                if (level[perm[i]] != CHOL_NONE) continue;
                got = chol_bfs(a, label, lab, level, perm[i], queue + begin, twin);
                stack[2 * sp] = lo + begin;
                stack[2 * sp + 1] = lo + begin + got;
                ++sp;
                begin += got;
            }
            for (i = 0; i < m; ++i) {
                level[queue[i]] = CHOL_NONE;
                perm[lo + i] = queue[i];
                label[queue[i]] = 0;
            }
            continue;
        }
        /* Two more sweeps approach a pseudo-peripheral start. */
        for (pass = 0; pass < 2; ++pass) {
            uint32_t far = queue[m - 1];
            for (i = 0; i < m; ++i) level[queue[i]] = CHOL_NONE;
            chol_bfs(a, label, lab, level, far, queue, twin);
        }
        nlev = (size_t)level[queue[m - 1]] + 1;
        if (nlev < 3) {
            for (i = 0; i < m; ++i) level[queue[i]] = CHOL_NONE;
            continue;
        }
        memset(lcount, 0, nlev * sizeof(size_t));
        for (i = 0; i < m; ++i) ++lcount[level[queue[i]]];
        /* Smallest level whose removal leaves both sides at least 30%; else
         * the level holding the median vertex. */
        cut = 0;
        best = m + 1;
        cum = 0;
        for (i = 0; i < nlev; ++i) {
            size_t before = cum, after = m - cum - lcount[i];
            if (i > 0 && i + 1 < nlev) {
                if (10 * before >= 3 * m && 10 * after >= 3 * m && lcount[i] < best) {
                    best = lcount[i];
                    cut = i;
                }
            }
            cum += lcount[i];
        }
        if (cut == 0) {
            cut = level[queue[m / 2]];
            if (cut == 0) cut = 1;
            if (cut + 1 >= nlev) cut = nlev - 2;
        }
        /* Separator vertices without a neighbor on the far side join the near
         * side. Order: near, far, separator. */
        na = nb = ns = 0;
        for (i = 0; i < m; ++i) {
            uint32_t v = queue[i];
            if (level[v] < cut) perm[lo + na++] = v;
        }
        for (i = 0; i < m; ++i) {
            uint32_t v = queue[i];
            size_t k;
            int far = 0;
            if (level[v] != cut) continue;
            for (k = a->rowptr[v]; k < a->rowptr[v + 1] && !far; ++k) {
                uint32_t w = a->colidx[k];
                far = label[w] == lab && level[w] != CHOL_NONE && level[w] > cut;
            }
            if (far) perm[hi - 1 - ns++] = v;
            else perm[lo + na++] = v;
        }
        for (i = 0; i < m; ++i) {
            uint32_t v = queue[i];
            if (level[v] > cut) perm[lo + na + nb++] = v;
        }
        for (i = 0; i < m; ++i) {
            level[queue[i]] = CHOL_NONE;
            label[queue[i]] = 0;
        }
        if (na > 0) { stack[2 * sp] = lo; stack[2 * sp + 1] = lo + na; ++sp; }
        if (nb > 0) { stack[2 * sp] = lo + na; stack[2 * sp + 1] = lo + na + nb; ++sp; }
    }
    rc = GEOMLIB_SPARSE_SUCCESS;
done:
    free(label); free(level); free(queue); free(lcount); free(stack);
    return rc;
}


static int _spatial_axis;
static const double *_spatial_coords;
static int _spatial_cmp(const void *pa, const void *pb)
{
    uint32_t a = *(const uint32_t *)pa, b = *(const uint32_t *)pb;
    double xa = _spatial_coords[3 * a + _spatial_axis];
    double xb = _spatial_coords[3 * b + _spatial_axis];
    return (xa > xb) - (xa < xb);
}

static int chol_order_spatial(const geomlib_spmat *a, uint32_t *perm, size_t leaf, const double *coords)
{
    size_t n = a->nrows;
    uint8_t *side = (uint8_t *)malloc(n);
    uint8_t *is_sep = (uint8_t *)calloc(n, 1);
    uint32_t *tmp = (uint32_t *)malloc(n * sizeof(uint32_t));
    size_t *stack_lo = (size_t *)malloc(2 * (n + 1) * sizeof(size_t));
    size_t *stack_hi = (size_t *)malloc(2 * (n + 1) * sizeof(size_t));
    size_t sp = 0;
    if (!side || !is_sep || !tmp || !stack_lo || !stack_hi) {
        free(side); free(is_sep); free(tmp); free(stack_lo); free(stack_hi);
        return GEOMLIB_SPARSE_ERROR_MEMORY;
    }
    for (size_t i = 0; i < n; ++i) perm[i] = (uint32_t)i;
    stack_lo[0] = 0; stack_hi[0] = n; sp = 1;
    while (sp > 0) {
        size_t lo, hi, m;
        --sp;
        lo = stack_lo[sp]; hi = stack_hi[sp];
        m = hi - lo;
        if (m <= leaf) continue;
        /* bounding box */
        double mn[3] = {1e300,1e300,1e300}, mx[3] = {-1e300,-1e300,-1e300};
        for (size_t i = lo; i < hi; ++i) {
            uint32_t v = perm[i];
            for (int d = 0; d < 3; ++d) {
                double val = coords[3 * v + d];
                if (val < mn[d]) mn[d] = val;
                if (val > mx[d]) mx[d] = val;
            }
        }
        int axis = 0;
        double best = mx[0]-mn[0];
        for (int d = 1; d < 3; ++d) {
            double ext = mx[d]-mn[d];
            if (ext > best) { best = ext; axis = d; }
        }
        /* median split */
        _spatial_axis = axis;
        _spatial_coords = coords;
        qsort(perm + lo, m, sizeof(uint32_t), _spatial_cmp);
        size_t mid = lo + m / 2;
        double median = coords[3 * perm[mid] + axis];
        /* mark sides */
        for (size_t i = 0; i < n; ++i) side[i] = 0;
        for (size_t i = lo; i < hi; ++i) {
            uint32_t v = perm[i];
            side[v] = (coords[3 * v + axis] < median) ? 0 : 1;
        }
        /* Simpler: separator if any neighbor in opposite side */
        for (size_t i = lo; i < hi; ++i) is_sep[perm[i]] = 0;
        for (size_t i = lo; i < hi; ++i) {
            uint32_t v = perm[i];
            int vside = side[v];
            int sep = 0;
            for (size_t k = a->rowptr[v]; k < a->rowptr[v + 1]; ++k) {
                uint32_t w = a->colidx[k];
                if (w >= n) continue;
                if (side[w] != (uint8_t)vside && side[w] <= 1) {
                    // w opposite side and part of this block? check range membership not needed
                    sep = 1;
                    break;
                }
            }
            if (sep) is_sep[v] = 1;
        }
        /* compact: left, right, separator */
        /* We'll build into tmp */
        size_t p = lo;
        for (size_t i = lo; i < hi; ++i) {
            uint32_t v = perm[i];
            if (is_sep[v]) continue;
            if (side[v] == 0) tmp[p++] = v;
        }
        size_t left_end = p;
        for (size_t i = lo; i < hi; ++i) {
            uint32_t v = perm[i];
            if (is_sep[v]) continue;
            if (side[v] == 1) tmp[p++] = v;
        }
        size_t right_end = p;
        for (size_t i = lo; i < hi; ++i) {
            uint32_t v = perm[i];
            if (is_sep[v]) tmp[p++] = v;
        }
        for (size_t i = lo; i < hi; ++i) perm[i] = tmp[i];
        size_t na = left_end - lo;
        size_t nb = right_end - left_end;
        if (na > 0) { stack_lo[sp]=lo; stack_hi[sp]=lo+na; ++sp; }
        if (nb > 0) { stack_lo[sp]=lo+na; stack_hi[sp]=lo+na+nb; ++sp; }
        /* separators at end are not recursed (they act as separator) */
    }
    free(side); free(is_sep); free(tmp); free(stack_lo); free(stack_hi);
    return GEOMLIB_SPARSE_SUCCESS;
}

/* Pattern of row `i` of L, in topological order, written to stack[top, n). */
static size_t chol_row_pattern(const geomlib_spmat *a, const uint32_t *perm,
                               const uint32_t *inv, const uint32_t *parent,
                               uint32_t *mark, uint32_t *stack, size_t i)
{
    size_t top = a->nrows, k;
    uint32_t old = perm[i];
    mark[i] = (uint32_t)i;
    for (k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
        uint32_t j = inv[a->colidx[k]];
        size_t len = 0;
        if (j >= i) continue;
        while (mark[j] != (uint32_t)i) {
            stack[len++] = j;
            mark[j] = (uint32_t)i;
            j = parent[j];
        }
        while (len > 0) stack[--top] = stack[--len];
    }
    return top;
}

static inline void chol_complex_update(double *x, const double *const col[4], size_t p, const double re[4],
                                       const double im[4])
{
    double a = x[0], b = x[1];
    for (size_t t = 0; t < 4; ++t) {
        double u = col[t][2 * p], v = col[t][2 * p + 1];
        a -= re[t] * u + im[t] * v;
        b -= im[t] * u - re[t] * v;
    }
    x[0] = a;
    x[1] = b;
}

/* The upper triangle of each row is unused. The lower entries are
 * complex values stored as consecutive real and imaginary coordinates. */
static int chol_hermitian_numeric(const geomlib_spmat *a, const double *imag, geomlib_chol *f,
                                  const uint32_t *inv, const uint32_t *parent, uint32_t *mark,
                                  uint32_t *stack, size_t *fill, double eps, const uint32_t *block_end)
{
    double *x = f->work;
    size_t n = f->n;
    for (size_t i = 0; i < n; ++i) {
        size_t top = chol_row_pattern(a, f->perm, inv, parent, mark, stack, i);
        uint32_t old = f->perm[i];
        double d = 0.0;
        for (size_t k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
            uint32_t j = inv[a->colidx[k]];
            if (j < i) {
                x[2 * j] = a->values[k];
                x[2 * j + 1] = imag[k];
            } else if (j == i)
                d = a->values[k];
        }
        for (; top < n; ++top) {
            size_t j = stack[top], b = f->lp[j], end = fill[j];
            /* Consecutive columns sharing a pattern have identical tails.
             * Solve the leading four rows before streaming each tail once. */
            if (block_end[j] - j >= 4 && n - top >= 4 && stack[top + 1] == j + 1 && stack[top + 2] == j + 2 &&
                stack[top + 3] == j + 3) {
                double re[4], im[4];
                const double *col[4];
                size_t len = end - b, dense = block_end[j] - j;
                const uint32_t *rows = f->li + (b - f->skip[j]);
                if (dense > len) dense = len;
                for (size_t t = 0; t < 4; ++t) {
                    size_t h = j + t, first = f->lp[h];
                    double r = x[2 * h] / f->lx[2 * first], s = x[2 * h + 1] / f->lx[2 * first];
                    x[2 * h] = x[2 * h + 1] = 0.0;
                    col[t] = f->lx + 2 * (first - t);
                    for (size_t p = t + 1; p < 4; ++p) {
                        double u = col[t][2 * p], v = col[t][2 * p + 1];
                        x[2 * (j + p)] -= r * u + s * v;
                        x[2 * (j + p) + 1] -= s * u - r * v;
                    }
                    d -= r * r + s * s;
                    re[t] = f->lx[2 * fill[h]] = r;
                    im[t] = f->lx[2 * fill[h] + 1] = s;
                    ++fill[h];
                }
                for (size_t p = 4; p < dense; ++p) chol_complex_update(x + 2 * (j + p), col, p, re, im);
                for (size_t p = dense; p < len; ++p) chol_complex_update(x + 2 * rows[p], col, p, re, im);
                f->li[end - f->skip[j]] = (uint32_t)i;
                top += 3;
                continue;
            }
            double r = x[2 * j] / f->lx[2 * b], s = x[2 * j + 1] / f->lx[2 * b];
            x[2 * j] = x[2 * j + 1] = 0.0;
            /* x[k] -= L(i,j) * conjugate(L(k,j)). */
            for (size_t p = b + 1; p < end; ++p) {
                size_t k = f->li[p - f->skip[j]];
                double u = f->lx[2 * p], v = f->lx[2 * p + 1];
                x[2 * k] -= r * u + s * v;
                x[2 * k + 1] -= s * u - r * v;
            }
            d -= r * r + s * s;
            f->li[end - f->skip[j]] = (uint32_t)i;
            f->lx[2 * end] = r;
            f->lx[2 * end + 1] = s;
            ++fill[j];
        }
        if (!(d > eps) || !isfinite(d)) return GEOMLIB_SPARSE_ERROR_INVALID;
        f->li[fill[i] - f->skip[i]] = (uint32_t)i;
        f->lx[2 * fill[i]] = sqrt(d);
        f->lx[2 * fill[i] + 1] = 0.0;
        ++fill[i];
    }
    return GEOMLIB_SPARSE_SUCCESS;
}

static int chol_factor(const geomlib_spmat *a, const double *imag, geomlib_chol *out, const double *coords)
{
    size_t n, i, k;
    uint32_t *inv = NULL, *parent = NULL, *anc = NULL, *mark = NULL, *stack = NULL;
    size_t *fill = NULL;
    double maxd = 0.0, eps;
    double *x;
    geomlib_chol f;
    int rc = GEOMLIB_SPARSE_ERROR_MEMORY;

    if (!a || !out || !a->rowptr || a->nrows != a->ncols || a->nrows == 0 ||
        a->nrows >= (size_t)CHOL_NONE)
        return GEOMLIB_SPARSE_ERROR_INVALID;
    n = a->nrows;
    memset(&f, 0, sizeof(f));
    f.n = n;
    f.paired = imag != NULL;
    f.perm = (uint32_t *)malloc(n * sizeof(uint32_t));
    f.lp = (size_t *)calloc(n + 1, sizeof(size_t));
    f.work = (double *)calloc(n, imag ? 2 * sizeof(double) : sizeof(double));
    inv = (uint32_t *)malloc(n * sizeof(uint32_t));
    parent = (uint32_t *)malloc(n * sizeof(uint32_t));
    anc = (uint32_t *)malloc(n * sizeof(uint32_t));
    mark = (uint32_t *)malloc(n * sizeof(uint32_t));
    stack = (uint32_t *)malloc(n * sizeof(uint32_t));
    fill = (size_t *)malloc(n * sizeof(size_t));
    if (!f.perm || !f.lp || !f.work || !inv || !parent || !anc || !mark ||
        !stack || !fill)
        goto done;
    /* Complex entries cost two doubles. Subdivide large systems further
     * to limit fill and the number of distinct row indices. */
    if (coords) {
        rc = chol_order_spatial(a, f.perm, imag && n >= GEOMLIB_CHOL_LARGE_COMPLEX ? 8 : CHOL_LEAF, coords);
    } else {
        rc = chol_order(a, f.perm, inv, imag && n >= GEOMLIB_CHOL_LARGE_COMPLEX ? 8 : CHOL_LEAF);
    }
    if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
    rc = GEOMLIB_SPARSE_ERROR_MEMORY;
    for (i = 0; i < n; ++i) inv[f.perm[i]] = (uint32_t)i;

    /* Elimination tree. */
    for (i = 0; i < n; ++i) {
        uint32_t old = f.perm[i];
        parent[i] = anc[i] = CHOL_NONE;
        mark[i] = CHOL_NONE;
        for (k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
            uint32_t j = inv[a->colidx[k]];
            while (j != CHOL_NONE && j < i) {
                uint32_t nx = anc[j];
                anc[j] = (uint32_t)i;
                if (nx == CHOL_NONE) parent[j] = (uint32_t)i;
                j = nx;
            }
        }
    }
    /* Column counts, then column pointers. */
    for (i = 0; i < n; ++i) {
        size_t top = chol_row_pattern(a, f.perm, inv, parent, mark, stack, i);
        ++f.lp[i + 1];
        for (; top < n; ++top) ++f.lp[stack[top] + 1];
    }
    for (i = 0; i < n; ++i) {
        if (f.lp[i + 1] > SIZE_MAX / sizeof(double) / (imag ? 2 : 1) - f.lp[i]) goto done;
        f.lp[i + 1] += f.lp[i];
        fill[i] = f.lp[i];
        mark[i] = CHOL_NONE;
    }
    /* The rows below a diagonal are a subset of its parent's rows.
     * If the next column is the parent and has exactly one fewer row,
     * its entire pattern is the suffix of this one. Share those indices
     * while retaining separate numerical values. Reuse anc for the end
     * of each consecutive diagonal block. */
    f.skip = (size_t *)malloc(n * sizeof(size_t));
    if (!f.skip) goto done;
    f.skip[0] = 0;
    for (i = 1; i < n; ++i) {
        size_t len = f.lp[i + 1] - f.lp[i];
        f.skip[i] = f.skip[i - 1];
        if (parent[i - 1] == i && f.lp[i] - f.lp[i - 1] == len + 1)
            f.skip[i] += len;
    }
    anc[n - 1] = (uint32_t)n;
    for (i = n - 1; i > 0; --i)
        anc[i - 1] = f.skip[i] == f.skip[i - 1] ? (uint32_t)i : anc[i];
    f.li = (uint32_t *)malloc((f.lp[n] - f.skip[n - 1]) * sizeof(uint32_t));
    f.lx = (double *)malloc(f.lp[n] * sizeof(double) * (imag ? 2 : 1));
    if (!f.li || !f.lx) goto done;

    for (i = 0; i < n; ++i)
        for (k = a->rowptr[i]; k < a->rowptr[i + 1]; ++k)
            if (a->colidx[k] == i && a->values[k] > maxd) maxd = a->values[k];
    eps = 1e-14 * maxd;

    if (imag) {
        rc = chol_hermitian_numeric(a, imag, &f, inv, parent, mark, stack, fill, eps, anc);
        if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
        goto success;
    }
    /* Row i of L solves L(0:i,0:i) l = A(0:i,i). */
    x = f.work;
    for (i = 0; i < n; ++i) {
        size_t top = chol_row_pattern(a, f.perm, inv, parent, mark, stack, i);
        uint32_t old = f.perm[i];
        double d = 0.0;
        for (k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
            uint32_t j = inv[a->colidx[k]];
            if (j < i) x[j] = a->values[k];
            else if (j == i) d = a->values[k];
        }
        for (; top < n; ++top) {
            uint32_t j = stack[top];
            size_t p, end = fill[j];
            /* Solve four consecutive columns of one supernode in order.
             * Their filled tails coincide, so each destination needs just
             * one gather and scatter. Preserve subtraction order. */
            if (anc[j] - j >= 4 && n - top >= 4 && stack[top + 1] == j + 1 &&
                stack[top + 2] == j + 2 && stack[top + 3] == j + 3) {
                double coeff[4];
                const double *col[4];
                size_t len = end - f.lp[j], dense = anc[j] - j;
                const uint32_t *rows = f.li + (f.lp[j] - f.skip[j]);
                if (dense > len) dense = len;
                for (size_t r = 0; r < 4; ++r) {
                    size_t b = f.lp[j + r];
                    double v = x[j + r] / f.lx[b];
                    x[j + r] = 0.0;
                    for (p = r + 1; p < 4; ++p) x[j + p] -= f.lx[b + p - r] * v;
                    d -= v * v;
                    coeff[r] = v;
                    col[r] = f.lx + (b - r);
                    f.lx[fill[j + r]++] = v;
                }
                for (p = 4; p < dense; ++p) {
                    double v = x[j + p];
                    for (size_t r = 0; r < 4; ++r) v -= col[r][p] * coeff[r];
                    x[j + p] = v;
                }
                for (; p < len; ++p) {
                    double v = x[rows[p]];
                    for (size_t r = 0; r < 4; ++r) v -= col[r][p] * coeff[r];
                    x[rows[p]] = v;
                }
                f.li[end - f.skip[j]] = (uint32_t)i;
                top += 3;
                continue;
            }
            double lij = x[j] / f.lx[f.lp[j]];
            x[j] = 0.0;
            size_t first = f.lp[j] + 1, dense = anc[j] - j - 1;
            if (dense > end - first) dense = end - first;
            for (p = 0; p < dense; ++p) x[j + 1 + p] -= f.lx[first + p] * lij;
            for (p = first + dense; p < end; ++p) x[f.li[p - f.skip[j]]] -= f.lx[p] * lij;
            d -= lij * lij;
            f.li[end - f.skip[j]] = (uint32_t)i;
            f.lx[end] = lij;
            fill[j] = end + 1;
        }
        if (!(d > eps) || !isfinite(d)) {
            rc = GEOMLIB_SPARSE_ERROR_INVALID;
            goto done;
        }
        f.li[fill[i] - f.skip[i]] = (uint32_t)i;
        f.lx[fill[i]++] = sqrt(d);
    }
success:
    *out = f;
    memset(&f, 0, sizeof(f));
    rc = GEOMLIB_SPARSE_SUCCESS;
done:
    free(inv); free(parent); free(anc); free(mark); free(stack); free(fill);
    geomlib_chol_free(&f);
    return rc;
}

int geomlib_chol_factor(const geomlib_spmat *a, geomlib_chol *out, const double *coords)
{
    return chol_factor(a, NULL, out, coords);
}

int geomlib_chol_factor_hermitian(const geomlib_spmat *a, const double *imag, geomlib_chol *out, const double *coords)
{
    if (!imag) return GEOMLIB_SPARSE_ERROR_INVALID;
    return chol_factor(a, imag, out, coords);
}

static void chol_solve_pairs(geomlib_chol *f, const double *b, double *x)
{
    double *w = f->work;
    for (size_t i = 0; i < f->n; ++i) {
        w[2 * i] = b[2 * f->perm[i]];
        w[2 * i + 1] = b[2 * f->perm[i] + 1];
    }
    for (size_t i = 0; i < f->n; ++i) {
        double diag = f->lx[2 * f->lp[i]];
        double r = w[2 * i] / diag, s = w[2 * i + 1] / diag;
        w[2 * i] = r;
        w[2 * i + 1] = s;
        for (size_t p = f->lp[i] + 1; p < f->lp[i + 1]; ++p) {
            size_t k = f->li[p - f->skip[i]];
            double u = f->lx[2 * p], v = f->lx[2 * p + 1];
            w[2 * k] -= u * r - v * s;
            w[2 * k + 1] -= u * s + v * r;
        }
    }
    for (size_t i = f->n; i-- > 0;) {
        double r = w[2 * i], s = w[2 * i + 1];
        for (size_t p = f->lp[i] + 1; p < f->lp[i + 1]; ++p) {
            size_t k = f->li[p - f->skip[i]];
            double u = f->lx[2 * p], v = f->lx[2 * p + 1];
            r -= u * w[2 * k] + v * w[2 * k + 1];
            s -= u * w[2 * k + 1] - v * w[2 * k];
        }
        w[2 * i] = r / f->lx[2 * f->lp[i]];
        w[2 * i + 1] = s / f->lx[2 * f->lp[i]];
    }
    for (size_t i = 0; i < f->n; ++i) {
        x[2 * f->perm[i]] = w[2 * i];
        x[2 * f->perm[i] + 1] = w[2 * i + 1];
    }
}

void geomlib_chol_solve(geomlib_chol *f, const double *b, double *x)
{
    if (f->paired) { chol_solve_pairs(f, b, x); return; }
    size_t n = f->n, i, p;
    double *w = f->work;
    for (i = 0; i < n; ++i) w[i] = b[f->perm[i]];
    for (i = 0; i < n; ++i) {
        double y = w[i] / f->lx[f->lp[i]];
        w[i] = y;
        for (p = f->lp[i] + 1; p < f->lp[i + 1]; ++p) w[f->li[p - f->skip[i]]] -= f->lx[p] * y;
    }
    for (i = n; i-- > 0;) {
        double s = w[i];
        for (p = f->lp[i] + 1; p < f->lp[i + 1]; ++p) s -= f->lx[p] * w[f->li[p - f->skip[i]]];
        w[i] = s / f->lx[f->lp[i]];
    }
    for (i = 0; i < n; ++i) x[f->perm[i]] = w[i];
}

/* Entries of the inverse on the pattern of L, from the last column to the first
 * (Takahashi, Fagan and Chin 1973). */
int geomlib_chol_inverse_diagonal(const geomlib_chol *f, double *d)
{
    if (f->paired) return GEOMLIB_SPARSE_ERROR_INVALID;
    size_t n = f->n, j, p, q, nnz = f->lp[n];
    double *z = (double *)malloc((nnz ? nnz : 1) * sizeof(double));
    size_t *at = (size_t *)malloc((n ? n : 1) * sizeof(size_t)); /* place in the current column */
    if (!z || !at) { free(z); free(at); return GEOMLIB_SPARSE_ERROR_MEMORY; }
    for (j = 0; j < n; ++j) at[j] = SIZE_MAX;
    for (j = n; j-- > 0;) {
        size_t b = f->lp[j], e = f->lp[j + 1];
        double s = 1.0 / f->lx[b];
        for (p = b; p < e; ++p) { at[f->li[p - f->skip[j]]] = p; z[p] = 0.0; }
        for (p = b + 1; p < e; ++p) {
            size_t k = f->li[p - f->skip[j]];
            /* Column k of the inverse holds all pairs of rows of column j from k on. */
            for (q = f->lp[k]; q < f->lp[k + 1]; ++q) {
                size_t i = at[f->li[q - f->skip[k]]];
                if (i == SIZE_MAX) continue;
                z[i] -= f->lx[p] * z[q];
                if (i != p) z[p] -= f->lx[i] * z[q];
            }
        }
        for (p = b + 1; p < e; ++p) z[p] *= s;
        for (p = b + 1; p < e; ++p) z[b] -= f->lx[p] * z[p];
        z[b] = (z[b] + s) * s;
        for (p = b; p < e; ++p) at[f->li[p - f->skip[j]]] = SIZE_MAX;
        d[f->perm[j]] = z[b];
    }
    free(z); free(at);
    return GEOMLIB_SPARSE_SUCCESS;
}

void geomlib_chol_free(geomlib_chol *f)
{
    if (!f) return;
    free(f->perm); free(f->lp); free(f->skip); free(f->li); free(f->lx); free(f->work);
    memset(f, 0, sizeof(*f));
}
