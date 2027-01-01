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
#if defined(__GLIBC__)
#include <malloc.h>
#endif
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

static int chol_has_far_neighbor(const geomlib_spmat *a, const uint32_t *label, uint32_t lab,
                                 const uint32_t *level, uint32_t v, uint32_t cut)
{
    for (size_t k = a->rowptr[v]; k < a->rowptr[v + 1]; ++k) {
        uint32_t w = a->colidx[k];
        if (label[w] == lab && level[w] > cut) return 1;
    }
    return 0;
}

/* Shorten a breadth-first separator by moving vertices to either side.
 * To preserve separation, move all their opposite-side neighbors into
 * the separator. Allow at most one such neighbor, shared with another
 * separator vertex, so the separator never grows. */
static void chol_refine_cut(const geomlib_spmat *a, const uint32_t *label, uint32_t lab,
                             uint32_t *level, const uint32_t *queue, size_t m, uint32_t cut)
{
    /* Start with the same near-side cleanup as an ordinary cut. */
    for (size_t i = 0; i < m; ++i) {
        uint32_t v = queue[i];
        if (level[v] == cut && !chol_has_far_neighbor(a, label, lab, level, v, cut)) --level[v];
    }
    for (int pass = 0; pass < 4; ++pass) {
        int changed = 0, to_far = pass & 1;
        for (size_t i = 0; i < m; ++i) {
            uint32_t v = queue[i], only = CHOL_NONE;
            if (level[v] != cut) continue;
            size_t k;
            for (k = a->rowptr[v]; k < a->rowptr[v + 1]; ++k) {
                uint32_t w = a->colidx[k];
                if (label[w] != lab || (to_far ? level[w] >= cut : level[w] <= cut)) continue;
                if (only != CHOL_NONE) break;
                only = w;
            }
            if (k != a->rowptr[v + 1]) continue;
            if (only != CHOL_NONE) {
                for (k = a->rowptr[only]; k < a->rowptr[only + 1]; ++k) {
                    uint32_t w = a->colidx[k];
                    if (w != v && label[w] == lab && level[w] == cut) break;
                }
                if (k == a->rowptr[only + 1]) continue;
                level[only] = cut;
            }
            level[v] = to_far ? cut + 1 : cut - 1;
            changed = 1;
        }
        if (!changed) break;
    }
}

/* Nested dissection. perm[lo, hi) holds the vertices of a pending block; its
 * separator moves to the end of the range and the two halves are pushed. */
static int chol_order(const geomlib_spmat *a, uint32_t *perm, uint32_t *twin, size_t leaf, int refine)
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
        if (refine && m > 16)
            chol_refine_cut(a, label, lab, level, queue, m, (uint32_t)cut);
        /* Separator vertices without a neighbor on the far side join the near
         * side. Order: near, far, separator. */
        na = nb = ns = 0;
        for (i = 0; i < m; ++i) {
            uint32_t v = queue[i];
            if (level[v] < cut) perm[lo + na++] = v;
        }
        for (i = 0; i < m; ++i) {
            uint32_t v = queue[i];
            if (level[v] != cut) continue;
            if (chol_has_far_neighbor(a, label, lab, level, v, (uint32_t)cut))
                perm[hi - 1 - ns++] = v;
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
        if (na == m || nb == m) continue;
        if (na > 0) { stack[2 * sp] = lo; stack[2 * sp + 1] = lo + na; ++sp; }
        if (nb > 0) { stack[2 * sp] = lo + na; stack[2 * sp + 1] = lo + na + nb; ++sp; }
    }
    rc = GEOMLIB_SPARSE_SUCCESS;
done:
    free(label); free(level); free(queue); free(lcount); free(stack);
    return rc;
}

/* Add the path from a lower-triangle entry to the first marked
 * ancestor. Keep the same traversal order for CSR and streamed rows. */
static size_t chol_reach(uint32_t j, uint32_t i, const uint32_t *parent,
                         uint32_t *mark, uint32_t *stack, size_t top)
{
    size_t len = 0;
    while (mark[j] != i) {
        stack[len++] = j;
        mark[j] = i;
        j = parent[j];
    }
    while (len > 0) stack[--top] = stack[--len];
    return top;
}

/* Pattern of row `i` of L, in topological order, written to stack[top, n). */
static size_t chol_row_pattern(const geomlib_spmat *a, const uint32_t *perm,
                               const uint32_t *inv, const uint32_t *parent,
                               uint32_t *mark, uint32_t *stack, size_t i)
{
    size_t top = a->nrows;
    uint32_t old = perm[i];
    mark[i] = (uint32_t)i;
    for (size_t k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
        uint32_t j = inv[a->colidx[k]];
        if (j < i) top = chol_reach(j, (uint32_t)i, parent, mark, stack, top);
    }
    return top;
}

typedef struct {
    geomlib_spmat *a;
    double **imag;
    int refine;
} chol_owned;

typedef struct {
    double re, im;
    uint32_t col;
} chol_entry;

/* Pack just the lower triangle in reverse elimination order. Each row
 * ends at its diagonal when read backwards. Thus a shrinking allocation
 * releases already consumed input as the factor grows. Keep the original
 * order within each row so the floating-point operations are unchanged. */
static chol_entry *chol_pack_rows(const geomlib_spmat *a, const double *imag,
                                  const uint32_t *perm, const uint32_t *inv, size_t count)
{
    if (count > SIZE_MAX / sizeof(chol_entry)) return NULL;
    chol_entry *rows = malloc(count * sizeof(*rows));
    if (!rows) return NULL;
    size_t at = 0;
    for (size_t i = a->nrows; i-- > 0;) {
        uint32_t old = perm[i];
        size_t diag = at++;
        rows[diag] = (chol_entry){0.0, 0.0, (uint32_t)i};
        for (size_t k = a->rowptr[old + 1]; k-- > a->rowptr[old];) {
            uint32_t j = inv[a->colidx[k]];
            if (j < i) rows[at++] = (chol_entry){a->values[k], imag[k], j};
            else if (j == i) rows[diag].re = a->values[k];
        }
    }
    return rows;
}

/* In a lattice system only edges across rotated seams can have an
 * imaginary coefficient. Mark each affected lower column and propagate
 * to its ancestors: all rows reached by eliminating that column belong
 * to this path. Unmarked columns can store one double per entry. */
static size_t *chol_imaginary_omissions(const geomlib_spmat *a, const double *imag, const geomlib_chol *f,
                                         const uint32_t *inv, const uint32_t *parent, uint32_t *active)
{
    size_t n = f->n, saved = 0;
    memset(active, 0, n * sizeof(*active));
    for (size_t i = 0; i < n; ++i) {
        uint32_t old = f->perm[i];
        for (size_t k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
            uint32_t j = inv[a->colidx[k]];
            if (j < i && imag[k] != 0.0) active[j] = 1;
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (!active[i]) saved += f->lp[i + 1] - f->lp[i];
        else if (parent[i] != CHOL_NONE) active[parent[i]] = 1;
    }
    if (saved <= n + 1) return NULL;
    size_t *omit = malloc((n + 1) * sizeof(*omit));
    if (!omit) return NULL;
    omit[0] = 0;
    for (size_t i = 0; i < n; ++i)
        omit[i + 1] = omit[i] + (active[i] ? 0 : f->lp[i + 1] - f->lp[i]);
    return omit;
}

static int chol_real_column(const geomlib_chol *f, size_t i)
{
    return f->omit && f->omit[i + 1] != f->omit[i];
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

/* Only the lower triangle participates in the numeric factorization. */
static int chol_hermitian_numeric(const geomlib_spmat *a, const double *imag, geomlib_chol *f,
                                  const uint32_t *inv, const uint32_t *parent, uint32_t *mark,
                                  uint32_t *stack, size_t *fill, double eps, const uint32_t *block_end,
                                  chol_entry *rows, size_t remaining)
{
    double *x = f->work;
    size_t n = f->n, capacity = remaining;
    int rc = GEOMLIB_SPARSE_SUCCESS;
    for (size_t i = 0; i < n; ++i) {
        size_t top = n;
        double d = 0.0;
        if (rows) {
            mark[i] = (uint32_t)i;
            for (;;) {
                const chol_entry e = rows[--remaining];
                if (e.col == i) { d = e.re; break; }
                top = chol_reach(e.col, (uint32_t)i, parent, mark, stack, top);
                x[2 * (size_t)e.col] = e.re;
                x[2 * (size_t)e.col + 1] = e.im;
            }
            /* Bound copying even on allocators that move a shrinking block. */
            if (remaining <= capacity / 2 && remaining >= 4096) {
                chol_entry *smaller = realloc(rows, remaining * sizeof(*rows));
                if (smaller) rows = smaller;
                capacity = remaining;
            }
        } else {
            uint32_t old = f->perm[i];
            top = chol_row_pattern(a, f->perm, inv, parent, mark, stack, i);
            for (size_t k = a->rowptr[old]; k < a->rowptr[old + 1]; ++k) {
                uint32_t j = inv[a->colidx[k]];
                if (j < i) {
                    x[2 * j] = a->values[k];
                    x[2 * j + 1] = imag[k];
                } else if (j == i)
                    d = a->values[k];
            }
        }
        for (; top < n; ++top) {
            size_t j = stack[top], b = f->lp[j], end = fill[j];
            size_t omit = f->omit ? f->omit[j] : 0;
            if (chol_real_column(f, j)) {
                double *col = f->lx + (2 * b - omit);
                double r = x[2 * j] / col[0];
                x[2 * j] = 0.0;
                for (size_t p = b + 1; p < end; ++p) {
                    size_t k = f->li[p - f->skip[j]];
                    x[2 * k] -= r * col[p - b];
                }
                d -= r * r;
                f->li[end - f->skip[j]] = (uint32_t)i;
                col[end - b] = r;
                ++fill[j];
                continue;
            }
            /* Columns sharing a tail form a chain of consecutive parents.
             * Once complex they stay complex, so one omission count covers
             * all four columns in the block update. */
            if (block_end[j] - j >= 4 && n - top >= 4 && stack[top + 1] == j + 1 && stack[top + 2] == j + 2 &&
                stack[top + 3] == j + 3) {
                double re[4], im[4];
                const double *col[4];
                size_t len = end - b, dense = block_end[j] - j;
                const uint32_t *rows = f->li + (b - f->skip[j]);
                if (dense > len) dense = len;
                for (size_t t = 0; t < 4; ++t) {
                    size_t h = j + t, first = f->lp[h];
                    double r = x[2 * h] / f->lx[2 * first - omit], s = x[2 * h + 1] / f->lx[2 * first - omit];
                    x[2 * h] = x[2 * h + 1] = 0.0;
                    col[t] = f->lx + (2 * (first - t) - omit);
                    for (size_t p = t + 1; p < 4; ++p) {
                        double u = col[t][2 * p], v = col[t][2 * p + 1];
                        x[2 * (j + p)] -= r * u + s * v;
                        x[2 * (j + p) + 1] -= s * u - r * v;
                    }
                    d -= r * r + s * s;
                    re[t] = f->lx[2 * fill[h] - omit] = r;
                    im[t] = f->lx[2 * fill[h] - omit + 1] = s;
                    ++fill[h];
                }
                for (size_t p = 4; p < dense; ++p) chol_complex_update(x + 2 * (j + p), col, p, re, im);
                for (size_t p = dense; p < len; ++p) chol_complex_update(x + 2 * rows[p], col, p, re, im);
                f->li[end - f->skip[j]] = (uint32_t)i;
                top += 3;
                continue;
            }
            double r = x[2 * j] / f->lx[2 * b - omit], s = x[2 * j + 1] / f->lx[2 * b - omit];
            x[2 * j] = x[2 * j + 1] = 0.0;
            /* x[k] -= L(i,j) * conjugate(L(k,j)). */
            for (size_t p = b + 1; p < end; ++p) {
                size_t k = f->li[p - f->skip[j]];
                double u = f->lx[2 * p - omit], v = f->lx[2 * p - omit + 1];
                x[2 * k] -= r * u + s * v;
                x[2 * k + 1] -= s * u - r * v;
            }
            d -= r * r + s * s;
            f->li[end - f->skip[j]] = (uint32_t)i;
            f->lx[2 * end - omit] = r;
            f->lx[2 * end - omit + 1] = s;
            ++fill[j];
        }
        if (!(d > eps) || !isfinite(d)) {
            rc = GEOMLIB_SPARSE_ERROR_INVALID;
            break;
        }
        f->li[fill[i] - f->skip[i]] = (uint32_t)i;
        size_t diag = 2 * fill[i] - (f->omit ? f->omit[i] : 0);
        f->lx[diag] = sqrt(d);
        if (!chol_real_column(f, i)) f->lx[diag + 1] = 0.0;
        ++fill[i];
    }
    free(rows);
    return rc;
}

static int chol_real_numeric(const geomlib_spmat *a, geomlib_chol f, const uint32_t *inv,
                             const uint32_t *parent, const uint32_t *anc, uint32_t *mark,
                             uint32_t *stack, size_t *fill, double eps)
{
    size_t n = f.n, i, k;
    double *x;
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
            return GEOMLIB_SPARSE_ERROR_INVALID;
        }
        f.li[fill[i] - f.skip[i]] = (uint32_t)i;
        f.lx[fill[i]++] = sqrt(d);
    }
    return GEOMLIB_SPARSE_SUCCESS;
}

/* Only values change between SLIM iterations. Recover the elimination tree
 * from L: the first entry below each diagonal gives its parent. */
int geomlib_chol_refactor(const geomlib_spmat *a, geomlib_chol *f)
{
    size_t n = f->n;
    if (!n || f->paired || a->nrows != n || a->ncols != n) return GEOMLIB_SPARSE_ERROR_INVALID;
    if (n > SIZE_MAX / (5 * sizeof(uint32_t))) return GEOMLIB_SPARSE_ERROR_MEMORY;
    uint32_t *inv = malloc(5 * n * sizeof(uint32_t));
    size_t *fill = malloc(n * sizeof(size_t));
    if (!inv || !fill) {
        free(inv);
        free(fill);
        return GEOMLIB_SPARSE_ERROR_MEMORY;
    }
    uint32_t *parent = inv + n, *anc = parent + n, *mark = anc + n, *stack = mark + n;
    double maxd = 0.0;
    for (size_t i = 0; i < n; ++i) {
        inv[f->perm[i]] = (uint32_t)i;
        fill[i] = f->lp[i];
        parent[i] = f->lp[i + 1] > fill[i] + 1 ? f->li[fill[i] + 1 - f->skip[i]] : CHOL_NONE;
        mark[i] = CHOL_NONE;
        for (size_t k = a->rowptr[i]; k < a->rowptr[i + 1]; ++k)
            if (a->colidx[k] == i && a->values[k] > maxd) maxd = a->values[k];
    }
    anc[n - 1] = (uint32_t)n;
    for (size_t i = n - 1; i > 0; --i)
        anc[i - 1] = f->skip[i] == f->skip[i - 1] ? (uint32_t)i : anc[i];
    memset(f->work, 0, n * sizeof(double));
    int rc = chol_real_numeric(a, *f, inv, parent, anc, mark, stack, fill, 1e-14 * maxd);
    free(inv);
    free(fill);
    return rc;
}

static int chol_factor(const geomlib_spmat *a, const double *imag, geomlib_chol *out, const chol_owned *owned)
{
    size_t n, i, k, lower = 0;
    uint32_t *inv = NULL, *parent = NULL, *anc = NULL, *mark = NULL, *stack = NULL;
    size_t *fill = NULL;
    double maxd = 0.0, eps;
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
    int large = imag && n >= GEOMLIB_CHOL_LARGE_COMPLEX;
    rc = chol_order(a, f.perm, inv, large ? 8 : CHOL_LEAF, large && owned && owned->refine);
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
            if (j < i) ++lower;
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
    if (imag && owned) f.omit = chol_imaginary_omissions(a, imag, &f, inv, parent, stack);
    size_t values = f.lp[n] * (imag ? 2 : 1) - (f.omit ? f.omit[n] : 0);
    f.lx = (double *)malloc(values * sizeof(double));
    if (!f.li || !f.lx) goto done;

    for (i = 0; i < n; ++i)
        for (k = a->rowptr[i]; k < a->rowptr[i + 1]; ++k)
            if (a->colidx[k] == i && a->values[k] > maxd) maxd = a->values[k];
    eps = 1e-14 * maxd;

    if (imag) {
        chol_entry *rows = NULL;
        if (owned && lower <= SIZE_MAX - n)
            rows = chol_pack_rows(a, imag, f.perm, inv, n + lower);
        if (rows) {
            geomlib_spmat_free(owned->a);
            free(*owned->imag);
            *owned->imag = NULL;
            imag = NULL;
            free(inv);
            inv = NULL;
#if defined(__GLIBC__)
            if (n >= GEOMLIB_CHOL_LARGE_COMPLEX) malloc_trim(0);
#endif
        }
        rc = chol_hermitian_numeric(a, imag, &f, inv, parent, mark, stack, fill, eps, anc, rows, n + lower);
        if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
        goto success;
    }
    rc = chol_real_numeric(a, f, inv, parent, anc, mark, stack, fill, eps);
    if (rc != GEOMLIB_SPARSE_SUCCESS) goto done;
success:
    *out = f;
    memset(&f, 0, sizeof(f));
    rc = GEOMLIB_SPARSE_SUCCESS;
done:
    free(inv); free(parent); free(anc); free(mark); free(stack); free(fill);
    geomlib_chol_free(&f);
    return rc;
}

int geomlib_chol_factor(const geomlib_spmat *a, geomlib_chol *out)
{
    return chol_factor(a, NULL, out, NULL);
}

int geomlib_chol_factor_hermitian(const geomlib_spmat *a, const double *imag, geomlib_chol *out)
{
    if (!imag) return GEOMLIB_SPARSE_ERROR_INVALID;
    return chol_factor(a, imag, out, NULL);
}

int geomlib_chol_factor_hermitian_take(geomlib_spmat *a, double **imag, int refine_order, geomlib_chol *out)
{
    if (!a || !imag) return GEOMLIB_SPARSE_ERROR_INVALID;
    chol_owned input = {a, imag, refine_order};
    int rc = *imag ? chol_factor(a, *imag, out, &input) : GEOMLIB_SPARSE_ERROR_INVALID;
    geomlib_spmat_free(a);
    free(*imag);
    *imag = NULL;
    return rc;
}

static void chol_solve_pairs(geomlib_chol *f, const double *b, double *x)
{
    double *w = f->work;
    for (size_t i = 0; i < f->n; ++i) {
        w[2 * i] = b[2 * f->perm[i]];
        w[2 * i + 1] = b[2 * f->perm[i] + 1];
    }
    for (size_t i = 0; i < f->n; ++i) {
        size_t b0 = f->lp[i], step = chol_real_column(f, i) ? 1 : 2;
        const double *col = f->lx + (2 * b0 - (f->omit ? f->omit[i] : 0));
        double r = w[2 * i] / col[0], s = w[2 * i + 1] / col[0];
        w[2 * i] = r;
        w[2 * i + 1] = s;
        for (size_t p = b0 + 1; p < f->lp[i + 1]; ++p) {
            size_t k = f->li[p - f->skip[i]], at = (p - b0) * step;
            double u = col[at], v = step == 1 ? 0.0 : col[at + 1];
            w[2 * k] -= u * r - v * s;
            w[2 * k + 1] -= u * s + v * r;
        }
    }
    for (size_t i = f->n; i-- > 0;) {
        size_t b0 = f->lp[i], step = chol_real_column(f, i) ? 1 : 2;
        const double *col = f->lx + (2 * b0 - (f->omit ? f->omit[i] : 0));
        double r = w[2 * i], s = w[2 * i + 1];
        for (size_t p = b0 + 1; p < f->lp[i + 1]; ++p) {
            size_t k = f->li[p - f->skip[i]], at = (p - b0) * step;
            double u = col[at], v = step == 1 ? 0.0 : col[at + 1];
            r -= u * w[2 * k] + v * w[2 * k + 1];
            s -= u * w[2 * k + 1] - v * w[2 * k];
        }
        w[2 * i] = r / col[0];
        w[2 * i + 1] = s / col[0];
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
    free(f->perm); free(f->lp); free(f->skip); free(f->li);
    free(f->omit); free(f->lx); free(f->work);
    memset(f, 0, sizeof(*f));
}
