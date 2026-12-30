/* Aggregation multigrid for scalar and connection Laplacians. */
#include "geomlib_mg.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct geomlib_mg {
    geomlib_spmat a;
    double *im, *inv, *phase, *rhs, *x, *work;
    uint32_t *group;
    geomlib_mg *next;
    geomlib_chol coarse;
};

int geomlib_mg_enabled(void) {
    const char *mode = getenv("FQ_SOLVER");
    return mode && !strcmp(mode, "mg");
}

void geomlib_mg_free(geomlib_mg *m) {
    if (!m)
        return;
    geomlib_mg_free(m->next);
    geomlib_chol_free(&m->coarse);
    geomlib_spmat_free(&m->a);
    free(m->im);
    free(m->inv);
    free(m->phase);
    free(m->rhs);
    free(m->x);
    free(m->work);
    free(m->group);
    free(m);
}

/* Greedy stars. Transport each child to the seed's frame. */
static int build(geomlib_mg *m, int depth) {
    geomlib_spmat *a = &m->a;
    size_t n = a->nrows, d = m->im ? 2 : 1, ng = 0;
    if (n <= 1024)
        return (m->im ? geomlib_chol_factor_hermitian(a, m->im, &m->coarse, NULL)
                      : geomlib_chol_factor(a, &m->coarse, NULL)) == GEOMLIB_SPARSE_SUCCESS;
    if (depth >= 20)
        return 0;
    m->inv = malloc(n * sizeof(double));
    m->group = malloc(n * sizeof(uint32_t));
    m->phase = calloc(n, 2 * sizeof(double));
    if (!m->inv || !m->group || !m->phase)
        return 0;
    memset(m->group, 255, n * sizeof(uint32_t));
    for (size_t i = 0; i < n; i++) {
        double diag = 0;
        for (size_t p = a->rowptr[i]; p < a->rowptr[i + 1]; p++)
            if (a->colidx[p] == i)
                diag = a->values[p];
        if (!(diag > 0) || !isfinite(diag))
            return 0;
        m->inv[i] = 1 / diag;
    }
    for (size_t i = 0; i < n; i++) {
        if (m->group[i] != UINT32_MAX)
            continue;
        m->group[i] = (uint32_t)ng;
        m->phase[2 * i] = 1;
        size_t count = 1;
        for (size_t p = a->rowptr[i]; p < a->rowptr[i + 1] && count < 8; p++) {
            size_t j = a->colidx[p];
            if (m->group[j] != UINT32_MAX)
                continue;
            double r = a->values[p], s = m->im ? m->im[p] : 0, h = hypot(r, s);
            if (h * sqrt(m->inv[i] * m->inv[j]) < 0.03 || (!m->im && r >= 0))
                continue;
            m->group[j] = (uint32_t)ng;
            m->phase[2 * j] = -r / h;
            m->phase[2 * j + 1] = s / h;
            count++;
        }
        ng++;
    }
    if (ng > n - n / 8)
        return 0;
    geomlib_mg *c = m->next = calloc(1, sizeof(*c));
    if (!c)
        return 0;
    c->rhs = malloc(ng * d * sizeof(double));
    c->x = malloc(ng * d * sizeof(double));
    uint32_t *head = malloc(ng * sizeof(uint32_t)), *link = malloc(n * sizeof(uint32_t));
    size_t *slot = calloc(ng, sizeof(size_t));
    if (!head || !link || !slot || !c->rhs || !c->x) {
        free(head);
        free(link);
        free(slot);
        return 0;
    }
    memset(head, 255, ng * sizeof(uint32_t));
    for (size_t i = n; i-- > 0;) {
        size_t g = m->group[i];
        link[i] = head[g];
        head[g] = (uint32_t)i;
    }
    /* Count first so the coarse matrix never reserves fine-level capacity. */
    size_t nz = 0;
    for (int pass = 0; pass < 2; pass++) {
        memset(slot, 0, ng * sizeof(size_t));
        nz = 0;
        for (size_t g = 0; g < ng; g++) {
            size_t start = nz;
            for (size_t i = head[g]; i != UINT32_MAX; i = link[i]) {
                double u = m->phase[2 * i], v = m->phase[2 * i + 1];
                for (size_t p = a->rowptr[i]; p < a->rowptr[i + 1]; p++) {
                    size_t j = a->colidx[p], k = m->group[j];
                    if (slot[k] <= start) {
                        if (pass) {
                            c->a.colidx[nz] = (uint32_t)k;
                            c->a.values[nz] = 0;
                        }
                        slot[k] = ++nz;
                    }
                    if (!pass)
                        continue;
                    /* P* A P */
                    size_t q = slot[k] - 1;
                    double r = a->values[p], s = m->im ? m->im[p] : 0, x = r * u + s * v, y = s * u - r * v;
                    c->a.values[q] += x * m->phase[2 * j] - y * m->phase[2 * j + 1];
                    if (c->im && k != g)
                        c->im[q] += x * m->phase[2 * j + 1] + y * m->phase[2 * j];
                }
            }
            if (pass)
                c->a.rowptr[g + 1] = nz;
        }
        if (!pass) {
            c->a = geomlib_spmat_create(ng, ng, nz);
            if (m->im)
                c->im = calloc(nz, sizeof(double));
            if (!c->a.rowptr || (m->im && !c->im)) {
                free(head);
                free(link);
                free(slot);
                return 0;
            }
            c->a.rowptr[0] = 0;
        }
    }
    free(head);
    free(link);
    free(slot);
    return build(c, depth + 1);
}

geomlib_mg *geomlib_mg_take(geomlib_spmat *a, double **imag) {
    if (!a || !a->nrows || a->nrows != a->ncols || a->nrows >= UINT32_MAX ||
        a->nrows > SIZE_MAX / (10 * sizeof(double)))
        return NULL;
    geomlib_mg *m = calloc(1, sizeof(*m));
    if (!m)
        return NULL;
    m->a = *a;
    m->im = imag ? *imag : NULL;
    m->work = calloc(a->nrows, (m->im ? 10 : 5) * sizeof(double));
    if (!m->work || !build(m, 0)) {
        memset(&m->a, 0, sizeof(m->a));
        m->im = NULL;
        geomlib_mg_free(m);
        return NULL;
    }
    memset(a, 0, sizeof(*a));
    if (imag)
        *imag = NULL;
    return m;
}

static void row(const geomlib_mg *m, size_t i, const double *x, double *r, double *s) {
    const geomlib_spmat *a = &m->a;
    *r = *s = 0;
    if (!m->im) {
        for (size_t p = a->rowptr[i]; p < a->rowptr[i + 1]; p++)
            *r += a->values[p] * x[a->colidx[p]];
    } else
        for (size_t p = a->rowptr[i]; p < a->rowptr[i + 1]; p++) {
            size_t j = 2 * (size_t)a->colidx[p];
            *r += a->values[p] * x[j] - m->im[p] * x[j + 1];
            *s += a->values[p] * x[j + 1] + m->im[p] * x[j];
        }
}

static void product(const geomlib_mg *m, const double *x, double *y) {
    size_t d = m->im ? 2 : 1;
    for (size_t i = 0; i < m->a.nrows; i++) {
        double r, s;
        row(m, i, x, &r, &s);
        y[d * i] = r;
        if (d == 2)
            y[d * i + 1] = s;
    }
}

/* Forward and reverse Gauss-Seidel make the V-cycle symmetric. */
static void cycle(geomlib_mg *m, const double *b, double *x) {
    geomlib_mg *c = m->next;
    if (!c) {
        geomlib_chol_solve(&m->coarse, b, x);
        return;
    }
    size_t n = m->a.nrows, d = m->im ? 2 : 1;
    memset(x, 0, n * d * sizeof(double));
    memset(c->rhs, 0, c->a.nrows * d * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        double r, s;
        row(m, i, x, &r, &s);
        x[d * i] = (b[d * i] - r) * m->inv[i];
        if (d == 2)
            x[d * i + 1] = (b[d * i + 1] - s) * m->inv[i];
    }
    for (size_t i = 0; i < n; i++) {
        double r, s;
        row(m, i, x, &r, &s);
        size_t g = m->group[i];
        r = b[d * i] - r;
        if (d == 1)
            c->rhs[g] += r;
        else {
            s = b[2 * i + 1] - s;
            double u = m->phase[2 * i], v = m->phase[2 * i + 1];
            c->rhs[2 * g] += u * r + v * s;
            c->rhs[2 * g + 1] += u * s - v * r;
        }
    }
    cycle(c, c->rhs, c->x);
    for (size_t i = 0; i < n; i++) {
        size_t g = m->group[i];
        if (d == 1)
            x[i] += c->x[g];
        else {
            double u = m->phase[2 * i], v = m->phase[2 * i + 1];
            x[2 * i] += u * c->x[2 * g] - v * c->x[2 * g + 1];
            x[2 * i + 1] += v * c->x[2 * g] + u * c->x[2 * g + 1];
        }
    }
    for (size_t i = n; i-- > 0;) {
        double r, s;
        row(m, i, x, &r, &s);
        x[d * i] += (b[d * i] - r) * m->inv[i];
        if (d == 2)
            x[d * i + 1] += (b[d * i + 1] - s) * m->inv[i];
    }
}

static double dot(size_t n, const double *a, const double *b) {
    double v = 0;
    for (size_t i = 0; i < n; i++)
        v += a[i] * b[i];
    return v;
}

int geomlib_mg_solve(geomlib_mg *m, const double *b, double *x, double tol, int limit) {
    size_t n = m->a.nrows * (m->im ? 2 : 1);
    double *r = m->work, *p = r + n, *z = p + n, *ap = z + n, *rhs = ap + n;
    memcpy(rhs, b, n * sizeof(double));
    if (b == x)
        memset(x, 0, n * sizeof(double));
    double norm = dot(n, rhs, rhs), prev = 0, goal = tol * tol * norm;
    if (!isfinite(norm))
        return GEOMLIB_SPARSE_ERROR_INVALID;
    if (norm == 0) {
        memset(x, 0, n * sizeof(double));
        return GEOMLIB_SPARSE_SUCCESS;
    }
    for (int it = 0; it <= limit; it++) {
        if (it % 8 == 0 || it == limit || dot(n, r, r) <= goal) {
            product(m, x, ap);
            for (size_t i = 0; i < n; i++)
                r[i] = rhs[i] - ap[i];
            double err = dot(n, r, r);
            if (getenv("FQ_PROFILE") && (err <= goal || it == limit))
                fprintf(stderr, "mg n=%zu iterations=%d residual=%g\n", n, it, sqrt(err / norm));
            if (err <= goal)
                return GEOMLIB_SPARSE_SUCCESS;
        }
        if (it == limit)
            break;
        cycle(m, r, z);
        double rho = dot(n, r, z);
        if (!(rho > 0) || !isfinite(rho))
            break;
        for (size_t i = 0; i < n; i++)
            p[i] = it ? z[i] + rho / prev * p[i] : z[i];
        product(m, p, ap);
        double den = dot(n, p, ap);
        if (!(den > 0) || !isfinite(den))
            break;
        double alpha = rho / den;
        for (size_t i = 0; i < n; i++) {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        prev = rho;
    }
    return GEOMLIB_SPARSE_ERROR_INVALID;
}

/* Release the hierarchy before allocating a direct factor. Restore the
 * last right-hand side even if the failed solve was in place. */
int geomlib_mg_recover(geomlib_mg **solver, geomlib_chol *factor, double *x)
{
    geomlib_mg *m = *solver;
    geomlib_spmat a = m->a;
    double *im = m->im;
    size_t n = a.nrows * (im ? 2 : 1);
    memcpy(x, m->work + 4 * n, n * sizeof(double));
    memset(&m->a, 0, sizeof(m->a));
    m->im = NULL;
    geomlib_mg_free(m);
    *solver = NULL;
    if (getenv("FQ_PROFILE")) fprintf(stderr, "mg direct recovery n=%zu\n", n);
    int rc = im ? geomlib_chol_factor_hermitian(&a, im, factor, NULL) : geomlib_chol_factor(&a, factor, NULL);
    geomlib_spmat_free(&a);
    free(im);
    if (rc == GEOMLIB_SPARSE_SUCCESS) geomlib_chol_solve(factor, x, x);
    return rc;
}
