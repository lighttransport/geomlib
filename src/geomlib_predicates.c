/*
 * geomlib - Robust geometric predicates (see geomlib_predicates.h)
 *
 * Expansion arithmetic follows the method published in:
 *   J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast
 *   Robust Geometric Predicates", DCG 18(3), 1997.
 *
 * No target library source was consulted. Only C11 and <math.h>/<float.h>
 * are used; there is no long double and no compiler extension, so this module
 * compiles identically for native and Emscripten (wasm32) targets.
 */

#include "geomlib/geomlib_predicates.h"

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------------- */
/* Expansion arithmetic                                                      */
/* ------------------------------------------------------------------------- */

/*
 * An expansion is a heap array of non-overlapping doubles sorted by increasing
 * magnitude whose exact sum is the represented value (Shewchuk 1997). Products
 * use fma() for the error term, which C11 requires to be correctly rounded, so
 * TWO-PRODUCT is exact for all finite inputs without splitting. Expansions are
 * heap-allocated so no size limit can silently truncate a result.
 */
typedef struct xp {
    double *e;
    int n;
} xp;

static void two_sum(double a, double b, double *s, double *e)
{
    double x = a + b;
    double bv = x - a;
    double av = x - bv;
    *s = x;
    *e = (a - av) + (b - bv);
}

/* h (capacity n+1) = e + b; h may alias e. */
static int xp_grow(const double *e, int n, double b, double *h)
{
    double q = b, hh;
    int i, k = 0;
    for (i = 0; i < n; ++i) {
        two_sum(q, e[i], &q, &hh);
        if (hh != 0.0) h[k++] = hh;
    }
    if (q != 0.0 || k == 0) h[k++] = q;
    return k;
}

static int xp_alloc(xp *x, int cap)
{
    x->e = (double *)malloc((size_t)(cap > 0 ? cap : 1) * sizeof(double));
    x->n = 0;
    return x->e != NULL;
}

/* r = a + b (new allocation). */
static int xp_add(const xp *a, const xp *b, xp *r)
{
    int j, n;
    if (!xp_alloc(r, a->n + b->n + 1)) return 0;
    memcpy(r->e, a->e, (size_t)a->n * sizeof(double));
    n = a->n;
    for (j = 0; j < b->n; ++j) n = xp_grow(r->e, n, b->e[j], r->e);
    if (n == 0) { r->e[0] = 0.0; n = 1; }
    r->n = n;
    return 1;
}

/* h (capacity 2n) = e * b. */
static int xp_scale_raw(const double *e, int n, double b, double *h)
{
    double q, hh;
    int i, k = 0;
    if (n == 0 || b == 0.0) { h[0] = 0.0; return 1; }
    q = e[0] * b;
    hh = fma(e[0], b, -q);
    if (hh != 0.0) h[k++] = hh;
    for (i = 1; i < n; ++i) {
        double p1 = e[i] * b, p0 = fma(e[i], b, -p1), t;
        two_sum(q, p0, &t, &hh);
        if (hh != 0.0) h[k++] = hh;
        two_sum(p1, t, &q, &hh);
        if (hh != 0.0) h[k++] = hh;
    }
    if (q != 0.0 || k == 0) h[k++] = q;
    return k;
}

/* r = a * b (new allocation). */
static int xp_mul(const xp *a, const xp *b, xp *r)
{
    double *t;
    int j;
    if (!xp_alloc(r, 2 * a->n * b->n + 1)) return 0;
    t = (double *)malloc((size_t)(2 * a->n + 1) * sizeof(double));
    if (!t) { free(r->e); r->e = NULL; return 0; }
    r->e[0] = 0.0;
    r->n = 1;
    for (j = 0; j < b->n; ++j) {
        int tn = xp_scale_raw(a->e, a->n, b->e[j], t), i;
        for (i = 0; i < tn; ++i) r->n = xp_grow(r->e, r->n, t[i], r->e);
    }
    free(t);
    return 1;
}

static int xp_sign(const xp *x)
{
    int i;
    for (i = x->n - 1; i >= 0; --i)
        if (x->e[i] != 0.0) return x->e[i] > 0.0 ? 1 : -1;
    return 0;
}

static void xp_free(xp *x)
{
    free(x->e);
    x->e = NULL;
    x->n = 0;
}

/* Exact determinant of an n x n matrix of expansion entries (row-major),
 * by Laplace expansion along the first row. Returns 0 on allocation failure. */
static int xp_det(int n, const xp *m, xp *out)
{
    xp acc;
    xp minor[4 * 4];
    int j;
    if (n == 1) {
        if (!xp_alloc(out, m[0].n)) return 0;
        memcpy(out->e, m[0].e, (size_t)m[0].n * sizeof(double));
        out->n = m[0].n;
        return 1;
    }
    if (!xp_alloc(&acc, 1)) return 0;
    acc.e[0] = 0.0;
    acc.n = 1;
    for (j = 0; j < n; ++j) {
        xp sub, term, sum;
        int idx = 0, i, k;
        if (xp_sign(&m[j]) == 0) continue;
        for (i = 1; i < n; ++i)
            for (k = 0; k < n; ++k)
                if (k != j) minor[idx++] = m[i * n + k];
        if (!xp_det(n - 1, minor, &sub)) { xp_free(&acc); return 0; }
        if (!xp_mul(&sub, &m[j], &term)) { xp_free(&sub); xp_free(&acc); return 0; }
        xp_free(&sub);
        if (j & 1) for (i = 0; i < term.n; ++i) term.e[i] = -term.e[i];
        if (!xp_add(&acc, &term, &sum)) { xp_free(&term); xp_free(&acc); return 0; }
        xp_free(&term);
        xp_free(&acc);
        acc = sum;
    }
    *out = acc;
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Floating-point filter                                                     */
/* ------------------------------------------------------------------------- */

/* Laplace expansion in floating point, with a bound on the sum of absolute
 * values of all permutation products. */
static void det_double(int n, const double *m, double *det, double *abs_sum)
{
    double minor[5 * 5];
    double d = 0.0;
    double a = 0.0;
    int j;

    if (n == 1) {
        *det = m[0];
        *abs_sum = fabs(m[0]);
        return;
    }
    for (j = 0; j < n; ++j) {
        double sd, sa, term;
        int idx = 0;
        int i, k;
        for (i = 1; i < n; ++i)
            for (k = 0; k < n; ++k)
                if (k != j) minor[idx++] = m[i * n + k];
        det_double(n - 1, minor, &sd, &sa);
        term = m[j] * sd;
        d += ((j & 1) ? -term : term);
        a += fabs(m[j]) * sa;
    }
    *det = d;
    *abs_sum = a;
}

/* Sign from the filter, or 2 when the filter cannot decide. `rel` covers the
 * rounding of entries computed before the determinant. */
static int filter_sign(int n, const double *m, double rel)
{
    double det, abs_sum;
    det_double(n, m, &det, &abs_sum);
    if (!isfinite(det) || !isfinite(abs_sum)) return 2;
    if (fabs(det) > (32.0 + rel) * DBL_EPSILON * abs_sum) return det > 0.0 ? 1 : -1;
    return 2;
}

/* Exact sign from expansion entries; falls back to the float sign if memory
 * runs out (documented as the only inexact path). */
static int exact_sign(int n, const xp *m, const double *approx)
{
    xp d;
    int s;
    if (!xp_det(n, m, &d)) {
        double det, abs_sum;
        det_double(n, approx, &det, &abs_sum);
        return det > 0.0 ? 1 : (det < 0.0 ? -1 : 0);
    }
    s = xp_sign(&d);
    xp_free(&d);
    return s;
}

int geomlib_pred_det_sign(int n, const double *m)
{
    double store[25];
    xp e[25];
    int i, s;

    if (n < 1 || n > 5 || m == NULL) return 0;
    s = filter_sign(n, m, 0.0);
    if (s != 2) return s;
    for (i = 0; i < n * n; ++i) {
        store[i] = m[i];
        e[i].e = &store[i];
        e[i].n = 1;
    }
    return exact_sign(n, e, m);
}

/* Exact difference a - b as a two-component expansion. */
static void diff2(double a, double b, double *buf, xp *out)
{
    two_sum(a, -b, &buf[1], &buf[0]);
    out->e = buf;
    out->n = 2;
}

/* ------------------------------------------------------------------------- */
/* Public predicates                                                         */
/* ------------------------------------------------------------------------- */

int geomlib_pred_orient2d(double ax, double ay,
                          double bx, double by,
                          double cx, double cy)
{
    /* Rows (x, y, 1) of the input points: every entry is exact. */
    double m[9] = {
        ax, ay, 1.0,
        bx, by, 1.0,
        cx, cy, 1.0
    };
    return geomlib_pred_det_sign(3, m);
}

int geomlib_pred_orient2df(float ax, float ay,
                           float bx, float by,
                           float cx, float cy)
{
    return geomlib_pred_orient2d((double)ax, (double)ay,
                                 (double)bx, (double)by,
                                 (double)cx, (double)cy);
}

int geomlib_pred_orient3d(double ax, double ay, double az,
                          double bx, double by, double bz,
                          double cx, double cy, double cz,
                          double dx, double dy, double dz)
{
    const double p[3][3] = {{bx, by, bz}, {cx, cy, cz}, {dx, dy, dz}};
    const double a[3] = {ax, ay, az};
    double m[9], buf[9][2];
    xp e[9];
    int i, k, s;
    for (i = 0; i < 3; ++i)
        for (k = 0; k < 3; ++k) m[3 * i + k] = p[i][k] - a[k];
    /* Each entry carries one rounding: widen the filter bound accordingly. */
    s = filter_sign(3, m, 8.0);
    if (s != 2) return s;
    for (i = 0; i < 3; ++i)
        for (k = 0; k < 3; ++k) diff2(p[i][k], a[k], buf[3 * i + k], &e[3 * i + k]);
    return exact_sign(3, e, m);
}

/* Lifted row (differences and their squared length) relative to q. */
static int lift_row(int dim, const double *pt, const double *q, double *buf, xp *row,
                    xp *lift)
{
    xp acc, sq, t;
    int k;
    acc.e = NULL;
    for (k = 0; k < dim; ++k) diff2(pt[k], q[k], buf + 2 * k, &row[k]);
    if (!xp_alloc(&acc, 1)) return 0;
    acc.e[0] = 0.0;
    acc.n = 1;
    for (k = 0; k < dim; ++k) {
        if (!xp_mul(&row[k], &row[k], &sq)) { xp_free(&acc); return 0; }
        if (!xp_add(&acc, &sq, &t)) { xp_free(&sq); xp_free(&acc); return 0; }
        xp_free(&sq);
        xp_free(&acc);
        acc = t;
    }
    *lift = acc;
    return 1;
}

/* Shared in-circle / in-sphere: sign of det[(p_i - q, |p_i - q|^2)]. */
static int lifted_sign(int dim, const double *pts, const double *q)
{
    int n = dim + 1, i, k, s, ok = 1;
    double m[16], buf[4][6];
    xp e[16], lifts[4];
    for (i = 0; i < n; ++i) {
        double l = 0.0;
        for (k = 0; k < dim; ++k) {
            double d = pts[i * dim + k] - q[k];
            m[i * n + k] = d;
            l += d * d;
        }
        m[i * n + dim] = l;
    }
    s = filter_sign(n, m, 16.0);
    if (s != 2) return s;
    for (i = 0; i < n; ++i) lifts[i].e = NULL;
    for (i = 0; i < n && ok; ++i) {
        ok = lift_row(dim, pts + i * dim, q, buf[i], &e[i * n], &lifts[i]);
        if (ok) e[i * n + dim] = lifts[i];
    }
    s = ok ? exact_sign(n, e, m) : filter_sign(n, m, 0.0);
    if (s == 2) {
        double det, abs_sum;
        det_double(n, m, &det, &abs_sum);
        s = det > 0.0 ? 1 : (det < 0.0 ? -1 : 0);
    }
    for (i = 0; i < n; ++i) xp_free(&lifts[i]);
    return s;
}

int geomlib_pred_incircle(double ax, double ay,
                          double bx, double by,
                          double cx, double cy,
                          double dx, double dy)
{
    const double pts[6] = {ax, ay, bx, by, cx, cy};
    const double q[2] = {dx, dy};
    /* det[(p_i - d, |p_i - d|^2)] > 0 iff d is inside for CCW a, b, c. */
    return lifted_sign(2, pts, q);
}

int geomlib_pred_insphere(double ax, double ay, double az,
                          double bx, double by, double bz,
                          double cx, double cy, double cz,
                          double dx, double dy, double dz,
                          double ex, double ey, double ez)
{
    const double pts[12] = {ax, ay, az, bx, by, bz, cx, cy, cz, dx, dy, dz};
    const double q[3] = {ex, ey, ez};
    /* For det[b-a, c-a, d-a] > 0 the lifted 4x4 determinant is negative when
     * e is inside; negate for the "inside is positive" convention. */
    return -lifted_sign(3, pts, q);
}
