/* Internal sparse Cholesky: accuracy, reuse, ordering edge cases, rejection. */
extern "C" {
#include "../src/geomlib_sparse_chol.h"
#include "../src/geomlib_mg.h"
}
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", name);
    if (!ok) ++failures;
}

struct Triplets {
    std::vector<uint32_t> r, c;
    std::vector<double> v;
    void add(size_t i, size_t j, double x)
    {
        r.push_back((uint32_t)i); c.push_back((uint32_t)j); v.push_back(x);
    }
    void edge(size_t i, size_t j, double w)
    {
        add(i, i, w); add(j, j, w); add(i, j, -w); add(j, i, -w);
    }
    geomlib_spmat build(size_t n) const
    {
        geomlib_spmat a = {};
        check(geomlib_spmat_from_triplets(r.data(), c.data(), v.data(), v.size(),
                                          n, n, &a) == GEOMLIB_SPARSE_SUCCESS,
              "assemble");
        return a;
    }
};

/* Relative max-norm residual over several right-hand sides, one factor. */
static double worst_residual(const geomlib_spmat &a, const geomlib_spmat *packed = nullptr,
                             const double *imag = nullptr)
{
    geomlib_chol f;
    int rc = packed ? geomlib_chol_factor_hermitian(packed, imag, &f) : geomlib_chol_factor(&a, &f);
    if (rc != GEOMLIB_SPARSE_SUCCESS) return 1e300;
    size_t n = a.nrows;
    std::vector<double> b(n), x(n), ax(n);
    double worst = 0.0;
    for (int k = 0; k < 3; ++k) {
        double e = 0.0, m = 0.0;
        for (size_t i = 0; i < n; ++i) b[i] = std::sin((double)((k + 1) * i) + k);
        geomlib_chol_solve(&f, b.data(), x.data());
        geomlib_spmat_mult_vec(&a, x.data(), ax.data());
        for (size_t i = 0; i < n; ++i) {
            e = std::fmax(e, std::fabs(ax[i] - b[i]));
            m = std::fmax(m, std::fabs(b[i]));
        }
        worst = std::fmax(worst, e / m);
        /* In-place solve gives the same answer. */
        geomlib_chol_solve(&f, b.data(), b.data());
        for (size_t i = 0; i < n; ++i)
            if (b[i] != x[i]) worst = 1e300;
    }
    geomlib_chol_free(&f);
    return worst;
}

static Triplets grid(size_t nu, size_t nv, bool wrap, size_t base)
{
    Triplets t;
    for (size_t i = 0; i < nu; ++i)
        for (size_t j = 0; j < nv; ++j) {
            size_t a = base + i * nv + j;
            t.add(a, a, 0.05);
            if (wrap || i + 1 < nu) t.edge(a, base + ((i + 1) % nu) * nv + j, 1.0);
            if (wrap || j + 1 < nv) t.edge(a, base + i * nv + (j + 1) % nv, 0.5);
        }
    return t;
}

/* Compare the multilevel result against a manufactured solution. The
 * complex case applies a quarter turn between successive vertices. */
static void multilevel(bool paired)
{
    const size_t n = 4096, d = paired ? 2 : 1;
    geomlib_spmat a = grid(64, 64, false, 0).build(n);
    double *im = paired ? (double *)calloc(a.nnz, sizeof(double)) : nullptr;
    std::vector<double> exact(n*d), rhs(n*d), x(n*d);
    for (size_t i = 0; i < n*d; ++i) exact[i] = std::sin(0.17*i);
    for (size_t i = 0; i < n; ++i)
        for (size_t p = a.rowptr[i]; p < a.rowptr[i+1]; ++p) {
            size_t j = a.colidx[p];
            if (paired && (i+j)%2) {
                im[p] = i < j ? a.values[p] : -a.values[p];
                a.values[p] = 0;
            }
            rhs[d*i] += a.values[p]*exact[d*j];
            if (paired) {
                rhs[2*i] -= im[p]*exact[2*j+1];
                rhs[2*i+1] += im[p]*exact[2*j] + a.values[p]*exact[2*j+1];
            }
        }
    geomlib_mg *mg = geomlib_mg_take(&a, paired ? &im : nullptr);
    check(mg && !a.rowptr && !im, "multigrid owns CSR after setup");
    if (mg) {
        check(geomlib_mg_solve(mg, rhs.data(), x.data(), 1e-10, 0) != GEOMLIB_SPARSE_SUCCESS,
              "reject unconverged solution");
        check(geomlib_mg_solve(mg, rhs.data(), x.data(), 1e-10, 128) == GEOMLIB_SPARSE_SUCCESS,
              "multilevel convergence");
        double err = 0;
        for (size_t i = 0; i < n*d; ++i) err = std::fmax(err, std::fabs(x[i]-exact[i]));
        check(err < 1e-7, "multilevel solution accuracy");
        check(geomlib_mg_solve(mg, rhs.data(), x.data(), 1e-10, 0) == GEOMLIB_SPARSE_SUCCESS,
              "reuse warm solution");
        check(geomlib_mg_solve(mg, rhs.data(), rhs.data(), 1e-10, 128) == GEOMLIB_SPARSE_SUCCESS &&
              x == rhs, "deterministic in-place solve");
        std::vector<double> zero(n*d);
        check(geomlib_mg_solve(mg, zero.data(), x.data(), 1e-10, 128) == GEOMLIB_SPARSE_SUCCESS &&
              x == zero, "zero right hand side");
    }
    if (mg) {
        geomlib_chol f = {};
        for (size_t i = 0; i < n*d; ++i) x[i] = 1;
        check(geomlib_mg_solve(mg, x.data(), x.data(), 1e-10, 0) != GEOMLIB_SPARSE_SUCCESS &&
              geomlib_mg_recover(&mg, &f, x.data()) == GEOMLIB_SPARSE_SUCCESS && !mg,
              "in-place recovery releases hierarchy and solves original system");
        if (!paired) check(std::fabs(x[0] - 20) < 1e-8, "recovery restores original RHS");
        geomlib_chol_free(&f);
    }
    geomlib_mg_free(mg);
    geomlib_spmat_free(&a);
    free(im);
}

/* Cross the large-ordering threshold and multiple input release points.
 * Each component has a few quarter-turn edges among ordinary grid edges. */
static void streamed_hermitian(bool refine)
{
    const size_t side = 9, block = side * side;
    const size_t n = (GEOMLIB_CHOL_LARGE_COMPLEX / block + 1) * block;
    geomlib_spmat a = geomlib_spmat_create(n, n, 5 * n - 4 * n / side);
    double *im = (double *)calloc(a.nnz, sizeof(double));
    check(a.rowptr && im, "allocate streamed grid");
    if (!a.rowptr || !im) { geomlib_spmat_free(&a); free(im); return; }
    std::vector<double> exact(2 * n), rhs(2 * n), ref(2 * n);
    for (size_t i = 0; i < exact.size(); ++i) exact[i] = std::sin(0.17 * i);
    size_t at = 0;
    for (size_t i = 0; i < n; ++i) {
        a.rowptr[i] = at;
        auto add = [&](size_t j) {
            bool turn = i != j && (i + j) % 37 == 0;
            double re = i == j ? 5.0 : turn ? 0.0 : -1.0;
            double si = turn ? (i < j ? 1.0 : -1.0) : 0.0;
            a.colidx[at] = (uint32_t)j;
            a.values[at] = re;
            im[at++] = si;
            rhs[2*i] += re * exact[2*j] - si * exact[2*j+1];
            rhs[2*i+1] += re * exact[2*j+1] + si * exact[2*j];
        };
        if (i % block >= side) add(i - side);
        if (i % side) add(i - 1);
        add(i);
        if ((i + 1) % side) add(i + 1);
        if (i % block < block - side) add(i + side);
    }
    a.rowptr[n] = at;
    geomlib_chol f = {};
    bool ok = at == a.nnz;
    if (!refine) {
        ok = ok && geomlib_chol_factor_hermitian(&a, im, &f) == GEOMLIB_SPARSE_SUCCESS;
        if (ok) geomlib_chol_solve(&f, rhs.data(), ref.data());
        geomlib_chol_free(&f);
    }
    int rc = geomlib_chol_factor_hermitian_take(&a, &im, refine, &f);
    check(!a.rowptr && !a.colidx && !a.values && !im, "streamed factor consumes both input arrays");
    check(rc == GEOMLIB_SPARSE_SUCCESS && f.omit && f.omit[n] > n && f.omit[n] < f.lp[n],
          "mixed real and complex columns share one factor");
    if (rc == GEOMLIB_SPARSE_SUCCESS) geomlib_chol_solve(&f, rhs.data(), rhs.data());
    for (size_t i = 0; i < rhs.size(); ++i)
        ok = ok && (refine || rhs[i] == ref[i]) && std::fabs(rhs[i] - exact[i]) < 1e-12;
    check(ok, refine ? "refined separator order preserves the known solution" :
                       "streamed in-place solution matches full complex storage and known solution");
    geomlib_chol_free(&f);
    geomlib_spmat_free(&a);
    free(im);
}

int main()
{
    streamed_hermitian(false);
    streamed_hermitian(true);
    multilevel(false);
    multilevel(true);
    {
        /* A positive shift and conjugate edge blocks. Include pure
         * imaginary edges, dense tails and an incomplete final block. */
        Triplets t, real, imag;
        const size_t n = 91;
        for (size_t i = 0; i < n; ++i) {
            real.add(i, i, 40.0);
            imag.add(i, i, 0.0);
            t.add(2*i, 2*i, 40.0);
            t.add(2*i+1, 2*i+1, 40.0);
            for (size_t j = i + 1; j < n && j <= i + 9; ++j) {
                double s = std::sin(double(i+j));
                real.add(i, j, j == i + 1 ? 0.0 : -0.5);
                real.add(j, i, j == i + 1 ? 0.0 : -0.5);
                imag.add(i, j, s);
                imag.add(j, i, -s);
                if (j != i + 1) {
                    for (size_t r = 0; r < 2; ++r) {
                        t.add(2*i+r, 2*j+r, -0.5);
                        t.add(2*j+r, 2*i+r, -0.5);
                    }
                }
                t.add(2*i, 2*j+1, -s);
                t.add(2*i+1, 2*j, s);
                t.add(2*j, 2*i+1, s);
                t.add(2*j+1, 2*i, -s);
            }
        }
        geomlib_spmat a = t.build(2*n);
        geomlib_spmat h = real.build(n), im = imag.build(n);
        check(worst_residual(a, &h, im.values) < 1e-12, "packed rotation residual and in-place solve");
        geomlib_chol f = {};
        check(geomlib_chol_factor_hermitian(&h, nullptr, &f) == GEOMLIB_SPARSE_ERROR_INVALID,
              "missing imaginary array");
        geomlib_spmat_free(&h);
        geomlib_spmat_free(&im);
        a.values[0] += 1.0;
        check(worst_residual(a) < 1e-12, "real solver still accepts unpaired matrix");
        geomlib_spmat_free(&a);
    }
    {
        geomlib_spmat a = grid(40, 30, false, 0).build(1200);
        check(worst_residual(a) < 1e-11, "open grid residual");
        geomlib_spmat_free(&a);
    }
    {
        geomlib_spmat a = grid(48, 32, true, 0).build(1536);
        check(worst_residual(a) < 1e-11, "periodic grid residual");
        geomlib_spmat_free(&a);
    }
    {
        /* Two grids plus isolated unknowns: several components. */
        Triplets t = grid(20, 20, false, 0), u = grid(15, 15, true, 400);
        t.r.insert(t.r.end(), u.r.begin(), u.r.end());
        t.c.insert(t.c.end(), u.c.begin(), u.c.end());
        t.v.insert(t.v.end(), u.v.begin(), u.v.end());
        for (size_t i = 625; i < 700; ++i) t.add(i, i, 2.0);
        geomlib_spmat a = t.build(700);
        check(worst_residual(a) < 1e-11, "disconnected residual");
        geomlib_spmat_free(&a);
    }
    {
        /* Path (long, thin) and star (one dense row) orderings. */
        Triplets p, s;
        for (size_t i = 0; i < 500; ++i) { p.add(i, i, 0.1); s.add(i, i, 0.1); }
        for (size_t i = 1; i < 500; ++i) { p.edge(i - 1, i, 1.0); s.edge(0, i, 1.0); }
        geomlib_spmat a = p.build(500), b = s.build(500);
        check(worst_residual(a) < 1e-11, "path residual");
        check(worst_residual(b) < 1e-11, "star residual");
        geomlib_spmat_free(&a);
        geomlib_spmat_free(&b);
    }
    {
        Triplets t;
        t.add(0, 0, 4.0);
        geomlib_spmat a = t.build(1);
        check(worst_residual(a) < 1e-15, "1x1");
        geomlib_spmat_free(&a);
    }
    {
        /* I plus the complete graph Laplacian has a dense factor and
         * inverse (I + 11^T)/(n+1). Every column shares one index list. */
        const size_t n = 24;
        Triplets t;
        for (size_t i = 0; i < n; ++i) {
            t.add(i, i, 1.0);
            for (size_t j = 0; j < i; ++j) t.edge(i, j, 1.0);
        }
        geomlib_spmat a = t.build(n);
        geomlib_chol f = {};
        check(worst_residual(a) < 1e-11, "shared row indices residual");
        int rc = geomlib_chol_factor(&a, &f);
        check(rc == GEOMLIB_SPARSE_SUCCESS, "dense factor");
        if (rc == GEOMLIB_SPARSE_SUCCESS) {
            check(f.lp[n] - f.skip[n - 1] == n, "one shared row list");
            double d[n] = {};
            bool ok = geomlib_chol_inverse_diagonal(&f, d) == GEOMLIB_SPARSE_SUCCESS;
            for (size_t i = 0; i < n; ++i)
                ok = ok && std::fabs(d[i] - 2.0 / (n + 1)) < 1e-12;
            check(ok, "shared row indices inverse diagonal");
            for (size_t i = 0; i < a.nnz; ++i) a.values[i] *= 2;
            ok = geomlib_chol_refactor(&a, &f) == GEOMLIB_SPARSE_SUCCESS &&
                 geomlib_chol_inverse_diagonal(&f, d) == GEOMLIB_SPARSE_SUCCESS;
            for (size_t i = 0; i < n; ++i)
                ok = ok && std::fabs(d[i] - 1.0 / (n + 1)) < 1e-12;
            check(ok, "refactor with new values and shared row indices");
            geomlib_chol_free(&f);
        }
        geomlib_spmat_free(&a);
    }
    {
        /* Singular (pure Laplacian) and indefinite systems are rejected. */
        Triplets s, d;
        for (size_t i = 1; i < 100; ++i) s.edge(i - 1, i, 1.0);
        for (size_t i = 0; i < 100; ++i) d.add(i, i, i == 57 ? -1.0 : 1.0);
        geomlib_spmat a = s.build(100), b = d.build(100);
        geomlib_chol f;
        check(geomlib_chol_factor(&a, &f) != GEOMLIB_SPARSE_SUCCESS, "singular rejected");
        check(geomlib_chol_factor(&b, &f) != GEOMLIB_SPARSE_SUCCESS, "indefinite rejected");
        double *im = (double *)calloc(b.nnz, sizeof(double));
        check(geomlib_chol_factor_hermitian_take(&b, &im, 0, &f) == GEOMLIB_SPARSE_ERROR_INVALID &&
              !b.rowptr && !im, "rejected streamed pivot releases the input");
        free(im);
        geomlib_spmat_free(&a);
        geomlib_spmat_free(&b);
    }
    {
        /* Unsorted, duplicated triplets are summed into sorted rows. */
        const uint32_t r[] = {1, 0, 1, 0, 1, 1}, c[] = {2, 1, 0, 1, 2, 1};
        const double v[] = {1, 2, 3, 4, 5, 6};
        geomlib_spmat a = {};
        geomlib_spmat_from_triplets(r, c, v, 6, 3, 3, &a);
        check(a.nnz == 4 && a.rowptr[1] == 1 && a.rowptr[2] == 4 && a.rowptr[3] == 4 &&
              a.colidx[0] == 1 && a.values[0] == 6.0 && a.colidx[1] == 0 &&
              a.colidx[2] == 1 && a.colidx[3] == 2 && a.values[3] == 6.0,
              "triplet assembly");
        geomlib_spmat_free(&a);
    }
    return failures ? 1 : 0;
}
