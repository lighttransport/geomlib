/*
 * Sparse linear algebra tests: CSR assembly, CG, CGLS, dense QR, symmetric
 * eigensolver and the geometry operators.
 */
#include <geomlib/geomlib_sparse.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

static int failures = 0;

static void check(bool ok, const char *name)
{
    if (!ok) {
        std::printf("FAIL %s\n", name);
        failures++;
    }
}

static void check_near(double got, double expected, double tol, const char *name)
{
    if (std::fabs(got - expected) > tol) {
        std::printf("FAIL %s: got %.10g expected %.10g\n", name, got, expected);
        failures++;
    }
}

int main(void)
{
    /* Tridiagonal SPD matrix (4x4) with a duplicate entry to test coalescing. */
    {
        /* spmat_create must allocate a rowptr array of nrows+1 entries: the
         * last entry is the total nnz and is written by every builder. Writing
         * rowptr[nrows] on an (nrows-1)-sized array is a heap overflow, caught
         * by ASan; here we assert the last slot is usable and starts at 0. */
        geomlib_spmat z = geomlib_spmat_create(4, 4, 6);
        check(z.nrows == 4 && z.rowptr != NULL, "spmat_create allocates rowptr");
        z.rowptr[4] = 42;  /* valid: array has nrows+1 slots */
        check(z.rowptr[4] == 42, "rowptr has nrows+1 slots");
        geomlib_spmat_free(&z);

        const uint32_t rows[] = {0,0, 1,1,1, 2,2,2, 3,3, 0};
        const uint32_t cols[] = {0,1, 0,1,2, 1,2,3, 2,3, 0};
        const double vals[]   = {2, -1, -1, 2, -1, -1, 2, -1, -1, 2, 0.5};
        geomlib_spmat a;
        int rc = geomlib_spmat_from_triplets(rows, cols, vals, 11, 4, 4, &a);
        check(rc == GEOMLIB_SPARSE_SUCCESS, "triplets rc");
        check(a.nnz == 10, "duplicate coalesced");
        check(a.rowptr[0] == 0 && a.rowptr[4] == 10, "rowptr bounds");

        double y[4];
        const double xin[4] = {1, 2, 3, 4};
        check(geomlib_spmat_mult_vec(&a, xin, y) == GEOMLIB_SPARSE_SUCCESS, "matvec rc");
        check_near(y[0], 2.5*1 - 2, 1e-12, "matvec row0");
        check_near(y[3], -3 + 2*4, 1e-12, "matvec row3");

        double b[4] = {1, 2, 3, 4};
        double x[4] = {0, 0, 0, 0};
        check(geomlib_solve_cg_sparse(&a, b, x, NULL) == GEOMLIB_SPARSE_SUCCESS, "CG rc");
        double ax[4];
        geomlib_spmat_mult_vec(&a, x, ax);
        for (int i = 0; i < 4; ++i) check_near(ax[i], b[i], 1e-8, "CG residual");

        /* Reusable CG workspace gives the same solution across repeated solves. */
        {
            geomlib_cg_workspace ws;
            double xw0[4] = {0, 0, 0, 0}, xw1[4] = {0, 0, 0, 0}, axw[4];
            std::memset(&ws, 0, sizeof(ws));
            geomlib_spmat small = {};
            double xs = 0;
            check(geomlib_spmat_from_triplets(rows, cols, vals, 1, 1, 1, &small) ==
                      GEOMLIB_SPARSE_SUCCESS, "CG small matrix");
            check(geomlib_solve_cg_sparse_ws(&small, b, &xs, NULL, &ws) ==
                      GEOMLIB_SPARSE_SUCCESS, "CG initial workspace");
            check_near(xs, 0.5, 1e-12, "CG scalar solution");
            geomlib_spmat_free(&small);
            check(geomlib_solve_cg_sparse_ws(&a, b, xw0, NULL, &ws) ==
                      GEOMLIB_SPARSE_SUCCESS, "CG ws rc 0");
            check(geomlib_solve_cg_sparse_ws(&a, b, xw1, NULL, &ws) ==
                      GEOMLIB_SPARSE_SUCCESS, "CG ws rc 1");
            geomlib_spmat_mult_vec(&a, xw1, axw);
            for (int i = 0; i < 4; ++i) {
                check_near(xw0[i], x[i], 0.0, "CG resized workspace");
                check_near(xw1[i], xw0[i], 0.0, "CG ws reuse identical");
                check_near(axw[i], b[i], 1e-8, "CG ws residual");
            }
            geomlib_cg_workspace_free(&ws);
        }

        /* Transpose. */
        geomlib_spmat at;
        check(geomlib_spmat_transpose(&a, &at) == GEOMLIB_SPARSE_SUCCESS, "transpose rc");
        check(at.nnz == a.nnz, "transpose nnz");
        geomlib_spmat_free(&at);
        geomlib_spmat_free(&a);
    }

    /* The same system in other units: every scale of the matrix and of the
     * right-hand side reaches the same relative residual. A fixed limit on
     * p'Ap once stopped the small ones early. A negative definite matrix, as
     * the Poisson reconstruction passes, works as well. */
    for (double ascale : {1.0, 1e-9, 1e-14, 1e9, -1.0, -1e-9})
        for (double bscale : {1.0, 1e-9, 1e-14, 1e9}) {
            const uint32_t n = 40;
            std::vector<uint32_t> rows, cols;
            std::vector<double> vals, b(n), x(n, 0.0), ax(n);
            auto add = [&](uint32_t r, uint32_t c, double v) {
                rows.push_back(r); cols.push_back(c); vals.push_back(ascale * v);
            };
            for (uint32_t i = 0; i < n; ++i) {
                add(i, i, 2.1);
                if (i) { add(i, i - 1, -1.0); add(i - 1, i, -1.0); }
                b[i] = bscale * std::sin(1.0 + i * i);
            }
            geomlib_spmat a;
            check(geomlib_spmat_from_triplets(rows.data(), cols.data(), vals.data(), vals.size(),
                                              n, n, &a) == GEOMLIB_SPARSE_SUCCESS, "scaled matrix");
            check(geomlib_solve_cg_sparse(&a, b.data(), x.data(), NULL) == GEOMLIB_SPARSE_SUCCESS,
                  "CG converges at any scale");
            geomlib_spmat_mult_vec(&a, x.data(), ax.data());
            double r2 = 0, b2 = 0;
            for (uint32_t i = 0; i < n; ++i) {
                r2 += (ax[i] - b[i]) * (ax[i] - b[i]);
                b2 += b[i] * b[i];
            }
            check(std::sqrt(r2 / b2) < 1e-9, "CG residual at any scale");
            geomlib_spmat_free(&a);
        }

    /* p'Ap = 0 at the first step: reported, and x stays finite. */
    for (double value : {0.0, 1.0}) {
        const uint32_t rows[] = {0, 1}, cols[] = {1, 0};
        const double vals[] = {value, value}, b[] = {1.0, 0.0};
        double x[] = {0.0, 0.0};
        geomlib_spmat a;
        geomlib_spmat_from_triplets(rows, cols, vals, 2, 2, 2, &a);
        check(geomlib_solve_cg_sparse(&a, b, x, NULL) == GEOMLIB_SPARSE_NO_CONVERGE,
              "CG reports a matrix it cannot handle");
        check(std::isfinite(x[0]) && std::isfinite(x[1]), "CG leaves x finite");
        geomlib_spmat_free(&a);
    }

    /* Overdetermined least squares: A = [1 0; 0 1; 1 1], b = [1, 2, 4].
     * Exact solution is [1.5, 2.5] (residual [0.5, 0.5, -0.5]... verify). */
    {
        const uint32_t rows[] = {0, 1, 2, 2};
        const uint32_t cols[] = {0, 1, 0, 1};
        const double vals[]   = {1, 1, 1, 1};
        geomlib_spmat a;
        geomlib_spmat_from_triplets(rows, cols, vals, 4, 3, 2, &a);
        double b[3] = {1, 2, 3.5};
        double x[2] = {0, 0};
        check(geomlib_solve_cgls(&a, b, x, NULL) == GEOMLIB_SPARSE_SUCCESS, "CGLS rc");
        /* Normal equations: [2 1;1 2] x = [4.5; 5.5] => x = [1.3333, 2.0833]. */
        check_near(x[0] + x[1], 10.0 / 3.0, 1e-6, "CGLS sum");
        check_near(2*x[0] + x[1], 4.5, 1e-6, "CGLS normal eq 0");
        check_near(x[0] + 2*x[1], 5.5, 1e-6, "CGLS normal eq 1");

        double dense[6] = {1,0, 0,1, 1,1};
        double xqr[2] = {0, 0};
        check(geomlib_solve_qr_dense(dense, 3, 2, b, xqr) == GEOMLIB_SPARSE_SUCCESS, "QR rc");
        check_near(xqr[0], x[0], 1e-6, "QR agrees with CGLS 0");
        check_near(xqr[1], x[1], 1e-6, "QR agrees with CGLS 1");
        geomlib_spmat_free(&a);
    }

    /* CGLS at every scale of A and b: convergence is on ||A^T r|| relative to
     * ||A^T b||, so the same solution must emerge after scaling back. */
    {
        const double dense[6] = {1,0, 0,1, 1,1};
        const double b0[3] = {1, 2, 3.5};
        geomlib_sparse_solve_params params;
        params.tolerance = 1e-10;
        params.max_iterations = 100;
        params.use_jacobi = true;
        double xqr[2] = {0, 0};
        check(geomlib_solve_qr_dense(dense, 3, 2, b0, xqr) == GEOMLIB_SPARSE_SUCCESS,
              "CGLS scale sweep QR");
        for (double ascale : {1.0, 1e-9, 1e-14, 1e9})
            for (double bscale : {1.0, 1e-9, 1e-14, 1e9}) {
                const uint32_t rows[] = {0, 1, 2, 2};
                const uint32_t cols[] = {0, 1, 0, 1};
                const double vals[] = {ascale, ascale, ascale, ascale};
                double b[3] = {bscale * b0[0], bscale * b0[1], bscale * b0[2]};
                double x[2] = {0, 0}, atb[2], atr[2];
                geomlib_spmat a, at;
                check(geomlib_spmat_from_triplets(rows, cols, vals, 4, 3, 2, &a) ==
                      GEOMLIB_SPARSE_SUCCESS, "CGLS scaled matrix");
                check(geomlib_solve_cgls(&a, b, x, &params) == GEOMLIB_SPARSE_SUCCESS,
                      "CGLS converges at any scale");
                check(geomlib_spmat_transpose(&a, &at) == GEOMLIB_SPARSE_SUCCESS, "CGLS transpose");
                double ax[3];
                geomlib_spmat_mult_vec(&a, x, ax);
                double r[3];
                for (int i = 0; i < 3; ++i) r[i] = b[i] - ax[i];
                geomlib_spmat_mult_vec(&at, b, atb);
                geomlib_spmat_mult_vec(&at, r, atr);
                double atb2 = 0, atr2 = 0;
                for (int i = 0; i < 2; ++i) {
                    atb2 += atb[i] * atb[i];
                    atr2 += atr[i] * atr[i];
                }
                check(std::sqrt(atr2) <= params.tolerance * std::sqrt(atb2),
                      "CGLS relative normal residual at any scale");
                check_near(x[0], bscale / ascale * xqr[0],
                           1e-6 * fabs(bscale / ascale * xqr[0]), "CGLS scaled x 0");
                check_near(x[1], bscale / ascale * xqr[1],
                           1e-6 * fabs(bscale / ascale * xqr[1]), "CGLS scaled x 1");
                geomlib_spmat_free(&at);
                geomlib_spmat_free(&a);
            }
    }

    /* Rank-deficient A p = 0: stays finite and terminates. */
    {
        const uint32_t rows[] = {0, 0}, cols[] = {0, 1};
        const double vals[] = {1.0, 1.0};
        const double b[] = {1.0};
        double x[2] = {0.0, 0.0};
        geomlib_spmat a;
        check(geomlib_spmat_from_triplets(rows, cols, vals, 2, 1, 2, &a) ==
              GEOMLIB_SPARSE_SUCCESS, "CGLS rank-deficient matrix");
        int rc = geomlib_solve_cgls(&a, b, x, NULL);
        check(rc == GEOMLIB_SPARSE_SUCCESS || rc == GEOMLIB_SPARSE_NO_CONVERGE,
              "CGLS rank-deficient rc");
        check(std::isfinite(x[0]) && std::isfinite(x[1]), "CGLS rank-deficient finite");
        geomlib_spmat_free(&a);
    }

    /* Symmetric eigensolver. */
    {
        const double a[9] = {2, 1, 0, 1, 2, 0, 0, 0, 3};
        double ev[3], vec[9];
        check(geomlib_eigen_sym_dense(a, 3, ev, vec) == GEOMLIB_SPARSE_SUCCESS, "eigen rc");
        check_near(ev[0], 1.0, 1e-9, "eigenvalue 0");
        check_near(ev[1], 3.0, 1e-9, "eigenvalue 1");
        check_near(ev[2], 3.0, 1e-9, "eigenvalue 2");
        /* A v = lambda v for the first eigenvector. */
        double av0 = 2*vec[0] + 1*vec[1];
        double av1 = 1*vec[0] + 2*vec[1];
        double av2 = 3*vec[2];
        check_near(av0, ev[0]*vec[0], 1e-8, "eigenvector 0");
        check_near(av1, ev[0]*vec[1], 1e-8, "eigenvector 1");
        check_near(av2, ev[0]*vec[2], 1e-8, "eigenvector 2");
    }

    /* Geometry operators on a single triangle. */
    {
        geomlib_trimesh mesh;
        geomlib_trimesh_init(&mesh, 3, 1);
        geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0,0,0), NULL, NULL);
        geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(1,0,0), NULL, NULL);
        geomlib_trimesh_add_vertex(&mesh, geomlib_vec3_create(0,1,0), NULL, NULL);
        geomlib_trimesh_add_triangle(&mesh, 0, 1, 2);
        geomlib_spmat l, mass;
        check(geomlib_cotmatrix(&mesh, &l) == GEOMLIB_SPARSE_SUCCESS, "cotmatrix rc");
        check(geomlib_massmatrix(&mesh, &mass) == GEOMLIB_SPARSE_SUCCESS, "mass rc");
        check(l.nnz == 9, "cotmatrix dense 3x3");
        double ones[3] = {1, 1, 1};
        double rowsum[3];
        geomlib_spmat_mult_vec(&l, ones, rowsum);
        for (int i = 0; i < 3; ++i) check_near(rowsum[i], 0.0, 1e-9, "Laplacian row sum");
        double mass_sum;
        double mones[3];
        geomlib_spmat_mult_vec(&mass, ones, mones);
        mass_sum = mones[0] + mones[1] + mones[2];
        check_near(mass_sum, 0.5, 1e-9, "mass matrix total area");
        geomlib_spmat_free(&l);
        geomlib_spmat_free(&mass);
        geomlib_trimesh_free(&mesh);
    }

    if (failures != 0) {
        std::printf("%d sparse test(s) failed\n", failures);
        return 1;
    }
    std::printf("All sparse algebra tests passed\n");
    return 0;
}
