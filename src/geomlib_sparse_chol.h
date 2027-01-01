/*
 * geomlib - Internal sparse Cholesky factorization
 *
 * Factor once, solve many times. Used where a mesh-sized SPD system is solved
 * repeatedly with the same matrix or where CG needs many iterations. Not part
 * of the public API.
 */

#ifndef GEOMLIB_SPARSE_CHOL_H
#define GEOMLIB_SPARSE_CHOL_H

#include "geomlib/geomlib_sparse.h"

/* Threshold in complex unknowns, each representing two real coordinates. */
#define GEOMLIB_CHOL_LARGE_COMPLEX 131072u

typedef struct {
    size_t n;
    uint32_t *perm; /* perm[new] = old */
    size_t *lp;     /* column pointers of L, length n + 1 */
    size_t *skip;   /* row index for entry p in column j is li[p - skip[j]] */
    uint32_t *li;   /* row indices; the diagonal is first in each column */
    size_t *omit;   /* optional prefix counts of structurally zero imaginary slots */
    double *lx;
    double *work;   /* length n, or 2n for paired factors */
    int paired;     /* complex system, with interleaved work vectors */
} geomlib_chol;

/* Factor a symmetric positive-definite CSR matrix (both triangles stored).
 * Returns GEOMLIB_SPARSE_ERROR_INVALID when a pivot is not safely positive.
 * `out` is only valid, and only needs freeing, on success. */
int geomlib_chol_factor(const geomlib_spmat *a, geomlib_chol *out);
/* Same real CSR pattern as the original factor. On failure free the factor. */
int geomlib_chol_refactor(const geomlib_spmat *a, geomlib_chol *f);
/* Both triangles share a CSR pattern for real and imaginary parts. */
int geomlib_chol_factor_hermitian(const geomlib_spmat *a, const double *imag, geomlib_chol *out);
/* Consume the matrix and its separately allocated imaginary values, even
 * on factorization failure. Large orientation systems may refine the
 * separator order. Lattice maps depend on the original rounding order. */
int geomlib_chol_factor_hermitian_take(geomlib_spmat *a, double **imag, int refine_order, geomlib_chol *out);
/* Solve A x = b. b and x may alias. */
void geomlib_chol_solve(geomlib_chol *f, const double *b, double *x);
/* Diagonal of the inverse of A, for about the cost of the factorization. */
int geomlib_chol_inverse_diagonal(const geomlib_chol *f, double *d);
void geomlib_chol_free(geomlib_chol *f);

#endif
