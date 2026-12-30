#ifndef GEOMLIB_MG_H
#define GEOMLIB_MG_H
#include "geomlib_sparse_chol.h"

typedef struct geomlib_mg geomlib_mg;
/* On success the hierarchy owns the matrix and optional imaginary array. */
geomlib_mg *geomlib_mg_take(geomlib_spmat *a, double **imag);
int geomlib_mg_solve(geomlib_mg *m, const double *b, double *x, double tol, int limit);
int geomlib_mg_recover(geomlib_mg **solver, geomlib_chol *factor, double *x);
void geomlib_mg_free(geomlib_mg *m);
int geomlib_mg_enabled(void);
#endif
