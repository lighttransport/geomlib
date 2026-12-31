/*
 * geomlib - Low-distortion parameterization without folds (SLIM)
 *
 * Minimizes the symmetric Dirichlet energy with a free boundary. See
 * docs/contracts/slim.md.
 */

#ifndef GEOMLIB_SLIM_H
#define GEOMLIB_SLIM_H

#include "geomlib_mesh.h"
#include "geomlib_parameterization.h"

#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_slim_params {
    int max_iterations;     /* default 30 */
    double tolerance;       /* stop when a step lowers the energy by less than this part
                             * of it (default 1e-3) and by less than a tenth of what
                             * is above an isometry */
    bool use_initial;       /* start from the given UVs if none is folded (default false) */
} geomlib_slim_params;

typedef struct geomlib_slim_stats {
    double initial_energy;  /* per unit of area; 4 is an isometry */
    double final_energy;
    int iterations;
    size_t flipped;         /* triangles not counterclockwise after rounding to float */
} geomlib_slim_stats;

geomlib_slim_params geomlib_slim_params_default(void);

/* Map a topological disk to the plane. uvs->uvs needs an entry per vertex. Lengths are
 * those of the surface as far as possible: nothing is normalized. The boundary may
 * overlap itself. params and stats may be NULL. */
int geomlib_parameterize_slim(const geomlib_trimesh *mesh, const geomlib_slim_params *params,
                              geomlib_uv_coords *uvs, geomlib_slim_stats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_SLIM_H */
