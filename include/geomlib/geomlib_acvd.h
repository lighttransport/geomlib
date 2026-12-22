/*
 * geomlib - ACVD-style remeshing
 *
 * Approximated Centroidal Voronoi Diagram remeshing: cluster a dense copy of
 * the surface into cells of minimal CVT energy and contract each cell to one
 * vertex, keeping the topology of the input.
 */

#ifndef GEOMLIB_ACVD_H
#define GEOMLIB_ACVD_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint32_t target_vertices;  /* Target number of vertices, in [10, 4000] */
    int lloyd_iterations;      /* Relaxation rounds in [0, 20]. Default 5 */
    uint32_t seed;             /* RNG seed (0 = deterministic default) */
    float feature_angle;       /* Keep edges with a dihedral above this angle in
                                  degrees, and their corners. Default 0 (off) */
} geomlib_acvd_params;

geomlib_acvd_params geomlib_acvd_params_default(uint32_t target_vertices);

/*
 * Remesh a surface with approximately `target_vertices` vertices. Coincident
 * input vertices are welded first. The output has the Euler characteristic and
 * boundary loops of the welded input, using more vertices than requested when
 * the topology needs them. Vertices lie on the input surface. Sharp features are
 * rounded off unless `feature_angle` is set; it then puts evenly spaced vertices
 * on creases and boundaries and one on each corner. Rejects non-finite coordinates and out-of-range indices.
 */
int geomlib_remesh_acvd(const geomlib_trimesh *input,
                        const geomlib_acvd_params *params,
                        geomlib_trimesh *output);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_ACVD_H */
