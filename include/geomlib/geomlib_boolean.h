/*
 * geomlib - Boolean operations on triangle meshes
 *
 * Grid-based booleans: both solids are sampled as signed distances on one grid, combined,
 * and the zero surface is extracted. Works for touching, nested and self-intersecting
 * input, but rounds edges and drops details smaller than a voxel.
 */

#ifndef GEOMLIB_BOOLEAN_H
#define GEOMLIB_BOOLEAN_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    GEOMLIB_BOOLEAN_UNION = 0,
    GEOMLIB_BOOLEAN_INTERSECTION,
    GEOMLIB_BOOLEAN_DIFFERENCE   /* A - B */
} geomlib_boolean_op;

/*
 * Compute the boolean operation on two closed, consistently oriented meshes.
 * `voxel_hint` is the grid spacing (<= 0 selects 1/32 of the largest extent). Spacings that
 * need more than 256 voxels along an axis are refused.
 * The output is a newly initialized mesh owned by the caller.
 */
int geomlib_mesh_boolean(const geomlib_trimesh *a,
                         const geomlib_trimesh *b,
                         geomlib_boolean_op op,
                         float voxel_hint,
                         geomlib_trimesh *out);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_BOOLEAN_H */
