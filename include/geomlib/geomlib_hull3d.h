/**
 * @file geomlib_hull3d.h
 * @brief Robust 3D convex hull (Quickhull on exact orient3d).
 *
 * Reference (paper only): C. B. Barber, D. P. Dobkin, H. Huhdanpaa,
 * "The Quickhull Algorithm for Convex Hulls", ACM TOMS 22(4), 1996.
 *
 * Every visibility decision uses geomlib_pred_orient3d on the exact double
 * values of the float inputs, so the result is a correct (non-strictly) convex,
 * closed, outward-wound triangulated surface for any finite input. Points that
 * lie exactly on the current hull (coplanar with a face, on an edge, or equal
 * to a vertex) are never added, so duplicates are merged and face-interior
 * coplanar points are dropped. Coplanar hull facets are returned triangulated.
 */
#ifndef GEOMLIB_HULL3D_H
#define GEOMLIB_HULL3D_H

#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Return codes (numerically equal to the GEOMLIB_MESH_* codes). */
#define GEOMLIB_HULL3D_SUCCESS 0
#define GEOMLIB_HULL3D_ERROR_MEMORY 1
#define GEOMLIB_HULL3D_ERROR_INVALID 2
#define GEOMLIB_HULL3D_ERROR_DEGENERATE 3

/* Degeneracy classification of the input (set on every compute call). */
#define GEOMLIB_HULL3D_DEGEN_NONE 0      /* full-dimensional hull */
#define GEOMLIB_HULL3D_DEGEN_POINT 1     /* all points coincide */
#define GEOMLIB_HULL3D_DEGEN_COLLINEAR 2 /* all points on one line */
#define GEOMLIB_HULL3D_DEGEN_PLANAR 3    /* all points on one plane */

typedef struct geomlib_hull3d {
    geomlib_trimesh mesh;   /* closed, outward-wound hull (positions only) */
    uint32_t *input_index;  /* mesh.vertex_count entries: hull vertex -> input index */
    int degeneracy;         /* GEOMLIB_HULL3D_DEGEN_* */
} geomlib_hull3d;

void geomlib_hull3d_init(geomlib_hull3d *hull);
void geomlib_hull3d_free(geomlib_hull3d *hull);

/**
 * Compute the convex hull of `count` points. `hull` must be initialised (or
 * previously used); old contents are released. Returns
 * GEOMLIB_HULL3D_ERROR_DEGENERATE (with hull->degeneracy set and an empty
 * mesh) when the points do not span 3D, GEOMLIB_HULL3D_ERROR_INVALID for NULL
 * arguments, fewer than 4 points or non-finite coordinates.
 */
int geomlib_hull3d_compute(const geomlib_vec3 *points, size_t count,
                           geomlib_hull3d *hull);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_HULL3D_H */
