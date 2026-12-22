/*
 * geomlib - Anisotropic curvature-adaptive remeshing
 *
 * Uses a per-vertex symmetric metric tensor (3x3, from the curvature) to
 * measure edge length; remeshing splits edges that are too long in the metric
 * so vertices concentrate in high-curvature regions.
 */

#ifndef GEOMLIB_ANISOTROPIC_H
#define GEOMLIB_ANISOTROPIC_H

#include "geomlib_mesh.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    float target_length;       /* Wanted edge length where the surface is flat. Edges
                                * more than a third longer are split */
    float curvature_scale;     /* How strongly curvature k refines (default 2.0): the
                                * wanted length along a direction is target_length /
                                * (1 + curvature_scale*target_length*k) */
    int iterations;            /* Remeshing iterations (default 5) */
    bool preserve_features;    /* Never split sharp edges (default true) */
    float feature_angle;       /* An edge is sharp if its two face normals differ by
                                * more than this (degrees, default 45, <= 0 = none) */
} geomlib_anisotropic_params;

geomlib_anisotropic_params geomlib_anisotropic_params_default(float target_length);

/*
 * Remesh in place using curvature-derived anisotropic metric tensors.
 * Edges are only split, in all their triangles at once, so a closed mesh stays
 * closed. The mesh grows to at most 8 times its vertices. Normals are recomputed
 * and texture coordinates interpolated.
 */
int geomlib_remesh_anisotropic(geomlib_trimesh *mesh,
                               const geomlib_anisotropic_params *params);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_ANISOTROPIC_H */
