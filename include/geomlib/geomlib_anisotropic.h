/*
 * geomlib - Anisotropic curvature-adaptive remeshing
 *
 * Uses a per-vertex symmetric metric tensor (3x3, from the curvature) to
 * measure edge length. Edges are split, collapsed and flipped and vertices moved
 * within the surface until most edges have the wanted length, so vertices
 * concentrate where, and in the direction in which, the surface bends.
 */

#ifndef GEOMLIB_ANISOTROPIC_H
#define GEOMLIB_ANISOTROPIC_H

#include "geomlib_mesh.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    float target_length;       /* Wanted edge length where the surface is flat (positive).
                                * Edges are kept between 0.8 and 1.33 times the wanted
                                * length where possible */
    float curvature_scale;     /* How strongly curvature k refines (default 2.0, >= 0): the
                                * wanted length along a direction is target_length /
                                * (1 + curvature_scale*target_length*k) */
    int iterations;            /* Remeshing iterations (default 5, at most 20) */
    bool preserve_features;    /* Keep the shape of sharp edges (default true): they are
                                * split along their length only and corners stay. If
                                * false, sharp edges are cut and rounded like the rest */
    float feature_angle;       /* An edge is sharp if its two face normals differ by
                                * more than this (degrees, default 45, <= 0 = none) */
    bool isotropic;            /* Same length in all directions, that of the strongest
                                * bend, for evenly shaped triangles (default false) */
    float min_length;          /* Never ask for less than this (default 0 = no limit).
                                * target_length is the most that is asked for */
    float max_error;           /* Ask for edges short enough to stay about this close to
                                * the input (default 0 = curvature_scale decides alone).
                                * min_length and corners that are not preserved win */
} geomlib_anisotropic_params;

geomlib_anisotropic_params geomlib_anisotropic_params_default(float target_length);

/*
 * For adaptive meshes with even triangles set isotropic, a target_length, and a max_error with
 * curvature_scale 0; geomlib_mesh_deviation() measures the error that was reached.
 *
 * Remesh in place using curvature-derived anisotropic metric tensors.
 * Topology is kept: a closed mesh stays closed. Vertices stay on the input
 * surface; boundaries and preserved sharp edges keep their exact shape, so their
 * bends are never removed, however short the edges between them. Weld duplicate
 * vertices first: an unwelded edge is a boundary. Normals are recomputed, texture
 * coordinates interpolated and isolated vertices removed.
 *
 * Returns GEOMLIB_MESH_ERROR_INVALID for a bad mesh, non-finite positions, a
 * target_length that is not positive and finite, a negative or non-finite
 * curvature_scale, min_length or max_error, or a min_length above target_length, and GEOMLIB_MESH_ERROR_MEMORY if memory runs out or the target
 * may need more than 2^25 triangles. The mesh is unchanged on failure.
 */
int geomlib_remesh_anisotropic(geomlib_trimesh *mesh,
                               const geomlib_anisotropic_params *params);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_ANISOTROPIC_H */
