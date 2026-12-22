/*
 * geomlib - Internal isotropic pre-remesh for the quad pairing pipeline.
 *
 * Not part of the public API. Unlike geomlib_refine_edges() and
 * geomlib_coarsen_edges(), which perform one operation per pass, every sweep
 * here applies an independent set of operations over the whole mesh.
 */

#ifndef GEOMLIB_PREMESH_H
#define GEOMLIB_PREMESH_H

#include "geomlib/geomlib_mesh.h"

typedef struct geomlib_premesh_params {
    float target_edge_length;
    int iterations;          /* split / collapse / flip rounds */
    int preserve_boundary;   /* boundary vertices never move or disappear */
    float feature_angle;     /* crease dihedral in degrees; <= 0 disables */
    size_t max_triangles;    /* fail with ERROR_MEMORY instead of exceeding */
} geomlib_premesh_params;

/* Remesh in place toward edges in [4/5, 4/3] * target. Vertex normals and
 * texture coordinates are dropped. On failure the mesh stays valid to free,
 * but its contents are unspecified. */
int geomlib_premesh_isotropic(geomlib_trimesh *mesh,
                              const geomlib_premesh_params *params);

#endif /* GEOMLIB_PREMESH_H */
