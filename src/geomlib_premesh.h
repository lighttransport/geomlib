/*
 * geomlib - Internal whole-mesh split / collapse / flip sweeps, used by the
 * quad pairing pipeline's pre-remesh and by ACVD remeshing.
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

/* The three functions below need every face to have three distinct, in-range
 * vertices, and expect no normals or texture coordinates. */

/* Split edges longer than max_len; original vertices keep their indices.
 * Fails with ERROR_MEMORY rather than exceeding max_tris. */
int geomlib_premesh_split(geomlib_trimesh *mesh, float max_len, size_t max_tris);

/* Collapse edges whose ends have the same label, as far as the link condition
 * allows, so topology is always kept. Vertices do not move; root[v] receives
 * the surviving vertex that v was merged into (itself if it survives). */
int geomlib_premesh_contract(geomlib_trimesh *mesh, const uint32_t *label,
                             uint32_t *root);

/* Flip interior edges while that increases the smallest angle. Edges with a
 * dihedral above feature_angle degrees are kept; <= 0 flips any edge. */
int geomlib_premesh_flip(geomlib_trimesh *mesh, float feature_angle);

#endif /* GEOMLIB_PREMESH_H */
