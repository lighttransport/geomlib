/*
 * geomlib - Internal edge collapsing that knows about sharp edges.
 *
 * Not part of the public API.
 */

#ifndef GEOMLIB_REMESH_INTERNAL_H
#define GEOMLIB_REMESH_INTERNAL_H

#include "geomlib/geomlib_mesh.h"

/* geomlib_coarsen_edges() that also keeps interior edges where the normals of the
 * two faces differ by more than feature_angle degrees (<= 0 = none). Vertices on
 * such an edge only move along it, and stay where edges meet or turn by more than
 * that angle. If there are such edges, no collapse turns a face over either. */
int geomlib_coarsen_edges_features(geomlib_trimesh *mesh, float min_edge_length, int max_passes,
                                   int preserve_boundary, float feature_angle);

#endif /* GEOMLIB_REMESH_INTERNAL_H */
