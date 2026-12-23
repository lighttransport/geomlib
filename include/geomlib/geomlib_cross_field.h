/*
 * geomlib - Cross fields on triangle meshes
 *
 * Generates a 4-directional (cross) field from the bending along the edges
 * and combs it across the surface so neighbouring directions differ minimally
 * modulo 90 degrees.
 */

#ifndef GEOMLIB_CROSS_FIELD_H
#define GEOMLIB_CROSS_FIELD_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    float *angles;      /* Cross-field direction per vertex, in local frame */
    float *normals_x;   /* Local frame first tangent per vertex */
    float *normals_y;   /* Local frame second tangent per vertex */
    size_t count;
} geomlib_cross_field;

geomlib_cross_field geomlib_cross_field_create(size_t count);
void geomlib_cross_field_free(geomlib_cross_field *f);

/* Generate and comb a cross field. */
int geomlib_compute_cross_field(const geomlib_trimesh *mesh,
                                geomlib_cross_field *out);

/* -------------------------------------------------------------------------
 * Orientation field (4-RoSy) with parallel transport
 *
 * The representative direction per vertex is stored as a full tangent
 * vector (not an angle in a partial frame), and angles are compared across
 * edges after transporting the neighbour's frame along the edge, so the
 * field is smooth in the geometric sense, not only modulo 90 degrees in
 * unrelated frames.
 * ------------------------------------------------------------------------- */

typedef struct geomlib_orientation_field {
    geomlib_vec3 *directions; /* unit tangent representative per vertex */
    geomlib_vec3 *frame_x;    /* local tangent frame, first axis */
    geomlib_vec3 *frame_y;    /* local tangent frame, second axis */
    size_t count;
} geomlib_orientation_field;

geomlib_orientation_field geomlib_orientation_field_create(size_t count);
void geomlib_orientation_field_free(geomlib_orientation_field *f);

/* Compute the 4-RoSy orientation field: seeded from the bending along edges (or
 * the boundary direction on boundary vertices), then smoothed by iterated
 * parallel transport with the 90-degree symmetry quotient. Succeeds on every
 * finite mesh with unit directions at a right angle to the vertex normals, at any
 * size. Non-finite coordinates and bad indices give GEOMLIB_MESH_ERROR_INVALID. */
int geomlib_compute_orientation_field(const geomlib_trimesh *mesh,
                                      geomlib_orientation_field *out);

/* MIQ-style refinement of the orientation field: integer matching, index
 * repair (cancel +/- singularity pairs) and a least-squares angle lift with
 * the repaired matching. Produces the same 4-RoSy representation, with a
 * singularity set consistent with the mesh's Euler characteristic. */
int geomlib_compute_orientation_field_miq(const geomlib_trimesh *mesh,
                                          geomlib_orientation_field *out);

/* Singularity index per vertex in quarter turns (0 = regular). Built from the
 * integer matching of the field plus the transport holonomy, with an
 * index-consistent rounding, so sum(index) = 4 * Euler characteristic of a
 * closed mesh. Caller frees *index_out. */
int geomlib_orientation_field_index(const geomlib_trimesh *mesh,
                                    const geomlib_orientation_field *field,
                                    int32_t **index_out);

/* Cone set used by the MIQ stage: |4 chi| unit cones (sign from chi) at the
 * vertices with the largest holonomy, as a per-vertex index array (0 = not a
 * cone). Sum of entries = 4 * chi. Caller frees *cones_out. */
int geomlib_orientation_field_cones(const geomlib_trimesh *mesh,
                                    const geomlib_orientation_field *field,
                                    int32_t **cones_out, size_t *ncones_out);

/* Integer period jump (matching) per seam edge. For each undirected seam edge
 * (a,b) returns k in Z with theta_b + T_ab - theta_a ~= (pi/2)*k, i.e. the
 * 90-degree period jump across that seam. jumps_out has seam_count entries,
 * one per seam edge, owned by the caller. */
int geomlib_orientation_field_seam_jumps(const geomlib_trimesh *mesh,
                                         const geomlib_orientation_field *field,
                                         const uint32_t *seam_edges,
                                         size_t seam_count,
                                         int32_t **jumps_out);

/* Parallel-transport angle from the frame of vertex b into the frame of
 * vertex a along edge (a, b), for the per-vertex frames built from the mesh
 * normals. Exposed for testing the transport (holonomy checks). */
int geomlib_transport_angle(const geomlib_trimesh *mesh, uint32_t a, uint32_t b,
                            float *angle_out);

/* Batched transport: n independent (from[i], to[i]) pairs, frames built once.
 * angles[i] receives the transport angle from to[i]'s frame into from[i]'s
 * frame (same convention as geomlib_transport_angle). */
int geomlib_transport_angles(const geomlib_trimesh *mesh, const uint32_t *from,
                             const uint32_t *to, size_t n, float *angles);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_CROSS_FIELD_H */
