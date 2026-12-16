/*
 * geomlib - LCQRemesh building blocks: per-face direction fields and
 * closed-loop / loop-family analysis of quad meshes.
 *
 * Clean-room port (first piece) of the concepts in LCQRemesh
 * (loop-constrained quad remeshing, Apache-2.0 upstream; reimplemented
 * here from the algorithm description, no upstream code):
 *
 *  - Upstream carries a per-FACE direction field (a unit direction_u and a
 *    confidence per input triangle). geomlib's cross/orientation fields are
 *    per-VERTEX, so geomlib_face_field adds the missing per-face container
 *    and a conversion from a geomlib_orientation_field.
 *  - On a quad mesh, a "loop" is a straight chain of edges: at every
 *    valence-4 interior vertex the chain continues along the opposite edge
 *    (the edge opposite in the cyclic order of incident edges around the
 *    vertex). Chains either close into loops or end at irregular /
 *    boundary / non-manifold vertices; only closed loops are reported.
 *  - Loops that run parallel and close together (within a small number of
 *    edges across the surface) form a "family". The variety of a family of
 *    size s (loop count) is min(s, 5) + 0.1 * max(s - 5, 0).
 *
 * This piece deliberately does NOT include the later LCQ stages (face-field
 * repair / collars around singularities, and the loop-constrained integer
 * grid / MIQ solve that consumes the loops). It provides the containers and
 * the loop analysis those stages will build on.
 */

#ifndef GEOMLIB_LCQREMESH_H
#define GEOMLIB_LCQREMESH_H

#include "geomlib_cross_field.h"
#include "geomlib_mesh.h"
#include "geomlib_quadremesh.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * Per-face direction field
 * ============================================================================ */

/*
 * Per-face unit direction vectors (one representative direction per face;
 * the direction is an unsigned axis) plus an optional per-face confidence
 * in [0, 1] (1 = all contributing directions agreed, 0 = no usable data).
 * confidence may be NULL in a manually built struct; the conversion
 * functions below always allocate it.
 */
typedef struct {
    geomlib_vec3 *directions; /* unit direction per face (zero = no data) */
    float *confidence;        /* per-face confidence in [0,1], may be NULL */
    size_t face_count;
} geomlib_face_field;

/* Allocate a zero-initialized field for face_count faces. On allocation
 * failure returns a zeroed struct with face_count == 0. */
geomlib_face_field geomlib_face_field_create(size_t face_count);

/* Free the owned arrays and zero the struct. NULL-safe. */
void geomlib_face_field_free(geomlib_face_field *f);

/*
 * Convert a per-vertex orientation field (geomlib_orientation_field, unit
 * tangent representative directions) to a per-face field over the
 * triangles of `mesh`.
 *
 * Per face the vertex directions are sign-aligned to the first corner's
 * direction (the directions are unsigned axes), summed, projected into the
 * face plane, and normalized. The confidence is the coherence of the
 * aligned sum before projection: |sum| / (#contributing corners) clamped
 * to [0,1]. Zero-length vertex directions are ignored; a face whose
 * contributing directions cancel (or whose area is degenerate and that
 * also cancels) gets confidence 0 and a zero direction.
 *
 * Limitation: sign alignment assumes the per-vertex representatives are
 * already chosen consistently modulo sign (as produced by
 * geomlib_compute_orientation_field after combing), not merely modulo the
 * 90-degree cross symmetry. Incoherent faces surface as low confidence
 * rather than silently wrong directions.
 *
 * `out` (zero-initialized or from a previous call) is overwritten; its
 * previous contents are freed.
 */
int geomlib_face_field_from_vertex_field(const geomlib_trimesh *mesh,
                                         const geomlib_orientation_field *field,
                                         geomlib_face_field *out);

/* Same conversion over the faces of a quad mesh (quads first, then
 * triangles). Quad corners are averaged the same way, projecting onto the
 * quad's Newell normal plane. */
int geomlib_face_field_from_vertex_field_quadmesh(
    const geomlib_quadmesh *mesh, const geomlib_orientation_field *field,
    geomlib_face_field *out);

/*
 * QuadWild-style .rosy interchange (the format the LCQRemesh C++ drivers
 * consume/produce): whitespace-separated, first the face count, then the
 * symmetry order (must be 4), then one 3D direction per face. The file
 * carries no confidence; directions read back with confidence 1 (zero
 * directions get 0). Read directions are normalized (zero stays zero).
 *
 * `expected_faces` == 0 accepts whatever count the header declares.
 * `out` (zero-initialized or from a previous call) is overwritten; its
 * previous contents are freed. Returns GEOMLIB_MESH_ERROR_INVALID for
 * NULL arguments, an unreadable/malformed file, a count mismatch, a
 * non-4 symmetry, or non-finite values; GEOMLIB_MESH_ERROR_MEMORY on
 * allocation failure.
 */
int geomlib_face_field_read_rosy(const char *path, size_t expected_faces,
                                 geomlib_face_field *out);

/* Write `field` as a .rosy file (see above). Confidence is not stored.
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments or write failure,
 * GEOMLIB_MESH_ERROR_MEMORY nowhere (no allocation). */
int geomlib_face_field_write_rosy(const char *path,
                                  const geomlib_face_field *field);

/*
 * Smooth a per-face field in place by Jacobi iterations over edge-sharing
 * neighbours (the combing/repair primitive of the LCQ field stage): each
 * neighbour's direction is projected into the face plane (parallel
 * transport along the shared edge, first order), sign-aligned to the
 * face's own direction (directions are unsigned axes), and averaged with
 * the face's own projected direction. Weights are confidence-derived when
 * a confidence array is present (w = 0.1 + 0.9*confidence, so an incoherent
 * face is pulled by its neighbours), else 1. A zero direction adopts its
 * neighbours' average. Degenerate faces (no well-defined normal) are left
 * untouched. Non-manifold edges contribute their first two faces only.
 *
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, a face_count that
 * does not match the mesh triangle count, out-of-range indices, or
 * iterations < 1; GEOMLIB_MESH_ERROR_MEMORY on allocation failure.
 */
int geomlib_face_field_smooth(const geomlib_trimesh *mesh,
                              geomlib_face_field *field, int iterations);

/* ============================================================================
 * Closed loops of a quad mesh
 * ============================================================================ */

/*
 * Closed straight chains ("loops") traced on a geomlib_quadmesh.
 *
 * Tracing is purely topological (vertex positions are not needed): edges
 * are the undirected edges of all faces; a vertex is eligible for
 * straight-through pairing when it is interior (no incident boundary
 * edge), manifold at every incident edge, has valence 4, and its four
 * incident edges form a single cyclic fan (checked via the incident
 * faces). At an eligible vertex the chain pairs opposite edges of the
 * fan. Boundary edges are never part of a closed loop, and chains that
 * reach an ineligible vertex are open and discarded (but their edges
 * still count as straight edges; see below).
 *
 * Degenerate faces (a repeated vertex index) are ignored for tracing.
 */
typedef struct {
    uint32_t *vertices; /* flat loop vertex ids, in chain order; the last
                           vertex of each loop connects back to its first */
    size_t *offsets;    /* loop_count + 1 offsets into vertices */
    size_t vertex_count; /* total stored vertices (== loop edge count) */
    size_t loop_count;

    size_t edge_count;          /* distinct undirected mesh edges */
    size_t straight_edge_count; /* edges with at least one straight-through
                                   (eligible) endpoint */
    float loop_edge_fraction;   /* loop edges / edge_count (0 if none) */
} geomlib_quad_loops;

/* Free the owned arrays and zero the struct. NULL-safe. */
void geomlib_quad_loops_free(geomlib_quad_loops *loops);

/*
 * Trace all closed loops of `mesh` into `out`. `out` must be
 * zero-initialized (or from a previous trace, which is freed first).
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, missing face
 * arrays, or out-of-range indices (an empty mesh succeeds with zero
 * loops), GEOMLIB_MESH_ERROR_MEMORY on allocation failure.
 */
int geomlib_quadmesh_trace_closed_loops(const geomlib_quadmesh *mesh,
                                        geomlib_quad_loops *out);

/* ============================================================================
 * Loop families and variety
 * ============================================================================ */

/*
 * Family assignment for a set of loops: loop_family[i] is the family id of
 * loop i (ids are dense and assigned in first-appearance order),
 * family_sizes[f] is the number of loops in family f.
 */
typedef struct {
    int32_t *loop_family;  /* [loop_count] */
    size_t *family_sizes;  /* [family_count] */
    size_t family_count;
    size_t loop_count;
} geomlib_quad_loop_families_result;

/* Free the owned arrays and zero the struct. NULL-safe. */
void geomlib_quad_loop_families_free(geomlib_quad_loop_families_result *families);

/*
 * Group the loops of `loops` (which must have been traced from `mesh`)
 * into families. Two loops are linked when the shortest path between one
 * of their edges and the other's, moving across quad faces from an edge
 * to its opposite edge, is at most `reach_edges` face crossings (3 in the
 * LCQ setting). Opposite-edge moves stay within one chain direction, so
 * crossing loop systems never merge. Families are the connected
 * components of that linking relation.
 *
 * `out` must be zero-initialized (or from a previous call, freed first).
 */
int geomlib_quad_loop_families(const geomlib_quadmesh *mesh,
                               const geomlib_quad_loops *loops,
                               size_t reach_edges,
                               geomlib_quad_loop_families_result *out);

/* Variety of one family of `size` loops: min(size,5) + 0.1*max(size-5,0). */
double geomlib_quad_family_variety_term(size_t size);

/* Total variety: the sum of geomlib_quad_family_variety_term over all
 * families. NULL or empty yields 0. */
double geomlib_quad_loop_families_variety(
    const geomlib_quad_loop_families_result *families);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_LCQREMESH_H */
