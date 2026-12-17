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
 * LCQ field repair: boundary alignment and curvature blend
 *
 * Both stages share a "power solve": with per-face frames (e1,e2) and the
 * connection angle kappa across each interior edge (neighbour frame carried
 * by shortest-arc rotation), minimize over complex z_f = exp(4i*theta_f)
 *   sum_edges |z_f - exp(4i*kappa) z_g|^2 + sum_f w_f |z_f - target_f|^2
 * assembled as a real 2F SPD system and solved by Jacobi PCG. Output
 * directions are cos(theta)*e1 + sin(theta)*e2 with theta = angle(z)/4.
 * Faces where |z| vanishes (singularities) keep their input direction.
 * The field is modified only on success; on any error it is unchanged.
 * ============================================================================ */

/* h = sqrt(total_area / target_quads); 0 on invalid arguments. */
double geomlib_lcq_target_edge_length(const geomlib_trimesh *mesh,
                                      size_t target_quads);

/*
 * Options for geomlib_face_field_align_boundary (required; h has no
 * default). LCQ defaults: near_steps=4, far_weight=10, near_weight=0.01,
 * rim_weight=1e4. h must be > 0.
 */
typedef struct {
    double h;             /* target edge length (quad size) */
    double near_steps;    /* rim band width, in multiples of h */
    double far_weight;    /* weight of faces outside the rim band */
    double near_weight;   /* weight of faces within near_steps*h of the rim */
    double rim_weight;    /* weight of rim faces (targets = rim direction) */
} geomlib_lcq_boundary_options;

/*
 * Align a per-face field with the mesh boundary (LCQ repair stage): rim
 * faces are held to their boundary-edge direction, faces within
 * near_steps*h (Euclidean centroid distance) of the rim are nearly free,
 * all other faces keep weight far_weight toward their current direction.
 * One power solve. A closed mesh (no boundary) is a no-op success.
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, h <= 0, negative
 * weights/steps, a face_count mismatch, or CG non-convergence;
 * GEOMLIB_MESH_ERROR_MEMORY on allocation failure.
 */
int geomlib_face_field_align_boundary(const geomlib_trimesh *mesh,
                                      geomlib_face_field *field,
                                      const geomlib_lcq_boundary_options *opts);

/*
 * Curvature-aligned field: per-face principal curvature directions from
 * the dihedral tensor S += |e|*beta_e*(ehat ehat^T) accumulated per vertex
 * (summed over corners per face), largest-|eigenvalue| eigenvector, solved
 * through the power system with weights = certainty^2 (certainty = relative
 * eigenvalue gap in [0,1]) and rim faces held at held_weight to their rim
 * direction. `out` receives the field with confidence := certainty.
 * iterations/held_weight defaults upstream are 5 / 1e6.
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, iterations < 1,
 * held_weight <= 0, or CG non-convergence; GEOMLIB_MESH_ERROR_MEMORY on
 * allocation failure. `out` is unchanged on error.
 */
int geomlib_face_field_curvature(const geomlib_trimesh *mesh,
                                 geomlib_face_field *out, int iterations,
                                 double held_weight);

/*
 * Blend: replace directions on faces whose confidence is at or below the
 * `share` quantile of all confidences (linear-interpolation quantile,
 * hard switch, upstream semantics) with the curvature field's directions.
 * Untaken faces are bitwise unchanged. share == 0 is a no-op success.
 * confidence must be present. taken_out (optional, face_count bytes) and
 * taken_count (optional) report the replaced mask.
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, missing
 * confidence, share outside [0,1], or CG non-convergence.
 */
int geomlib_face_field_blend_curvature(const geomlib_trimesh *mesh,
                                       geomlib_face_field *field, float share,
                                       int iterations, uint8_t *taken_out,
                                       size_t *taken_count);

/* ============================================================================
 * Per-face integer matching and singularity index
 *
 * The matching is the integer quarter-turn branch choice across every
 * interior half-edge, matching[h] = round((theta_f - theta_g - kappa_h) /
 * (pi/2)), decided once per edge from the lower half-edge and mirrored
 * (exactly antisymmetric); boundary half-edges hold zero. The vertex index
 * in quarter turns is rint((sum of residuals at the vertex + angle defect) /
 * (pi/2)), forced to zero on boundary vertices. A closed mesh's indices sum
 * to 4 * Euler characteristic.
 * ============================================================================ */

typedef struct {
    int32_t *matching; /* [3F] quarter turns per half-edge */
    int32_t *index;    /* [V] quarter turns per vertex, boundary = 0 */
    size_t face_count;
    size_t vertex_count;
} geomlib_lcq_matching;

void geomlib_lcq_matching_free(geomlib_lcq_matching *m);

/*
 * Compute the matching and index of a per-face field. `out` is overwritten
 * (freed first) and zeroed on error. Returns GEOMLIB_MESH_ERROR_INVALID for
 * NULL arguments, a face-count mismatch, out-of-range indices, or a field
 * with no usable face frames; GEOMLIB_MESH_ERROR_MEMORY on allocation
 * failure.
 */
int geomlib_lcq_field_matching(const geomlib_trimesh *mesh,
                               const geomlib_face_field *field,
                               geomlib_lcq_matching *out);

/* Index in quarter turns for an existing matching (e.g. one edited by
 * geomlib_lcq_move_index), without recomputing the matching. `*index_out`
 * is newly allocated [vertex_count] and owned by the caller. Returns the
 * same codes as geomlib_lcq_field_matching (GEOMLIB_MESH_ERROR_INVALID for
 * NULL arguments, a face-count mismatch, out-of-range indices, or a
 * non-finite matching entry). */
int geomlib_lcq_field_index(const geomlib_trimesh *mesh,
                            const geomlib_face_field *field,
                            const int32_t *matching, int32_t **index_out);

/* One unit of index routed along a shortest path of interior edges:
 * `from` loses a quarter turn, `to` gains it, and `edges` half-edge pairs
 * had their matching stepped (+1 forward, -1 twin). */
typedef struct {
    uint32_t from, to;
    int32_t quarters;
    size_t edges;
} geomlib_lcq_index_move;

/* Route index surplus along shortest (3D length) interior-edge paths so
 * that each vertex's index changes by delta[v] (delta is updated to zero,
 * its sum must be 0). Matching entries on the paths are stepped by the
 * path direction. `*moves_out` is newly allocated and owned by the caller
 * (may be NULL). Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, a
 * nonzero delta sum, out-of-range vertices, or an unreachable pair (before
 * modifying anything), GEOMLIB_MESH_ERROR_MEMORY on allocation failure. */
int geomlib_lcq_move_index(const geomlib_trimesh *mesh, int32_t *matching,
                           int32_t *delta, geomlib_lcq_index_move **moves_out,
                           size_t *move_count_out);

/*
 * Rim clearance (LCQ field repair): move singular vertices that are closer
 * than `clearance` * h to a rim (the mesh boundary) out to a band vertex
 * `target`..`target` + 0.5 h from the rim.
 *
 * The Euclidean distance from every vertex to the nearest rim vertex is
 * measured with a k-d tree and divided by h. Band vertices are interior
 * vertices in [target, target + 0.5) h. Each singular vertex (index != 0,
 * interior, within clearance) tries its `candidates` nearest free band
 * vertices: the vertex's index charge is routed there with
 * geomlib_lcq_move_index, the angles are refitted by one sparse solve with
 * the matching held (faces near the cone->target segment nearly free, the
 * rest held), and the move is accepted only if the recomputed index set is
 * exactly the intended one; otherwise the matching and field are restored
 * and the next candidate is tried.
 *
 * A closed mesh (no boundary) is a no-op success. moved_out / failed_out
 * (both optional) report accepted moves and singularities with no accepted
 * candidate. LCQ defaults: clearance 1.0, target 1.5, candidates 6.
 *
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, h <= 0,
 * clearance < 0, target < 0, candidates < 1, a face-count mismatch, or a
 * refit solve that does not converge; GEOMLIB_MESH_ERROR_MEMORY on allocation
 * failure. The field is modified only by accepted moves.
 */
int geomlib_lcq_clear_rims(const geomlib_trimesh *mesh,
                           geomlib_face_field *field, double h,
                           double clearance, double target, int candidates,
                           size_t *moved_out, size_t *failed_out);

/*
 * Dipole cancellation (LCQ field repair): cancel pairs of singular vertices
 * of opposite sign that are closer than `max_units` local edge lengths.
 *
 * The singular vertices (index != 0) of the field's matching are paired
 * (+ with -) closest first, with multiplicity: a vertex takes part up to
 * |index| times. For each chosen pair (a, b) one quarter turn is moved from
 * b to a with geomlib_lcq_move_index, and the angles are refitted by one
 * sparse solve holding the new matching (faces near the a-b segment nearly
 * free, the rest held to the current field). The pair is kept only when the
 * index recomputed from the refitted field is exactly the intended one
 * (a loses one, b gains one); otherwise the matching and field are restored
 * and the pair counts as failed. LCQ default max_units is 2.0.
 *
 * `h` is the target edge length used to scale the per-vertex local length
 * (the mean incident edge length); h == 0 uses the raw mean lengths. The
 * distance test is |Va - Vb| / (0.5 * (local[a] + local[b])).
 *
 * pairs_out / failed_out (both optional) report accepted and rejected
 * pairs. Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, h < 0,
 * max_units < 0, non-finite h/max_units, a face-count mismatch, or a refit
 * solve that does not converge; GEOMLIB_MESH_ERROR_MEMORY on allocation
 * failure. The field changes only through accepted pairs.
 */
int geomlib_lcq_cancel_dipoles(const geomlib_trimesh *mesh,
                               geomlib_face_field *field, double h,
                               double max_units, size_t *pairs_out,
                               size_t *failed_out);

/* ============================================================================
 * Collars round openings
 *
 * Rings of faces round every opening (concentric level sets of the heat
 * distance to the opening's rim) with the field turned to run along the
 * rings, so the field is round the hole before it meets the boundary.
 * ============================================================================ */

/* One collar source: the rim vertices of an opening (e.g. one loop from
 * geomlib_extract_boundary_loops) and the number of rings (`levels`, the
 * LCQ collar size k; 0 disables this source). */
typedef struct {
    const uint32_t *vertices;
    size_t vertex_count;
    int32_t levels;
} geomlib_lcq_collar_source;

/* Extracted collar band. `direction` is the ring-following angle in each
 * face's own frame (geomlib_face_field frame convention), valid where band. */
typedef struct {
    uint8_t *band;      /* [F] faces inside the collar (level < 1) */
    uint8_t *margin;    /* [F] one ring outside the collar */
    double *direction;  /* [F] angle, valid where band */
    size_t face_count;
    size_t band_count;
    size_t margin_count;
} geomlib_lcq_collar;

void geomlib_lcq_collar_free(geomlib_lcq_collar *c);

/*
 * Build the collar bands and ring directions for `sources`. Per face and
 * source: level = mean(heat distance at the corners) / (levels * reach),
 * reach = mean local edge length (or `local_edge_length` when given), with
 * heat time = collar_smoothing * mean_edge^2. A face belongs to the source
 * with the smallest level; it is in the band when level < 1 and the
 * distance gradient is strong (> 0.5), and in the margin for
 * 1 <= level < 1 + 3/levels. The direction is the level-set direction
 * (normal cross gradient) in the face frame.
 *
 * Returns GEOMLIB_MESH_ERROR_INVALID for NULL arguments, no usable
 * sources, or out-of-range indices; GEOMLIB_MESH_ERROR_MEMORY on
 * allocation failure. `out` is overwritten (freed first) and left zeroed
 * on error.
 */
int geomlib_lcq_collar_build(const geomlib_trimesh *mesh,
                             const geomlib_lcq_collar_source *sources,
                             size_t source_count,
                             const float *local_edge_length,
                             double collar_smoothing,
                             geomlib_lcq_collar *out);

/*
 * Boundary alignment with a collar: as geomlib_face_field_align_boundary,
 * plus collar band faces pulled with weight `collar_weight` toward the
 * ring-following direction and margin faces nearly free (near_weight).
 * `opts` follows geomlib_face_field_align_boundary; `collar` may be NULL
 * (then this is exactly geomlib_face_field_align_boundary).
 * Returns the same error codes as geomlib_face_field_align_boundary
 * (GEOMLIB_MESH_ERROR_INVALID on CG non-convergence or mismatched sizes).
 */
int geomlib_face_field_align_boundary_collars(
    const geomlib_trimesh *mesh, geomlib_face_field *field,
    const geomlib_lcq_boundary_options *opts,
    const geomlib_lcq_collar *collar, double collar_weight);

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
