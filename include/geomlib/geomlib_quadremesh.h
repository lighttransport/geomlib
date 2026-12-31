/*
 * geomlib - Quad remeshing via triangle pairing
 *
 * Builds the triangle dual graph, scores candidate triangle pairs with
 * geometric and planarity costs, and merges them with a greedy pass plus
 * maximum-cardinality matching and 2-opt refinement. Unpaired triangles are
 * kept in mixed mode; all-quad mode applies a conforming linear
 * Catmull-Clark split. An optional surface-projected relaxation improves
 * shape and planarity.
 */

#ifndef GEOMLIB_QUADREMESH_H
#define GEOMLIB_QUADREMESH_H

#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef enum geomlib_quad_match_mode {
    GEOMLIB_QUAD_MATCH_GREEDY = 0,          /* Sort edges by cost, pair greedily */
    GEOMLIB_QUAD_MATCH_MAX_CARDINALITY = 1  /* Greedy + blossom augmenting paths + 2-opt */
} geomlib_quad_match_mode;

typedef enum geomlib_quad_output_mode {
    GEOMLIB_QUAD_OUTPUT_MIXED = 0,          /* Quads plus any unpaired triangles */
    GEOMLIB_QUAD_OUTPUT_ALL_QUAD = 1        /* Linear Catmull-Clark split of the mixed mesh */
} geomlib_quad_output_mode;

typedef struct {
    float max_dihedral;        /* Max angle between the two triangle normals (deg) */
    float min_quad_angle;      /* Min interior quad angle (deg) */
    float max_quad_angle;      /* Max interior quad angle (deg) */
    int smoothing_iterations;  /* Tangential/projection relaxation iterations */

    /* Matching and output selection (appended; defaults keep a robust mixed
     * quad-dominant result). */
    geomlib_quad_match_mode match_mode;
    geomlib_quad_output_mode output_mode;

    /* Feature and boundary preservation. */
    int preserve_features;     /* Do not pair across sharp edges (default 1) */
    int preserve_boundaries;   /* Lock boundary vertices during relaxation (default 1) */
    float feature_angle;       /* Sharp-edge dihedral threshold in degrees (default 45) */

    /* Geometric post-processing. */
    int project_to_surface;    /* Project relaxed vertices back to the input surface */
    int planarize_iterations;  /* Best-fit-plane projection iterations for quads */

    /* Optional isotropic pre-remesh toward this edge length (it refines and
     * coarsens). 0 disables it. preserve_features keeps creases in place and
     * preserve_boundaries keeps every boundary vertex, so boundaries are
     * refined but never coarsened. pre_remesh_passes is the number of
     * split / collapse / flip rounds; 0 selects 4. The call fails with
     * GEOMLIB_MESH_ERROR_MEMORY when the target needs more triangles than
     * max_memory_bytes allows. */
    float target_edge_length;
    int pre_remesh_passes;

    /* Matching is O(V^3) in the worst case. Meshes above this triangle count
     * use greedy matching plus 2-opt. 0 selects the default (200000). */
    size_t max_matching_triangles;

    /* Hard cap on the remeshing working set in bytes. 0 = 10 GiB (capped at
     * SIZE_MAX on 32-bit targets). The call fails with
     * GEOMLIB_MESH_ERROR_MEMORY when the estimated working set exceeds it. */
    size_t max_memory_bytes;

    /* Field-aligned (geomlib_quadrangulate_field) options. */
    int use_miq;   /* Closed parts: try the MIQ cross-field first (default 0).
                    * Parts with a boundary take their directions from it. */
    int field_p5;  /* No effect. Kept so that callers still compile. */
} geomlib_quadremesh_params;

geomlib_quadremesh_params geomlib_quadremesh_params_default(void);

/* Mixed quad/triangle output mesh. Vertices are shared between quads and
 * remaining triangles. */
typedef struct {
    geomlib_vec3 *vertices;
    size_t vertex_count;
    uint32_t *quads;      /* 4 indices per quad */
    size_t quad_count;
    uint32_t *triangles;  /* 3 indices per remaining triangle */
    size_t triangle_count;
} geomlib_quadmesh;

void geomlib_quadmesh_free(geomlib_quadmesh *m);

/* Aggregate quality and topology of a quad/triangle mesh. */
typedef struct geomlib_quadmesh_stats {
    size_t vertex_count;
    size_t quad_count;
    size_t triangle_count;
    size_t edge_count;
    size_t boundary_edges;
    size_t nonmanifold_edges;
    size_t irregular_vertices;   /* Interior vertices with valence != 4 */

    int euler_characteristic;    /* V - E + F */
    int is_manifold;
    int is_oriented;

    float all_quad_ratio;        /* Q / (Q + T) */

    float min_scaled_jacobian;   /* Min of the two triangle shape measures per quad */
    float mean_scaled_jacobian;
    float min_angle;             /* Worst interior angle over quads and triangles */
    float max_angle;
    float mean_angle_deviation;  /* Mean |angle - 90| over quad corners */
    float max_planarity_error;   /* Max distance to best-fit quad plane / diagonal */
    float mean_planarity_error;
    float min_aspect_ratio;      /* Min(max edge / min edge) over faces */
    float max_aspect_ratio;

    uint32_t valence_histogram[16]; /* Last bin collects valence >= 15 */

    /* Sine of the angle at every quad corner, negative where the corner turns
     * against the normal of its quad. A square gets 1; the triangle measure above
     * gives it 0.83 and favours some skewed quads. */
    float min_corner_jacobian;
    float mean_corner_jacobian;
} geomlib_quadmesh_stats;

/*
 * Convert a triangle mesh to a mixed quad/triangle mesh. Adjacent triangle
 * pairs that pass the quality criteria become quads; the rest stay triangles.
 * With output_mode == GEOMLIB_QUAD_OUTPUT_ALL_QUAD the mixed result is split
 * conformingly (linear Catmull-Clark) so every output face is a quad.
 */
int geomlib_remesh_to_quads(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output);

/* Compute topology and quality statistics. Returns GEOMLIB_MESH_ERROR_INVALID
 * for out-of-range indices or degenerate faces. */
int geomlib_quadmesh_compute_stats(const geomlib_quadmesh *m,
                                   geomlib_quadmesh_stats *stats);

/* Stricter check: all indices valid and distinct, no degenerate faces, every
 * edge manifold, orientation consistent. Fills stats when non-NULL. */
int geomlib_quadmesh_validate(const geomlib_quadmesh *m,
                              geomlib_quadmesh_stats *stats);

/* Triangulate quads for rendering/export. The output owns its arrays. */
int geomlib_quadmesh_to_trimesh(const geomlib_quadmesh *m,
                                geomlib_trimesh *out);

/* Conforming linear Catmull-Clark split: every edge gets a midpoint, every
 * n-gon becomes n quads, original vertex positions are unchanged. */
int geomlib_quadmesh_linear_subdivide(const geomlib_quadmesh *in,
                                      geomlib_quadmesh *out);

/* Local conforming refinement of a mixed quad/triangle mesh (red-green).
 * Triangles are split into 3 quads by adding edge midpoints and a face
 * centre. An edge shared with a triangle gets a midpoint; a quad with k of
 * those edges is kept (k = 0), split into two quads (k = 2) or refined with
 * a transition triangle (k = 1 and 3); k = 4 uses a centre vertex and four
 * quads. No midpoint is added to an edge that does not already have one, so
 * the output is edge-manifold with no T-junctions and fewer faces than the
 * global linear subdivision when the input has many quads. */
int geomlib_quadmesh_local_subdivide(const geomlib_quadmesh *in,
                                     geomlib_quadmesh *out);

/* Field-aligned quadrangulation: an all-quad mesh whose edges follow a smooth
 * direction field or the boundary. The quad size is params->target_edge_length, or the mean
 * input edge length when 0. params may be NULL for defaults.
 *
 * Large smooth closed genus-zero parts may use a reduced field solve
 * followed by fitting and validation on the original surface. Selection
 * is per part and keeps the scene's quad size. Set FQ_PROXY=0 to force
 * full-resolution field solves.
 *
 * Every connected part keeps its genus and its holes. Rows of quads run along each
 * boundary. A vertex lies on every sharp corner (interior angle under 135 or over 225
 * degrees), except where an outline is jagged at the size of the quads: there corners
 * can be cut. Where the method finds no valid grid, and on one-sided or non-manifold
 * parts, the part gets the all-quad result of geomlib_remesh_to_quads. The quads of a
 * one-sided surface cannot be oriented consistently. On failure the output is empty. */
int geomlib_quadrangulate_field(const geomlib_trimesh *input,
                                const geomlib_quadremesh_params *params,
                                geomlib_quadmesh *output);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_QUADREMESH_H */
