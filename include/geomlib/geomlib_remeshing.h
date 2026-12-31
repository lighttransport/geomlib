/*
 * geomlib - Remeshing Module
 *
 * DEPRECATED remeshing operations.
 *
 * The geomlib_remesh*() entry points below used to run a Botsch-Kobbelt
 * incremental remesher. That implementation was retired: it could fail to
 * terminate for small target edge lengths and it did not preserve topology
 * (a watertight sphere came out with hundreds of boundary edges and leaked
 * vertices). The operations now delegate to the tested, topology-preserving
 * primitives in geomlib_remesh_split.h and geomlib_remesh_collapse.h:
 *
 *     geomlib_refine_edges(mesh, target*4/3, passes);
 *     geomlib_coarsen_edges(mesh, target*4/5, passes, preserve_boundary);
 *
 * New code should call those two directly. The wrappers here exist only so
 * existing callers keep working; GEOMLIB_REMESH_ADAPTIVE is approximated by a
 * uniform target (the primitives have no per-region sizing). For triangles sized by
 * curvature or by a wanted error, see geomlib_remesh_anisotropic(), also in its isotropic
 * mode.
 *
 * The utility functions (target/mean edge length, statistics) are unaffected.
 *
 * References:
 * - "A Remeshing Approach to Multiresolution Modeling"
 *   Botsch & Kobbelt, SGP 2004
 * - PMP Library: https://www.pmp-library.org/remeshing.html
 * - Geometry Central: https://geometry-central.net/surface/algorithms/remeshing/
 */

#ifndef GEOMLIB_REMESHING_H
#define GEOMLIB_REMESHING_H

#include "geomlib_mesh.h"
#include "geomlib_linalg.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Remeshing mode */
typedef enum geomlib_remeshing_mode {
    GEOMLIB_REMESH_UNIFORM,      /* Uniform target edge length */
    GEOMLIB_REMESH_ADAPTIVE      /* Adaptive based on curvature */
} geomlib_remeshing_mode;

/* Remeshing parameters */
typedef struct geomlib_remeshing_params {
    /* Mode */
    geomlib_remeshing_mode mode;

    /* Target edge length (for uniform mode) */
    float target_edge_length;

    /* Min/max edge length (for adaptive mode) */
    float min_edge_length;
    float max_edge_length;

    /* Number of iterations */
    int iterations;

    /* Feature preservation */
    float feature_angle;         /* Keep edges sharp where the face normals differ by more than
                                  * this (degrees, <= 0 = none). They are still split and
                                  * shortened along their length. */
    bool preserve_boundaries;    /* Preserve mesh boundaries */

    /* Projection */
    bool project_to_surface;     /* Put vertices back on the original surface (default false) */

    /* Advanced parameters */
    float split_threshold;       /* Edge split if length > split_threshold * target (<= 0 = 4/3) */
    float collapse_threshold;    /* Edge collapse if length < collapse_threshold * target
                                  * (<= 0 = 4/5); must be below split_threshold */
    int smoothing_iterations;    /* Rounds of smoothing within the surface after splitting and
                                  * collapsing (default 0) */
} geomlib_remeshing_params;

/* Default parameters */
geomlib_remeshing_params geomlib_remeshing_params_default(
    geomlib_remeshing_mode mode,
    float target_edge_length
);

/* Main remeshing function
 *
 * @deprecated Delegates to geomlib_refine_edges()/geomlib_coarsen_edges();
 *             prefer calling those directly. Kept for existing callers.
 */
int geomlib_remesh(
    geomlib_trimesh *mesh,
    const geomlib_remeshing_params *params
);

/* Uniform remeshing (simplified interface)
 * @deprecated Use geomlib_refine_edges()/geomlib_coarsen_edges().
 */
int geomlib_remesh_uniform(
    geomlib_trimesh *mesh,
    float target_edge_length,
    int iterations
);

/* Adaptive remeshing (simplified interface)
 * @deprecated Approximated by a uniform target; use the primitives directly.
 */
int geomlib_remesh_adaptive(
    geomlib_trimesh *mesh,
    float min_edge_length,
    float max_edge_length,
    int iterations
);

/* Compute target edge length from desired vertex count */
float geomlib_compute_target_edge_length(
    const geomlib_trimesh *mesh,
    size_t target_vertex_count
);

/* Compute average edge length of mesh */
float geomlib_compute_mean_edge_length(const geomlib_trimesh *mesh);

/* Statistics */
typedef struct geomlib_remeshing_stats {
    int edges_split;
    int edges_collapsed;
    int edges_flipped;
    float min_edge_length;
    float max_edge_length;
    float mean_edge_length;
    float min_angle;            /* Minimum triangle angle in degrees */
    float max_angle;            /* Maximum triangle angle in degrees */
    int irregular_vertices;     /* Vertices with valence != 6 */
} geomlib_remeshing_stats;

/* Compute mesh quality statistics */
void geomlib_compute_remeshing_stats(
    const geomlib_trimesh *mesh,
    geomlib_remeshing_stats *stats
);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_REMESHING_H */
