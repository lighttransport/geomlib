/**
 * @file geomlib_sphere_tree.h
 * @brief Sphere-set approximation of closed meshes with a bounding hierarchy,
 *        for robot collision checking.
 *
 * Construction (after Bradshaw & O'Sullivan 2004, "Adaptive medial-axis
 * approximation for sphere-tree construction", ACM TOG 23(1); Hubbard 1996,
 * "Approximating polyhedra with spheres for time-critical collision
 * detection", ACM TOG 15(3)):
 *  1. sample the signed distance on a regular grid (closest point via BVH,
 *     inside/outside via the fast winding number); depth = -SDF;
 *  2. candidate centres = interior grid nodes that are local maxima of depth
 *     (a discrete medial-axis approximation), radius = depth (+ optional
 *     allowed protrusion);
 *  3. greedy (lazy) set cover of surface samples: a sample s is covered by
 *     (c, r) when |s - c| <= r + tolerance. If medial candidates leave samples
 *     uncovered, every interior node becomes a candidate;
 *  4. refinement: a few descent steps per sphere (depth-gradient step and
 *     axis steps, radius re-fitted to the exact depth so protrusion stays
 *     bounded) accepted when the number of uncovered samples does not grow;
 *     spheres made redundant are dropped;
 *  5. top-down binary hierarchy: split at the median of the longest centre
 *     axis; every node sphere bounds its children's spheres.
 *
 * Queries use branch-and-bound over the hierarchy. Distances are signed:
 * negative means penetration.
 */
#ifndef GEOMLIB_SPHERE_TREE_H
#define GEOMLIB_SPHERE_TREE_H

#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mesh.h"
#include "geomlib_sdf.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_SPHERE_TREE_SUCCESS 0
#define GEOMLIB_SPHERE_TREE_ERROR_INVALID (-1)
#define GEOMLIB_SPHERE_TREE_ERROR_MEMORY (-2)

typedef struct geomlib_sphere {
    geomlib_vec3 center;
    float radius;
} geomlib_sphere;

/** Leaf: left = right = -1 and spheres[first, first+count). */
typedef struct geomlib_sphere_tree_node {
    geomlib_sphere bound;
    int32_t left, right;
    uint32_t first, count;
} geomlib_sphere_tree_node;

typedef struct geomlib_sphere_tree {
    geomlib_sphere *spheres;          /* leaf spheres, ordered by leaf */
    size_t sphere_count;
    geomlib_sphere_tree_node *nodes;  /* nodes[0] is the root */
    size_t node_count;
    float tolerance;                  /* coverage tolerance used by build */
    size_t uncovered_samples;         /* build samples left uncovered */
} geomlib_sphere_tree;

typedef struct geomlib_sphere_tree_params {
    uint32_t grid_resolution;   /* grid cells along the longest axis (default 48) */
    float tolerance;            /* coverage tolerance; 0 = 1.5 grid cells */
    uint32_t surface_samples;   /* random area samples (+ all vertices); 0 = auto, ~area/(tol/2)^2 */
    uint32_t max_spheres;       /* 0 = unlimited */
    float min_radius;           /* smallest medial candidate; 0 = half a cell */
    float allowed_protrusion;   /* radius = depth + this (default 0) */
    uint32_t refine_iterations; /* descent steps per sphere (default 4) */
    uint32_t leaf_size;         /* spheres per leaf (default 1) */
    uint64_t seed;
    unsigned num_threads;       /* 0 = all hardware threads */
} geomlib_sphere_tree_params;

/** Signed field callback; must be 1-Lipschitz (a true distance) for pruning. */
typedef float (*geomlib_sphere_tree_field_fn)(geomlib_vec3 p, void *user);

geomlib_sphere_tree_params geomlib_sphere_tree_params_default(void);
void geomlib_sphere_tree_init(geomlib_sphere_tree *tree);
void geomlib_sphere_tree_free(geomlib_sphere_tree *tree);

/** Approximate a closed mesh by spheres and build the hierarchy. */
int geomlib_sphere_tree_build(const geomlib_trimesh *mesh,
                              const geomlib_sphere_tree_params *params,
                              geomlib_sphere_tree *out);

/** Build only the hierarchy over a given sphere set. */
int geomlib_sphere_tree_from_spheres(const geomlib_sphere *spheres, size_t count,
                                     uint32_t leaf_size, geomlib_sphere_tree *out);

/** min_i |p - c_i| - r_i (negative inside). `sphere_index` optional. */
float geomlib_sphere_tree_point_distance(const geomlib_sphere_tree *tree, geomlib_vec3 p,
                                         uint32_t *sphere_index);

/** min_{i,j} |c_i - c_j| - r_i - r_j between two sphere sets. */
float geomlib_sphere_tree_tree_distance(const geomlib_sphere_tree *a,
                                        const geomlib_sphere_tree *b,
                                        uint32_t *index_a, uint32_t *index_b);

/** min_i field(c_i) - r_i for a 1-Lipschitz signed distance field. */
float geomlib_sphere_tree_field_distance(const geomlib_sphere_tree *tree,
                                         geomlib_sphere_tree_field_fn field, void *user,
                                         uint32_t *sphere_index);

/** field_distance against a geomlib_sdf grid (negative inside the SDF). */
float geomlib_sphere_tree_sdf_distance(const geomlib_sphere_tree *tree,
                                       const geomlib_sdf *sdf, uint32_t *sphere_index);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_SPHERE_TREE_H */
