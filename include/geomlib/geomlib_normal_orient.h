/**
 * @file geomlib_normal_orient.h
 * @brief Consistent normal orientation for unorganized point clouds.
 *
 * Method (Hoppe, DeRose, Duchamp, McDonald, Stuetzle, "Surface reconstruction
 * from unorganized points", SIGGRAPH 1992):
 *  - Riemannian graph: symmetric kNN graph, optionally united with the
 *    Euclidean MST so the graph is connected;
 *  - edge cost 1 - |n_i . n_j| (plus a tiny length term to break ties);
 *  - per connected component, a minimum spanning tree of that graph is grown
 *    (Prim) from the point with maximum z, whose normal is oriented to +z;
 *    each tree child is flipped to agree with its parent (n_i . n_j >= 0).
 *
 * Optional global refinement: for each component, the dipole (generalized
 * winding number) field w(q) = sum_j a_j (p_j - q).n_j / (4 pi |p_j - q|^3)
 * built from the oriented points is evaluated just behind each point
 * (q = p_i - eps n_i). For outward normals w ~ +1 there; if the component's
 * vote is negative its normals are all flipped. Areas a_j = pi r_j^2 with r_j
 * the distance to the k-th neighbour (Barill et al., "Fast winding numbers
 * for soups and clouds", SIGGRAPH 2018, as the field description).
 */
#ifndef GEOMLIB_NORMAL_ORIENT_H
#define GEOMLIB_NORMAL_ORIENT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_NORMAL_ORIENT_SUCCESS 0
#define GEOMLIB_NORMAL_ORIENT_ERROR_INVALID (-1)
#define GEOMLIB_NORMAL_ORIENT_ERROR_MEMORY (-2)

typedef struct geomlib_normal_orient_params {
    uint32_t k;            /* neighbours in the Riemannian graph (default 10) */
    bool use_emst;         /* add Euclidean MST edges (default true, O(n^2)) */
    bool global_refine;    /* winding-number vote per component (default true) */
    uint32_t vote_samples; /* max evaluation points per component (default 512) */
} geomlib_normal_orient_params;

geomlib_normal_orient_params geomlib_normal_orient_params_default(void);

/**
 * Orient `normals` in place (they need not be unit length; zero normals are
 * left as is and do not propagate). `component_count` (optional) receives the
 * number of connected components of the Riemannian graph.
 */
int geomlib_normal_orient(const geomlib_vec3 *points, geomlib_vec3 *normals, size_t count,
                          const geomlib_normal_orient_params *params,
                          size_t *component_count);

/** PCA normals from the k nearest neighbours, then geomlib_normal_orient. */
int geomlib_normal_estimate_orient(const geomlib_vec3 *points, size_t count,
                                   const geomlib_normal_orient_params *params,
                                   geomlib_vec3 *normals_out,
                                   size_t *component_count);

#ifdef __cplusplus
}
#endif

#endif /* GEOMLIB_NORMAL_ORIENT_H */
