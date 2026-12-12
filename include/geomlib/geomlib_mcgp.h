/**
 * @file geomlib_mcgp.h
 * @brief Grid-free Monte Carlo PDE solvers (Walk on Spheres / Walk on Stars).
 *
 * Solves the (screened) Poisson equation on a 3D domain bounded by triangle
 * meshes, without meshing the volume:
 *
 *     Δu − σ u = −f   in Ω
 *          u = g      on ∂Ω_D   (Dirichlet mesh)
 *      ∂u/∂n = h      on ∂Ω_N   (Neumann mesh, outward normal, optional)
 *
 * With no Neumann mesh the solver is Walk on Spheres (WoS): each step jumps to
 * a uniform point on the largest empty sphere around the walker, until it is
 * within `epsilon` of the Dirichlet boundary. With a Neumann mesh it is Walk on
 * Stars (WoSt): the step radius is bounded by the distance to the Dirichlet
 * boundary and to the Neumann *silhouette* as seen from the walker, and the
 * step direction is ray cast against the Neumann boundary, so walks reflect
 * off it. Rays go through geomlib_accel (lightrt when built in).
 *
 * Estimators are unbiased up to the ε-shell and the step cap:
 *  - source term: one sample per step, radius importance-sampled from the
 *    ball Green's function (pdf ∝ r²G(r)), so its weight is the constant R²/6;
 *  - screening σ > 0: each sphere step is weighted by λR / sinh(λR), λ = √σ,
 *    and the source weight by the Yukawa/Laplace Green's-function ratio;
 *  - Neumann data h: area-sampled boundary points inside the star, weighted by
 *    the ball Green's function;
 *  - gradient: antithetic first-step estimator on the largest ball free of
 *    any boundary, ∇u(x) ≈ (c/2)(u(x+Rν) − u(x−Rν))ν with c = λ/i₁(λR)
 *    (3/R for σ = 0), plus the screened source-gradient term.
 *
 * References (clean-room, from the papers only):
 *  - Sawhney, Crane. "Monte Carlo Geometry Processing", SIGGRAPH 2020.
 *  - Sawhney, Miller, Gkioulekas, Crane. "Walk on Stars", SIGGRAPH 2023.
 *  - Muller. "Some continuous Monte Carlo methods for the Dirichlet problem",
 *    1956.
 *
 * Walks are independent and run in parallel (geomlib_parallel). Each query
 * point i uses PCG32 stream (seed, i), so results do not depend on the thread
 * count.
 */
#ifndef GEOMLIB_MCGP_H
#define GEOMLIB_MCGP_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mesh.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GEOMLIB_MCGP_SUCCESS 0
#define GEOMLIB_MCGP_ERROR_INVALID (-1)
#define GEOMLIB_MCGP_ERROR_MEMORY (-2)
#define GEOMLIB_MCGP_ERROR_UNAVAILABLE (-3) /* built without the needed backend */

/** Boundary geometry with its acceleration structures. Opaque. */
typedef struct geomlib_mcgp_scene geomlib_mcgp_scene;

/** Scalar field callback (Dirichlet value g, source f). */
typedef float (*geomlib_mcgp_field_fn)(geomlib_vec3 x, void *user);
/** Neumann flux callback h(x) = ∂u/∂n at boundary point x with outward normal n. */
typedef float (*geomlib_mcgp_flux_fn)(geomlib_vec3 x, geomlib_vec3 n, void *user);

typedef struct geomlib_mcgp_problem {
    geomlib_mcgp_field_fn dirichlet; /* g, required */
    geomlib_mcgp_flux_fn neumann;    /* h, NULL = 0 (insulated / reflecting) */
    geomlib_mcgp_field_fn source;    /* f, NULL = 0 (Laplace) */
    float screening;                 /* σ >= 0 */
    void *user;
} geomlib_mcgp_problem;

typedef struct geomlib_mcgp_params {
    uint32_t walks;        /* walks per query point (default 256) */
    uint32_t max_steps;    /* step cap per walk (default 1024) */
    float epsilon;         /* stopping shell; 0 = 1e-3 * bounding diagonal */
    uint64_t seed;         /* PCG32 seed */
    unsigned num_threads;  /* 0 = all hardware threads */
} geomlib_mcgp_params;

geomlib_mcgp_params geomlib_mcgp_params_default(void);

/**
 * Build a scene. `dirichlet` is required (non-empty); `neumann` may be NULL.
 * Together they must bound the domain. Neumann normals (triangle winding)
 * must point out of the domain. Meshes are referenced and must outlive the
 * scene.
 */
geomlib_mcgp_scene *geomlib_mcgp_scene_create(const geomlib_trimesh *dirichlet,
                                              const geomlib_trimesh *neumann);
void geomlib_mcgp_scene_free(geomlib_mcgp_scene *scene);

/** Distance from x to the Dirichlet boundary. */
float geomlib_mcgp_dirichlet_distance(const geomlib_mcgp_scene *scene, geomlib_vec3 x);

/**
 * Distance from x to the closest silhouette point of the Neumann boundary as
 * seen from x (FLT_MAX with no Neumann mesh). Silhouette edges are boundary
 * edges and edges whose two faces face x with opposite orientation. A ball of
 * radius min(dirichlet distance, silhouette distance) around x is star-shaped
 * with respect to x.
 */
float geomlib_mcgp_silhouette_distance(const geomlib_mcgp_scene *scene, geomlib_vec3 x);

/**
 * Estimate u at n points. values[i] receives the mean; stderr_out (optional)
 * the standard error of the mean. Points must lie inside the domain.
 */
int geomlib_mcgp_solve(const geomlib_mcgp_scene *scene,
                       const geomlib_mcgp_problem *problem,
                       const geomlib_mcgp_params *params,
                       const geomlib_vec3 *points, size_t n,
                       float *values, float *stderr_out);

/** Estimate ∇u at n interior points (params->walks antithetic pairs each). */
int geomlib_mcgp_solve_gradient(const geomlib_mcgp_scene *scene,
                                const geomlib_mcgp_problem *problem,
                                const geomlib_mcgp_params *params,
                                const geomlib_vec3 *points, size_t n,
                                geomlib_vec3 *gradients);

/**
 * Multi-resolution volume evaluation. A grid of base cell size `cell` covers
 * the boundary's bounds. Cells inside the domain are evaluated at their
 * centres; cells within `refine_band` cells of the boundary are split into 8
 * children, recursively up to `levels` extra levels, so resolution
 * concentrates where the solution varies fastest. Inside-ness uses the
 * winding number of the boundary meshes.
 */
typedef struct geomlib_mcgp_grid {
    geomlib_vec3 origin; /* lower corner of the base grid */
    float cell;          /* base cell size */
    size_t count;
    int32_t *ijk;        /* 3*count integer coordinates at the sample's level */
    uint8_t *level;      /* 0 = base; cell size is cell / 2^level */
    geomlib_vec3 *position;
    float *value;
    float *stderr_value;
} geomlib_mcgp_grid;

int geomlib_mcgp_solve_grid(const geomlib_mcgp_scene *scene,
                            const geomlib_mcgp_problem *problem,
                            const geomlib_mcgp_params *params,
                            float cell, uint32_t levels, float refine_band,
                            geomlib_mcgp_grid *out);
void geomlib_mcgp_grid_free(geomlib_mcgp_grid *grid);

/**
 * tinyvdb export (needs GEOMLIB_HAVE_TINYVDB, else ERROR_UNAVAILABLE).
 * Level l of a grid has cell size h = cell / 2^l and its samples have integer
 * coordinates ijk at that level; the world position of voxel ijk is
 * origin + (ijk + 0.5) h. One tree per level keeps the data lossless (levels
 * overlap: a refined cell's parent is also stored at the coarser level).
 *
 * grid_to_vdb_sparse appends level l to a tvdb_sparse_grid (initialized by
 * the caller), setting voxel_size = h and ox/oy/oz to the voxel-0 centre.
 * grid_to_vdb builds a float 5/4/3 tvdb_grid_t (free it with
 * tvdb_grid_destroy_owned) whose transform maps index i to i·h; add
 * origin + h/2 for world positions. solve_grid_vdb runs solve_grid and fills
 * grids_out[0..levels] (levels + 1 trees, which the caller frees).
 */
int geomlib_mcgp_grid_to_vdb_sparse(const geomlib_mcgp_grid *grid, uint32_t level, void *tvdb_sparse_grid_out);
int geomlib_mcgp_grid_to_vdb(const geomlib_mcgp_grid *grid, uint32_t level, float background,
                             void *tvdb_grid_out);
int geomlib_mcgp_solve_grid_vdb(const geomlib_mcgp_scene *scene, const geomlib_mcgp_problem *problem,
                                const geomlib_mcgp_params *params, float cell, uint32_t levels,
                                float refine_band, float background, void *tvdb_grids_out);

/**
 * Boundary value caching (after Miller, Sawhney, Crane, Gkioulekas,
 * "Boundary Value Caching for Walk on Spheres", 2023). Walks are spent once,
 * at `samples` stratified boundary points y_j (split between the Dirichlet
 * and Neumann meshes by area):
 *  - Dirichlet: u = g known, q ≈ ∂u/∂n from the WoS gradient at y − δn and
 *    y − 2δn, Richardson-extrapolated (2q(δ) − q(2δ)) to remove the O(δ)
 *    offset bias, except where a Neumann face cuts the gradient ball;
 *  - Neumann: q = h known, u ≈ u(y − δn) + δh from ordinary walks.
 * With a source, about 4 × `samples` jittered interior points carry the volume
 * quadrature of ∫ G f. Afterwards u anywhere inside is the representation
 * formula for −Δu + σu = f, with no walks:
 *
 *   u(x) = c + Σ_j w_j [G_λ q_j − u_j ∂G_λ/∂n_y + c ∂G_0/∂n_y] + Σ_k G_λ w_k f_k,
 *
 * G_λ = e^{−λr}/(4πr), λ = √σ, and c the value at the closest boundary point
 * (g there on Dirichlet, the nearest cached u on Neumann). Adding c with the
 * Laplace double layer (∫∂G_0/∂n = −1) cancels the strongest singularity.
 *
 * Normals: Dirichlet sides are classified with the winding number (samples
 * with no clear interior side are dropped); Neumann normals must point out
 * of the domain, as for the solver. `offset` δ = 0 selects 0.02 × bounding
 * diagonal and must stay below the local feature size. params->walks is the
 * walk count per probe (Dirichlet samples use two gradient probes).
 * Evaluation uses a Barnes-Hut tree (O(log N) per point for θ > 0) and is
 * deterministic.
 */
typedef struct geomlib_mcgp_bvc geomlib_mcgp_bvc;

geomlib_mcgp_bvc *geomlib_mcgp_bvc_build(const geomlib_mcgp_scene *scene,
                                         const geomlib_mcgp_problem *problem,
                                         const geomlib_mcgp_params *params,
                                         size_t samples, float offset);

/**
 * As geomlib_mcgp_bvc_build with a median-of-means estimator for the
 * Dirichlet normal derivative: the walk budget is split into
 * `robust_groups` independent groups. Samples whose gradient ball is cut by
 * the Neumann boundary take the median of the group estimates, others their
 * mean (0 = automatic: one group per 32 walks, at most 4; 1 = plain mean;
 * 2..64 explicit).
 *
 * Measured on the mixed cube (u = x + y, 12288 samples, 128 walks, 8 seeds):
 * mean error 7.5% with 1 group, 6.3% with a pure median of 4 groups and 6.9%
 * with the hybrid over 4 seeds. The smooth-sphere error regressed from 0.9%
 * to 4.6% with a pure median. The heavy-tailed q bias near Neumann edges is
 * therefore not fixed by robust averaging; the API stays for experiments.
 */
geomlib_mcgp_bvc *geomlib_mcgp_bvc_build_ex(const geomlib_mcgp_scene *scene,
                                            const geomlib_mcgp_problem *problem,
                                            const geomlib_mcgp_params *params,
                                            size_t samples, float offset,
                                            uint32_t robust_groups);
int geomlib_mcgp_bvc_eval(const geomlib_mcgp_bvc *cache, const geomlib_vec3 *points, size_t n,
                          float *values, unsigned num_threads);

/**
 * As geomlib_mcgp_bvc_eval with an explicit Barnes-Hut opening angle: a tree
 * node of radius ρ whose centroid is at distance D from x is summed through
 * a second-order Taylor expansion of its moments when ρ < θ D. The error
 * falls about as θ²: on the unit sphere, 1.7% relative at θ = 0.5, 0.5% at
 * θ = 0.25 and 0.2% at θ = 0.15. θ = 0 gives the exact sum.
 * geomlib_mcgp_bvc_eval uses θ = 0.25.
 */
int geomlib_mcgp_bvc_eval_ex(const geomlib_mcgp_bvc *c, const geomlib_vec3 *pts, size_t n, float *values,
                             unsigned num_threads, float theta);
/** Cached boundary samples (positions, outward normals, u, ∂u/∂n); count returned. */
size_t geomlib_mcgp_bvc_samples(const geomlib_mcgp_bvc *cache, const geomlib_vec3 **positions,
                                const geomlib_vec3 **normals, const float **dirichlet,
                                const float **flux);
void geomlib_mcgp_bvc_free(geomlib_mcgp_bvc *cache);

#ifdef __cplusplus
}
#endif
#endif
