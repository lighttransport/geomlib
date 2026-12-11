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

#ifdef __cplusplus
}
#endif
#endif
