/**
 * @file geomlib_mcgp2d.h
 * @brief Grid-free Monte Carlo PDE solver in 2D: walk on circles / Walk on
 *        Stars over polyline boundaries.
 *
 * Solves  -Δu + σu = f  in a planar domain bounded by polylines, with
 * Dirichlet data u = g on one set of segments and Neumann data ∂u/∂n = h on
 * another (n the outward normal). The 2D counterpart of geomlib_mcgp.h, with
 * the same estimators:
 *  - circle step: u(x) = E[u(x + Rω)] / I₀(λR) + ∫ G_σ f, λ = √σ;
 *  - source: |y − x| sampled from the Laplace disk Green's function
 *    G₀(r) = ln(R/r)/(2π) (∫G₀ = R²/4), reweighted by G_σ/G₀ with
 *    G_σ(r) = (K₀(λr) − K₀(λR) I₀(λr)/I₀(λR)) / (2π);
 *  - Neumann: star-shaped steps of radius min(Dirichlet distance, silhouette
 *    distance); a step ray that hits a Neumann segment at t < R stops there
 *    with weight λt (K₁(λt) + K₀(λR) I₁(λt)/I₀(λR)) (1 for σ = 0), and the
 *    flux enters by length-sampling the Neumann segments.
 *
 * Segment orientation: Neumann segments (a, b) have outward normal
 * (b − a)⊥ = (dy, −dx)/|b − a|, i.e. the domain lies to the left (outer
 * boundary counter-clockwise, holes clockwise). Dirichlet orientation is
 * free. Silhouette points are polyline endpoints and vertices whose two
 * segments face x with opposite orientation.
 *
 * Bessel functions use the Abramowitz & Stegun 9.8.1–9.8.8 polynomial
 * approximations. Walks are independent; point i uses PCG32 stream
 * (seed, i), so results do not depend on the thread count.
 *
 * References (clean-room, from the papers only): Muller 1956; Sawhney &
 * Crane 2020; Sawhney, Miller, Gkioulekas, Crane 2023 (Walk on Stars).
 */
#ifndef GEOMLIB_MCGP2D_H
#define GEOMLIB_MCGP2D_H

#include <stddef.h>
#include <stdint.h>

#include "geomlib_linalg.h"
#include "geomlib_mcgp.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct geomlib_mcgp2d_scene geomlib_mcgp2d_scene;

typedef float (*geomlib_mcgp2d_field_fn)(geomlib_vec2 x, void *user);
typedef float (*geomlib_mcgp2d_flux_fn)(geomlib_vec2 x, geomlib_vec2 n, void *user);

typedef struct geomlib_mcgp2d_problem {
    geomlib_mcgp2d_field_fn dirichlet; /* g, required */
    geomlib_mcgp2d_flux_fn neumann;    /* h, NULL = 0 */
    geomlib_mcgp2d_field_fn source;    /* f, NULL = 0 */
    float screening;                   /* σ >= 0 */
    void *user;
} geomlib_mcgp2d_problem;

/**
 * Build a scene; vertex and segment arrays are copied. Segments are index
 * pairs into the matching vertex array. Dirichlet segments are required;
 * Neumann ones are optional (count 0).
 */
geomlib_mcgp2d_scene *geomlib_mcgp2d_scene_create(const geomlib_vec2 *dirichlet_vertices,
                                                  size_t dirichlet_vertex_count,
                                                  const uint32_t *dirichlet_segments,
                                                  size_t dirichlet_segment_count,
                                                  const geomlib_vec2 *neumann_vertices,
                                                  size_t neumann_vertex_count,
                                                  const uint32_t *neumann_segments,
                                                  size_t neumann_segment_count);
void geomlib_mcgp2d_scene_free(geomlib_mcgp2d_scene *scene);

float geomlib_mcgp2d_dirichlet_distance(const geomlib_mcgp2d_scene *scene, geomlib_vec2 x);
/** FLT_MAX without Neumann segments. */
float geomlib_mcgp2d_silhouette_distance(const geomlib_mcgp2d_scene *scene, geomlib_vec2 x);

/** Estimate u at n interior points (mean; optional standard error). */
int geomlib_mcgp2d_solve(const geomlib_mcgp2d_scene *scene, const geomlib_mcgp2d_problem *problem,
                         const geomlib_mcgp_params *params, const geomlib_vec2 *points, size_t n,
                         float *values, float *stderr_out);

/**
 * Estimate ∇u at n interior points: antithetic first step on the largest
 * disk free of any boundary, ∇u ≈ (c/2)(u(x+Rω) − u(x−Rω))ω with
 * c = λ/I₁(λR) (2/R for σ = 0), plus the source gradient: |y − x| drawn with
 * density ∝ 1 − (r/R)², weight 2R/3 times the screened/Laplace ratio of the
 * kernel λ[K₁(λr) − K₁(λR)I₁(λr)/I₁(λR)] vs 1/r − r/R². params->walks
 * antithetic pairs per point.
 */
int geomlib_mcgp2d_solve_gradient(const geomlib_mcgp2d_scene *scene,
                                  const geomlib_mcgp2d_problem *problem,
                                  const geomlib_mcgp_params *params, const geomlib_vec2 *points,
                                  size_t n, geomlib_vec2 *gradients);

/** Modified Bessel functions (A&S 9.8), exposed for testing. x > 0 for K. */
double geomlib_bessel_i0(double x);
double geomlib_bessel_i1(double x);
double geomlib_bessel_k0(double x);
double geomlib_bessel_k1(double x);

/* -------------------------------------------------------------------------
 * Boundary value cache (BVC) in 2D: cache boundary samples and evaluate u at
 * many points without repeated walks. The 2D counterpart of geomlib_mcgp_bvc.
 * ------------------------------------------------------------------------- */

typedef struct geomlib_mcgp2d_bvc geomlib_mcgp2d_bvc;

/**
 * Build a BVC: sample the boundary, estimate u and q (normal derivative) at
 * each sample, and build a Barnes-Hut tree for fast evaluation. samples is
 * the total number of boundary samples (split between Dirichlet and Neumann
 * proportional to arc length). offset is the probe distance for gradient
 * estimation (0 = 2% of bounding box diagonal).
 */
geomlib_mcgp2d_bvc *geomlib_mcgp2d_bvc_build(const geomlib_mcgp2d_scene *scene,
                                             const geomlib_mcgp2d_problem *problem,
                                             const geomlib_mcgp_params *params,
                                             size_t samples, float offset);

/**
 * Diagnostic options for geomlib_mcgp2d_bvc_build_ex. The exact-data
 * overrides let tests separate the walk estimator error (q from gradients,
 * u from walks) from quadrature and representation-formula error. Every
 * field may be NULL for the default behavior.
 */
typedef struct geomlib_mcgp2d_bvc_opts {
    /** Exact gradient: when set, q = grad(x) · n on Dirichlet samples. */
    geomlib_vec2 (*exact_grad)(geomlib_vec2 x, void *user);
    /** Exact boundary value: when set, replaces u on every sample. */
    float (*exact_u)(geomlib_vec2 x, geomlib_vec2 n, int is_neumann, void *user);
    void *user;
} geomlib_mcgp2d_bvc_opts;

/**
 * As geomlib_mcgp2d_bvc_build, with diagnostic overrides. opts == NULL is
 * identical to geomlib_mcgp2d_bvc_build.
 */
geomlib_mcgp2d_bvc *geomlib_mcgp2d_bvc_build_ex(const geomlib_mcgp2d_scene *scene,
                                               const geomlib_mcgp2d_problem *problem,
                                               const geomlib_mcgp_params *params,
                                               size_t samples, float offset,
                                               const geomlib_mcgp2d_bvc_opts *opts);

/** Free a BVC. */
void geomlib_mcgp2d_bvc_free(geomlib_mcgp2d_bvc *cache);

/**
 * Evaluate u at n points using the cached boundary samples and Barnes-Hut
 * tree. theta is the opening angle (0 = exact sum, 0.2 recommended). Returns
 * GEOMLIB_MCGP_SUCCESS or an error code.
 */
int geomlib_mcgp2d_bvc_eval(const geomlib_mcgp2d_bvc *cache, const geomlib_vec2 *points, size_t n,
                            float *values, float theta);

/** Retrieve the boundary samples (positions, normals, optional u and q). */
size_t geomlib_mcgp2d_bvc_samples(const geomlib_mcgp2d_bvc *cache, const geomlib_vec2 **pos,
                                  const geomlib_vec2 **nrm, const float **u, const float **q);

#ifdef __cplusplus
}
#endif
#endif
