# Contract: Monte Carlo PDE solvers (Walk on Spheres / Walk on Stars)

**Status:** implemented (Wave 4).

## Source (papers only)

- Rohan Sawhney, Keenan Crane, "Monte Carlo Geometry Processing: A Grid-Free
  Approach to PDE-Based Methods on Volumetric Domains", SIGGRAPH 2020.
- Rohan Sawhney, Bailey Miller, Ioannis Gkioulekas, Keenan Crane, "Walk on
  Stars: A Grid-Free Monte Carlo Method for PDEs with Neumann Boundary
  Conditions", SIGGRAPH 2023.
- Mervin E. Muller, "Some Continuous Monte Carlo Methods for the Dirichlet
  Problem", Ann. Math. Statist. 1956.

## Specification

Solves `Δu − σu = −f` in Ω with `u = g` on the Dirichlet mesh and
`∂u/∂n = h` on the optional Neumann mesh (outward winding).

- Step radius `R = min(d_Dirichlet, d_silhouette)`. Silhouette edges are
  boundary edges and edges whose faces face x with opposite signs. Edge-on
  faces count as silhouette, which is conservative: a smaller R is still a
  valid star radius.
- Next point: a uniform direction (the inward hemisphere on the Neumann
  boundary), ray cast against the Neumann mesh up to R.
- Source: radius sampled with CDF `3t² − 2t³` (pdf ∝ r²G), weight `R²/6`.
- Screening: sphere-step weight `λR/sinh λR`. A boundary-hit weight
  `(λt cosh λ(R−t) + sinh λ(R−t))/sinh λR` comes from `−∂G_σ/∂r`. The source
  weight is multiplied by `G_σ/G_0`.
- Neumann data: one area sample per step, weighted by `A·G_R(|z−x|)·h`,
  doubled on the boundary (α = 1/2).
- Gradient: antithetic first step on a ball free of any boundary, scaled by
  λ/i₁(λR) (3/R for σ = 0, i₁(z) = (z cosh z − sinh z)/z²), plus
  the source gradient. The source gradient samples |y−x| with pdf ∝ 1 − (r/R)³
  and has weight 3R/4 times the screened/Laplace kernel ratio.
- Termination: within ε of the Dirichlet boundary, or at the step cap, where
  the walk takes g at the closest Dirichlet point (biased).

## API

`geomlib_mcgp_scene_create/free`, `geomlib_mcgp_solve`,
`geomlib_mcgp_solve_gradient`, `geomlib_mcgp_solve_grid` (adaptive multi-level
cell-centre evaluation, refined near the boundary),
`geomlib_mcgp_silhouette_distance`, `geomlib_mcgp_dirichlet_distance`.
Parallel over query points; PCG32 stream per point, so results do not depend
on the thread count. Rays use geomlib_accel (lightrt when built in).

## Acceptance

`tests/test_mcgp.cpp`, each check within 4 standard errors plus a geometric
tolerance:
- harmonic `x² − y² + z` on a sphere;
- Poisson `1 − |x|²` with f = 6;
- screened `exp(λx)`;
- gradients of both;
- mixed boundary conditions on a cube: `u = x` with insulated sides, and
  `u = x + y` with ±1 flux;
- the silhouette distance of an open box;
- determinism across thread counts.

## Lean target

Not applicable (stochastic estimator).

## WASM

Yes (single-threaded; builtin BVH).

## Boundary value caching

After Miller, Sawhney, Crane, Gkioulekas, "Boundary Value Caching for Walk on
Spheres", SIGGRAPH 2023. Supported only for Laplace problems with a closed
Dirichlet boundary.

- **Build.** Take N area-uniform boundary samples y_j. Each normal is
  oriented outward by classifying y ± δn with the winding number; samples
  with no clear interior side are dropped. The cached normal derivative is
  q_j = ∇u(y_j − δn_j)·n_j, using the WoS gradient estimator with
  params->walks antithetic pairs.
- **Evaluate.**
  u(x) = g(p) + (A/N) Σ_j [G q_j − (g_j − g(p)) ∂G/∂n_y], with
  G = 1/(4π|x − y|) and p the closest boundary point. Subtracting g(p) uses
  ∫∂G/∂n_y = −1 and removes one order of the kernel singularity.
- **Accuracy.** Per-sample q is noisy, and the noise only weakly depends on δ,
  because walks started near the boundary have variance proportional to their
  distance from it. The formula averages it over N, so accuracy is set by
  N × walks, independent of the number of evaluation points.
- **Variance reduction.** Boundary samples are systematic along the area
  CDF, uᵢ = (i + ξᵢ)/N, with triangles in Morton order, so consecutive
  area slices are spatially adjacent and the samples cover the surface
  evenly.
  - With exact q, the quadrature error dropped from 2.07% to 0.24% RMS.
    Before this change the quadrature error, not the q noise, dominated.
  - Gradient pairs share their random stream, which correlates the two
    paths: q RMS went from 0.86 to 0.75.
  - Tried and rejected: second-order finite differences for q (1.7x
    noisier), and point-reflected partner walks (decorrelate near the
    boundary).
  - Net effect at 8192 samples × 128 walks: evaluation error went from 2.2%
    to 0.8% RMS.
- **Default δ** = 0.02 × diagonal. Measured on the unit sphere: about 0.8% RMS (2% before the variance reduction)
  for N = 8192 with 128 walks.
- **Cost.** For 16,384 points, BVC took 6.7 s at 2.2% RMS error; direct WoS
  with 512 walks per point took 28.8 s at 4.3%.

## Silhouette query

The edge BVH stores, per node, a normal cone over the faces adjacent to its
edges, plus a flag for open-boundary edges, which are always silhouettes.

A node is skipped when the view cone from x to its box, and the normal cone,
show every face strictly from the same side. Skipping also requires
D·sin(margin) > 2·plane_tol, so it never contradicts the edge-on tolerance of
the exact test. Results are identical to the exhaustive search.

Measured on a 65k-triangle Neumann sphere: 0.1 → 54k queries/s. On a wavy
sphere: 0.1 → 6.3k queries/s.

The traversal recurses instead of dropping children when its stack fills.
