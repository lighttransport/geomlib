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
Spheres", SIGGRAPH 2023. It supports the full problem −Δu + σu = f, with
Dirichlet and Neumann boundaries. A Dirichlet mesh and a callback are
required.

- **Build.** Take N boundary samples, split between the Dirichlet and Neumann
  meshes by area. Each sample y_j stores both u_j and q_j = ∂u/∂n:
  - **Dirichlet samples.** u_j = g is known. The normal is oriented outward
    by classifying y ± δn with the winding number, and samples with no
    clear interior side are dropped. q_j is the WoS gradient at y − δn and
    at y − 2δn, Richardson-extrapolated as 2q(δ) − q(2δ). This removes the
    O(δ) bias of probing inside the domain: for u = 1 − |x|², the mean q
    goes from −1.86 to −2.007, against an exact −2.
  - **Exception:** Richardson is skipped where a Neumann face is closer
    than 2δ. There the gradient ball is small and the 2a − b combination
    amplified its noise: the mixed-cube error went from 3.3% to 17%.
  - **Neumann samples.** q_j = h is known, and the outward face normal is
    used. u_j ≈ u(y − δn) + δh, from ordinary walks.
  - **Source.** A jittered interior grid of about 4N cells is kept where the
    winding number says inside. Each kept cell stores h³ f. These points
    cost no walks. Using 4N rather than N halves the Poisson error; 16N
    gains nothing more.
- **Evaluate.**
  u(x) = c + Σ_j w_j [G_λ q_j − u_j ∂G_λ/∂n_y + c ∂G_0/∂n_y] + Σ_k G_λ h³f_k
  - G_λ = e^{−λr}/(4πr), λ = √σ, and
    ∂G_λ/∂n_y = n·(x−y)(1+λr)e^{−λr}/(4πr³).
  - c is g at the closest Dirichlet point, or the nearest cached u when a
    Neumann face is closer.
  - The added Laplace double layer integrates to −1, so the c term cancels
    the strongest singularity. This holds for any σ, because only G_0 is
    used for it.
- **Accuracy.** Per-sample q is noisy, and the noise only weakly depends on
  δ, because walks started near the boundary have variance proportional to
  their distance from it. The formula averages that noise over N, so
  accuracy is set by N × walks and does not depend on the number of
  evaluation points.
- **Variance reduction.**
  - Boundary samples are systematic along the area CDF, uᵢ = (i + ξᵢ)/N,
    with triangles in Morton order. Consecutive area slices are then
    spatially adjacent, so the samples cover the surface evenly. With exact
    q, the quadrature error dropped from 2.07% to 0.24% RMS.
  - Gradient pairs share their random stream, which correlates the two
    paths.
  - Tried and rejected: second-order finite differences of walk means for q
    (1.7x noisier), and point-reflected partner walks.
- **Measured** at the default δ = 0.02 × diagonal. Errors are relative RMS,
  given as the range over 8 seeds:

  | Problem | Domain | N | Walks | Error |
  |---|---|---|---|---|
  | Harmonic | Unit sphere | 8192 | 128 | 0.7–1.5% |
  | Screened e^{1.5x} | Unit sphere | 8192 | 64 | 0.6–0.9% |
  | Poisson 1 − \|x\|² | Unit sphere | 8192 | 64 | 1.8–5.1% |
  | Screened Poisson | Unit sphere | 8192 | 64 | 1.3–2.0% |
  | Mixed x + y (4 Neumann faces) | Cube | 12288 | 128 | 4.9% |

- **Mixed problems: adaptive offset near Neumann edges.** The mixed case was
  previously dominated by heavy-tailed Dirichlet q estimates near Neumann
  edges (error 7.5% mean, worst 11.5% over 8 seeds). The root cause was the
  uniform offset: when a Neumann face was within 2δ of the probe point,
  Richardson extrapolation was skipped, leaving only the biased single-probe
  estimate.
  - **Solution.** For each Dirichlet sample, compute an adaptive offset
    δ_i = min(δ, 0.5 d_N) where d_N is the distance to the Neumann boundary.
    This keeps the gradient ball clear of the Neumann face. Richardson
    extrapolation is skipped only when δ_i < 0.5 δ (the sample is so close to
    the Neumann edge that the offset had to be shrunk by more than 50%).
  - **Result.** Mean error over 8 seeds reduced from 7.5% to 4.9%. Replacing
    q with exact values still brings the error from 9.5% to 2.0%, confirming
    the q estimator is the limiting factor. The adaptive offset is the default
    in `geomlib_mcgp_bvc_build`; no API change.
  - Median-of-means over walk groups (`geomlib_mcgp_bvc_build_ex`) remains
    available for experiments but is not the default: the median is biased for
    the skewed q distribution and regressed the smooth-sphere error from 0.9%
    to 4.6% when applied everywhere.
- **Cost.** Each Dirichlet sample needs two gradient probes, and each
  Neumann sample one value probe.
- **Evaluation (Barnes–Hut).** Boundary and volume samples go into one
  binary tree, split at the midpoint of the longest axis with 8 items per
  leaf.
  - Each node stores second-order moments about its centroid: Σ s,
    Σ s δ, Σ s δδᵀ, Σ wun, Σ wun δᵀ, Σ wn and Σ wn δᵀ, with δ = y − c.
  - A node of radius ρ at distance D is expanded when ρ < θD, using
    ∇_y G = dF and Hess_y G = −F I + H₂ ddᵀ, where
    F = k(1 + λr)e^{−λr}/r³ and H₂ = k e^{−λr}(λ²r² + 3λr + 3)/r⁵.
  - `geomlib_mcgp_bvc_eval` uses θ = 0.25. `geomlib_mcgp_bvc_eval_ex`
    takes θ, and θ = 0 gives the exact sum.
  - The neighbouring Neumann value c is found by a branch-and-bound
    nearest-neighbour search on the same tree.
- **Measured** on the unit sphere, 100k points, 32 threads:

  | θ | Time, N = 8192 | Time, N = 65536 | Error vs exact sum |
  |---|---|---|---|
  | 0 (exact) | 1.48 s | 10.3 s | 0 |
  | 0.5 | 0.18 s | 0.17 s | 1.6% |
  | 0.25 | 0.30 s | 0.36 s | 0.44–0.52% |
  | 0.15 | 0.53 s | 0.81 s | 0.17–0.23% |

  **Adaptive theta.** Each node stores an error bound (Frobenius norm of
  second-order moments) computed during tree build. The opening criterion
  scales θ down for nodes with large error bounds: θ_eff = θ / (1 + ‖M₂‖),
  where ‖M₂‖ is the error bound. This brings the θ = 0.5 error from 1.7% to
  1.6% on the unit sphere test. The improvement is modest because the
  double-layer remainders on curved surfaces are systematic (same sign), not
  random; adaptive θ cannot fully cancel them. For accuracy-critical
  applications, use θ ≤ 0.25. Full third-order moments would bring the error
  to O(θ³) but triple the moment storage; not implemented.

  The error falls about as θ², not θ³. The double-layer remainders of a
  curved surface all have the same sign and accumulate. Each node's
  expansion was checked against its exact sum: single layers agree to
  about 0.1%, double layers to 3–6% at ρ/D ≈ 0.35.

## Performance: batched walks and the point-query bound

A wavefront rewrite was benchmarked: each thread would advance 64 walks
together and issue their distance queries as a batch. The keep-or-drop bar
was 1.5x. Setup: unit sphere with 261k triangles, lightrt backend.

- **Profile.** 94.6% of solve time is in `lrt_tri_closest_point_bound`
  (measured before the pruning change below). Throughput is 5.0k walks/s on
  one thread and 97k walks/s on 32 threads, at about 18 steps per walk.
- **Query order.** The same 346k recorded walk queries were replayed in
  per-walk order and in 64-wide wavefront order: 11.4 µs vs 11.2 µs per
  query, a 1.01x difference. Batching alone only reorders queries.
- **SIMD point-query batch.** `lrt_tri_closest_point_bound_batch` queries
  four points per shared BVH traversal (per-lane box and point-triangle
  tests vectorized, shared stack). On coherent packets (points within a
  small neighbourhood) it is 1.4x on the 12k-triangle sphere and 2.0x on
  the 196k-triangle sphere at ratio 0.9, measured against four scalar
  queries. Packets whose points diverge across the surface are slower
  (0.4-0.9x), because each leaf is then tested for lanes that do not need
  it. The walk is not rewired: its trajectories diverge after a few steps
  and its RNG streams are sequential per point, so batching would change
  every sample for a marginal gain.
- **Pruning at ratio^2 * best.** The lightrt bound query used to prune nodes
  at `best`, so from inside a closed surface nearly every node stayed in play
  (box distance converges to the true distance from below). It now prunes
  at `ratio^2 * best` and reports `ratio^2 * best`, which still satisfies
  `ratio^2 d^2 <= bound <= d^2`. Deep-inside queries at ratio 0.9 on the
  196k-triangle sphere drop from 287 µs to 7.2 µs per query (scalar, one
  thread); on the 12k sphere from 53 µs to 7.4 µs. `test_mcgp` runs 11%
  faster end to end (58.2 s → 51.6 s). The cost is a step radius up to
  1/ratio^2 smaller, so the number of walk steps grows; on the mcgp
  fixtures the net effect is a win, and the ratio stays 0.9 by default.
  The builtin BVH keeps `best` pruning: its BVC eval accuracy check
  regressed at ratio^2 pruning in the serial build.
- **Lower-bound ratio.** End-to-end walk time for ratios 0.95, 0.9, 0.7,
  0.5 and 0.3 was 4.24, 4.13, 3.94, 3.67 and 3.50 s (before the pruning
  change). Cheaper queries mean more steps (18 → 43), so the best case is
  1.2x. The default stays at 0.9.
- **Conclusion.** The cost is the query itself. The pruning change is the
  large win; the SIMD batch is a modest win that the walk cannot use
  because its sample paths diverge.

## tinyvdb export

This needs `GEOMLIB_HAVE_TINYVDB`. Without it, the functions return
`GEOMLIB_MCGP_ERROR_UNAVAILABLE`.

- **One tree per refinement level.** Level l has cell size h = cell/2^l.
  Levels overlap, because a refined cell's parent stays at the coarser
  level, so separate trees keep the data lossless. Resampling into the
  finest tree would not.
- **Coordinates.** A voxel's index ijk is the sample's integer coordinate at
  its level. Its world position is origin + (ijk + 0.5)h.
- **`geomlib_mcgp_grid_to_vdb_sparse`** appends one level to a
  `tvdb_sparse_grid`. It sets the voxel size to h and the origin to the
  voxel-0 centre.
- **`geomlib_mcgp_grid_to_vdb`** builds a float 5/4/3 `tvdb_grid_t`. Free it
  with `tvdb_grid_destroy_owned`. The template is the level set of one
  small triangle, the same approach as the TSDF exporter. Its transform
  maps index i to i·h, so add origin + h/2 to get world positions.
- **`geomlib_mcgp_solve_grid_vdb`** runs `solve_grid` and fills
  `levels + 1` trees.
  - `solve_grid` already produces a sparse sample list, so no dense array
    is materialized at any point.
  - Values read back with `tvdb_grid_to_sparse_ex` are bit-identical to
    the grid samples (tested).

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
