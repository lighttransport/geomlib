# Contract: 2D Monte Carlo PDE solver (walk on circles / Walk on Stars)

**Status:** implemented (Wave 4).

## Source (papers only)

- Mervin E. Muller, "Some Continuous Monte Carlo Methods for the Dirichlet
  Problem", Ann. Math. Statist. 1956.
- Rohan Sawhney, Keenan Crane, "Monte Carlo Geometry Processing", SIGGRAPH 2020.
- Rohan Sawhney, Bailey Miller, Ioannis Gkioulekas, Keenan Crane, "Walk on
  Stars", SIGGRAPH 2023.
- M. Abramowitz, I. Stegun, "Handbook of Mathematical Functions", 9.8.1–9.8.8
  (polynomial approximations of I₀, I₁, K₀, K₁).

## Problem

−Δu + σu = f in a planar domain bounded by polylines; u = g on Dirichlet
segments, ∂u/∂n = h on Neumann segments (n outward; the domain lies to the
left of each Neumann segment).

## Estimators

- Circle step of radius R = min(Dirichlet distance, silhouette distance):
  weight 1/I₀(λR), λ = √σ.
- Source: r/R drawn with density 4u ln(1/u) (rejection, bound 4/e). Weight
  R²/4 · G_σ(r)/G₀(r), with 2πG₀ = ln(R/r) and
  2πG_σ = K₀(λr) − K₀(λR) I₀(λr)/I₀(λR).
- Neumann hit at t < R: weight λt (K₁(λt) + K₀(λR) I₁(λt)/I₀(λR)). This is 1
  for σ = 0 and equals 1/I₀(λR) at t = R, by the Wronskian. Rays are cast to
  R(1 + 1e-4), so a segment tangent to the circle counts as a hit. Hit points
  snap onto the segment.
- Neumann flux: one length sample per step, weight (on boundary: ×2)
  L · G_σ(|z − x|) · h(z), visible samples only.
- Termination: within ε (default 1e-3 × bounding diagonal) of the Dirichlet
  boundary, or at the step cap, where the nearest Dirichlet value is used.

## Gradient

`geomlib_mcgp2d_solve_gradient` uses an antithetic first step on the largest
disk free of any boundary: ∇u ≈ (c/2)(u(x+Rω) − u(x−Rω))ω.

- c = λ/I₁(λR). The circle mean of e^{λR cos θ}cos θ is I₁(λR), and c → 2/R
  as λ → 0.
- Source gradient: the gradient kernel of the disk Green's function at the
  centre is k₀(r) = (1/r − r/R²)/(2π), the free-space term minus the image
  term. Its screened version is k_σ = λ[K₁(λr) − K₁(λR)I₁(λr)/I₁(λR)]/(2π).
  It vanishes on the circle and tends to k₀ as λ → 0.
- r/R is drawn with density ∝ 1 − t² by rejection; the weight is
  2R/3 · k_σ/k₀.
- With 131k walks the four test problems converge to within 0.01 of the
  analytic gradients.

## Geometry

- Segment BVH: median split, at most 4 segments per leaf. Exact closest
  point, first ray hit.
- Silhouette points: polyline endpoints and non-manifold vertices, plus
  vertices whose two segments see x from opposite sides.
  - Up to 1024 vertices, the search is a linear scan.
  - Beyond that, a vertex BVH is searched nearest-first. Each node carries a
    cone of its incident segment normals. A node is skipped when the view
    cone from x and the normal cone prove every segment sees x from the same
    side, with a 1e-3 rad slack.
  - Angles are computed with atan2, which stays accurate near 0, unlike acos.
  - Results equal the linear scan; this is regression-tested on a
    20k-vertex wavy curve. At 100k vertices, queries go from 1.6k to about
    20k per second.

## Error and bias

- Statistical error is reported as the standard error per point.
- The ε shell gives an O(ε) bias. Example: about −0.003 for the Poisson
  test with ε = 2e-3.
- The polygon approximation of curved boundaries adds the sagitta error.
- Results are deterministic per seed for any thread count.

## Tests

`tests/test_mcgp2d.cpp` checks:

- the Bessel functions against reference values and the Wronskian;
- the Laplace, Poisson, screened, and screened-Poisson problems on a
  512-gon disk;
- a mixed problem, u = x + y on the unit square with Neumann top and bottom;
- determinism across thread counts;
- invalid input.

Set `W=<walks>` for high-precision runs.

## Boundary Value Cache (BVC)

**Status:** implemented; < 1% mean relative error at N = 2048 samples.

The 2D BVC mirrors the 3D BVC structure (`geomlib_mcgp_bvc`) with 2D Green's
functions. The API is declared in `geomlib_mcgp2d.h`:

- `geomlib_mcgp2d_bvc_build()` -- build cache with boundary samples
- `geomlib_mcgp2d_bvc_build_ex()` -- as above with diagnostic overrides
  (exact boundary data, for tests)
- `geomlib_mcgp2d_bvc_eval()` -- evaluate u at points using cached samples
- `geomlib_mcgp2d_bvc_free()` -- free cache
- `geomlib_mcgp2d_bvc_samples()` -- retrieve boundary samples

The implementation includes:
- Stratified boundary sampling by arc length on segments; samples lie on the
  boundary and carry weight L/N per boundary set (Dirichlet and Neumann are
  sampled separately)
- Outward normals: Neumann ones from the domain-on-the-left convention,
  Dirichlet ones oriented with an even-odd inside test
- Dirichlet q from a one-sided difference against the exact boundary value,
  q ≈ (g − u(x − δn))/δ; Neumann u from u(x − δn) + δq. The probe distance is
  shrunk near Neumann edges
- Barnes-Hut tree with second-order moments and error bounds; θ = 0.2 is
  recommended, θ = 0 gives exact summation
- Evaluation with the 2D representation formula u(x) = ∫G q − ∫∂G/∂n u, plus
  the c(1 + ∫∂G/∂n) control variate for the Laplace kernel
- 2D Green's functions: G = K₀(λr)/(2π), ∂G/∂n = λK₁(λr)(n·d)/(2πr)
- Source quadrature via 2D jittered grid

Measured in `test_mcgp2d` on analytic circle and mixed square cases:
- formula + quadrature with exact boundary data, θ = 0: ≤ 0.1% at N = 512
- adding the Barnes-Hut tree at θ = 0.2: ≤ 1% at N = 2048
- full pipeline (walk-estimated boundary data), N = 2048, 512 walks,
  θ = 0.2: < 1% on the circle cases, 1.3% on the mixed square
  (walk-estimator limited)

