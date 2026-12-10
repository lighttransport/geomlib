# Contract: Continuous collision detection

**Status:** implemented.

## 1. Bibliographic source (papers only)

- X. Provot, "Collision and self-collision handling in cloth model dedicated
  to design garments", Graphics Interface 1997 (coplanarity cubic).
- B. Wang, Z. Ferguson, T. Schneider, X. Jiang, M. Attene, D. Panozzo,
  "A Large-scale Benchmark and an Inclusion-based Algorithm for Continuous
  Collision Detection", ACM TOG 40(5), 2021 (multilinear inclusion, time-
  ordered conservative subdivision).
- B. Mirtich, "Impulse-based Dynamic Simulation of Rigid Body Systems", PhD
  thesis, UC Berkeley 1996; X. Zhang, M. Lee, Y. J. Kim, "Interactive
  continuous collision detection for non-convex polyhedra", Visual Computer
  2006 (conservative advancement bound).

No CGAL, libigl, Geogram, Bullet, FCL or libccd source was consulted.

## 2. Specification

- Primitives move linearly over t ∈ [0,1]. VF: `F = p − (a + u(b−a) +
  v(c−a))`, u,v ≥ 0, u+v ≤ 1. EE: `F = a0 + u(a1−a0) − b0 − v(b1−b0)`.
- Zero thickness: the coplanarity cubic `det(x1−x0, x2−x0, x3−x0)(t)` is
  written in Bernstein form (coefficient k = mean of the determinant over
  endpoint assignments with k "t=1" factors) and subdivided by de Casteljau;
  an interval is dropped only if all 4 coefficients exceed `1e-12 L³` with one
  sign. Near-zero cubics (parallel/coplanar motion) keep the whole interval.
- Inside the kept intervals F is multilinear in (t,u,v), so its exact per-
  component range over a box is spanned by the 8 corners. Boxes whose range
  misses `[−(δ+ε), δ+ε]³` are discarded; survivors are processed in order of
  lower t (ties: deeper first). Accept when the time span ≤ time_tolerance and
  either a domain point at the box's end time is within the cube δ+dtol
  (certificate) or the (u,v) extent ≤ dtol. Reported TOI = box lower t.
- Guarantee: never later than the earliest true contact (no root can be in a
  discarded box); at most ~time_tolerance earlier than a cube-metric contact
  (Euclidean distance ≤ √3 δ). Budget exhaustion reports the earliest
  unresolved time (conservative).
- Mesh–mesh: swept triangle AABBs (padded δ/2), sort-and-sweep on x, then
  all 6 VF and 9 EE pairs per overlapping triangle pair, pruned by the best
  TOI so far.
- Conservative advancement: constant linear velocity and rotation vector per
  shape over [0,1]; step `Δt = (d − δ)/μ`, `μ = (vA − vB)·n + |ωA| rA +
  |ωB| rB` with rA, rB the shape bound radii. Stops when `d − δ ≤ dtol`
  (hit), μ ≤ 0 or t > 1 (no hit).

## 3. Derivation notes

Bernstein coefficients follow from multilinearity of the determinant in its
three linear factors. No tables.

## 4. API

`geomlib_ccd_options_default`, `geomlib_ccd_coplanarity_intervals`,
`geomlib_ccd_vertex_face`, `geomlib_ccd_edge_edge`, `geomlib_ccd_mesh_mesh`,
`geomlib_ccd_shape_at`, `geomlib_ccd_conservative_advancement`.
Return 1 (hit), 0 (no hit), < 0 error.

## 5. Acceptance (`tests/test_ccd.cpp`)

- Analytic: point through triangle (0.5; 0.45 with δ=0.1), rising triangle
  (0.25), miss, initial contact (0), crossing edges (0.5 / 0.45), miss.
- Degenerate: coplanar parallel edges approaching (cubic ≡ 0), parallel
  static / sliding edges, in-plane vertex motion outside and entering the
  triangle, zero-area triangle, zero-length edge, static.
- Randomized: 800 VF/EE cases vs dense sampling (4000 steps + bisection):
  no misses, never late (> 1e-6), never earlier than the cube bound.
  (Also run once with 10 000 cases.)
- Mesh: cube dropped on a plane (0.5, 0.475 with δ=0.05), sideways miss,
  edge-on cubes (EE, (4−√2)/4).
- Conservative advancement: sphere vs box (0.375; 0.35 with δ=0.1), moving
  away, too short, spinning rod vs sphere checked against dense sampling,
  initial overlap.

## 6. Lean target

None yet (candidate: multilinear range = corner hull).

## 7. WASM capability

Yes; single-threaded, uses malloc for the box heap and broad phase.

## Limitations

The thickness test uses the L∞ cube (conservative; may report contact up to
√3 δ). No self-collision within one mesh. The broad phase is a single-axis
sort-and-sweep (O(n log n + k)). CA requires bound_radius for custom shapes.
