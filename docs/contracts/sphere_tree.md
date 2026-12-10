# Contract: Sphere-tree approximation for collision checking

**Status:** implemented (Wave 4).

## Source (papers only)

- Gareth Bradshaw, Carol O'Sullivan, "Adaptive Medial-Axis Approximation for
  Sphere-Tree Construction", ACM Transactions on Graphics 23(1), 2004.
- Philip M. Hubbard, "Approximating Polyhedra with Spheres for Time-Critical
  Collision Detection", ACM Transactions on Graphics 15(3), 1996.
- Greedy set cover: Chvátal, "A greedy heuristic for the set-covering
  problem", Math. Oper. Res. 1979 (lazy evaluation uses submodularity).

## Specification

Input: a closed triangle mesh (either winding). Output: spheres `(c, r)` and a
binary hierarchy whose node spheres bound their children.

- Depth `D(x) = ±dist(x, mesh)`, + inside (|fast winding number| > 0.5).
  Distance uses BVH branch-and-bound with an exact point–triangle distance.
- Grid spacing `h = longest extent / grid_resolution`. Candidates are
  interior nodes with `D >= min_radius` that are 26-neighbour local maxima
  of `D` (discrete medial axis). Radius `r = D(c) + allowed_protrusion`.
- Samples: all vertices plus area-weighted random points (auto count
  ≈ area/(tol/2)²). A sample s is covered by `(c, r)` iff `|s−c| <= r + tol`.
- Lazy-greedy cover over the medial candidates. If samples stay uncovered,
  every interior node becomes a candidate.
- Refinement (per sphere, `refine_iterations` steps): try a depth-gradient
  step and six axis steps. Each move refits r to the exact depth and is
  accepted if the uncovered count does not rise. Then redundant spheres
  (every sample they cover is covered elsewhere) are removed, smallest first.
- Protrusion invariant: `r − D(c) = allowed_protrusion` (exact up to float).
- Coverage is guaranteed only at the build samples
  (`uncovered_samples == 0` unless `max_spheres` caps the cover). Between
  samples the gap is bounded by roughly tol + sample spacing.
- Hierarchy: top-down median split on the longest centre axis. A node's
  sphere is centred on the AABB of its spheres and has radius
  `max(|c−c_child| + r_child)`.
- Queries are branch-and-bound and signed (negative = penetration):
  point, set–set, and a 1-Lipschitz field (`geomlib_sdf` or a callback).
  Field pruning relies on `f(x) >= f(c) − R` within a ball.

## API

`geomlib_sphere_tree_params_default`, `geomlib_sphere_tree_init/free`,
`geomlib_sphere_tree_build`, `geomlib_sphere_tree_from_spheres`,
`geomlib_sphere_tree_point_distance`, `geomlib_sphere_tree_tree_distance`,
`geomlib_sphere_tree_field_distance`, `geomlib_sphere_tree_sdf_distance`.
Return codes `GEOMLIB_SPHERE_TREE_SUCCESS / _ERROR_INVALID / _ERROR_MEMORY`.

## Acceptance

`tests/test_sphere_tree.cpp`:
- box 2×1×0.8 and capsule (L=0.6, R=0.3): no uncovered build samples;
  ≥ 99 % of 20 000 fresh samples within tol, all within 1.5 tol;
- protrusion against the analytic SDF ≤ 1e-3 (box) / 0.01 (capsule);
- every node bounds its children and its leaf spheres;
- point, set–set and field distances equal brute force;
- `max_spheres` cap honoured.

## Lean target

Not applicable (heuristic cover). Bounding invariant is checked by the tests.

## WASM

Yes (grid evaluation uses geomlib_parallel and runs serially without threads).
