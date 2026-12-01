# Mutation-testing notes

Record of the mutation-testing work on geomlib. This file is deliberately
narrow about what was *proven* versus what was *not individually verified*.

## What was done

A harness mutated one arithmetic/relational operator per source module, rebuilt
`geomlib` plus every related test (a test is related if it is named
`test_<module>` or includes `geomlib_<module>.h` or the umbrella `geomlib.h`),
and ran them (15 s timeout). All **194** modules that have a matching test file
were swept. A mutation is CAUGHT if some related test fails; MISSED otherwise.

The first sweep used same-name-only test mapping; because many tests include
the umbrella header, that mapping was wrong for modules such as
`parameterization` (whose real guard is `test_solver_parameterization`) and
`subdivision` (`test_extras`). The sweep was re-run for every previously-MISSED
module with the umbrella-aware mapping.

## Mutation gaps fixed (each verified: mutation fails the test, baseline passes)

Reproduce any line with:
`sed -i "<line>s/<orig>/<mut>/" src/geomlib_<m>.c`, rebuild
`geomlib`+`test_<m>`, run; then `git checkout -- src/`.

| module:line | mutation | added test case |
|---|---|---|
| quality:76 | law-of-cosines `len0*len2`→`len0/len2` | scalene triangle angles 90/26.565 |
| holefill:78 | `(i+1)%n`→`(i-1)%n` | hole normal = +z on plate |
| circle_triangle:18 | `ux²+uy²`→`ux²-uy²` | diagonal-edge signed distance -0.1 |
| circle_line:27 | `ux²+uy²`→`ux²-uy²` | diagonal secant ±(1/√2,1/√2) |
| optimize:23 | FNV `*16777619`→`/` | exact hash(1,2,3) |
| subdivision:35 | `2π/n`→`2/π/n` | loop_beta(6)=1/16 |
| ellipse:18 | rotation `c*dx`→`c/dx` | rotated implicit value 2.5 |
| polygon_intersection_area:28 | `(i+1)%n`→`(i-1)%n` (shoelace) | triangle∩square area 2.125 |
| geodesic:48 | `t*3`→`t/3` | exact grid mean edge (2+√2)/3 |
| ray_sphere:19 | `dx²+dy²`→`dx²-dy²` | diagonal direction (2,2,0) |
| sphere_aabb / capsule / capsule_aabb / circle_aabb / sphere_obb / sphere_triangle / circle_ellipse / plane_sphere / circle_circle | `radius>=0`→`>` | zero-radius (point/segment) cases |
| aabb_distance, random, sparse, deform, marching_tets, ray_cone, registration, obb_obb, ray_obb, aabb_obb, decimation, curvature, healing, statistics, polygon_offset, bvh, linalg, bounding_sphere, segment_distance, solver, cfd | (earlier rounds — see git log) | — |

The zero-radius family is worth calling out: `radius >= 0` -> `>` is a **real**
bug (a point is valid input; `>` rejects it and returns an unset result),
verified by direct value comparison, and fixed in nine modules.

## Verified-equivalent mutants

For the following, the mutation was applied and the observable output compared
directly and found identical (or the two branches provably coincide):

- `(i+1)%n` → `(i-1)%n` in `polygon_width`, `polygon_distance2d`,
  `capsule_triangle`, `tri_tri_distance`: these use `fabs(cross)` or an
  endpoint-symmetric segment distance, so traversal direction does not change
  the result (outputs compared, identical).
- `tau >= 0 ? 1 : -1` → `tau > 0 ? ...` in `pca`/`plane_fit`/`point_curvature`/
  `rigid_fit`/`symmetry`/`mls`: at tau==0 both branches give t=±1, which
  diagonalise the same 2×2 block to the same eigenvalues/eigenvectors (verified
  on a covariance with equal diagonal entries).
- `circle_area` `radius > 0`: a zero-radius circle has zero area either way.

## Not individually verified (recorded MISSED, left as such)

The 194-module sweep left ~100 MISSED. Most are structural comparisons
(`>= n` index guards, `<= 0` loop-exit thresholds, `<= eps` boundary tests,
capacity-size expressions, `memset` sizes) that a well-formed test input cannot
distinguish, plus a set of arithmetic mutants on `static` helpers reachable only
through a large pipeline. These were **not** each independently proven
equivalent this session. In particular, `dot3`-sign mutants in
`tri_aabb`/`tri_tri`/`aabb_obb` and the `f*3` index in `geodesic_mmp`'s
`third_vertex` are NOT proven equivalent — they are un-exercised by the
existing tests and are candidates for further test cases (they need
off-axis / asymmetric meshes that the current tests do not use).

## Status

209/209 tests pass in debug, strict `-Werror`, and ASan/UBSan+LeakSanitizer.
This note claims the *fixed* list above is verified; it does not claim the
remaining MISSED set is all equivalent.
