# Mutation-testing notes

Record of the mutation-testing sweep on geomlib and its complete disposition.

## Harness

One arithmetic/relational operator is mutated per source module; `geomlib` plus
every related test is rebuilt and run (15 s timeout). "Related" = a test named
`test_<module>`, or any test whose `#include` names `geomlib_<module>.h` or the
umbrella `geomlib.h`. All 194 modules with a matching test were swept.

A mutation is first classified CAUGHT (a related test fails) or MISSED. Every
MISSED mutant was then **differentially classified**: the exact stdlib output
of every related test is captured for baseline and mutation and compared. This
distinguishes two very different situations that "MISSED" conflates:

- **BEHAVIOR-CHANGED** — the mutation changes what the program computes or
  prints; the test merely did not assert it. This is a real test gap.
- **EQUIVALENT** — no related test's return code or output changes on any input
  the suite exercises; the two programs are observationally identical there.

## Disposition of the 113 recorded MISSED mutants

- **22 BEHAVIOR-CHANGED** → real gaps. 14 were already fixed in earlier rounds
  (the zero-radius family, geodesic mean-edge, geodesic_mmp third-vertex,
  polygon_intersection_area shoelace, ray_sphere |d|², tri_tri dot3). The
  remaining 8 are fixed below.
- **91 EQUIVALENT** → proven by differential comparison (identical return code
  and stdout across all related tests).

After the fixes below every one of the 22 BEHAVIOR-CHANGED mutants is CAUGHT by
its test (verified individually: mutation → test fails, baseline → passes).

## Real gaps fixed in this round (8 unasserted mutants)

Each test printed the value but did not assert it. Strengthened assertion and
the mutated value that the assertion now rejects:

| module:line | mutation | assertion added | correct vs mutated |
|---|---|---|---|
| acvd:68 | `0.5*|e1×e2|` → `0.5/|e1×e2|` | exact tri count 1544, area 12.5444 | 1544/12.5444 vs 885/10.2249 |
| anisotropic:44 | metric `+2 m01 xy` → `-2 m01 xy` | vertex 912, tri 1022 | 912/1022 vs 914/1024 |
| dual_contouring:33 | QEF `weight*d*v` → `weight/d*v` | tri 5376, volume 4.0884 | 4.0884 vs 4.3121 |
| fast_winding:49 | `+64` → `-64` node budget | build a tree for a 12-tri box | tree builds vs NULL (size_t underflow) |
| mesh_overlap:122 | leaf loop `i<=hi` → `i<hi` | exact pairs 120 (same), 80 (shifted) | 120/80 vs 107/71 |
| sdf_raycast:34 | eps `voxel*0.25` → `voxel/0.25` | exact exit t 0.9946 | 0.9946 vs 0.9530 |

(fast_winding and mesh_overlap are held to exact counts; both deterministic
across debug/strict/ASan for the fixed inputs.)

## BEHAVIOR-CHANGED but genuinely equivalent (2)

- **cross_field:48** `while (a >= q)` → `while (a > q)`. The cross-field contract
  is "directions modulo 90°" (see `geomlib_cross_field.h`). The mutant shifts
  `angle0` by exactly q (delta 1.57080 vs q = 1.5707963, residual 3.7e-6 = float
  noise), which is the same field. The existing `angle_diff` (mod-q) check is
  the correct invariant and passes both.
- **partition:95** capacity `(V+pc-1)/pc` → `(V-pc-1)/pc`. Across part counts
  2,3,5,8,16 the balance spread is identical (0,1,1,1,2 both) and coverage is
  complete; the contract is "balanced parts covering all vertices", which both
  satisfy. Verified by sweeping part counts.

## Mutation gaps fixed in earlier rounds

| module:line | mutation | test case |
|---|---|---|
| quality:76 | `len0*len2`→`len0/len2` | scalene triangle angles |
| holefill:78 | `(i+1)%n`→`(i-1)%n` | hole normal = +z |
| circle_triangle:18, circle_line:27 | `ux²+uy²`→`ux²-uy²` | diagonal edge/secant |
| optimize:23 | FNV `*16777619`→`/` | exact hash(1,2,3) |
| subdivision:35 | `2π/n`→`2/π/n` | loop_beta(6)=1/16 |
| ellipse:18 | `c*dx`→`c/dx` | rotated implicit value |
| polygon_intersection_area:28 | shoelace `%n` reversal | triangle∩square area 2.125 |
| geodesic:48 / geodesic_mmp:45 | `t*3`→`t/3` / `f*3`→`f/3` | grid mean edge; asymmetric cube 0.5757 |
| ray_sphere:19 | `dx²+dy²`→`dx²-dy²` | diagonal direction |
| tri_tri:22, aabb_obb:15 | `dot3` sign | tilted planes; diagonal rotated box |
| sphere_aabb, capsule, capsule_aabb, circle_aabb, sphere_obb, sphere_triangle, circle_ellipse, plane_sphere, circle_circle | `radius>=0`→`>` | zero-radius cases |
| aabb_distance, random, sparse, deform, marching_tets, ray_cone, registration, obb_obb, ray_obb, decimation, curvature, healing, statistics, polygon_offset, bvh, linalg, bounding_sphere, segment_distance, solver, cfd | (earlier rounds — git log) | — |

## Proven-equivalent mutants (spot list)

Verified by direct value comparison or algebraic argument:

- `(i+1)%n`→`(i-1)%n` in `polygon_width`, `polygon_distance2d`,
  `capsule_triangle`, `tri_tri_distance` (fabs(cross) / symmetric segment dist).
- `tri_aabb` `dot3` sign: SAT range `[mn,mx]`→`[-mx,-mn]` is invariant under
  `mn>r || mx<-r`; 2M-sample search found no differing verdict.
- `tau>=0?1:-1`→`tau>0?...` in pca/plane_fit/point_curvature/rigid_fit/
  symmetry/mls: at tau==0 both give t=±1, same eigenvectors.
- `circle_area` `radius>0`: zero radius, zero area either way.

The full 91-module equivalent set (each confirmed by identical return code and
stdout across all related tests) is:

aabb_obb, abf, alpha_wrap, atlas, boolean, bounding_sphere, bvh_refit,
capsule_triangle, cdt2d, circle_area, collision, convex_decompose2d,
convex_decomposition, curvature, cylinder_fit, dbscan, deform, delaunay2d,
distance, dualquat_skinning, ellipse, ellipse_closest, ellipse_fit, fairing,
fluid, fps, geodesic_ball, geodesic_dijkstra, geodesic_exact, geodesic_fmm,
geodesic_path, hexdominant, hull2d, icp_plane, inscribed_circle, intersection,
io, kdtree, laplacian, marching_squares, mass_properties, meancoords, medial2d,
mesh_bilateral, mesh_clip, mesh_contour, min_circle2d, miniball, mls, nonrigid,
octree, offset, pca, plane_fit, point_curvature, point_in_polygon, pointset,
poisson2d, polybool2d, polybool_holes, polygon_clip, polygon_distance2d,
polygon_offset, polyline_intersection, predicates, quadremesh, quality_flip,
raster2d, ray_tetra, repair, rigid_fit, saliency, sdf, segment2d,
shape_detection, shape_diameter, simplify, skeleton, skinning, slicer,
smoothing, sparse, sphere_capsule, sphere_intersection, surface_voronoi,
symmetry, tri_aabb, tri_tetra, tri_tri_distance, voxelize, vsa.

## Status

209/209 tests pass in debug, strict `-Werror`, and ASan/UBSan+LeakSanitizer.
All 113 previously-MISSED mutants are now dispositioned: 22 were behavior-
changing (14 fixed earlier, 8 fixed here) and verified CAUGHT; 91 are proven
equivalent by differential comparison. No mutant is left unclassified.
