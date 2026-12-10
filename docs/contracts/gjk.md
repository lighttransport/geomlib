# Contract: GJK distance, EPA penetration depth, box contact manifold

**Status:** implemented.

## 1. Bibliographic source (papers only)

- E. G. Gilbert, D. W. Johnson, S. S. Keerthi, "A fast procedure for computing
  the distance between complex objects in three-dimensional space", IEEE J.
  Robotics and Automation 4(2), 1988.
- M. Montanari, N. Petrinic, E. Barbieri, "Improving the GJK algorithm for
  faster and more reliable distance queries between convex objects", ACM TOG
  36(3), 2017 (termination criteria).
- G. van den Bergen, "Proximity Queries and Penetration Depth Computation on
  3D Game Objects", GDC 2001 (Expanding Polytope Algorithm).
- Sutherland, Hodgman, "Reentrant polygon clipping", CACM 1974 (manifold).

No CGAL, libigl, Geogram, Bullet, FCL or libccd source was consulted.

## 2. Specification

- A shape is a local-frame support function (custom callback, point cloud /
  convex hull vertices, sphere = point, capsule = segment, box = half extents)
  with a rigid pose (row-major rotation or quaternion, translation) and an
  inflation radius. Distances are computed between cores and the radii
  subtracted, which makes spheres/capsules exact.
- GJK in double precision. Sub-distance: Johnson's algorithm in barycentric
  form — every face of the current simplex (up to 15) is projected, the
  closest projection with all barycentrics >= 0 wins, ties go to the smaller
  face. Termination: relative duality gap `|v|² − v·w <= 1e-12 |v|²`,
  repeated vertex, no progress, or 128 iterations (then
  `GEOMLIB_GJK_ERROR_NO_CONVERGENCE`, best estimate returned).
- Overlap of cores (|v| ≈ 0 or a full tetrahedron): EPA. Lower-dimensional
  simplices are inflated to a tetrahedron with axis / perpendicular / normal
  support probes; a flat result means touching cores (core depth 0). Depth =
  core depth + both radii.
- Outputs: distance, depth, signed distance, witness points, unit normal A→B.
  Separated: `point_b = point_a + distance·normal`. Overlapping: translating B
  by `depth·normal` makes the shapes touch.
- Box manifold: reference face = the box face best aligned with the contact
  normal (the other box if better aligned by > 1e-3); incident face clipped
  by the reference side planes; points below the reference plane (within
  tolerance) kept, reported midway; reduced to 4 (deepest, farthest, max
  area on each side).

## 3. Derivation notes

No tables. Tolerances: 1e-12 relative (GJK gap), 1e-9 relative (EPA gap).

## 4. API

`geomlib_gjk_shape_{custom,points,sphere,capsule,box}`,
`geomlib_gjk_shape_set_pose{,_matrix}`, `geomlib_gjk_support`,
`geomlib_gjk_distance`, `geomlib_gjk_penetration`, `geomlib_gjk_intersect`,
`geomlib_gjk_box_manifold`. No allocation (EPA uses a fixed stack polytope:
160 vertices / 640 faces).

## 5. Acceptance (`tests/test_gjk.cpp`)

- Sphere–sphere distance, normal and witness; margin-only overlap; concentric.
- Box–box face, corner, rotated-vertex distances; EPA depth along x, z and a
  rotated vertex, and translate-by-depth gives touching.
- Capsule–capsule (crossing, end-to-end), capsule–sphere, capsule–box, and
  crossing core segments (depth = rA + rB).
- 60 random rotated point-cloud polytopes vs brute-force distance over all
  Minkowski-difference triangles (1e-7); overlapping ones checked by
  translate-by-depth and 200 random directions (no shallower support).
- Manifold: resting box (4 points, exact depth/positions), 45° rotated box,
  overhanging box (clipped), separated (0 points).

## 6. Lean target

None yet (candidate: Johnson sub-distance optimality on a simplex).

## 7. WASM capability

Yes; pure C, no threads, no allocation.

## Limitations

Manifold helper is box–box only. Curved custom shapes converge linearly in
GJK (use the radius field for spheres/capsules). EPA on a custom curved core
is approximate to the EPA tolerance.
