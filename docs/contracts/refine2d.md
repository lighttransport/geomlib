# Contract: 2D Delaunay refinement

**Status:** implemented (Wave 3).

## Source (paper only)

- Chew, "Guaranteed-Quality Triangular Meshes", 1989.
- Ruppert, "A Delaunay Refinement Algorithm for Quality 2-Dimensional Mesh
  Generation", 1995.

## Approach

Repeatedly build a constrained Delaunay triangulation of the whole convex hull
of the current points and boundary constraints. Select the worst triangle whose
centroid is strictly inside the simple polygon; insert its circumcentre when it
is inside, otherwise split that triangle's longest edge at its midpoint (or at a
boundary edge midpoint) and update the constraint list. Rebuild until the angle
target is met or the Steiner-point budget runs out. Exterior hull triangles are
kept to close the boundary constraints but are not refined.

## API / constraints

`geomlib_refine_polygon2d(polygon, n, params, out)` with
`geomlib_refine2d_params_default` and `geomlib_cdt2d_min_angle`. The result owns
its vertices and triangles. This is a best-effort refinement: highly elongated
domains can retain self-similar skinny triangles, so the angle target is not a
formal guarantee. For a concave outline, no Steiner point is placed outside the
polygon; exterior hull triangles remain unconstrained by the angle target. Where
the outline crosses itself, the crossings become vertices. C11, wasm32 safe.

## Acceptance

`tests/test_refine2d.cpp`: a 4×1 rectangle gains Steiner points (20 vertices) while area stays 4.0000, all triangles remain inside the domain,
and the minimum angle does not get worse; L-shape and U-shape concave polygons keep
all Steiner points inside or on the boundary, preserve the boundary constraints and
do not worsen interior angles. WASM smoke checks Steiner insertion.

## Lean target

Not yet formalized.
