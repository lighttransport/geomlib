# Contract: Navigation mesh generation and path queries

**Status:** implemented (Wave 4).

## Source (descriptions only)

- Mikko Mononen, public talks and blog posts on Recast/Detour, used as a
  feature description only: voxel heightfield, walkable filters, erosion,
  region partitioning, contour simplification, and the "simple stupid
  funnel" algorithm. No source code was read.
- D.T. Lee, F.P. Preparata, "Euclidean shortest paths in the presence of
  rectilinear barriers", Networks 14, 1984 (funnel algorithm).
- P.E. Hart, N.J. Nilsson, B. Raphael, "A Formal Basis for the Heuristic
  Determination of Minimum Cost Paths", IEEE TSSC 1968 (A*).
- D. Douglas, T. Peucker, 1973 (polyline simplification).

## Specification

The environment is a triangle mesh with +Z up. Upward faces must be wound
CCW as seen from above.

1. Rasterisation: each triangle is clipped against each X/Y cell (Sutherland–
   Hodgman), giving a span from floor(zmin/ch) to ceil(zmax/ch). A span is
   walkable if `n_z/|n| >= cos(max_slope)`. Overlapping spans merge, and the
   higher top surface decides walkability; tops within `climb` OR their flags.
2. Filters: an unwalkable span whose top is within `climb` of a walkable
   span below becomes walkable. A walkable span with less than
   `agent_height` of clearance becomes unwalkable.
3. Open spans are linked 4-connected when `|Δfloor| <= climb` and the shared
   clearance is `>= agent_height`.
4. Erosion: chamfer distance (2 orthogonal / 3 diagonal) to spans with fewer
   than 4 links. Spans with `dist < 2·ceil(radius/cs)` are removed.
5. Regions come from a monotone sweep. Runs along +x are merged with the
   region below (−y) when that region is reached by this run alone. Regions
   with fewer than `min_region_area` spans are dropped.
6. Contours: a wall-following trace on cell corners. Corner height is the
   max floor of the up to 4 linked spans. A vertex is kept if the
   neighbouring region changes there (or, if it never changes, at the
   lexicographic min/max). Each run between kept vertices is simplified
   with Douglas–Peucker (`max_edge_error`), so shared boundaries agree.
7. Each region's loops (outer and holes) are triangulated with geomlib_cdt2d.
   A triangle is kept when its centroid is inside under the even–odd rule.
   Steiner vertices get heights interpolated along their constraint.
8. Portals link triangles that share vertex indices, or that have collinear,
   opposite, overlapping boundary edges (2D tolerance 1e-3·cs, height
   tolerance climb + 2·ch). Portals are stored CSR, sorted by polygon.

Queries:
- `find_poly`: triangles within agent_radius + 2cs in X/Y and
  `max_vertical` in Z. The nearest wins, and the point is snapped onto it.
- `find_path`: A* over triangles. Costs are 3D distances between portal
  midpoints, with a Euclidean heuristic. The corridor's portals are put in
  left/right order relative to the triangle centroid and pulled with the
  funnel algorithm. It returns NO_POLY, NO_PATH, or BUFFER_TOO_SMALL
  (truncated).
- `raycast`: 2D walk across portals. Returns 1 with t at a boundary hit, or
  0 if the segment reaches its end.
- `components`: union–find over the portals.

Limitations:
- No ledge filter.
- Polygons are triangles (they are not merged into larger convex
  polygons).
- Closed hollow volumes with enough inner clearance produce walkable but
  disconnected interior areas (heightfield semantics).
- Cross-region portals are found by O(B²) matching over boundary edges.
- The A* midpoint metric is not exactly shortest. The funnel pulls the
  path taut inside the chosen corridor.

## API

`geomlib_navmesh_params_default`, `geomlib_navmesh_init/free`,
`geomlib_navmesh_build`, `geomlib_navmesh_find_poly`,
`geomlib_navmesh_components`, `geomlib_navmesh_find_path`,
`geomlib_navmesh_raycast`. Return codes `GEOMLIB_NAVMESH_*`.

## Acceptance

`tests/test_navmesh.cpp`. The scene is a 20×20 floor with a 4×12×1.2 box
obstacle, a 1 m platform reached by an ~11° ramp, and a 1 m platform with
no ramp.
- All triangles are CCW and the portal CSR is consistent.
- The floor, ramp and platform form one component; the unreachable platform
  is in another.
- No navmesh inside the obstacle footprint.
- The path around the obstacle is 17.5–21.5 m long (taut ≈ 19), has at
  least 4 points, and no segment enters the obstacle.
- A path up the ramp ends at z ≈ 1.
- The unreachable platform and the obstacle top give NO_PATH; a point off
  the mesh gives NO_POLY.
- A raycast hits the obstacle at t ≈ 0.16 and passes freely across open
  floor.

## Lean target

Not applicable.

## WASM

Yes (single-threaded, no platform dependencies).
