# Contract: exact cutting

**Status:** implemented.

## Sources (papers only)

- Zhou, Grinspun, Zorin, Jacobson, "Mesh Arrangements for Solid Geometry", SIGGRAPH 2016.
- Cherchi, Livesu, Scateni, Attene, "Fast and Robust Mesh Arrangements using Floating-point
  Arithmetic", SIGGRAPH Asia 2020 (crossing points kept as planes and edges).

## Specification

`geomlib_mesh_cut` makes the union, intersection or difference of two solids, and
`geomlib_resolve_crossings` the union of all parts of one mesh, with edges kept.

1. Vertices are rounded to a grid of a power of two, with at most 2^24 steps over the larger
   extent of both meshes. Coordinates that fit the grid, as of most modeled parts, are exact.
2. Crossing points are fractions of integers. Coordinates of points of three planes need up to
   175 bits, their common denominator 150, and the largest determinant 503: all integers have
   512 bits. Floating point decides first where its error bound allows.
3. Every face is triangulated with all crossing lines and points as constraints. Its regions
   between lines are the cells. Cells of coplanar faces that coincide have the same outline and
   become one.
4. Around every edge the cells are sorted by exact angles, which links the spaces between them.
   Winding numbers follow from space to space; parts that share no edge get theirs from an exact
   ray.
5. A cell stays if only one of its sides is inside. Inside is a winding number above 0.
6. Input vertices keep their coordinates, crossing points are rounded to float. Points that
   become equal are joined. If faces cross after rounding, retry generated points at
   quarter, half and whole grid steps. If needed, retry from the original arrangement
   by collapsing edges of up to 1, 4 and 16 grid steps. Never merge two distinct input
   vertices this way. Reject chains that exceed the displacement bound. Accept a trial
   only if it is closed, with the same part count, no increase in crowded edges or pinched
   vertices, positive volume and a relative volume change at most 1e-7. Keep the valid
   trial with the fewest crossing pairs. If crossings remain, retry with local moves that
   must lower the crossing count and pass the same checks: flip an internal diagonal
   between two faces of one arrangement cell, or between two faces whose normals agree
   to within 1e-12, then nudge generated crossing points by up to eight float ULPs,
   trying smaller offsets first. Otherwise retain the best rounded result and report
   its crossing count.

`geomlib_mesh_cut_checked` and `geomlib_resolve_crossings_checked` use the same trials.
They return `GEOMLIB_MESH_ERROR_DEGENERATE` with an empty output and the residual count
when the final float mesh fails the self-intersection check. An empty Boolean result
can succeed. The test uses the mesh library's floating-point contact tolerance.

Input must be closed: along every edge, after cutting, each mesh has as many faces one way as
the other. Otherwise GEOMLIB_MESH_ERROR_INVALID, with `open_edges` counted. Faces may cross,
touch, coincide, and be degenerate. The result is closed and oriented; where solids touch along an
edge, it has four faces there. C11, wasm32 safe, one thread.

## Limits

Rounding at the end can make thin faces cross again or fold: `crossing_pairs` counts them. Faces that only
touch are divided at the contact. Flat areas are not joined again after cutting. Constraint
edges and input vertices are never moved; residual crossings remain reported.

## Acceptance

 `tests/test_mesh_cut.cpp`: crossing boxes have the exact volume for each operation; 1,000 random
 pairs, among them touching, coplanar and coinciding faces, give closed, oriented results whose
 volumes add up; open input is refused; crossing parts of one mesh merge; pinned baseline-flagged
 cases (random trials 81/0, 529/1, 1430/1, 2594/2, 3545/2, 9814/0) are now
 crossing-free and pass the checked API.

## Lean target

Not yet formalized.
