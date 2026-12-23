# Contract: 2D polygon triangulation with holes

**Status:** implemented (Wave 3).

## Source (paper only)

- Chew, "Constrained Delaunay Triangulations", Algorithmica 1989 (CDT is used
  to respect all boundary edges).
- Standard region classification by a sample point.

## Approach

Constrain every ring edge in one triangulation (see cdt2d.md). No ring passes
through the regions between constrained edges, so the largest triangle of each
region decides whether the region lies inside the outer polygon and outside all
holes, by the even-odd rule. Triangle indices refer to the vertex array of the
result: the concatenated input vertices, then one vertex per crossing.

## API / constraints

`geomlib_triangulate_with_holes(outer, no, holes, hole_sizes, nh, out)` and
`geomlib_polytri_result_free`. The outer polygon may be concave, and rings may
touch, overlap or cross; the area inside any hole is removed. C11, wasm32 safe.

## Acceptance

`tests/test_polytri_holes.cpp`: a 4×4 square with a 2×2 hole yields 8 triangles
of total area 12.0000 with none covering the hole; an 8×4 box with two 1×1
holes yields area 30.0000. A hole that crosses the outline removes only the overlap,
and an L-shaped outline gives its own area, not that of its hull. WASM smoke
checks area 3 for a 2×2 square with a 1×1 hole.

## Lean target

Not yet formalized.
