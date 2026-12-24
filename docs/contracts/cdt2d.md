# Contract: 2D constrained Delaunay triangulation

**Status:** implemented (Wave 3).

## Source (paper only)

- Chew, "Constrained Delaunay Triangulations", Algorithmica 1989.
- Anglada, "An improved incremental algorithm for constructing restricted
  Delaunay triangulations", Computers & Graphics 21(2), 1997.

## Approach

Build the Delaunay triangulation (see delaunay2d.md), then insert the segments in
order. The triangles that a segment crosses are removed, and each side is filled
again with the triangles whose circles are empty, so the rest stays constrained
Delaunay. A segment is divided at every point that lies exactly on it. Where it
crosses an earlier one, the crossing is rounded to float and added as a point, and
the pieces of both segments are inserted again. Rounding can make new crossings;
this ends because pieces only pass points between their ends, and because an end
within the rounding error of the other segment is used instead of a new point.

## API / constraints

`geomlib_cdt2d_build(points, n, segments, m, out)`,
`geomlib_cdt2d_has_edge` (linear search), `geomlib_cdt2d_free`. `vertices[k]` is
input point k; crossings follow. Of equal points only the first is used in
triangles and constraints. `constraints` lists each constrained edge once and
`constraint_count` is the number of edges. Segments with equal or out-of-range
ends are skipped. Collinear or non-finite points are INVALID. A segment that
crosses k edges takes O(k log k) on usual input; on lined-up rows the cavity
apex search samples sqrt(k) candidates and walks from the best seed, so
100,000 points in two rows with a segment between them take 1.4 s
(25k/50k/100k: 0.21/0.58/1.42 s; the full scan took 15.2 s at 25k).
C11, wasm32 safe.

## Acceptance

`tests/test_cdt2d.cpp`: the square, rim and 9-point cases; both diagonals of a
square meet in an added centre; segments through points; duplicates keep their
slot; 2,000 points in two lined-up rows with a constraint between them
(constraint present, Delaunay interior and area); 60 random crossing segments at
three scales are all present as chains, with every other edge exactly Delaunay
and the area equal to the hull area. WASM smoke checks the diagonal case.

## Lean target

Not yet formalized.
