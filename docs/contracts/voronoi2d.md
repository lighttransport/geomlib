# Contract: 2D Voronoi diagram

**Status:** implemented (Wave 3).

## Source (paper only)

- Voronoi, "Nouvelles applications des paramètres continus à la théorie des
  formes quadratiques", 1908. Half-plane intersection of perpendicular
  bisectors is the classical primal construction.

## Approach

Start each cell with the caller's bounding box (CCW) and clip it by the bisectors
of the site and its Delaunay neighbours (see delaunay2d.md), in index order, with
Sutherland-Hodgman. No other site can share an edge with the cell. For collinear
sites the neighbours are the previous and the next one on the line. Coordinates
are relative to the site and tolerances relative to the box, so the result does
not depend on scale. Cells are convex, CCW, and stored as offsets into a flat
vertex array.

## API / constraints

`geomlib_compute_voronoi2d(points, n, bmin, bmax, out)`,
`geomlib_voronoi2d_locate`, `geomlib_voronoi2d_cell_area`,
`geomlib_voronoi2d_create/free`. Sites within 1e-9 of an earlier one are ignored;
in a box smaller than 1 the distance is 1e-9 of its longer side. Non-finite input
is INVALID. The result also holds the Delaunay neighbours of each site;
`locate` walks along them and returns one of the nearest sites. Building takes
O(n log n) expected time, plus O(d^2) for a site with d neighbours. C11, wasm32
safe.

## Acceptance

`tests/test_voronoi2d.cpp`: 25 sites on a 5×5 grid tile the unit box with total
area 1.000000, all 100 cell vertices are nearest to their own site, and 400
nearest-site queries agree with convex-cell containment. Random sites tile the box
at scales 1, 1e-4 and 1e4, and a clip by all other sites gives the same areas. WASM smoke checks a
16-site diagram tiles the box.

## Lean target

Not yet formalized.
