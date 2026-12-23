# Contract: 2D Delaunay triangulation

**Status:** implemented (Wave 3).

## Source (paper only)

- Lawson, "Software for C1 surface interpolation", 1977 (edge flips).
- Amenta, Choi, Rote, "Incremental constructions con BRIO", SoCG 2003.
- Devillers, Pion, Teillaud, "Walking in a triangulation", IJFCS 13(2), 2002.
- Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust
  Geometric Predicates", 1997.

## Approach

`src/geomlib_tri2d.c` is the core shared with the constrained Delaunay,
polygon-with-holes and Voronoi modules. Points are inserted in a biased random
order along a Hilbert curve, located by walking, and made Delaunay by flips.
Ghost triangles with a corner at infinity cover the outside of the hull, so there
is no super-triangle. Predicates are exact for all finite floats.

## API / constraints

`geomlib_delaunay2d(points, count, out)`: counterclockwise triangles that tile the
hull and refer to the caller's array. Only exactly equal points are merged, into
the first one. Collinear input succeeds with no triangles; fewer than 3 different
points or non-finite input is INVALID. Cocircular points give one of the valid
triangulations. The random order is fixed, so the output is reproducible. Expected
O(n log n). C11, wasm32 safe.

## Acceptance

`tests/test_delaunay2d.cpp`: exact empty circles, area equal to the hull area and
the same count at scales 1, 1e-2, 1e-4 and 1e4, for random points; also grids,
cocircular, nearly collinear and duplicate points. WASM smoke triangulates a
square.

## Lean target

2D Delaunay flip termination is future work (related formal work exists for
in-circle axioms in `formal/GeomLibFormal/Delaunay.lean`).
