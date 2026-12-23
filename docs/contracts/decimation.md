# Contract: quadric error decimation

**Status:** implemented.

## Source (paper only)

- Garland & Heckbert, "Surface Simplification Using Quadric Error Metrics",
  SIGGRAPH 1997.

## Approach

Collapse the cheapest edge until the target is reached. Among edges of equal
cost the shorter goes first, then the one with the lower first index. On flat
ground all costs are zero, so there this order alone decides.

- **Position.** The point of least error, with a pull towards the middle of the
  edge of 1e-5 of the largest curvature of the error. Along flat and straight
  parts, where the error says nothing, this keeps the point in the middle; any
  test is relative, so the result does not depend on the size of the mesh.
- **Rounding.** An error below that of the coordinates (1e-7 of the largest one)
  counts as zero. Quadrics are built in double precision.
- **Folding.** No collapse may turn a remaining face by 90 degrees or more, turn
  it to more than 78 degrees from the faces around it, or make it thinner than
  1/100 of its longest side. If the best position does, the cheapest of the two
  ends and the middle that does not is used, once its cost is the lowest. If none
  is left, the edge waits until something around it changes. This holds for all
  border settings.
- **Topology** (`preserve_topology`). An edge may collapse when its ends share
  only the vertices opposite to it, and do not both have a face with these two.

## Limits

- The target may be out of reach. With borders kept, a sheet with `b` border
  edges needs at least `b - 2` triangles, and shapes get coarse near that limit:
  use `max_error` to stop earlier.
- With `boundary_weight` 0 nothing holds the outline, and it shrinks.
- The checks look at one collapse at a time. On a sheet with noise of 2/3 of its
  edge length, 3 of 16,000 faces still ended up turned over.
- Faces that point against their surroundings in the input may stay so. Two
  distant parts of a surface may still pass through each other.

## API / constraints

`geomlib_decimate_qem(mesh, params, stats)` and the `geomlib_decimate_to_*`
wrappers change the mesh in place. C11, wasm32 safe.

## Acceptance

`tests/test_decimation.cpp`: a flat sheet of 32,768 triangles reaches 10% with at
most 20 triangles at any vertex, with borders kept and free. Flat, tilted, noisy
and wavy sheets reach 10% and 2.5% (or what kept borders allow) without a fold, a
box keeps its shape down to 12 triangles, and a mesh scaled by 2^-60 or 2^40
gives the same triangles.

## Lean target

Not yet formalized.
