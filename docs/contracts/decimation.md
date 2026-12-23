# Contract: quadric error decimation

**Status:** implemented.

## Source (paper only)

- Garland & Heckbert, "Surface Simplification Using Quadric Error Metrics",
  SIGGRAPH 1997.

## Approach

Collapse the cheapest edge until the target is reached. Among edges of equal
cost the shorter goes first, then the one with the lower first index. On flat
ground all costs are zero, so there this order alone decides.

## API / constraints

`geomlib_decimate_qem(mesh, params, stats)` and the `geomlib_decimate_to_*`
wrappers change the mesh in place. C11, wasm32 safe.

## Acceptance

`tests/test_decimation.cpp`: a flat sheet of 32,768 triangles reaches 10% with at
most 20 triangles at any vertex, with borders kept and free.

## Lean target

Not yet formalized.
