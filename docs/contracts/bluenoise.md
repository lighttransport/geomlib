# Contract: blue-noise surface sampling

**Status:** implemented (Wave 2).

## Source (paper only)

- Robert L. Cook, "Stochastic Sampling in Computer Graphics", ACM Transactions
  on Graphics 5(1), 1986: dart throwing, here with area-weighted triangle
  selection.
- Robert Bridson, "Fast Poisson Disk Sampling in Arbitrary Dimensions",
  SIGGRAPH 2007 Technical Sketch: the background grid. It is a hash grid, so it
  needs no bounds, and each dart costs O(log triangles + 1) whatever the number of
  samples.

## API / constraints

`geomlib_blue_noise_surface(mesh, min_distance, rng, out)` returns positions,
normals and source triangle IDs. A NULL RNG uses a fixed deterministic seed.
C11, wasm32 safe.

## Acceptance

`tests/test_bluenoise.cpp`: 562 samples on a unit sphere (24 segments, 12 rings,
seed 42) at min_distance 0.12; separation respected on meshes of many sizes and
positions, for distances from far below to far above the mesh size; deterministic
for a fixed seed. WASM smoke checks the returned point array.

## Lean target

Not applicable (sampling algorithm).
