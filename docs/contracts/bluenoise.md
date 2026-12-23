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
- David Cline, Stefan Jeschke, Kenric White, Anshuman Razdan and Peter Wonka, "Dart
  Throwing on Surfaces", Eurographics Symposium on Rendering 2009: finding gaps by
  subdividing triangles.

## API / constraints

`geomlib_blue_noise_surface(mesh, min_distance, rng, out)` returns positions,
normals and source triangle IDs. A NULL RNG uses a fixed deterministic seed.
C11, wasm32 safe.

- **Separation:** no two samples are closer than `min_distance` in a straight line
  through space. Sheets closer together than that share their samples.
- **Covering:** every point of the surface has a sample within `min_distance` plus
  1/64 of it (or plus the spacing of floats at the largest coordinate, if that is
  more), in a straight line. Darts go to the whole surface first, 10 for every
  accepted sample. Then every triangle is split until each piece lies within
  `min_distance` of one sample, with a dart into every piece that does not. The last
  samples, about one in five, therefore only fill gaps. Triangles whose computed area
  is zero, or vanishes next to the total, are skipped.
- **Count:** about 0.7 area / `min_distance`² on surfaces that are large compared with
  `min_distance`, on any triangulation. The densest packing would have 1.15.
- **Limit:** at most `GEOMLIB_BLUE_NOISE_MAX_SAMPLES` (4,194,304) samples, about
  120 MB for the result and 160 MB while running. When it is reached the samples keep
  their distance but do not cover the surface: compare the count with the limit, or
  keep `min_distance` above `sqrt(area / 5.5e6)`.
- **Failure:** 0 samples and an empty set for invalid arguments, without memory, and
  for a mesh whose area is zero or not finite.
- **Time:** about linear in the number of samples, plus one pass over the triangles:
  some 20 µs for each sample on one desktop core.

## Acceptance

`tests/test_bluenoise.cpp`: 595 samples on a unit sphere (24 segments, 12 rings,
seed 42) at min_distance 0.12; separation respected on meshes of many sizes and
positions, for distances up to far above the mesh size; deterministic for a fixed
seed; planes of 2 and 5,000 triangles, a thin strip and tiny separate triangles are
covered; a distance that needs too many samples stops at the limit. WASM smoke
checks the returned point array.

## Lean target

Not applicable (sampling algorithm).
