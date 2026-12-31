# Contract: scalable locally injective parameterization (SLIM)

**Status:** implemented.

## Sources (papers only)

- Rabinovich, Poranne, Panozzo, Sorkine-Hornung, "Scalable Locally Injective Mappings",
  ACM TOG 2017.
- Smith & Schaefer, "Bijective Parameterization with Free Boundaries", SIGGRAPH 2015
  (symmetric Dirichlet energy, largest step before a triangle folds).
- Tutte, "How to draw a graph", 1963 (start map).

## Specification

Input: a triangle mesh that is one topological disk. Output: one UV per vertex, in the
units of the surface (an isometric map has scale 1), all triangles counterclockwise.

- **Energy.** Sum over triangles of area * (s1^2 + s1^-2 + s2^2 + s2^-2), s1 and s2 the
  singular values of the map from the triangle to the plane. An isometry costs 4 * area.
- **Start.** The given UVs when asked for and none is folded, scaled to the best size.
  Otherwise a Tutte map with equal weights and the boundary on a circle.
- **Step.** Each triangle gets the closest rotation R and the weight W with singular values
  sqrt((s - s^-3) / (s - 1)) (2 at s = 1). Minimize sum area * |W (J - R)|^2 plus a small
  proximal term by one sparse Cholesky solve for both coordinates.
- **Line search.** Start from 0.8 of the step at which the first triangle folds (at most 1),
  halve until the energy falls. No triangle ever folds.
- **Degenerate triangles** have no shape to keep. They use a small equilateral triangle, so
  that they still cannot fold.

The boundary can still overlap itself; only folds are excluded. Callers check for that.
UVs are returned in single precision. Triangles that fold by rounding are counted in
`flipped`; double precision keeps them positive.

## API / constraints

`geomlib_parameterize_slim(mesh, params, uvs, stats)`; `GEOMLIB_PARAM_SLIM` in
`geomlib_parameterize`. Returns `GEOMLIB_MESH_ERROR_INVALID` when the mesh is not a disk.
C11, double precision, wasm32 safe.

## Acceptance

`tests/test_slim.cpp`: flat sheets come out isometric; hemispheres, noisy patches and a
long strip have no fold and less distortion than the harmonic map; closed, tube-shaped and
pinched meshes are refused; slivers do not fold; repeated runs agree bit for bit.

## Lean target

Not yet formalized.
