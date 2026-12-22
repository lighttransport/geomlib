# Contract: Surface reconstruction from points

**Status:** implemented; all four methods rewritten or repaired 2026-12-22.

## Sources (papers only)

- Gopi, Krishnan, Silva, "Surface Reconstruction based on Lower Dimensional
  Localized Delaunay Triangulation", 2000 (greedy projection).
- Bernardini, Mittleman, Rushmeier, Silva, Taubin, "The Ball-Pivoting Algorithm
  for Surface Reconstruction", 1999.
- Hoppe et al., "Surface Reconstruction from Unorganized Points", 1992 (normal
  orientation).
- Edelsbrunner, Mücke, "Three-Dimensional Alpha Shapes", 1994.

## Guarantees

`geomlib_reconstruct_surface(pc, params, output)`:

- Greedy projection, ball pivoting and alpha shape return an oriented manifold,
  with or without boundary, for any finite input. Output vertices keep the
  order of the input points; points that were not used stay unreferenced.
- Without normals, all methods but alpha shape estimate them and turn each
  connected part outward. Supplied normals must be consistently oriented.
- Non-finite points return `GEOMLIB_MESH_ERROR_INVALID`; input that gives no
  surface returns `GEOMLIB_MESH_ERROR_DEGENERATE`, never an empty success.
- Results do not depend on global state such as `rand()`.

## Method notes

- **Ball pivoting:** an automatic radius uses five balls, small to large, and
  closes holes of up to 24 edges. A given `ball_radius` uses that ball only.
- **Alpha shape:** a given `alpha` keeps the Delaunay tetrahedra of smaller
  circumradius, which suits solid samples. The automatic mode keeps everything a
  ball cannot reach from outside, with the smallest ball that leaves no point
  bare. In both, tetrahedra are added where the boundary would touch itself.

## Limits

- The output of an alpha shape is always closed, so an open sheet becomes a thin
  solid; coplanar points are an error. Points just below its surface are skipped
  (up to about 9% on tori and genus-2 samples).
- Marching cubes also closes open clouds into a slab.
- Without normals, two sheets closer than the point spacing cannot be told
  apart; ball pivoting then covers one of them.

## Acceptance

`tests/test_reconstruction.cpp`: sphere and torus clouds are closed with the
right Euler characteristic, area and outward volume, for every method, with and
without normals; repeated points, a cocircular plane grid, automatic and given
alpha, repeatable statistics.
