# Contract: screened Poisson reconstruction

**Status:** implemented.

## Sources (papers only)

- Kazhdan, Bolitho, Hoppe, "Poisson Surface Reconstruction", SGP 2006.
- Kazhdan, Hoppe, "Screened Poisson Surface Reconstruction", ACM TOG 32(3), 2013.

## Specification

`geomlib_reconstruct_screened_poisson` finds the function u that minimizes

    integral |grad u - V|^2 + screening / h * sum_i area_i u(p_i)^2

where V spreads the normals over the grid, each times the area its point stands for, and h is
the cell size of the level. u is negative inside.

1. A point's spacing is that of its 8 nearest; its area is its share of that disk, times its
   confidence over the mean confidence of those neighbors.
2. The grid is a cube, `scale` times the longest side of the points. A point reaches the level
   whose cells hold about `samples_per_cell` points, but none with cells below `min_cell`, nor
   beyond `depth`. The finest level is the deepest that a thousandth of the points reach.
3. Trilinear elements on nested grids: 33^3 nodes for level 5, with free boundary; above that
   blocks of 8^3 nodes around the points that reach the level. A normal goes to the level of
   its point. Each level is solved after the coarser ones, for what they leave over, with
   conjugate gradients (at most 60 steps, energy of the residual down by 1e-6).
4. The surface is the level set at the mean of u over the points by area. It is followed from
   the points by `geomlib_sparse_contour`: closed, manifold, and without crossings except
   where `crossing_pairs` says so. Sheets that no point is near are never found.
5. Specks with a diagonal below `min_part` cells go, except the largest part.
6. With `trim`, faces go that have a vertex further from the nearest point than `trim` times
   the spacing there (at least a cell), unless their patch is narrower than 3 times the widest
   such distance, then parts with under a hundredth of the faces. Vertices where
   two fans are left are split.
7. `distance` gives the distance to the nearest point per vertex.

Results do not depend on the number of threads. `max_memory` covers the grid and contouring,
not the search tree; beyond it the call returns `GEOMLIB_MESH_ERROR_MEMORY`. C11, wasm32 safe.

## Differences from the papers

Trilinear instead of quadratic elements: a stencil of 27 instead of 125 nodes. The gradient of
u jumps between cells, so contour normals come from central differences.

## Limits

Normals must point outward. Edges are rounded over about a cell. Two sheets closer than about
two cells merge. For noisy points set `min_cell` to about 3 times the noise that
`geomlib_prepare_points` reports, and `screening` to 1; otherwise bumps and small handles
appear. On noisy smooth shapes the dense solver, which smooths more, is a little closer.

## Acceptance

`tests/test_screened_poisson.cpp`: every shape and capture closed, manifold, with the right
parts and Euler characteristic; clean samples off by less than a quarter cell on average, noisy
ones by less than the noise; at the same depth no worse than `geomlib_reconstruct_poisson` by
more than 0.03 cells;
open scans stay open when trimmed; same result for one and four threads; limits and bad input.

## Lean target

Not yet formalized.
