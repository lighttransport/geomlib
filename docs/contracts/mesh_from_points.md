# Contract: mesh from points or splats

**Status:** implemented.

## Specification

`geomlib_mesh_from_points` runs, each with its own parameters:

0. With `crop`, only points and centers of splats inside `region` count. An empty region is an
   error.
1. `geomlib_prepare_points` ([point preparation](point_prepare.md)); given normals count as
   that contract says.
2. With `adapt_to_noise`, cells of at least 3 times the noise found, and a screening of at most
   1 if the noise is over 0.15 spacings.
3. `geomlib_reconstruct_screened_poisson` ([screened Poisson](screened_poisson.md)).
4. `geomlib_remove_tunnels` ([tunnels](tunnels.md)) for loops up to `max_tunnel` cells.
5. `geomlib_make_clean_mesh` ([clean mesh](clean_mesh.md)) if `clean.target_length` is set or
   faces still cross. With `poisson.trim`, holes stay open and the grid is not used.
6. `geomlib_transfer_point_attributes` for the values, if asked for.

`geomlib_mesh_from_splats` first turns splats into points, orients their normals, and always
limits the screening to 1. The values belong to the splats.

`geomlib_transfer_point_attributes` averages the values of the nearest points with weights
(1 - d / 1.1 d_last)^2. With normals on both sides, points that face away do not count, so that
the colors of a thin wall do not mix; if all face away, all count.

On failure `out` and `out_values` are empty. Results do not depend on the number of threads.
C11, wasm32 safe.

## Limits

Those of the steps. A capture holds a whole scene: use `crop` for an object in it, or the grid
is spent on the background. Noisy splats give hundreds of small tunnels on fine grids; a `depth`
of 6 or so avoids them but loses fine detail. Values are per vertex: detail finer than the mesh needs a bake from a dense
mesh with `geomlib_bake`.

## Acceptance

`tests/test_mesh_from_points.cpp`: colored points and splats to a clean mesh, quads, atlas and
baked color, with no overlaps, at most 2 % misses, and baked colors within 0.03 of the true ones
on average; an open scan stays open; both sides of a thin plate keep their colors; same result
for one and four threads; bad input is refused.

## Lean target

Not yet formalized.
