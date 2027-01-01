# Contract: clean mesh

**Status:** implemented.

## Specification

`geomlib_make_clean_mesh(mesh, params, stats)` runs, in place:

1. [surface_repair.md](surface_repair.md), which leaves good faces alone.
2. With `allow_cut`, and if the mesh is closed and only crosses itself,
   [exact cutting](mesh_cut.md), which keeps edges and all other faces. Faces that cross after
   rounding are smoothed over. Dropped unless the result is clean.
3. [volume_repair.md](volume_repair.md), only if the mesh still has open, crowded, turned or
   pinched parts, crossing faces, or no positive volume, and `allow_volume` is set. All faces
   are new then.
4. With a `target_length`, [anisotropic.md](anisotropic.md) in its isotropic mode, with
   `max_error` and edges of no less than a tenth of the target. Where faces
   cross afterwards, as in the tight folds of noisy surfaces, the vertices around are smoothed,
   over up to three more rings if that is not enough; there `max_error` does not hold. A result
   that is still not clean is dropped, as for slits narrower than twice `max_error`.

`stats` has the report before and after. C11, wasm32 safe. The mesh is unchanged on failure.

## Limits

An open scan is closed: its rim is filled if it has at most `max_hole_edges` edges, else it is
wrapped to a shell. On a real, rough scan that shell had hundreds of small tunnels. For open
scans set `keep_open`: no hole is filled, the grid is not used, and remeshing counts if it
makes no defect worse. Tunnels up to `max_tunnel` go before remeshing if the mesh is manifold
([tunnels](tunnels.md)).

## Acceptance

`tests/test_clean_mesh.cpp`: every broken shape becomes clean with the wanted parts and
topology; the grid is used only for parts that cross; remeshed lengths and error are as
asked; and a broken blob goes on through quads, atlas and bake.

## Lean target

Not yet formalized.
