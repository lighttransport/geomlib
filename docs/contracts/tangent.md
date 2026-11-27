# Contract: streaming tangent accumulation (SWTA)

**Status:** implemented (Wave 4).

## Source (paper only)

- Eric Lengyel, "Computing Tangent Space Basis Vectors for an Arbitrary Mesh",
  Terathon Software 3D Graphics Library, 2001 — per-triangle UV-gradient
  accumulation, Gram-Schmidt orthogonalization against the vertex normal, and
  the handedness sign `w = sign(dot(cross(N,T), tdir))`.
- Morten S. Mikkelsen, "Simulation of Wrinkled Surfaces Revisited", MSc thesis,
  2008 — orientation/mirror consistency and degenerate-face handling concepts.

No library source (MikkTSpace, meshoptimizer, libigl, CGAL, Geogram) was copied;
the algorithms were written from the published descriptions.

## Approach

Streaming Weighted Tangent Accumulation (SWTA) is a single-pass specialization
of the tangent-space algebra to meshes that are already welded (pre-split at UV
seams, as geomlib's one-UV-per-vertex representation requires). For every
triangle it computes

```
sdir = (t2*dP1 - t1*dP2) / det,   tdir = (s1*dP2 - s2*dP1) / det
det  = s1*t2 - s2*t1
```

and accumulates the unit `sdir` and `tdir` directions at each corner weighted
by the corner angle into two `vec3` accumulators per vertex, so UV slivers
cannot dominate. A one-byte state records whether a
positive and/or negative UV orientation was seen and whether a non-degenerate
face touched the vertex. Finalization Gram-Schmidts the accumulated u-derivative
against the vertex normal and derives the handedness from the accumulated
v-derivative. When accumulation is degenerate a deterministic fallback frame
(`|n.x| < 0.9 ? x : y` reference axis, projected and normalized) guarantees a
finite orthonormal result.

**Deviation from MikkTSpace (explicit).** SWTA emits per-vertex frames, does no
welding/hashing, builds no corner adjacency and allocates no per-triangle or
per-corner scratch. Vertices that see conflicting UV orientations receive
`GEOMLIB_TANGENT_FLAG_SEAM`; callers must split them. This trades MikkTSpace's
automatic seam handling for `O(V)` auxiliary memory and a single triangle pass.
A faithful per-corner variant is provided by `geomlib_mikktspace_compute`.

Memory: two `vec3` accumulators (24 B) + state (2 B) per vertex; no `O(T)`
scratch. Time: `O(T + V)`.

## API / constraints

`geomlib_tangent_compute_streaming(mesh, opts, out)` fills a
`geomlib_tangent_field` of `vertex_count` `geomlib_vec4` (xyz unit tangent, w
handedness). `opts->compute_bitangent` also fills `B = w*cross(N,T)`;
`opts->per_corner` broadcasts the per-vertex frame to `3*T` corners. Requires
texture coordinates; normals are computed into a temporary buffer when absent
and `compute_missing_normals` is set. Flags: `DEGENERATE`, `SEAM`, `ZERO_UV`.
Degenerate tests use exact zero for the UV determinant and position area.
C11, wasm32 safe.

## Acceptance

`tests/test_tangent.cpp`: flat quad gives `T=(1,0,0)`, `w=+1`,
`B=(0,1,0)`; mirrored UVs give `w=-1` with `B` unchanged; a 45-degree rotated
quad recovers the object-space u/v directions; a UV-mapped sphere yields finite
unit tangents orthogonal to the normals; an all-zero-UV triangle produces a
valid fallback frame with `DEGENERATE|ZERO_UV`; a mirror seam sets `SEAM` on the
shared vertex. WASM smoke checks `tangentDemo().success`.

## Lean target

`formal/GeomLibFormal/TangentSpace.lean` verifies, over bounded integers, that
the UV-gradient numerators recover the affine derivative
(`uv_deriv_recovers_u/v`), that the signed UV area is cyclic-invariant and
mirror-negating (`det2_cyclic`, `det2_swap_neg`, `sign_cyclic`,
`sign_swap_flips`), that Gram-Schmidt removes the normal component exactly
(`gs_orthogonal`), that a conflict-free mask forces one orientation
(`mask_no_conflict_consistent`), and order-independent accumulation
(`accum_order_free`).
