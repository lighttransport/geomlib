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

Corner angles are weighted through `geomlib_tangent_acos`, a degree-6 polynomial
times `sqrt(1-|x|)` approximation of `acos` with float32 maximum error below
`1e-6` (about 1.6x faster than libm `acosf` in a release build). Coefficients
are pinned by IEEE-754 bit patterns shared with the Lean model.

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
and `compute_missing_normals` is set. Flags: `DEGENERATE`, `SEAM`, `ZERO_UV`,
emitted in both per-vertex and per-corner mode (each corner carries its source
vertex's flags). Degenerate tests use exact zero for the UV determinant and
position area. `geomlib_tangent_acos` clamps inputs outside `[-1,1]` (including
`±inf`) and returns a finite value in `[0, pi]` for any non-NaN input; a NaN
input propagates as NaN (caller error). C11, wasm32 safe.

`geomlib_tangent_split_seams(mesh, out)` resolves the `SEAM` condition the
caller is told about: it duplicates each vertex whose incident faces disagree
about UV orientation, once per orientation, so the output mesh is pre-split and
has no seam flags. Positions, normals, UVs, triangle count and the surface are
preserved; only indices are renumbered. Returns the number of splits (>= 0, like
`geomlib_split_nonmanifold_vertices`) or a negative error code.

This helper targets SWTA, which keys seam state per source vertex index.
MikkTSpace welds by the full position/normal/UV tuple, so the bit-identical
duplicates are welded back together and it keeps reporting the seam — correctly,
since it resolves seams internally and does not need the split. A test pins this
(`split: mikktspace still flags the welded seam`).

## Acceptance

`tests/test_tangent.cpp`: flat quad gives `T=(1,0,0)`, `w=+1`,
`B=(0,1,0)`; mirrored UVs give `w=-1` with `B` unchanged; a 45-degree rotated
quad recovers the object-space u/v directions; a UV-mapped sphere yields finite
unit tangents orthogonal to the normals; an all-zero-UV triangle produces a
valid fallback frame with `DEGENERATE|ZERO_UV`; a mirror seam sets `SEAM` on the
shared vertex; `geomlib_tangent_split_seams` duplicates exactly that vertex,
preserves positions/attributes and triangle count, leaves no `SEAM` flags, and
the split mesh keeps the same surface. `geomlib_tangent_acos` is scanned over
200 001 points against
`acosf` (observed maximum error 4.8e-7, asserted below 1e-6) and checked for
endpoints, clamping and monotonicity. A refinement check regenerates
`include/geomlib/generated/tangent_acos_table.h` from the verified Lean model
(`formal/gen_tangent_acos.lean`) and asserts the C implementation reproduces all
2049 entries bit-for-bit. WASM smoke checks `tangentDemo().success`.

**WASM comparison surface.** `web/binding.cc` adds
`createMeshFromArrays(positions, normals, uvs, indices)` (bulk-copied indexed
buffers; normals and UVs may each be omitted) and
`computeTangentFrames(mesh, algorithm)` returning per-corner `Float32Array(4·3T)`
tangents plus a `Uint8Array(3T)` flag array. Both geomlib algorithms emit true
per-corner output with flags, so the corner order matches
`BufferGeometry.toNonIndexed()`; that is what lets `web/demo/tangent.html` diff
all four algorithms corner-for-corner. `web/smoke.mjs` checks the corner counts,
the flag arrays, flat-quad agreement between the two geomlib algorithms,
creation from a mesh with omitted normals, rejection of UV-less meshes, and
rejection of out-of-range indices.

## Lean target

`formal/GeomLibFormal/TangentSpace.lean` verifies, over bounded integers, that
the UV-gradient numerators recover the affine derivative
(`uv_deriv_recovers_u/v`), that the signed UV area is cyclic-invariant and
mirror-negating (`det2_cyclic`, `det2_swap_neg`, `sign_cyclic`,
`sign_swap_flips`), full-vector cyclic invariance and the mirror action
(`sdir_cyclic_component`, `tdir_cyclic_component`, `det2_sneg`, `tdir_sneg`),
that Gram-Schmidt removes the normal component exactly and vanishes iff the
tangent is parallel to the normal (`gs_orthogonal`, `gs_zero_iff_parallel`),
fallback-frame non-degeneracy (`fallback_nonzero`, `fallback_axis_x`),
handedness fixtures (`handedness_identity/mirror`), welding as an equivalence
relation and orientation-separating group keys (`weld_key_equivalence`,
`group_splits_orientation`), a conflict-free mask
(`mask_no_conflict_consistent`), general permutation-invariant weighted sums and
grouped accumulators (`sum_perm_int`, `weighted_accum_perm`, `groupSum_perm`),
that the UV numerators satisfy the original linear system
(`uv_system_first/second`), TBN cross-product orthogonality
(`cross_orthogonal_left/right`), Gram-Schmidt linearity, squared norm,
orthogonal-fix and idempotence (`gs_smul`, `gs_add`, `gs_norm_sq`,
`gs_of_orthogonal`, `gs_idempotent`), cosine-clamp stability
(`clampCa_idempotent`, `clampCa_range`), and cross-product algebra
(`triple_product`, `cross_anticommutative`). The second fallback branch is
covered by `fallback_axis_y`.

`formal/GeomLibFormal/TangentAlgebra.lean` proves the scalar UV-gradient
identities for **all integers** (not a bounded box) using the core
`Init.Omega` tactic (still mathlib-free): `det2_cyclic`, `det2_cyclic_third`,
`det2_swap_neg`, `sdir_cyclic`, `tdir_cyclic`, `det2_sneg`, `tdir_sneg`,
`uv_deriv_u/v` and `uv_system_first/second`, plus the universal vector results:
dot-product commutativity and linearity (`dot3_comm`, `dot3_smul`, `dot3_add`),
the distributive expansions (`sum_orth`, `sum_sq`, `gs_orthogonal_factored`),
cross-product anticommutativity and orthogonality (`cross_anticommutative`,
`cross_orthogonal_left/right`), the scalar triple product (`triple_product`),
and the full Gram-Schmidt identities `gs_orthogonal`, `gs_norm_sq`, `gs_add`,
`gs_smul`, `gs_of_orthogonal` and `gs_idempotent` (with component lemmas).
These are proved
for all integers by a structured reflection: unfold only the outer dot product
with `rfl`, apply the verified distributive lemma, then close the small scalar
residual with `int_ring` (a mathlib-free `simp`+`omega` normalization).

`formal/GeomLibFormal/TangentApprox.lean` pins the float32 coefficients by bit
pattern and establishes, with `decide +native`, dense 20 001-, 100 001- and
1 000 001-point error certificates `|fastAcos(x) - acos(x)| <= 1e-6`, exact
`acos(1) = 0`, clamping, range `[0, pi]` and the reflection identity
`f(x) + f(-x) ~ pi`. The *global* real-analytic statement -- that the same
`sqrt(1-x)·P(x)` approximation is within `1e-6` of `Real.arccos` for every
`x ∈ [0,1]` -- cannot be stated in the mathlib-free core (no `Real.acos`), but
it is now **proved** in the Mathlib workspace by
`formal/mathlib/GlobalAcosBound.lean` (`g_arccos_global_le`), which upgrades the
dense certificate to a whole-interval theorem. See
[`formal/GLOBAL_ACOS.md`](../../formal/GLOBAL_ACOS.md).
