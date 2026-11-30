# Contract: Mikkelsen-compatible tangent spaces

**Status:** implemented (Wave 4).

## Source (paper only)

- Morten S. Mikkelsen, "Simulation of Wrinkled Surfaces Revisited", MSc thesis,
  2008 — the tangent-space standard for normal-map baking.
- The public MikktSpace interface description (mikktspace.com): unindexed
  per-corner output, unit tangent + handedness sign, `B = sign*cross(N,T)`,
  consistent results independent of face/vertex order, degenerate primitives
  inherit neighbouring tangent space.

No reference implementation source was transcribed; behaviour was implemented
from the published algorithm. Consequently the result is
**specification-compatible**, not bit-identical to the reference floats.

## Approach

1. **Validate** the mesh (indices, texture coordinates, normals; temporary
   normals are computed when `compute_missing_normals` is set).
2. **Weld** indices whose position, normal and UV are bit-identical (with
   `-0.0` normalised to `+0.0`) using an open-addressed hash table at load
   factor 0.5.
3. **Per-face tangent** from the UV gradients. A face is degenerate when its UV
   determinant is zero or its position area is zero.
4. **Group by (welded vertex, orientation sign)**: consistent-orientation
   sub-groups never average mirrored charts together. Accumulate unit
   `sdir`/`tdir` weighted by the corner angle (from `geomlib_tangent_acos`).
   This replaces the reference union-find while remaining order-independent.
5. **Finalize** each group: Gram-Schmidt the accumulated u-derivative against
   the group normal, normalize, and derive the handedness from the accumulated
   v-derivative.
6. **Emit** one `geomlib_vec4` per face corner (`3 * triangle_count`). Degenerate
   faces inherit a non-degenerate frame of the same welded vertex when one
   exists, otherwise a deterministic fallback frame.

Order independence follows because welding is attribute-keyed, accumulation is
commutative, and group lookup is key-based.

## API / constraints

`geomlib_mikktspace_compute(mesh, opts, out)` produces a per-corner field by
default (`out->per_corner == true`, `out->count == 3*triangle_count`), matching
the standard. Set `opts->per_vertex` to collapse the per-corner result to one
frame per source vertex (`out->count == vertex_count`, `per_corner == false`)
with `SEAM`/`DEGENERATE`/`ZERO_UV` flags, for callers that want an indexed
per-vertex buffer; a vertex whose corners fall in more than one
(weld, orientation) group is flagged `SEAM` and takes the frame of its
larger top-fan (accumulated corner-angle weight), which keeps the collapse
independent of face order. In the default per-corner mode `out->flags` is also
filled (one byte per corner) with the same flag bits SWTA reports: `SEAM` when
the corner's welded vertex is touched by both UV orientations, and
`DEGENERATE`/`ZERO_UV` when the corner's face has zero UV or position area.
`opts->compute_bitangent` also fills `B = w*cross(N,T)`. C11, wasm32 safe.

## Acceptance

`tests/test_tangent.cpp`: flat and mirrored quads produce `w = ±1` per corner;
the per-corner count is `3*T`; a mirror seam yields opposite handedness on the
two charts; relabelling triangle order and cyclically rotating each triangle
leaves every corner frame unchanged within `1e-5` on a well-conditioned
heightfield; sphere and degenerate fixtures stay finite and unit. In
`per_vertex` mode a seam vertex's collapsed frame is also checked to be
order-independent (regression for the first-seen-group collapse), and a vertex
touched by a degenerate face plus a valid negative-orientation face must not be
flagged `SEAM` (degenerate faces carry no orientation). WASM smoke
checks `tangentDemo().success`.

## Lean target

`formal/GeomLibFormal/TangentSpace.lean` shares the verified algebra with SWTA:
UV-gradient correctness, cyclic/mirror determinant behaviour, Gram-Schmidt
orthogonality and the parallel characterization, fallback non-degeneracy,
handedness fixtures, welding equivalence, conflict-free orientation consistency
and permutation-invariant weighted accumulation. The scalar UV-gradient algebra
is also proved for all integers in `formal/GeomLibFormal/TangentAlgebra.lean`.
The angle approximation is certified in `formal/GeomLibFormal/TangentApprox.lean`
(dense float32 error certificate below `1e-6`). Welding and hash-table behaviour
are implementation details covered by the order-independence test.
