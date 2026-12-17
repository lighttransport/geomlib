# Design note: exact integer-grid cell extraction for P5

Status: open. This note records the verified facts and the formulation reached
by measurement; the extraction is not yet solved.

## Verified facts (from `FQ_DUMP_UV` dumps, gated path)

- The hard-seam map gives, for every seam pair, `x1 = R^k x0 + t` at both
  endpoints with one integer `t` (max error 9.5e-7 on torus-16x8, 0 on
  sphere-16x8). Distinct `(k, t)` classes: torus 10, sphere 1 (`k=0, t=0`).
- On the torus every cut-boundary original edge is in the seam pair list
  (33/33 paired, 66 boundary half-edges = 2 copies each): node pairing is
  complete.
- The current production walk on torus-16x8 MIQ produces a component that is
  a genus-3 sheet (chi = -8 before caps, 4 boundary loops) with consistent
  orientation, no multi-edges and no duplicate faces.
- Offline canonical-cell prototypes (torus):
  - rasterized covered points, translations reduced to a Z-basis
    `(-2,-1), (3,-6)` (det 15), grid closure + cell dedup: chi = 0 (V=27,
    E=55, F=28);
  - exact cell-level seam gluing in UV parameter: chi = -1 (3 boundary
    loops);
  - corner correspondence from mapped corners: worse; reverted.
- Sphere: the seam transitions are the identity in UV, so UV coincidence
  cannot distinguish the two sides of the slit. The cell complex has 376
  edge incidences over 216 edges (160 edges used twice, 56 once), i.e. the
  two sheets are not exactly coincident after rasterization.

## Cut-mesh topology (measured 2026-12-17, regenerated dumps)

With the current tree-cotree cut (`b5b4181`) both cut meshes are genuine disks
and the seam pairing gives the correct Euler characteristic directly, with no
period lattice needed:

| cut mesh | V | E | F | chi(cut) | boundary edges | boundary vertex occurrences / classes | edge pairs | chi after pairing |
|---|---|---|---|---|---|---|---|---|
| torus-16x8 | 162 | 417 | 256 | 1 | 66 (all degree 2) | 66 / 32 | 33 | 1-34+33 = **0** |
| sphere-16x8 | 155 | 378 | 224 | 1 | 84 (all degree 2) | 84 / 43 | 42 | 1-41+42 = **2** |

So the boundary pairing (a0~a1, b0~b1 per seam pair) is well defined and
correct; the open problem is only transferring that pairing from the seam
polyline to the staircase boundary of the rasterized cell complex, and the
chart-transform machinery used earlier for that transfer is buggy (it
invents a period (-1,0) on the sphere, where every pair transition is the
identity). The next prototype must use the per-pair transitions only, never
propagated chart transforms.

### Earlier note (superseded by the table above)

| cut mesh | V | E | F | chi | boundary | predicted chi after seam gluing |
|---|---|---|---|---|---|---|
| torus-16x8 | 162 | 417 | 256 | 1 | one simple loop, 66 half-edges, 33 seam pairs | 1 - (66-32) + 33 = **0** |
| sphere-16x8 | 126 | 350 | 224 | 0 | one pinched component, 27 vertices in 16 classes, 11 seam pairs | 0 - (27-16) + 11 = 0 (but a sphere must be 2) |

The torus cut is a genuine disk, so a correct exact extraction there must
give chi = 0. The sphere cut is NOT a disk: `fq_unpinch` takes it from chi = 1
(boundary 22) to chi = 0 with a pinched boundary. Skipping it
(`FQ_NO_UNPINCH`, measured then reverted) is mixed: sphere MIQ irregulars
72 -> 98 (worse) but the torus field becomes a sane map (Q 11942 -> 689)
instead of a runaway one. A disk-preserving unpinch is the needed variant.

The best offline torus quotient so far is V=27, E=55, F=28 (chi = 0) but with
one boundary cell (two edges used once), i.e. one cell short of a manifold
torus (a closed quad torus needs E = 2F).

## Formulation

The surface is the cut mesh (a disk) with its boundary sides identified by
the seam transitions. For an integer-grid decomposition:

- VERTICES and EDGES live in UV: covered lattice points and unit edges, with
  seam copies identified by the pairing.
- FACES are counted per preimage component of each unit square in the disk:
  a square cut by the seam has pieces on both sheets. Pieces are connected
  only across shared NON-seam edges.

Counting the pieces naively and then gluing along the seam gives
`chi = chi(disk) = 1` for the sphere, which contradicts `chi = 2`. So the
accounting of how seam tips and seam-crossed squares glue is not yet right:
the combinatorial effect of `fq_unpinch` (fan split at seam tips) must be
mirrored exactly. In Euler terms, gluing `m` seam edge pairs must raise chi by
one on the sphere: `#edge pairs - #vertex pairs = 1`, which depends on the
exact tip pairing (a tree slit with `m` edges has `m+1` tree vertices, and the
boundary visits each twice).

## Why the exact zipper cannot be validated yet (measured 2026-12-17)

On the torus-16x8 MIQ dump (cut mesh a verified disk), the boundary unit
edges of the rasterized cell complex were paired by seam parameter with
endpoint correspondence from `x1 = R^k x0 + t`. Result: only **4 of 118**
boundary unit edges are crossed by the seam (sphere: 0 of 66). The seam is
not the boundary of the covered region for most of its length because the
LSCM UV map **overlaps itself**: the seam period lattice has determinant 15
(one fundamental domain is ~15 unit cells) while the covered image spans
~120 cells. An overlapping parameterization has no well-defined one-quad-
per-cell extraction, so the exact zipper can only be validated after the UV
is injective (the P4 work), not before.

## Next steps

1. Derive the exact vertex-pair count from `fq_unpinch`'s fan split (which
   copy is adjacent to which boundary half-edge) on a hand-checkable fixture
   (single-edge slit on a tetrahedron, then sphere-16x8).
2. Implement the preimage-component count with that exact pairing and require
   torus chi = 0 and sphere chi = 2 on both dumps.
3. Only then port into the gated `FQ_QEX` path (the production walk would be
   replaced by the canonical extraction).

## Tooling committed

- `FQ_DUMP_QUADS`, `FQ_DUMP_UV`, `FQ_HIST` (field_bench) diagnostics.
- `tools/lcq_compare/canonical_cells.py` (rasterized quotient prototype,
  torus chi = 0 in the closed variant).
- `tools/lcq_compare/canonical_cells_exact.py` (cell-level seam gluing
  prototype, torus chi = -1 / sphere chi = 1).
- `tools/lcq_compare/field_dump.c`, `compare_field.py` (stagewise field
  comparison against the LCQ reference).
