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
