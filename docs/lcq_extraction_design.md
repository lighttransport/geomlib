# Design note: exact integer-grid cell extraction for P5

Status: implemented design (2026-12-18). The extraction now uses the exact
unit-cell pullback on the hard-seam cut atlas; the earlier diagnostics below
are kept as measurement history. Phase 6 evaluation keeps this path opt-in
behind the gated flags rather than promoting it to the default.

## Production design (2026-12-18)

Gate: `FQ_CONECUT=1 FQ_HARD_SEAM=1 FQ_QEX=1` (with `FQ_NO_UNPINCH=1
FQ_P4_EARLY=1` on the closed fixtures). The default path is unchanged.

1. **Deterministic seam rotations `k`.** For closed surfaces with
   `chi = V - E + F > 0` the seam holonomy must carry the Gauss-Bonnet
   charge. Choose `N = 4*chi` seam-graph vertices (vertices incident to seam
   pairs with seam degree > 1; fall back to all seam vertices if fewer than
   `N`), using deterministic farthest-point sampling in 3D seeded at the
   maximum-x seam vertex (ties lower original-vertex index). Assign target
   `delta = +1` (quarter-turn index) at those vertices and solve the seam
   tree flow bottom-up on a BFS spanning tree rooted at the smallest seam
   vertex; non-tree pairs keep `k = 0`. For `chi <= 0` (torus/genus > 0)
   set all `k = 0`; negative branch points are handled in step 2. This
   reproduces the clean sphere-16x8 (`{3:8,4:...}`), sphere-64x32,
   cube, torus (`{4:...}`) and genus-2 (`{4:...,8:2}`) seam assignments.

2. **Branch-point lattice placement.** For `chi <= 0` all seam rotations
   are zero, and the P4 barrier solve first reaches a fold-free UV. The
   solver then accumulates UV angles per original vertex across its cut
   copies and computes the quarter-turn defect `4 - angle_sum/(pi/2)`.
   Negative branch points with defect below `-1.5` (genus-2 has two `-4`
   vertices with `8*(pi/2)` total angle) are snapped to the nearest
   half-quad lattice point `(round(2*u)/2, round(2*v)/2)`. For each such
   vertex one unpinned DSU representative/cut copy per seam class gets a
   spring target; a deterministic 14-stage L-BFGS continuation grows the
   pin weight (`1e-4 * 8^stage`, `FQ_P4_SNAP_MU` default `1e-3`) while
   keeping all triangle determinants positive, and the final stage writes the
   exact lattice target into the reduced variable. The solver refreshes the
   context pin pointers after allocating auto-pins. Post-solve SLIM, cone
   re-snap, seam untangle, and the final local untangle/Tutte stages are
   skipped on the `FQ_QEX` path so the lattice pins and exact seam transforms
   survive. The genus-2 dump reaches zero flips and a clean chi = -2
   pullback (field `V=2298, E=4600, F=2300`; MIQ `V=2894, E=5792,
   F=2896`), with both rows closed, manifold, oriented, and only the two
   valence-8 branch points irregular.

3. **Unit-cell pullback extraction.** Work in doubled quad UV (`U = 2*u`,
   `V = 2*v`); this makes every cone/branch singularity land on a unit-grid
   vertex (sphere cones at integer or half-integer quad UV, genus-2 branch
   points at `(6,21)`/`(13.5,22)` -> `(12,42)`/`(27,44)`).
   - For each cut triangle, enumerate face pieces `(tri, cell)` with positive
     intersection area against the open unit square (`area_eps = 1e-14` so
     tiny degenerate slivers still participate instead of opening holes),
     edge pieces `(tri, unit segment)` clipped to the closed triangle, and
     vertex pieces `(tri, integer point)` in the closed triangle.
   - Build directed seam transforms from the final P4 pair list and the
     final UV: `x_side1 = R^k x_side0 + t` with integer
     `t = round(mid1 - R^k mid0)` from the endpoints.
   - Glue pieces across every shared interior mesh edge and across every
     boundary seam edge: face pieces whose cells meet the shared edge are
     identified via the exact integer cell transform; edge/vertex pieces on
     the edge are identified by exact segment/point transform. Pieces are
     joined by DSUs (faces, edges, vertices).
   - For every face piece component, propagate integer frames by BFS from
     the lowest-index piece. A face is valid only if all four abstract cell
     corners map into each piece's vertex pieces and resolve to exactly one
     vertex DSU component each; duplicate corners are rejected.
   - Lift each used vertex component to 3D by barycentric interpolation in
     its first contributing cut triangle and emit its oriented quad.

4. **Acceptance invariants.** Emit the extracted quad mesh only when every
   face has four distinct corners, every undirected edge has exactly two
   oppositely oriented incident quads, and there are no boundary or
   non-manifold edges. The log line
   `fq: PB V=... E=... F=... chi=... badface=... bnd=... nm=... ori_bad=...
   incon=... seam_miss=...` records the result. On acceptance the pullback
   output replaces the legacy QEx output and skips its cleanup passes
   (duplicate/component filtering, doublet merge, edge flips, odd-hole
   pairing, hole fill). The legacy QEx tracer fallback and its obsolete
   experimental A/B flags were retired in the 2026-12-18 cleanup; when the
   pullback rejects, the gated path reports rejection instead of falling back,
   and the default (ungated) path is unchanged.

## Phase 6 evaluation status (2026-12-18)

`tools/quad_compare/field_bench --p5 --time` runs this pullback on closed
manifold fixtures (skipping non-closed inputs) and records the full table in
`docs/contracts/quadremesh.md`. Against the pairing path, the pullback passes
zero flips, closed manifold/oriented all-quad output, expected Euler
characteristic and Hausdorff upper bound on all 12 closed field/MIQ rows, but
fails the other promotion gates: genus-2 has 2 irregular valence-8 branch
points instead of 8 field cones, mean/min scaled Jacobians still miss the
pairing/0.2 thresholds on the cube and genus-2 rows, and runtime is
0.27-16.67 s versus 0.000-0.041 s for pairing. Post-evaluation hardening adds
adaptive P5 relaxation (24 total smoothing iterations kept only when min and
mean Jacobian improve) and ignores the hard-seam flags on non-closed inputs
so unsupported open meshes stay on the default path. Decision: keep pairing
as default; keep this extraction opt-in behind the five-flag gate
(`FQ_QEX=1 FQ_CONECUT=1 FQ_HARD_SEAM=1 FQ_NO_UNPINCH=1 FQ_P4_EARLY=1`).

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

## Negative results and open blockers (2026-12-18 follow-up experiments)

- **Negative-cone branch sector (genus-2).** A valence-5 cone needs a seam
  through its vertex with at least two cut copies (seam degree >= 2) so the
  total UV angle can exceed 360 degrees. Adding shortest seam paths to all 8
  field cones on the clean tree-cotree cut graph (`FQ_P5_NO_BRANCHCUTS`
  experiment) reaches P4 zero flips, but the barrier still lands in the mixed
  sector: `7/8` cones became valence-1 (`+3` defect) with compensating `-4`
  branch points, or `4/8` valence-5 with 4 compensating branch points.
- **Exhaustive Z4 handle holonomy search.** For the genus-2 cut graph the
  seam-pair graph has four non-tree edges, so all 256 handle `k` cocycles were
  enumerated with the field cones as targets. Best valid integer map: **4 of
  8** cones at valence 5 (clean cut graph, code 96); the default branch-cut
  graph reached at most **3 of 8**. The other cones stayed at valence 1 and
  were balanced by `-4` branch points. Some cocycles produced fractional
  vertex defects (inexact seam congruence through rotation pins) and were
  rejected. Single-component translation shifts, initial-candidate and
  post-barrier boundary-neighbor kicks, and angle-penalty continuations
  reverted to the same sector or left folds.
- **Sector invariance.** Within a fold-free connected component the per-origin
  total UV angle is topologically fixed (angle penalty has zero gradient
  there), so changing a cone from valence 1 to valence 5 requires a different
  cut/spine topology or a continuous-angle homotopy that crosses a twist
  sector, not a local optimizer kick.
- **P5 relaxation saturation.** Raising the adaptive tangential/planarization
  relaxation from 24 to 50-250 iterations does not approach the Phase 6
  Jacobian targets: cube field plateaus at `0.287/0.658`, cube MIQ at
  `0.108/0.692`, genus-2 field stays `0.172/0.623`, and genus-2 MIQ stays
  `0.238/0.735` (min/mean). A shape-targeted quad optimizer and the correct
  cone layout are both still required.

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

## Historical next steps (superseded by the production design above)

1. Derive the exact vertex-pair count from `fq_unpinch`'s fan split (which
   copy is adjacent to which boundary half-edge) on a hand-checkable fixture
   (single-edge slit on a tetrahedron, then sphere-16x8).
2. Implement the preimage-component count with that exact pairing and require
   torus chi = 0 and sphere chi = 2 on both dumps.
3. Only then port into the gated `FQ_QEX` path (the production walk would be
   replaced by the canonical extraction).

## Pullback cell complex on the cut mesh (2026-12-17, Phase 2 attempt)

`tools/lcq_compare/canonical_pullback.py` replaces the global raster with the
exact pullback of the integer grid onto the cut surface: for each triangle it
constructs face pieces `(triangle, unit cell)`, edge pieces
`(triangle, unit grid segment)` and vertex pieces `(triangle, integer point)`,
then glues them across shared mesh edges and across seam pairs using only the
per-pair transitions `x1 = R^k x0 + t`.

Measured on the current dumps (`tuv2`, `suv2`):

| dump | folded triangles | F | E | V | chi | face_edge_hist | eface | valence |
|---|---|---|---|---|---|---|---|---|
| tuv2 (torus) | 4 | 405 | 797 | 396 | **4** | nonquad 118, quad 287 | 2 every | 4:393, 5:2 |
| suv2 (sphere) | 1 | 515 | 1025 | 513 | **3** | nonquad 54, quad 461 | 2 every | 4:512, 0 irregular |

Key results:

- Global UV overlap is harmless: the pullback builds a closed cell complex on
  the surface regardless of how many sheets cover the same UV cell.
- Every edge has exactly two incident faces in both dumps.
- The Euler characteristic is exactly `chi_surface + #folded_triangles`
  (torus `0 + 4 = 4`, sphere `2 + 1 = 3`), and every non-quad face contains a
  fold-triangle piece (torus: all 118; sphere: 51/54, the rest adjacent).
- Valence is almost everywhere 4 (torus 393/395, sphere 512/513; the 1 extra
  vertex is isolated). This is the valence structure the target extraction
  needs, far better than the walk output (irr 56/107/429).

So the remaining blocker is strictly **local fold-free UV**:
1. Sphere: a single seamless chart with identity transitions is impossible
   fold-free. The signed UV area over the closed surface must sum to zero, so
   any single-chart map has positive area equal to negative area; the current
   sphere dump has 1 folded triangle of area ~258, balancing the positive
   triangles. Eliminating all sphere folds requires multi-chart / cone-sheet
   transitions, not another descent.
2. Torus: topology allows a fold-free periodic map; current dump has 4 folded
   triangles (2 interior, 1 boundary, 1 mixed). A fold-free torus UV would
   make the pullback extraction produce an all-quad closed chi=0 torus with
   valence 4 everywhere without further extraction changes.

### Plan impact

Phase 2's sheet-labeled canonical extraction is proven to work on positive
triangles (valence and local manifoldness are right); the port into C waits on
Phase 1's fold-free/multi-chart parameterization. The single-chart sphere
target must be dropped/replaced by a cone-chart formulation rather than
retried by optimizers.

## Tooling committed

- `FQ_DUMP_QUADS`, `FQ_DUMP_UV`, `FQ_HIST` (field_bench) diagnostics.
- `tools/lcq_compare/canonical_cells.py` (rasterized quotient prototype,
  torus chi = 0 in the closed variant).
- `tools/lcq_compare/canonical_cells_exact.py` (cell-level seam gluing
  prototype, torus chi = 0 / sphere chi = 2 via seam pairing).
- `tools/lcq_compare/canonical_pullback.py` (pullback cell complex on the cut
  mesh; exact except folded triangles, valence measured as above).
- `tools/lcq_compare/field_dump.c`, `compare_field.py` (stagewise field
  comparison against the LCQ reference).
