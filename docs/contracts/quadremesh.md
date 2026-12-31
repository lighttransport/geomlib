# Contract: quad remeshing

**Status:** implemented (Wave 3; robust matching and all-quad output added).

## Sources (papers and documentation only)

- Botsch, Kobbelt, Pauly, Alliez, Levy, "Polygon Mesh Processing", AK Peters
  2010, chapter on remeshing (indirect triangle-to-quad conversion).
- Remacle, Lambrechts, Seny, Marchandise, Johnen, "Blossom-Quad: A
  non-uniform quadrilateral mesh generator using a minimum-cost perfect
  matching algorithm", IJNME 2012 (triangle pairing as a matching problem).
- Huang, Zhou, Niessner, Shewchuk, Guibas, "QuadriFlow: A Scalable and Robust
  Method for Quadrangulation", SGP 2018 (target semantics and failure modes).
- Bommes, Zimmer, Kobbelt, "Mixed-Integer Quadrangulation", SIGGRAPH 2009
  (reference for the later field-aligned phase only).

CGAL, libigl, Geogram and QuadriFlow are **comparison-only black boxes** under
`third_party/`. Their source is never read or copied into the core library;
they are not linked into `libgeomlib`, the WASM build, or installed targets.
`tools/quad_compare/` invokes them as external executables and compares the
resulting meshes numerically.

## Approach

1. **Pre-remesh (optional).** When `target_edge_length > 0`, run
   `pre_remesh_passes` rounds of split (> 4/3 target), collapse (< 4/5 target)
   and min-angle edge flips (Botsch and Kobbelt, SGP 2004) in
   `src/geomlib_premesh.c`. Creases and boundaries stay in place, collapses
   need the link condition and may not turn a face over, and the triangle count
   is bounded by `max_memory_bytes`. The public one-operation-per-pass
   primitives (`geomlib_refine_edges`, `geomlib_coarsen_edges`) are not used.
2. **Topology cleanup.** Remove duplicate faces, orient consistently, drop
   isolated vertices, then build the unique undirected edge set. Edges with
   more than two incident faces are excluded from pairing.
3. **Candidate scoring.** For each interior edge shared by two triangles,
   evaluate the merged quad:
   - dihedral angle between the two triangle normals,
   - all four interior angles against `min_quad_angle`/`max_quad_angle`,
   - minimum corner sine (scaled Jacobian proxy),
   - best-fit-plane planarity normalized by the mean edge length,
   - aspect ratio.
   Pairs over `max_dihedral`, outside the angle bounds, or across a sharp
   feature (`preserve_features`, `feature_angle`) are rejected. Accepted pairs
   receive a scalar cost and are sorted.
4. **Matching.** Greedy cost-ordered pairing, then augmenting paths on the
   triangle dual graph (BFS). The BFS is exact for bipartite dual graphs, which
   covers regular quad meshes, but it does not contract odd blossoms; the
   result is therefore *maximum-cardinality in practice*, not a proof of
   global optimality. A bounded 2-opt pass then swaps pairs when the total
   geometric cost decreases without changing cardinality. Meshes above
   `max_matching_triangles` (default 200,000) use greedy + 2-opt only, which
   leaves far more triangles unpaired (16% vs 2% on irregular meshes).
5. **Emission.** Matched pairs become quads in the orientation of the first
   triangle; unpaired triangles are kept. Mixed mode satisfies
   `2Q + T = T_input`.
6. **Relaxation.** Optional tangential Laplacian smoothing followed by
   best-fit-plane projection of quad corners. Boundary vertices and vertices
   incident to sharp feature edges are locked. Every moved vertex is projected
   back onto the input surface with the BVH/lightrt closest-point query when
   `project_to_surface` is set.
7. **All-quad mode (optional).** A conforming linear Catmull-Clark split gives
   every edge a midpoint and every `n`-gon `n` quads: `4Q + 3T` quads, no
   triangles. Original vertex positions are unchanged before optional surface
   projection. This raises the face count; it does not remove the mixed output
   from the pipeline.
8. **Local subdivision (optional).** Conforming red-green refinement of the
   mixed mesh. Triangles become 3 quads each; every edge shared with a triangle
   gets a midpoint. A quad with `k` midpoint-bearing edges is kept for `k = 0`,
   split into two quads for `k = 2`, refined into a triangle + quad for `k = 1`
   and two quads + triangle for `k = 3`, and split into four quads around a
   centre vertex for `k = 4`. No midpoint is introduced on an edge that does
   not already have one, so no T-junctions are created and the refinement stays
   local. Produces fewer faces than linear subdivision (e.g. 224 vs 480 for a
   sphere with 96 quads and 32 triangles).

## Invariants

- Output indices are in range and each face has distinct vertices.
- Mixed mode conserves input triangles: `2Q + T = T_input`.
- Pairing never merges across a boundary or non-manifold edge.
- `geomlib_quadmesh_validate` requires an edge-manifold, consistently oriented
  mesh with non-degenerate faces.
- `geomlib_quadmesh_stats` reports `V - E + F`, boundary/non-manifold edges,
  all-quad ratio, scaled-jacobian proxy, angle extrema/deviation, planarity,
  aspect ratio, irregular interior vertices and a valence histogram.
- The scaled Jacobian of the stats rates the triangles of a quad: a square gets
  0.828 and some skewed quads more. `min/mean_corner_jacobian` is the sine of the
  corner angle: a square gets 1, and a corner that folds over is negative.
- Remeshing is deterministic for a fixed input and parameter set.

## API / constraints

```c
geomlib_quadremesh_params geomlib_quadremesh_params_default(void);
int geomlib_remesh_to_quads(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output);
int geomlib_quadmesh_compute_stats(const geomlib_quadmesh *m,
                                   geomlib_quadmesh_stats *stats);
int geomlib_quadmesh_validate(const geomlib_quadmesh *m,
                              geomlib_quadmesh_stats *stats);
int geomlib_quadmesh_to_trimesh(const geomlib_quadmesh *m,
                                geomlib_trimesh *out);
int geomlib_quadmesh_linear_subdivide(const geomlib_quadmesh *in,
                                      geomlib_quadmesh *out);
int geomlib_quadmesh_local_subdivide(const geomlib_quadmesh *in,
                                     geomlib_quadmesh *out);
```

Defaults: maximum-cardinality matching, mixed output, feature and boundary
preservation, 3 smoothing iterations, 2 planarization iterations, surface
projection, no pre-remesh. `params == NULL` uses the defaults. C11, wasm32
safe, no external dependencies.

`params->max_memory_bytes` is a hard cap on the remeshing working set
(0 = 10 GiB; 32-bit targets are capped at `SIZE_MAX`). It is checked against a
conservative per-triangle bound before any allocation and the call returns
`GEOMLIB_MESH_ERROR_MEMORY` when the input cannot fit. The field-aligned
pipeline (`geomlib_quadrangulate_field`, including the P5 path) enforces the
same cap before doing any work and zeroes the output on rejection.

## Performance and memory

Measured on subdivided sphere fixtures with a minimal driver (load + remesh
only, mixed output, `build-nobe`):

| Triangles | Time | Peak RSS | Input bytes | RSS / input |
|---|---|---|---|---|
| 3,584 | 0.02 s | 5.2 MB | 65 KB | process baseline |
| 14,336 | 0.11 s | 6.8 MB | 258 KB | process baseline |
| 57,344 | 0.47 s | 14.9 MB | 1.03 MB | ~14x |
| 229,376 | 2.1 s | 48 MB | 4.13 MB | ~12x |

Input bytes are vertex + index arrays (12 B per vertex, 12 B per triangle).
Scaling is near-linear in the triangle count. Work that keeps the footprint
down: duplicate faces are removed with a sort (not O(n²)), the edge array and
BVH nodes are allocated to their exact final size, the accel builds a single
acceleration structure, the projection structure is built only after the
matching peak, and glibc builds trim the arena between phases. The remaining
working set is dominated by the O(T) candidate/graph arrays and the
projection BVH. The 2x-input working-set target is below the floor set by the
input copy, the output mesh and the projection structure; 10x is reachable
for large inputs.

## Acceptance

`tests/test_quadremesh.cpp`:

- planar 5x5 grid: 25 quads, no triangles, all-quad ratio 1, planar quads,
  well-shaped quads, boundary count 20, deterministic;
- greedy mode still pairs at least 20 of the 50 triangles;
- welded cube: 6 quads, `chi = 2`, closed;
- UV sphere: valid manifold output, closed, `chi = 2`, low sampled Hausdorff
  distance, all-quad mode and direct linear subdivision produce only quads;
  local subdivision produces a valid manifold mesh with fewer faces than
  linear when the input is mixed;
- parametric torus: closed, `chi = 0`;
- odd triangle count (3-triangle fan): mixed element conservation and all-quad
  mode output;
- welded cylinder: valid, no non-manifold edges;
- open parts: a torus with a jagged hole (and its turned copy and the other
  diagonal) and a sphere with two jagged holes pass the boundary gates; two
  seeded random jagged holes from the 80-hole sweep do as well (Jacobian > 0.2,
  gap <= 0.15, cover >= 0.97, no corners lost);
- field pipeline at 16x8: valid manifold all-quad patch;
- field pipeline at 64x32: valid, manifold, one boundary loop and `chi = 1`
  (a single disk patch, cleared of the LSCM folds);
- gated hard-seam P4 path (`FQ_HARD_SEAM=1 FQ_CONECUT=1 FQ_P4_EARLY=1`):
  sphere/torus at 16x8 and 64x32 plus welded cube, field and MIQ, all reach
  zero P4 flips, zero final cut-UV flips, exact P4 seam residual (<=1e-12),
  propagated residual <=1e-4, and valid all-quad output;
- gated P5 unit-cell pullback path (`FQ_QEX=1 FQ_HARD_SEAM=1 FQ_CONECUT=1
  FQ_P4_EARLY=1 FQ_NO_UNPINCH=1`): sphere/torus at 16x8 and 64x32, welded
  cube and SDF genus-2, field and MIQ (12 rows); every row accepts the
  pullback, has zero P4 post flips, and produces a valid, consistently
  oriented, closed manifold all-quad mesh with Euler characteristic
  `2/2/0/0/2/-2` and irregular count `8/8/0/0/8/8`;
- optional pre-remeshing still yields a valid mesh.

`web/smoke.mjs` continues to check a nonzero quad count through the unchanged
`geomlib_remesh_to_quads` signature.

## Lean target

`formal/GeomLibFormal/QuadRemesh.lean` (core Lean, no mathlib; checked by
`formal/check.sh`) models the integer arithmetic of the open-surface lattice path:

- `rot2` is the quarter-turn table of `fq_rot_vec` (`src/geomlib_quad_internal.h`)
  and `lattice_rot` (`src/geomlib_quadfield_lattice.c`); `rot2_comp`, `rot2_inv`
  and `rot2_det` prove the group law, the inverse `4 - k % 4`, and that the
  determinant of two vectors is kept.
- `unfoldUV` and `initZ` model `fq_unfold_uv` and the initial unknowns of
  `geomlib_fq_unfold`. `pinned_keeps_uv` proves that a loop vertex pinned by
  `part_unfold` (both dof components -1, offset set to its current UV, unknown
  initialised to zero) keeps its UV, and `frozen_unknown_stays_zero` that a
  fixed dof stays at zero through any number of updates, since `fq_unfold_eval`
  zeroes its gradient.
- `loop_steps_are_side_sum` proves that the step count of a lattice loop
  (`lattice_lengths` sums the arcs' vectors into the loop and into each side)
  equals the sum of its sides' step counts.
- `moebius_all_quads` and `moebius_short_leaves_triangles` prove that pairing
  takes two triangles per quad: the Moebius strip's 576 triangles give 288
  quads, and 287 quads or fewer leave at least two triangles;
- `moebius_size_gate_fails` and `moebius_no_pass`: with `want = area / size² =
  216.37`, 288 quads give ratio 1.331, over the 1.33 gate (`moebius_no_pass`: any
  pairing either has `q ≥ 288` and fails the size gate or leaves two triangles).

`formal/GeomLibFormal/Quads.lean` models the quad-mesh counts of
`geomlib_quadmesh_compute_stats` and the angle bound of `disk-coarse`:

- `boundary_edges_even`, `euler_quad_closed`, `euler_quad_open`,
  `quad_gauss_bonnet` prove from `2E = 4Q + B` that the boundary has an even number
  of edges, `V - Q = χ` without boundary, `V - Q = χ + B/2` in general, and
  `Σ_v (4 - deg v) - V_b = 4χ` with `deg` the incident edge count (equivalently
  `Σ_v (4 - qdeg v) - 2 V_b` with `qdeg` the incident quad count);
- `moebius_input_*` and `moebius_quad_*` prove the strip's counts (336 vertices,
  576 triangles, 96 boundary edges, `χ = 0`; 288 quads give `E = 624` and keep 336
  vertices);
- `octagon_disk_deviation` and `octagon_disk_mean_deviation` prove that a quad with
  two rim corners summing to 135° deviates by at least 45°, eight such pairs plus
  32 other corners summing to 3240° deviate by at least 720° in total, so 12 quads
  filling the octagon have mean angle deviation at least 15°. Fewer quad maps
  reach 17.9°, so no map of that shape at 12 quads can pass the 15° gate.
- `octagon_deviation_general`, `octagon_mean_ge_15`, `disk_coarse_size_fails` and
  `disk_coarse_no_pass` generalize this to any quad count: the octagon rim gives
  mean deviation at least `180/Q` degrees, so `Q ≤ 12` fails the 15° skew gate,
  while `want = 9.148` puts `Q ≥ 13` over the 1.33 size gate (`13/9.148 = 1.42`).
  No quad count on `disk-coarse` passes both gates.

`formal/GeomLibFormal/LatticeRules.lean` models the integer step-count rules of
`lattice_open_cost`, `lattice_bent_penalty` and `lattice_lengths`:

- `smallTerm` — the `small` term: a side below its minimum pays the difference;
  minimums are 1 for an arc and 3 for a loop; zero exactly when the minimum is met;
- `loopMinActive` — a loop gets a bend minimum only for 4 to 249 bends
  (`nb > 3 && nb < 250`); `loopPenalty` (weight 5) is zero exactly when the loop has
  at least `b` steps, positive when short of them;
- `bentSidePenalty` — the short bent side term: zero exactly when the side gets
  at least 2 quads, positive at one quad or zero;
- `sqSum` — the squared side-length mismatch (`even` term): zero exactly when every
  side matches its geometric length.

`formal/GeomLibFormal/Pairing.lean` models pairing and all-quad subdivision counts:

- `pairStep_invariant`, `pairSteps_counts`, `pairSteps_invariant`,
  `pairSteps_all_paired` — pairing keeps `2Q + T`; `n` pairs turn `(q, t)` into
  `(q + n, t − 2n)`; pairing all triangles gives half as many quads (`pairSteps 288
  0 576 = (288, 0)`);
- `paired_quad_angle_sum` — the quad from two triangles across a diagonal sums to
  360°; `quad_gate_deviation` — the gate `[30°, 150°]` bounds each corner's
  deviation by 60°;
- `subdivideQuads`, `subdivideBoundary`, `subdivideVertices` — `geomlib_quadmesh_linear_subdivide`
  gives `4Q + 3T` quads, `2B` boundary edges and `V + E + F` vertices (Moebius:
  1152 quads, 192 boundary edges, 1248 vertices);
- `pinned_keeps_uv_steps` in `QuadRemesh.lean` — a pinned loop vertex keeps its UV
  through any number of updates.

`formal/GeomLibFormal/RimSnap.lean` models the rim classification and snap rules of
`geomlib_fq_boundary_build` and `geomlib_fq_rim_init`:

- `isCorner` — a corner when the angle defect exceeds 45° (60° in the strict
  modes); `corner_threshold_loose`, `corner_threshold_strict`, `staircase_is_corner`
  and `mild_defect_not_corner` pin the thresholds and the torus-hole defects;
- `isBend` — a bend when not a corner and the chord turn exceeds 20°; `turn_17_not_bend`,
  `turn_18_not_bend`, `turn_20_not_bend`, `turn_21_is_bend`, `corner_not_bend`,
  `bend_not_corner`, `torus_hole_mild_turns`, `torus_hole_bends` give the torus-hole
  rim: 14 corners, 2 bends at 26.2°, and 4 mild turns (16.9° and 18.0°) that are
  neither corners nor bends, so snapping never moves them;
- `snapReach` — the snap radius `0.5² = 25` hundredths of a quad squared
  (`half_quad_boundary`, `snap_reach_under_half_quad`), and `fixedAtCorner` — a grid
  vertex on a corner is fixed (`corner_grid_fixed`);
- `snapWalk` — the snap loop visits rim vertices in order and skips fixed grid
  vertices: `snap_never_moves_fixed` (a corner's grid vertex is never moved),
  `snap_moves_each_grid_once` (no grid vertex is snapped twice),
  `snap_candidate_turn_gt_20` and `mild_turn_not_candidate` (only turns over 20° are
  candidates).

`formal/GeomLibFormal/Cones.lean` models the cone count of `geomlib_fq_open_cones`:

- `cornerValue` — the rounded quarter turns map to 1 (positive), -2 (below -1) or
  -1 (`cornerValue_pos`, `cornerValue_neg`, and the four small values);
- `coneCount chi turns = |4 χ - turns|` — `coneCount_nonneg`, `coneCount_eq_zero_iff`
  (no cones iff `turns = 4χ`), `coneCount_closed` (a closed surface has `|4χ|`
  cones); `tri_boundary_parity` — `2E = 3T + nb` makes `T + nb` even;
- measured: `torus_hole_turns` (`6·1 + 6·(-1) + 2·(-2) = -4`), `torus_hole_euler`
  (`795 - 2368 + 1572 = -1`) and `torus_hole_cones` (0 cones); `disk_coarse_euler`
  (`17 - 40 + 24 = 1`) and `disk_coarse_cones` (4 cones, turns = 0 because the 45°
  turns sit on the corner threshold); `sphere_cones` (χ = 2 → 8).

`formal/GeomLibFormal/Valence.lean` models the valence sums behind
`geomlib_quadmesh_compute_stats` (`irregular_vertices`: interior vertices whose quad
degree is not 4):

- `deficit_identity` — splitting `Σ_v (4 - deg) - 2 V_b = 4χ` into interior and
  boundary parts gives `Di + Db = 4χ` with `Di = Σ_int (4 - deg)` and
  `Db = Σ_b (2 - deg)` (deg = incident quads; edge valence on the boundary is one
  more); `closed_deficit` — with no boundary `Di = 4χ`;
- `closed_all_deg4_is_torus` — a closed quad mesh with all interior degrees 4 has
  `χ = 0`; `deficitSum_ne_zero_has_irregular` — non-zero deficit means some degree is
  not 4;
- `deficitSum_of_counts`, `sphere_irregular_balance`, `sphere_at_least_eight_irregulars`
  — with degrees only 3, 4 and 5, `t3 - t5 = 4χ`, so on a sphere `t3 + t5 ≥ 8`;
- `disc_boundary_deficit_nonpos`, `disc_interior_deficit_at_least_four`,
  `disc_has_interior_irregular` — with no degree-1 boundary vertices an open mesh
  (`χ ≥ 1`) has `Di ≥ 4` and an interior irregular vertex;
- measured histograms: `torus_hole_*` (591 × degree 4 interior; boundary 6 × 1,
  10 × 2, 6 × 3, 2 × 4 gives `Db = -4 = 4χ`, `χ = -1`), `disk_coarse_deficits`
  (`Di = 4`, `Db = 0`, `χ = 1`), `octahedron_deficit` (`Di = 8`, `χ = 2`),
  `moebius_deficits` (`Di = Db = 0`, `χ = 0`).

`test_valence_identities` in `tests/test_quadremesh.cpp` computes the quad degrees
and the deficits on the octagon, octahedron, torus-hole and Moebius fixtures and
checks `Di + Db = 4χ`, the histograms above, and that `irregular_vertices` matches.

`formal/GeomLibFormal/Closed.lean` models the closed sphere fixtures and their size
gates:

- `sphere_vertices`, `closed_min_quads` — a closed sphere quadrangulation has
  `V = Q + 2`, and with every vertex of degree at least 3 (`4Q = Σdeg ≥ 3V`) it has
  at least six quads; `octahedron_counts`, `octahedron_degree_sum`,
  `octahedron_at_bound` — the octahedral quadrangulation (`V = 8`, `E = 12`, `Q = 6`,
  all degrees 3) meets the bound;
- `tetra_want_bounds` (`173² ≤ 3·100² ≤ 174²`, so `1.73 ≤ √3 ≤ 1.74`) and
  `octa_want_bounds` (`346² ≤ 12·100² ≤ 347²`, so `3.46 ≤ 2√3 ≤ 3.47`) bound the
  fixtures' `want = area / size²` without reals;
- `octahedron_size_gate_fails`, `tetrahedron_size_gate_fails` — `Q ≥ 6` with those
  bounds gives `100 Q / want > 133 / 100` (ratio ≥ 1.73 and ≥ 3.45): the SIZE flag of
  both coarse closed shapes is a consequence of the count, not a search miss;
- `tetra_split_quads`, `tetra_vertices`, `tetrahedron_counts`, `tetra_quad_sum`,
  `tetra_quad_deviation`, `tetra_mean_deviation`, `tetra_gate_needs_rounding` — the
  tetrahedron's split gives 12 quads of angles 60° 90° 120° 90° with mean deviation
  exactly 15°, so its SKEWED flag (measured `15.000001`) is float rounding on the
  gate.

`test_closed_size_gates` checks the two fixtures: counts, Euler characteristic,
minimum quad degree, `want` bounds, the failing size gate, the tetrahedron's angle
multiset and its 15° mean deviation.

`formal/GeomLibFormal/Refine.lean` models midpoint subdivision, the refine loop,
`geomlib_quadmesh_validate` and the acceptance rules of `part_pairing`:

- `midpoint_counts` — `T' = 4T`, `V' = V + E`, `E' = 2E + 3T`, `B' = 2B` keeps `χ`;
  `after`, `after_pos`, `after_grows`, `refine_reaches`, `refine_stops_within_four` —
  `T → 4T` grows strictly and four steps take any non-empty mesh past
  `FQ_PART_MIN_TRIANGLES = 128`; measured `octagon_subdivide_level1/2`
  (`17, 24, 40, 8 → 57, 96, 152, 16 → 209, 384, 592, 32`), `octagon_refine_steps` (2)
  and `tetra_refine_steps` (3);
- `validateVerdict` — SUCCESS (0) iff there are faces, the mesh is manifold and
  oriented and the smallest scaled Jacobian exceeds `1e-6` (`validate_success_iff`,
  `validate_success`, `validate_manifold_of_success`, `validate_oriented_of_success`);
  empty, unoriented and collapsed meshes give INVALID (2) or DEGENERATE (3); measured
  `validate_square`, `validate_unoriented`, `validate_degenerate`, `moebius_validate`,
  `octahedron_validate`;
- `directAccepts` and `allQuadAccepts` — the one-sided direct attempt needs all quads,
  Jacobian above `0.2` and validation SUCCESS or INVALID on a manifold mesh; the
  ALL_QUAD attempts accept the weak `1e-6` one-sided override, reject a boundary on a
  closed part and reject triangles; `direct_requires_no_triangles`,
  `direct_jacobian_above_override`, `allquad_closed_rejects_boundary`,
  `direct_implies_allquad`; measured `moebius_direct_accepts` (verdict INVALID,
  Jacobian 0.704), `moebius_allquad_weaker` (Jacobian 0.0625 passes `1e-6`, fails the
  `0.2` direct gate) and `octahedron_allquad_accepts`.

`test_refine_counts` checks the subdivision counts and the loop bound on the octagon
and a tetrahedron; `test_validate_accept` checks the validate verdicts on a square, an
unoriented seam, a collapsed quad, the Moebius strip and the octahedron, and the two
acceptance rules.

`formal/GeomLibFormal/LatticeSelect.lean` models the candidate bookkeeping of
`lattice_short` and `lattice_keep`:

- `signOf`, `shortSum` — `lattice_short`: the sign makes the loop-length total
  non-negative (`signOf_mul_self`, `signOf_neg`); the shortfall sum is non-negative
  and zero exactly when every side reaches its minimum (`shortSum_nonneg`,
  `shortSum_eq_zero_iff` with `ZipGe`); flipping the lattice point flips every side
  and keeps the shortfall (`shortSum_neg`, `shortSum_neg_sign`);
- `dot`, `negL` — side forms: `z` and `-z` negate every side length and keep their
  absolute values (`dot_negL_left`, `dot_negL_both`, `iabs_dot_negL`);
- `keep` — `lattice_keep`: a candidate that is the same grid as a kept one
  (`sameGrid`, reflexive, symmetric) is dropped (`keep_dup`); otherwise it goes after
  the last entry of no larger cost (`insPos`) and the list is capped:
  `keep_length_le` (cap), `keep_sorted` (best first, `SortedCost`), `keep_nodup`
  (no two entries the same grid, `dupFree`), `keep_keeps_new` (a candidate whose
  insertion index is below the cap is kept) and `keep_grows_when_room` (a roomy new
  candidate adds one entry).

`test_lattice_select` runs the lattice search on the torus-hole fixture as an open
part: 1..8 maps, a conformal plane, and the maps ordered best first by cost.

The following core Lean models cover retries and incremental updates.

- `Pairing.mixed_conserves` counts each matching group once, including a
  rejected pair whose two triangles are emitted separately. The count refers
  to the working mesh after pre-remeshing. `Refine.pairing_all_quads` checks
  the direct and two split attempts in order, including an allocation failure
  that stops the split retries.
- `RimSnap.soft_keeps_hard` and `soft_in_order` prove that accumulating turns
  on one side preserves every flagged bend in order. `selected_fits` and
  `selected_keeps_hard` cover the slot limit. Angles use tenths of a degree.
- `Cones.balance_removes_cone` proves the unique half-turn correction removes
  one cone without changing the number of rim vertices. `cut_cycles` assumes
  disjoint spanning trees. `protected_node`, `prune_loose` and `emit_once`
  check the leaf guard, degree count and seam orientation selection.
- `LatticeWalk.lean` proves the quadratic and linear updates for a unit step
  and the cost bound for the bounded walk. The model uses exact integer
  coefficients and costs in units of 10⁻¹². Floating-point comparisons and
  convergence of the solver remain outside the proof.
- `QuadRemesh.updateDot_eq_twoPass` proves that combining the vector update
  with the next dot product preserves the vector and accumulation order for
  the same scalar operations. It assumes the history coordinates are supplied
  in the correct order.

`test_formal_models`, `test_quad_counting` and `test_rim_snap_rules` in
`tests/test_quadremesh.cpp` check the C quarter-turn table against `rot2`, the
Moebius counts, the counting identities and octagon bound on real outputs (8 rim
vertices with two corners summing to 135°, the other 32 corners summing to 3240°,
mean deviation at least 15°), that `want = 9.15` keeps 12 quads in the size gate
and puts 13 over it, that `want = 216.37` puts 288 Moebius quads over 1.33 and 287
under it, quad angle sums of 360°, the pairing and subdivision counts, that both
octagonal tube rims get their 8 bend steps, and the rim classification of the
torus-hole fixture through `geomlib_fq_boundary_build` (20 rim vertices: 14
corners, 2 bends at 26.2°, 4 mild turns of 16.9° and 18.0°; corner and bend flags
match the 45° defect and 20° turn rules), and the cone counts of
`geomlib_fq_open_cones` on the torus-hole cut (χ = -1, turns = -4, 0 cones) and the
octagon cut (χ = 1, turns = 0, 4 cones).

## Known limitations

- Odd blossoms are not contracted, so the matching is heuristic on non-bipartite
  dual graphs; 2-opt reduces but does not eliminate suboptimal pairings.
- Exact minimum-cost matching (Blossom-Quad) was measured and not adopted: on
  irregular meshes it lowers the pairing cost by 1-3% and pairs 1-7 more quads
  for 7-12x the matching time (see `goal.md`).
- With `preserve_boundaries` the pre-remesh refines boundary edges but never
  coarsens them, so a much larger target leaves a dense boundary ring.
- Field-aligned resampling (Instant Meshes / QuadriFlow-style) is a separate
  experimental phase and is not part of this contract.
- Local subdivision can leave transition triangles (odd `k`) and does not
  improve valence; it is a refinement, not a remeshing.
- Outlines that are jagged at the size of the quads keep their corners. Counting every
  sweep flag as a failure, 44 of the 46 open sweep shapes pass (`disk-coarse` on
  skewed angles with 17.9 degrees mean angle deviation, and `moebius` only on count
  ratio, 1.331 against the 1.33 gate). One-sided parts first try pairing without
  pre-remeshing or splitting (`part_pairing`); the Moebius strip pairs into one quad
  per input cell, 288 all-quad with angles 84..96 and Jacobian 0.705, where
  pre-remeshing and splitting gave 414 with angles 18..161. Collapsing one interior
  edge of the input before pairing removes one pair and brings the ratio to 1.326,
  with all quads and boundary at 96, but the best Laplacian relaxation with the
  boundary held still reaches only Jacobian 0.220 and mean deviation 11.9 degrees
  after 2 steps (0.294 and 10.4 after 50), below the strip's quality gate
  (Jacobian > 0.5, deviation < 5), so the 288-quad pairing stays. `disk-coarse` is an
  octagon with 45-degree turns at every rim vertex and about 9 quads wanted: at 12
  quads its bend angles force a mean deviation of at least 15 degrees, and the lattice
  map reaches 17.9, while the finer maps that stay under 15 degrees use 16 to 21 quads
  (count ratio above 1.7). It stays skewed rather than oversized. On `torus-hole` and
  its two turned variants the punched rim is a 20-vertex staircase of about 90-degree
  steps. The maps whose side lengths follow it (four quads along the two long sides)
  fold in two triangles at the cones around the hole and were dropped; unfolded with
  the boundary loop held still they open without losing rim corners, with 24 boundary
  edges instead of 16, gap 0.07 instead of 0.22, angles 30..158 and Jacobian 0.380.
  A seeded sweep of 80 random jagged holes on the 40x20 torus (centre uniform, radius
  0.25..0.45) now leaves no quad under a scaled Jacobian of 0.2 (worst 0.214, mean
  angle deviation at most 8.5 degrees); 12 of the 80 did before (worst 0.024). Cone-to-
  cone sides along the jagged rim that had not reached the next cone left a tree-arc side
  at length zero, so the lattice returned no map and pairing took over. On the same 80
  holes the output boundary still misses the rim polyline by more than 0.15 of a quad on
  34 and covers less than 0.98 of the surface on 20, as jagged rim corners are traced by
  chords in places; the two regression fixtures in the suite are from the passing ones
  (`gap` 0.08 and 0.14, `cover` 0.981 and 0.982). The same generator over 408 seeds
  leaves 0 with a quad under a scaled Jacobian of 0.2 (worst 0.208), 20 with a quad
  whose corner measure is at most 0.2 (worst -0.327), 187 above the gap limit, 104
  below the cover limit and 2 over the count-ratio limit. A clear folded
  corner (`min_corner_jacobian < -0.02`, `FQ_OPEN_MIN_CORNER`) does not end the plan
  search; it took the dented inputs from 25 to 22 of 408 and the cover failures from
  105 to 104 without adding a flag (e.g. seed 41's corner went from -0.248 to 0.550),
  while mild rim creases near -0.01 are still accepted. Results with a quad under a
  scaled Jacobian of 0.2 get extra Laplacian steps (2, 5, 10, 15) with boundary
  vertices locked and the best one kept when its Jacobian is higher; that lifts the
  three pairing fallbacks above the gate (seeds 94, 188, 221; worst quad at 0.225,
  0.273 and 0.268) and improves the other three (maximum mean deviation drops from
  18.3 to 13.1 degrees), without changing any sweep row. Interior corner moves
  (`part_open_corners` with the boundary held fixed) then open the two remaining flat
  pairing results (seeds 168 and 266, worst quad 0.142 -> 0.387 and 0.188 -> 0.364)
  and one of the other low dents. A boundary edge shorter than 0.05 quad is next
  treated as collapsed onto a rim corner: the free endpoint moves along its rim edge
  to a separation of 0.2 quad, and interior corner moves run once more with the rim
  held fixed (the move is kept only when the resulting minimum scaled Jacobian clears
  0.2 and the corner measure does not drop). Seed 383 goes from Jacobian 0.049 and
  corner -0.050 to 0.208 and 0.022; the corpus then had 0 low-Jacobian inputs, 20
  dented, and unchanged gap/cover/ratio counts. An open result that covers less than
  0.98 of the input area and still has room in the count ratio retries once with a
  quad 10% smaller; the retry is kept when it covers more, keeps the minimum scaled
  Jacobian above 0.2 and stays within a count ratio of 1.33. Measured with the sweep's
  rim distance on the 408 seeds, this takes cover failures from 31 to 2, gap failures
  from 184 to 170, and dented inputs from 24 to 19, with 0 low-Jacobian and 2 ratio
  flags (same as before) and no sweep row changed; the first 80 seeds go from 6 to 0
  cover failures, 36 to 32 gap failures and 4 to 3 dented inputs. When the boundaries of
  the result and the input are then more than 0.15 quads apart, or a quad is dented
  (corner Jacobian at most 0.2), the cover is below 0.98 or the count ratio outside
  0.75-1.33, the search runs again
  with at least as many steps as quads fit on every side longer than 1.5 quads, and the
  vertices of a side are given to its bends in order, so that no bend is left without
  one. Where a round part turns only a little at each vertex, a bend is taken wherever the
  turns add up to more than 20 degrees, if the side has enough vertices. A side that runs past its corner in the map and comes back is straightened first:
  it has no fold, but leaves the corner two quads short. Sizes of 1, 0.90, 0.95 and 1.05
  times the wanted one are tried until all four are in
  order. A retry is kept only when the first of gap, worst corner, cover and count that is
  off gets better and a closed gap stays closed, and when it has the same topology, and takes no
  other measure (both Jacobians, cover, count ratio) below its gate. If the gap is still
  open and projection is enabled, take the rejected retry with the highest cover among
  those that closed the gap and missed only the cover gate. Hold the rim fixed and move
  each interior vertex by the average displacement of its edge midpoints to the input
  surface, projecting the vertex back after each step. Stop at 0.98 cover or 32 steps
  and keep the result only if it passes all gates. If the gap persists, check the
  jointly rounded corners at the requested size. When exactly one corner turns by
  −2 quarter turns and the sum is 4χ − 1, try −1 there. This keeps the tooth and
  balances the turns without an interior cone. Only the first joint map search
  and its pinned unfold run again, and all gates must pass. On the 408 seeds gap
  failures go from 170 to 0, dented inputs from 19 to 0, cover failures from 2 to 0
  and count failures from 2 to 0. Letting the boundary move
  in the Laplacian choice adds gap and cover failures (seed 168 gap 0.00 -> 0.74, cover 0.986 -> 0.974;
  seed 383 cover 0.983 -> 0.977), so the boundary stays locked. Requiring a fully
  dent-free result to end the plan search (as `part_try_maps` already does per map)
  reduced the dented inputs to 11 of 408 but moved random-jagged seed 49 from gap 0.14
  to 0.16, above its 0.15 test gate; it was reverted. Guards against boundary vertices
  moving onto each other during the corner moves (minimum boundary spacing 0.125, 0.2
  or 0.25 of a quad) were also tried and reverted: 0.2-0.25 pushed seed 49's gap from
  0.14 to 0.16 and added gap/cover flags on the 408 corpus, while 0.125 kept seed 383
  under the Jacobian gate; applying the guard as a retry after the boundary-locked
  Laplacian still chose guarded maps for seeds 139 and 367 whose unguarded results
  improved more. The narrower post-polish rule above avoids those regressions.
- In the closed sweep, `tetrahedron` and `octahedron` fail only SIZE (`tetrahedron`
  also SKEWED by float rounding of its exact 15° mean deviation). Both coarse shapes
  have `want = area / size² = √3` and `2√3`, and any closed all-quad sphere with no
  degree-2 vertex has at least six quads (`Closed.lean`), so their count ratios are
  at least 3.45 and 1.73 against the 1.33 gate; their outputs are the minimal
  quadrangulations (12 quads at 8 irregular vertices, 6 quads at 8).
- The mean input edge length counts for the quad size of all parts together.
- A tube with room for only two quads around it cannot get right angles.

## Field-aligned quadrangulation

`geomlib_quadrangulate_field()` splits the input into connected parts. Options:
`target_edge_length` (quad size, default the mean input edge), `use_miq` (which
orientation field is tried first on closed parts). `field_p5` has no effect any more.

### Automatic selection for large shells

The default field path can solve on a reduced surface for each eligible
closed component. A single clean shell can bypass full-scene labelling.
Otherwise a stable scatter groups triangles by edge connectivity, preserving
first occurrence order and the scene's target edge length. Open components
and closed components with handles retain their existing solvers.

Before any collapse the reducer checks connectivity and directed vertex
links and measures the mean squared difference of adjacent unit face normals.
This dimensionless estimate and the requested density determine whether to
attempt reduction. The automatic path uses one eighth of the input faces.
The original component supplies area, projection, crease samples and
the final surface checks. A rejected candidate is discarded before the
ordinary solver runs on that component. Allocation failures return a memory
error. Explicit memory limits and MIQ requests bypass automatic reduction.

The proxy can change the mesh hash. `FQ_PROXY=0` disables reduction and
`FQ_PROFILE=1` reports selection and recovery. The
[comparison harness](../../tools/quad_compare/README.md#intact-million-triangle-cpu-benchmark)
describes the thresholds and distance samples.

### Closed parts (since 2026-12-23)

Every closed part gives a closed all-quad mesh of the same genus. Files:
`geomlib_quadfield_part.c`, `_cones.c`, `_lattice.c`, `_solve.c`, `_pullback.c`.

1. **Cones.** The orientation field gives `|4 chi|` cones of one sign, none on a
   torus. Each then moves to the vertex with the lowest energy of the flat metric
   that has these cones, which must also turn by whole quarter turns around every
   handle.
2. **Integer maps.** The surface is cut to a disk through the cones. Harmonic maps
   whose cut edges differ by quarter turns and whole steps form a lattice of small
   dimension. One sparse factorization gives a harmonic map per basis vector, so
   energy and area (the number of quads) of every integer map are quadratic forms.
   Lattice points near the most conformal maps, over 9 scales and 45 angles, are
   ranked by stretch, by count against area / size^2 and by angle to the field.
3. **Selection.** Up to 8 maps without folds are tried in that order; if none
   works, one map with folds is unfolded. The exact pullback of the integer grid
   gives the quads. Then every quad pulls its corners towards a square, on the
   surface. The first result with a minimum scaled Jacobian above 0.2 is taken,
   else the best valid one.
4. **Fallback.** Next the other orientation field, then the all-quad pairing result
   pre-remeshed to twice the size.

Inputs under 128 triangles are first split at edge midpoints. Coordinates are never
compared with an axis, so turned and scaled copies give nearly the same count.

### Parts with a boundary (since 2026-12-24)

The same lattice of integer maps, with the boundary as part of the grid
(`geomlib_quadfield_boundary.c`):

1. **Corners.** A boundary vertex with an interior angle under 135 or over 225 degrees
   can take one quarter turn out, or one or two in. The turns of a loop are chosen
   together (dynamic program): least squares of the rounding error of every corner and
   of the sum of the errors so far, which fades over 2 quads. A saw tooth of 327 and 30
   degrees so gets -1 and +1; rounded alone it got -2 and +1, and each tooth added a
   false quarter turn. An outer and an inner corner less than half a quad apart cancel.
2. **Cones.** `4 chi - sum of corners` cones lie inside: none for a rectangle, L-shape
   or tube, 4 for a disk, -4 more per round hole. They minimise the same energy, with
   the corners as fixed charges and the mirror force of the boundary, and stay 0.9
   quads away from it and from each other. Closer, the grid would put them on the
   boundary line and the map would fold. A cone with five quads needs a vertex with at
   least five triangles. One turning condition per further loop keeps
   the loops aligned.
3. **Maps.** The stretch between two corners, or a smooth loop, is one side without a
   partner: its length is an integer of at least 1 (3 for a loop) and its points slide
   along one grid line. A cone-to-cone side walks the boundary arcs up to the next cone,
   across any corners in between, so the whole stretch gets the minimum of one quad even
   when one of its arcs is a tree arc with no length of its own (a side that stopped at
   the first arc gave such a side a length of zero and the search found no map at all).
   That fixes the rotation, so there is one best direction, and
   only 41 scales are scanned. Free points are nudged by 1e-4 quads, because flat
   symmetric input puts many mesh edges exactly on grid lines.
   The first attempt adds a small cost for sides with more or fewer quads than they are
   long. If every map has a side without a quad, the side lengths take part in the
   rounding. A map that wraps a point twice is rejected: it has no folds, but no quads.
   A short side (one to three quads long) with a bend of more than 20 degrees inside it,
   at least a quarter quad from either end, gets a second search that charges it
   heavily for fewer than two quads: one quad there would cut the bend. Candidates of
   both searches share one list, ranked by cost plus a penalty for such a side of one
   quad, so a map that leaves room for the bend is tried early when its cost is close.
   A loop whose boundary polyline has b bends (interior angles under 160 degrees) also
   needs at least b steps: with fewer, polygon sides merge into chords that cut whole
   corners off (an octagon rim given 7 steps cuts one corner to a chord). Loops with b
   between 4 and 249 get that floor in the same second search and ranking. Since the
   walk slides a loop back to a smaller length minimum, the second search also offers
   candidates rounded directly onto the loop floor without walking.
4. **Polish.** Boundary vertices move along their own arc only. Corners are fixed, and
   the nearest vertex moves onto each milder bend unless that costs too much quality.
   Then the vertices of flat or dented quads move one by one to where the worst corner
   around them opens most, and flat quads start at the better diagonal.
5. **Attempts,** until the minimum scaled Jacobian is above 0.2: corners rounded
   together, with and without the side cost, on the mesh refined once, and with
   unfolding; the same with every corner rounded alone; only corners sharper than 60
   degrees; also without steps of up to two quads. Else the best result, else pairing.
   One-sided and non-manifold parts go to pairing directly.
   Right after the first attempt comes the same attempt unfolded with the boundary loop
   held still: the side lengths that fit a jagged rim fold at the cones inside it, and
   moving the loop points would lose the rim corners. Only maps with at most four
   folds try it, since unfolding is slow on heavily folded maps (on `four-round-holes`
   an eight-fold map failed after nine rounds and took 6.9 s instead of 0.36 s).
   Attempts with unfolding start from the maps already found. Unfolding skips maps with a
   triangle that stays flat wherever its corners move: all three lie on one straight side,
   or two share one point, such as neighbouring cones on the same grid point. It ends after two rounds without
   fewer folds in which the worst triangle is flat (under 1% of the median one), after 12
   rounds in all (maps that open do so within a few, and a map with 45 folds could
   otherwise drop its folds by one for 25 rounds or more before stalling), or would need
   more than 12 further rounds. Closed parts use the same limits.

Directions come from the boundary, so `use_miq` has no effect here. Counting every
sweep flag as a failure, 44 of the 46 open sweep shapes pass (`quad_sweep --tori 0
open`): all but the very coarse `disk-coarse` (skewed angles, deviation 17.9 degrees)
and `moebius` (count ratio 1.331 against the 1.33 gate; its other measures pass with
angles 84..96 and Jacobian 0.705). `genus2-hole` passes (gap 0.11, 0 corners lost),
`tube-coarse` passes (cover 1.000, gap 0.00, 90-degree angles, Jacobian 0.826, count
ratio 1.30), and `torus-hole` and its turned variants pass (gap 0.07, cover 0.981,
Jacobian 0.380). The old method passed none of them.

### Development log

The rest of this section, and the benchmark and phase sections after it, are history.
Where they describe hard seams, seam translations, retries on smoothed copies, fold
repair, the P4 continuation, `fq_p4_*`, or the open patch, the code is gone and the
methods above replace it. The numbers are kept for comparison.

`geomlib_quadrangulate_field()` is the first R3 slice. Options are passed via
`geomlib_quadremesh_params` (no environment variables):

```c
geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
p.use_miq = 1;    /* MIQ cross-field */
p.field_p5 = 1;   /* gated P5 hard-seam pullback path */
geomlib_quadrangulate_field(&mesh, &p, &out);
```

It cuts the surface to
a disk (`geomlib_compute_cut_graph` + `geomlib_cut_mesh`, with seam tips
unpinched so the boundary walk is simple), builds a 4-RoSy orientation field
(`geomlib_compute_orientation_field`), solves a Poisson system for UV
coordinates whose gradient follows the combed field, and extracts the integer
grid (a quad per covered UV cell, corners lifted to 3D barycentrically).

Status: end-to-end and produces a valid manifold all-quad mesh (a
single-chart patch with a boundary, not a closed seamless atlas - the closure
of that boundary is unsolved, see below), but not yet competitive with the
triangle-pairing path. The 2026-12-14 baseline below is superseded by the
2026-12-15 refresh table later in this document. Fixture comparison (mean
scaled Jacobian / mean planarity error / Hausdorff upper):

| Fixture | Pairing path | Field pipeline |
|---|---|---|
| sphere | 96Q+32T, 0.659 / 0.00047 / 0.589 | 74Q, 0.683 / 0.00436 / 1.114 |
| torus | 128Q, 0.703 / 0.00081 / 0.621 | 75Q, 0.628 / 0.02273 / 0.885 |
| cube | 6Q, 0.828 / 0.00000 / 1.414 | not reproducible (non-welded box) |

Re-measured with the fold-free UV pass (Hausdorff upper bound, default
parameters, UV sphere 16x8, torus 16x8, unit box). The pairing numbers
reproduce the earlier ones; the field pipeline improved (sphere planarity
0.01312 -> 0.00647, Hausdorff 1.270 -> 1.039, quads 65 -> 77). The cube row is
the non-welded `geomlib_create_box` soup (24 vertices, 6 disconnected faces),
on which the field pipeline returns INVALID; the earlier 5Q row used a welded
cube.

Local injectivity pass: after the harmonic interior solve, `fq_untangle`
moves each interior vertex toward its incident triangles' centroid, shortened
to the largest step that keeps every incident triangle positively oriented
(the signed area is linear in the moved vertex, so the limit is exact; the
boundary is fixed). Each pass can only keep or remove flips. The pass is now
followed by a fold-repair pass and, if folds survive, a minimal blend toward an
arc-length Tutte map (see the refresh section). Measured on the sphere fixture
(default params, 2026-12-15): UV flips 12/224 -> 0 after untangling; at 64x32
the LSCM has 222 folds, untangle leaves 40, fold repair 18, and the Tutte blend
clears the rest. Sphere-16x8: 70 quads, mean scaled Jacobian 0.625, planarity
0.00604, Hausdorff 0.456(0.891); torus-16x8: 67 quads, 0.704, 0.01454,
1.011(1.430). A min-angle phase (incenter and circumcentre/longest-edge targets
under the same fold-free guard) was measured and not kept: it changed the
extracted metrics by under 2% and left the minimum scaled Jacobian unchanged
(0.052 at the time). After the pass the UV minimum triangle area is 0.042
against a 0.307 mean, so the remaining seamless-solve difficulty is not
dominated by sliver triangles.

Pieces in place:
- cut graph, seam-tip unpinching, simple boundary walk;
- 4-RoSy orientation field with parallel transport;
- exact singularity index (`geomlib_orientation_field_index`, sum = `4*chi`)
  and branch cuts from those singular vertices to the seam (since 2026-12-15,
  replacing the raw ring-angle detector);
- per-triangle rotation combing, Poisson UV solve with an LSCM-derived
  boundary, fold repair plus a minimal arc-length Tutte blend (see the refresh
  section below), grid-density normalization, post-relaxation with the seam
  locked.

Remaining gap: the UV is still a single continuous function, so the rotational
part of the field can only be absorbed along seams. A fully seamless
parameterization (integer translations and rotations as explicit seam
variables, then rounding) would remove the residual folding and the
sheet-crossing quads. The branch cuts are the prerequisite for that and are
already in place.

Seamless attempt (measured 2026-12-14): per-sector UVs with explicit 90-degree
rotation and integer translation transitions across every seam (penalty form
with the translations eliminated, rounded greedily, then re-solved). The seam
residual drops to 0.03 cells on average with the transitions enforced, but the
map folds (78-151 of 224 sphere triangles, 493 of 1024 torus triangles) and
extracts fewer quads than the current solve. The cause is upstream: the
field's target gradients are dominated by their curl, so the least-squares UV
collapses without the injective LSCM boundary that the current solve uses. The
4-RoSy field is the blocker: it still carries 24 singular vertices on the
sphere and 48 on the torus, and its quarter-index sum matches Poincare-Hopf
only on the torus. The next step is a field solver with singularity
constraints (or index-consistent transition rounding), not more UV tuning.

MIQ-style field stage (`geomlib_compute_orientation_field_miq`, opt-in). The
field is refined on its angle lift: per-edge integer matching, per-vertex real
index `K_v + H_v` (matching circulation plus `2 * angle_defect / pi`), rounding
to integers whose sum is exactly `4 * chi`, pairing +/- singularities along
shortest paths, and a convex least-squares lift `theta_b - theta_a = c_e` with
the repaired matching (three rounds). The sphere's index set is `8` (4*chi,
versus the raw detector's -24) and the torus is singularity-free. With the
fold-free UV and the exact-index cuts the pipeline comparison is (2026-12-15,
see the refresh table): sphere-16x8 79Q, 0.049/0.593, chi = 1, one boundary
loop; sphere-64x32 1414Q, min/mean 0.037/0.742, one boundary loop, chi = 1;
torus-16x8 91Q, 0.000/0.386, chi = 1; genus-2 2129Q, chi = 1 (one disk patch).
The MIQ field is still intrinsically rougher than the power iteration (sphere
64x32 residual energy 102.2 vs 36.5; rough edges 516/11904 vs 160), so it stays
opt-in. A failed lift solve now keeps the previous valid pass instead of
invalidating the field.

Seamless retry (2026-12-14, later session): the quadremesh part of the saved
patch re-applies cleanly to the current tree (only its obsolete cross-field
smoothing hunk is dropped). Results on the sphere fixture: align-only path 41
flips / 609 quads (36 / 336 with the MIQ field) versus 16 flips in the current
non-seamless solve; the `FQ_RESOLVE` seamless re-solve still folds, 151/224
triangles with the default field and 80/224 with the MIQ field (area is
positive with MIQ, 31 quads). Variants: translation-only transitions 103
flips, stronger seam weight (lambda 1e6) 49, consistent union-find rounded
translations 121 (75 at lambda 1e6), flipped rotations 77. A fold-aware line search between the injective-boundary
harmonic UV and the seamless solution (blend alpha chosen to minimise the flip
count) is the only non-folding variant: alpha 0.1-0.2 gives 13-14 flips
(below both endpoints) but enforces only a tenth of the transitions, so the
seam is not stitched. The seamless map is still not competitive; the penalty
formulation always trades boundary injectivity for transition consistency.
A log-det barrier Newton (dense equilibrated Cholesky, trust region, fold-free
line search) starting from the untangled UV does maintain zero flips over 12
iterations, but it cannot enforce the transitions: the seam residual stays at
15-16 cells and the UV barely moves (identical quads). The patch stays out of
the tree.

Next steps to finish it:
1. Seamless variables: per-sector UVs with integer translation/rotation
   transition variables across seams.
2. Round the translations (greedy or local search), re-solve, extract.
3. Compare against the triangle-pairing path on the fixtures; keep the better
   one as the default.

## Field benchmark refresh (2026-12-15)

`tools/quad_compare/field_bench` now prints the pairing path, the field
pipeline with the default field and with the MIQ field (`use_miq=1`), the field
diagnostics (cones, quarter index sum, rough edges above 20 degrees, residual
energy, cone-cut edges) and the patch topology (boundary loops, closed, Euler).
Fixtures: welded cube, sphere 16x8/64x32, torus 16x8/64x32, cylinder, a curved
open disk, a plane and a genus-2 surface (union of two SDF tori, chi = -2).

Geometry, default parameters (scaled Jacobian min/mean, mean planarity,
Hausdorff lower(upper), irregular vertices, boundary edges, boundary loops,
non-manifold edges, Euler characteristic):

| Fixture | Path | Quads (+tri) | Jacobian min/mean | Planarity | Hausdorff | Irr | Bnd | Loops | NM | Chi |
|---|---|---|---|---|---|---|---|---|---|---|
| cube | pair | 6 | 0.828/0.828 | 0.00000 | 0.000(1.414) | 8 | 0 | 0 | 0 | 2 |
| cube | field | 5 | 0.248/0.520 | 0.05296 | 0.987(2.121) | 0 | 10 | 1 | 0 | 1 |
| sphere-16x8 | pair | 96 (+32) | 0.502/0.659 | 0.00047 | 0.017(0.589) | 2 | 0 | 0 | 0 | 2 |
| sphere-16x8 | field | 70 | 0.066/0.625 | 0.00604 | 0.456(0.891) | 0 | 78 | 1 | 0 | 0 |
| sphere-64x32 | pair | 1920 (+128) | 0.183/0.643 | 0.00000 | 0.000(0.140) | 2 | 0 | 0 | 0 | 2 |
| sphere-64x32 | field | 1401 | 0.000/0.692 | 0.00044 | 1.114(1.201) | 0 | 184 | 1 | 0 | 1 |
| torus-16x8 | pair | 128 | 0.571/0.703 | 0.00081 | 0.052(0.621) | 0 | 0 | 0 | 0 | 0 |
| torus-16x8 | field | 67 | 0.045/0.704 | 0.01454 | 1.011(1.430) | 0 | 74 | 2 | 0 | 2 |
| torus-64x32 | pair | 2048 | 0.697/0.762 | 0.00000 | 0.001(0.151) | 0 | 0 | 0 | 0 | 0 |
| torus-64x32 | field | 1348 | 0.011/0.756 | 0.00159 | 0.549(0.618) | 0 | 550 | 10 | 0 | -19 |
| cylinder | pair | 32 (+64) | 0.186/0.298 | 0.00000 | 0.000(1.005) | 2 | 128 | 4 | 0 | 2 |
| cylinder | field | 16 | 0.039/0.732 | 0.03758 | 0.465(1.180) | 0 | 24 | 1 | 0 | 1 |
| disk | pair | 80 (+16) | 0.519/0.642 | 0.00000 | 0.001(0.405) | 1 | 16 | 1 | 0 | 1 |
| disk | field | 64 | 0.113/0.691 | 0.00051 | 0.207(0.573) | 0 | 40 | 1 | 0 | 1 |
| plane | pair | 64 | 0.828/0.828 | 0.00000 | 0.000(0.177) | 0 | 32 | 1 | 0 | 1 |
| plane | field | 51 | 0.020/0.659 | 0.00000 | 0.177(0.284) | 0 | 32 | 1 | 0 | 1 |
| genus-2 | pair | 2368 (+1112) | 0.223/0.770 | 0.00206 | 0.016(0.190) | 981 | 0 | 0 | 0 | -2 |
| genus-2 | field | 1124 | 0.000/0.710 | 0.00053 | 2.174(2.324) | 0 | 596 | 14 | 0 | -15 |

MIQ field rows (`use_miq=1`, same metrics):

| Fixture | Quads | Jacobian min/mean | Planarity | Hausdorff | Bnd | Loops | Chi |
|---|---|---|---|---|---|---|---|
| cube | 5 | 0.442/0.581 | 0.04708 | 0.500(1.715) | 12 | 1 | 1 |
| sphere-16x8 | 79 | 0.049/0.593 | 0.00925 | 0.197(1.061) | 48 | 1 | 1 |
| sphere-64x32 | 1414 | 0.037/0.742 | 0.00053 | 0.017(0.316) | 196 | 1 | 1 |
| torus-16x8 | 91 | 0.000/0.386 | 0.01940 | 0.512(0.915) | 42 | 1 | 1 |
| torus-64x32 | 1505 | 0.001/0.503 | 0.00207 | 0.172(0.324) | 174 | 1 | 1 |
| cylinder | 16 | 0.356/0.780 | 0.03684 | 0.465(1.106) | 24 | 1 | 1 |
| disk | 64 | 0.113/0.691 | 0.00051 | 0.207(0.573) | 40 | 1 | 1 |
| plane | 51 | 0.020/0.659 | 0.00000 | 0.177(0.284) | 32 | 1 | 1 |
| genus-2 | 2129 | 0.000/0.510 | 0.00220 | 0.684(0.783) | 222 | 1 | 1 |

Field diagnostics (quarter index sum is `4*chi` by construction; rough edges
are edges whose transported residual exceeds 20 degrees; energy is the sum of
squared residuals in radians; cone-cut is the seam-edge count of
`geomlib_cut_graph_through_cones` on the cone set):

| Fixture | Field | Cones | Index | Rough | Energy | Cone-cut |
|---|---|---|---|---|---|---|
| cube | default | 8 | 8 | 16/36 | 3.128 | 7 |
| cube | MIQ | 8 | 8 | 28/36 | 6.783 | 7 |
| sphere-16x8 | default | 8 | 8 | 80/672 | 19.631 | 11 |
| sphere-16x8 | MIQ | 8 | 8 | 236/672 | 49.002 | 11 |
| sphere-64x32 | default | 8 | 8 | 160/11904 | 36.488 | 39 |
| sphere-64x32 | MIQ | 8 | 8 | 516/11904 | 102.216 | 39 |
| torus-16x8 | default | 0 | 0 | 144/768 | 35.343 | 0 |
| torus-16x8 | MIQ | 0 | 0 | 392/768 | 73.119 | 0 |
| torus-64x32 | default | 0 | 0 | 320/12288 | 66.132 | 0 |
| torus-64x32 | MIQ | 0 | 0 | 896/12288 | 176.317 | 0 |
| cylinder | default | 8 | 8 | 0/384 | 0.000 | 4 |
| cylinder | MIQ | 8 | 8 | 0/384 | 0.000 | 4 |
| disk | default | 4 | 4 | 16/528 | 6.190 | 7 |
| disk | MIQ | 4 | 4 | 120/528 | 21.846 | 7 |
| plane | default | 4 | 4 | 0/384 | 0.000 | 24 |
| plane | MIQ | 4 | 4 | 0/384 | 0.000 | 24 |
| genus-2 | default | 8 | -8 | 376/17544 | 89.392 | 46 |
| genus-2 | MIQ | 8 | -8 | 1160/17544 | 238.514 | 46 |

### What changed in this refresh

- **Exact singularity index in the pipeline.** `fq_branch_cuts` now calls
  `geomlib_orientation_field_index` (matches to `4*chi`) instead of the raw
  ring-angle detector, which sums to -24 on the sphere. `FQ_RAWINDEX` restores
  the old detector for comparison. Sphere-16x8 default: 74Q / min Jacobian
  0.052 -> 70Q / 0.066, same chi = 0 patch; sphere-16x8 MIQ: 71Q with 3
  boundary loops and chi = -2 -> 78Q with one loop and chi = 1.
- **Fold-free UV guarantee.** After `fq_untangle`, a new fold-repair pass
  (`fq_repair_flips`) moves one interior corner along the gradient of a flipped
  triangle's signed area, guarded so no incident triangle flips. On sphere-64x32
  it takes 40 residual folds to 18 (the LSCM map has 222 before untangling);
  the remaining folds are cleared by an arc-length Tutte map blended in as
  little as needed (alpha = 1.0 at 64x32, 0 on 16x8). This is what turns the
  64x32 output from 6 boundary loops / chi = -8 into one loop / chi = +1.
- **Extraction robustness.** The big-edge filter is now 5x the target cell
  (3x dropped mildly stretched cells and punched holes: the plane lost its disk
  property at 3x). Bow-tie cells are topologically valid, so only *boundary*
  bow-ties are dropped; an interior one is kept because dropping it punches a
  hole (measured on sphere-64x32: 11 interior drops take one boundary loop to
  8). `FQ_DROP_BOWTIE` restores the old filter.
- **Open meshes.** A mesh that is already a disk (chi = 1 with a boundary) skips
  the tree-cotree cut graph: its "keep at least one edge" rule opens an interior
  slit and leaves an annulus (the plane's UV had no boundary loop and produced
  zero quads). Cone branch cuts are seeded from the input boundary too, so the
  cut tree attaches to it and cutting keeps a disk.
- **Solver robustness.** An LSCM failure falls back to the Tutte boundary; an
  empty reduced system (a cut mesh whose vertices are all boundary, e.g. the
  cube) no longer fails; a failed MIQ lift keeps the previous (valid) field
  pass instead of invalidating the whole field.
- **Cone placement experiments (both kept opt-in, measured negative).**
  Restricting cones to interior valence 4-6 vertices (`FQ_CONE_INTERIOR`) is
  neutral on the sphere (the picked cones are already valence 6 with holonomy
  0.006) and worse on the disk (MIQ energy 21.8 -> 36.6, rough edges 120 ->
  237). Scoring cones by the rounded index instead of the holonomy
  (`FQ_CONE_INDEX`) is worse on the sphere (energy 102.2 -> 146.8, rough edges
  516 -> 754). The MIQ energy gap against the unconstrained field (36.5 on the
  64x32 sphere) is the hard-cone trade-off, not a placement artifact; closing
  it needs the trivial-connection / mixed-integer field stage.

- **Cone cut graph wired (P2, 2026-12-15).** For closed genus-0 surfaces
  (chi == 2, no boundary) the MIQ path (`FQ_MIQ`) uses
  `geomlib_cut_graph_through_cones` instead of the tree-cotree + branch-cuts
  path, reducing the seam from 65 to 11 edges on sphere-16x8 (42 -> 11 for the
  MIQ field) and from 787 to 39 on sphere-64x32. `FQ_CONECUT` forces it for the
  default field; `FQ_TREECUT` forces the legacy path. The legacy path remains
  the default for the plain field and for open/genus>0 meshes. Result:
  sphere-64x32 MIQ 1414Q, 0.037/0.742, one loop, chi = 1 (was 1370Q, two loops,
  chi = 0); sphere-16x8 MIQ 79Q, 0.049/0.593, chi = 1.
  `geomlib_orientation_field_seam_jumps` exposes the integer period jump k per
  seam edge (tested in `test_cross_field`).
- **Hard-transition MIQ UV (P3, gated).** `FQ_HARD_SEAM` enforces
  `u(side1) = R^k u(side0) + t` with integer `t` after scale/rotate, via a
  DSU-substitution constrained solve: seam copies are expressed through reps
  (`u_copy = R u_rep + T` from integer `t`), back-edge cycle defects are
  solved jointly for integer `t` (Newton least squares over the defect
  Jacobian), rotation-holonomy cycles pin their rep, cone reps snap to the
  integer lattice, and every rep is pinned to the integer lattice (root
  copies keep their scaled-LSCM values). The Poisson interior solve and the
  final area rescale are skipped on the gated path so congruence is preserved
  in the output UVs. Measured (`FQ_CONECUT=1 FQ_HARD_SEAM=1`): sphere-64x32
  field and MIQ both reach conflicts=0/39, max_residual=0, with flips before
  the injectivity (untangle) pass of 67/3968 (1.7%) and 59/3968 (1.5%);
  sphere-16x8 residual 0 (flips 8/224, 15/224). Gated-path quad quality is
  still below the default (sphere-64x32 Q=514/422, chi=-4/-2, vs default
  1401/1414Q, chi=1), so the default path is unchanged.
- **Injectivity with hard transitions (P4, gated).** Behind
  `FQ_P4_EARLY` (with `FQ_NO_UNPINCH=1 FQ_HARD_SEAM=1 FQ_CONECUT=1`) the
  hard-seam UV is optimized over the DSU-reduced variables, so seam
  congruence remains exact by construction. Integer seam translations `t`
  are chosen in the cycle-constraint nullspace: deterministic xorshift
  sampling of coefficients in `[-2, 2]^dim` (N=200000 for the <=32-triangle
  cube, N=20000 for <=512-triangle meshes, N=4000 otherwise), ranked by
  forced triangles, zero direct flips, total signed area descending, then
  flip count; up to 64 candidates are retried. The search also triggers when
  the base transitions have direct flips on <=512-triangle meshes. Each
  candidate pins only rotation-holonomy classes (cone/anchor pins are not
  required for congruence) and minimizes
  `wdir*Dirichlet - mu*sum log(det/scale+C)` with L-BFGS (max 40 barrier
  stages, `C = -dn + margin*max(0.01, |dn|)`). Each P5 attempt shares one
  cone index array across its cut, metric, seam candidates and winding check.
  Developed metrics set seam rotation `k` from the signed angle between
  corresponding UV edges rounded to quarter turns. The LSCM path uses the
  topology solve. Historical measurements (`FQ_NO_UNPINCH=1 FQ_HARD_SEAM=1 FQ_CONECUT=1
  FQ_P4_EARLY=1`, field / MIQ rows):

  | fixture | P4 flips pre -> post | P4 post maxres | final flips | final propagated maxres |
  |---|---|---|---|---|
  | sphere-16x8 | 10->0 / 3->0 | 0 / 0 | 0/224 / 0/224 | 5.3e-7 / 4.8e-7 |
  | sphere-64x32 | 58->0 / 47->0 | 0 / 8.9e-16 | 0/3968 / 0/3968 | 1.3e-6 / 1.9e-6 |
  | torus-16x8 | 60(+retry 49)->0 / 38->0 | 2.2e-16 / 0 | 0/256 / 0/256 | 1.2e-6 / 7.2e-7 |
  | torus-64x32 | 239->0 / 125->0 | 3.1e-15 / 1.8e-15 | 0/4096 / 0/4096 | 4.1e-6 / 1.9e-6 |
  | cube | 0->0 / 0->0 | 0 / 0 | 0/12 / 0/12 | 0 / 0 |

  Torus-16x8 field uses candidate 2/64: candidate 1 reaches 1 flip (a
  barrier local trap), candidate 2 reaches 0. The P4-stage residual is exact
  to double roundoff; the later seam propagation stores UVs as float, hence
  the ~1e-6 final residual. `test_quadremesh` covers all 10 gated rows
  (including the separate `make_torus` fixture) and checks 0 P4 flips, final
  flips, P4 residual <=1e-12, propagated residual <=1e-4 and valid all-quad
  output. Default/ungated output is unchanged.
- **Unit-cell pullback extraction (P5, gated, implemented).** Behind
  `FQ_QEX=1` with `FQ_CONECUT=1 FQ_HARD_SEAM=1` (closed fixtures also use
  `FQ_NO_UNPINCH=1 FQ_P4_EARLY=1`), the hard-seam path emits the exact pullback
  of the doubled quad UV grid (`U = 2*u`, `V = 2*v`). For closed surfaces with
  `chi != 0`, the UV map is built from the discrete conformal vertex-scaling
  metric with target curvature `cones[i] * pi/2` (Newton on the vertex scale
  factors with a cotangent-Laplacian CG solve) and developed triangle-by-triangle
  on the cut disk; the developed metric edge rotations overwrite the seam `k`,
  and the P4 reduced solve rounds the developed seam translations to integers
  and pins the cone representatives. For `chi = 0` the all-zero topology seam
  rotation path and LSCM map are retained. Negative-cone genus-2 cuts connect
  all 8 field cones to the seam graph through shortest paths plus one dangling
  slit per negative cone (so each cone has at least two cut copies); for MIQ
  genus-2, branch cuts are derived from the non-MIQ field so the cut graph
  matches the field singularity structure and the integer seam-translation
  constraints stay consistent. Post-solve SLIM, cone re-snap, seam untangle,
  and final untangle/Tutte stages are bypassed on this gate so the exact
  lattice and seam transforms survive. The pullback enumerates positive-area
  face/edge/vertex pieces per cut triangle, glues them across interior edges
  and seam pairs via exact integer transforms (`x_side1 = R^k x_side0 + t`),
  checks face corner consistency and closed manifold/oriented edge incidence,
  and replaces the retired legacy QEx output. A post-pullback shape polish
  optimizes each quad's scaled Jacobian (analytic shape-measure gradient,
  Adam with surface projection) and is kept only when both minimum and mean
  Jacobian improve. A pullback rejection reports rejection rather than falling
  back (cleanup 2026-12-18); the default/ungated path is unchanged. Measured
  (`test_quadremesh`, field / MIQ; `V/Q/chi/irr`):
  sphere-16x8 `148/146/2/8` / `134/132/2/8`; sphere-64x32 `2388/2386/2/8` /
  `2402/2400/2/8`; torus-16x8 `216/216/0/0` / `272/272/0/0`; torus-64x32
  `680/680/0/0` / `1380/1380/0/0`; cube `64/62/2/8` / `84/82/2/8`; genus-2
  `4994/4996/-2/8` / `4978/4980/-2/8`. All 12 rows have P4 post flips=0,
  pullback accepted, `bnd=0`, `nm=0`, `ori_bad=0`, and `is_manifold &&
  is_oriented`. Default/ungated output is unchanged.
- **Seam-aware extraction (P5, historical attempts before the pullback).**
  Historical A/B flags named in this log and other obsolete experimental
  toggles (`FQ_RAWINDEX`, `FQ_DROP_BOWTIE`, `FQ_TREECUT`, `FQ_P4_KCONE/KJUMP/KMOD/KZERO/PIN/SNAP_MU`,
  `FQ_SLIMCONT`, `FQ_NO_*`, `FQ_RING`, `FQ_LOAD_UV`, `FQ_DUMP_QUADS`,
  `FQ_BIG_EDGE_FACTOR`, `FQ_SEAM_WELD/FOLD`) were removed in the 2026-12-18
  cleanup; this log is retained as measurement history. Two gated variants were
  implemented and measured on the hard-seam path, then left opt-in
  (`FQ_SEAM_WELD` / `FQ_SEAM_FOLD`, off by default): (1) canonical corner/cell
  keys via inverse seam transitions (association by best-triangle side1
  incidence, then by BFS nearest-segment partition): sphere-64x32 field
  boundary 200 -> 188 (best-triangle keys, Q=490, chi=-3) or 138 (BFS keys,
  Q=350, chi=-1, drop(no corners)=130); strip folding plus BFS weld closes
  the field output (bnd=0, chi=0) but with degenerate quads (jac=0, INVALID);
  MIQ is unchanged in all variants (bnd=158, chi=-2, zero welds). Grid points
  on opposite sides of a seam coincide only on the seam line itself, so
  key welding cannot close the strip boundary ring. The remaining work is
  true QEx-style grid-edge tracing: trace integer grid edges through cut
  triangles, continue across seam edges by applying the transition to the
  traced endpoint, and emit quads as traced edge cycles. A second gated
  variant (strip triangles generated both raw and folded, BFS-distance weld,
  duplicate/degenerate quad removal) was also measured: field welds
  656->592 corners but topology worsens (nm=11, chi=-9, bnd=175) from
  over-welding collisions near region borders/cones, and MIQ still welds
  nothing (folded cells coincide with existing disk coverage in the narrow
  seam corridor). Both variants stay opt-in; the gated extraction behavior
  is otherwise the P3 baseline. A third variant implements actual QEx-style
  tracing behind `FQ_QEX`: integer grid edges are traced through cut
  triangles on the original surface (edge-intersection nodes merged across
  seams by edge parameter, interior lattice nodes per triangle), faces are
  walked as half-edge cycles with seam-frame rotation at seam nodes, and
  quads are emitted from traced cycles with collinear nodes removed.
  Measured (`FQ_CONECUT=1 FQ_HARD_SEAM=1 FQ_QEX=1`): sphere-64x32 field
  reaches chi=2 (from -4) with bnd=142 (from 200), Q=444; MIQ reaches chi=-1
  (from -2) with bnd=190 (from 158), Q=558. About 700 (field) / 900 (MIQ)
  face walks still fail (dead ends / repeats), concentrated in folded UV
  regions where continuation segments fold back - those need the P4
  injectivity solve (0 flips) before tracing can close the manifold.
  `FQ_QEX` stays opt-in; default and gated-baseline outputs are unchanged.
  Follow-ups to the tracing variant (same gate): face-walk angles moved to a
  3D rotation system (per-node tangent bases from incident triangle normals),
  which makes every walk close (dead/repeat = 0; the earlier UV-angle walk
  failed ~700-900 times in overlap regions); non-quad traced faces are
  fan-filled from a centroid (even faces directly, odd faces via a longest-
  edge midpoint), digon faces get midpoint quads with neighbor edge splits,
  and remaining output boundary loops are fan-filled after cleanup.
  Measured: sphere-64x32 field bnd=40->36, chi=-11; MIQ bnd=18->6, chi=-2,
  loops=2. Remaining boundary comes from pruned dangling-segment holes and
  T-junctions at fan/digon split points (boundary graph not Eulerian), plus
  ~18-24 flipped triangles still present after reduced-variable flip repair
  (which itself cut gated flips 67->23 field / 59->18 MIQ in the DSU solve).
  Further injectivity work on the reduced variables (coordinated pair moves,
  pocket-cluster simultaneous gradient moves, stochastic escape with
  incremental flipped list + displacement caps + annealing acceptance, and
  the SLIM-lite polish gated on 0 flips) reaches field=15 / MIQ=8 flips on
  sphere-64x32 (sphere-16x8: 1-3). The remaining flips cluster in one folded
  pocket (tris ~1860-1884, incl. a pinned cone rep) where no single, pair,
  cluster-gradient, or annealed random move improves incident flip counts;
  with `FQ_QEX` the output there is field bnd=24/chi=-6, MIQ bnd=6/chi=0.
  Closed-manifold exit (bnd=0, chi=2, valence 4 except cones) remains unmet.
  Exit criteria (closed, chi=2, valence 4 except cones) are still unmet;
  `FQ_QEX` remains opt-in and the default/gated paths are unchanged.
  Injectivity work on the DSU-reduced variables (same gated solve): single-
  variable flip repair (gradient + centroid trials, recount acceptance),
  coordinated pair moves, stochastic escape (incremental flipped list,
  displacement-capped acceptance, best-state snapshot/restarts), and a
  SLIM-lite gradient descent that only runs at 0 flips. Measured flips in
  the gated UV: field 95 -> 11, MIQ 122 -> 12 (sphere-64x32; sphere-16x8
  reaches 1-3). With `FQ_QEX` on the repaired UV: field bnd=24, MIQ bnd=6.
  Remaining flips cluster in one folded pocket (tris ~1860-1884) where no
  single/pair move improves incident flip counts; closing the manifold
  (bnd=0, chi=2, valence 4 except cones) still requires unfolding that
  pocket (coordinated cluster moves) plus eliminating fan-center/T-junction
  irregular vertices. Default path unchanged (1401Q/1414Q, chi=1).
  Cone reps were then temporarily unpinned during stochastic/pocket/SLIM
  phases (re-snapped to the lattice afterward) and per-chart pocket-expansion
  moves were added; measured: sphere-16x8 flips reach 1 (field) / 1 (MIQ),
  sphere-64x32 stays at 15 (field) / 8 (MIQ) - the pocket tris ~1860-1884
  (including a cone rep) reject all single, pair, cluster-gradient,
  expansion, and annealed moves. With `FQ_QEX`: field bnd=24/chi=-6,
  MIQ bnd=6/chi=0. Exit criteria remain unmet. The stochastic<->t-resolve
  rounds oscillate (flips 0 -> pin recompute -> 4-6 -> stochastic -> 1)
  because holonomy rep positions reachable with residual 0 form a discrete
  lattice (fixed points of cycle transforms as integer t varies): the
  unfolded continuous rep positions from free stochastic moves are generally
  not on that lattice, and snapping back re-folds the pocket. A joint
  (reps,t) search scoring flips + rotation-defect magnitude together, or a
  lattice search over cycle-edge t deltas nearest the unfolded reps, is the
  remaining ingredient. Target-guided lattice descent (scored by
  flips*1000 + holonomy-fixed-point distance to the unfolded rep positions
  captured after free stochastic) plus the joint search reaches transient
  flips=0 states on sphere-16x8 (enough for the SLIM polish to run,
  energy 22242 -> 174), but cone re-snap and later phases reintroduce
  flips there (final 1 flip, bnd=12), and sphere-64x32 remains at
  flips ~8-19 round-dependent. Penalized joint stochastic acceptance (score =
  flips*10 + rotation-defect magnitude, defects maintained incrementally
  per root) was also tried: it reaches flips=0 on sphere-16x8 field but
  t-resolve pin recompute (moving holonomy reps by ~0.1-0.5 units to cycle
  fixed points) re-folds 4-12 near-degenerate pocket triangles, so the
  rounds oscillate without a joint fixed point (final flips: 16x8 1/1,
  64x32 field 11-19 round-dependent, MIQ 8; residual 0 at round ends).
  Ramping the defect weight 1->60 over stochastic iterations does not
  break the oscillation either (pin snap still re-folds near-degenerate
  pocket tris). The remaining step is a lattice search over cycle-edge
  integer t deltas (coordinate descent scored by post-snap flips). That
  lattice descent (single + pair integer t deltas, defect-preserving by
  construction, scored by post-snap global flips) was also implemented and
  reduces flips within rounds (e.g. sphere-16x8 field rounds converge to
  flips=1-2) but the outer stochastic<->resolve cycle still oscillates
  (sphere-64x32 stays at flips ~8-19 round-dependent; with `FQ_QEX` MIQ
  bnd=6/chi=0, field bnd=24/chi=-6). Exit criteria remain unmet. A joint
  penalized (reps,t) stochastic search (interleaved rep moves and integer
  t deltas, score = flips*10 + rotation-defect magnitude, best snapshot)
  reaches joint states with flips=1 and residual 0 on sphere-16x8, but the
  outer rounds still oscillate (final flips 1/1 on 16x8, 11-19/8 on 64x32).
  Cone reps snapped inside acceptance evaluations (stochastic/joint/
  lattice/SLIM) so re-snap is a no-op on the final state: no change in
  outcome (final flips 16x8 1/1, 64x32 field 11-19/MIQ 8). With lattice
  passes raised to 12, sphere-16x8 field reaches sustained flips=0 (SLIM
  polish runs to completion there); its QEx output is bnd=12/chi=-2 from
  traced-face skips and T-junctions. Sphere-64x32 remains oscillatory
  (field flips 11-19, MIQ 8; QEx MIQ bnd=6/chi=0). A per-root analytic
  lattice solve (finite-difference t contributions to holonomy fixed points,
  coordinate descent placing fixed points at unfolded rep positions) reduces
  sphere-64x32 field flips across rounds (23 -> 18 -> 9) but does not reach
  a sustained joint fixed point.
  Triple-var lattice moves over finite-difference-identified cycle-relevant
  t variables (all-vars fallback when no holonomy roots exist) were added to
  the lattice descent: sphere-16x8 field reaches sustained flips=0 with SLIM
  polish (QEx bnd=6, chi=0); sphere-16x8 MIQ stays at flips=1 (bnd=6, chi=0);
  sphere-64x32 unchanged (field flips 11-19, MIQ 8; QEx field bnd=30/chi=-9,
  MIQ bnd=6/chi=0).
  A flip-aware SLIM continuation (softened symmetric-Dirichlet barrier,
  lambda annealed 0.02->1, holonomy reps movable, cone reps lattice-projected
  per iteration) was also tried before t-resolve: it drives flips *up*
  (2 -> 114, 8 -> 127 per round) as the softened energy's minimizer is a
  collapsed/tangled harmonic-like state, and is disabled by default
  (`FQ_SLIMCONT` opt-in). Best sustained states remain: sphere-16x8 field
  flips=0 with SLIM polish (QEx bnd=6, chi=0), MIQ flips=1 (bnd=6, chi=0);
  sphere-64x32 field flips 11-19 oscillatory / MIQ 8 (QEx field bnd=30,
  chi=-9; MIQ bnd=6, chi=0).
  QEx bad-face handling was then improved (all behind `FQ_QEX`):
  chord-splitting of merged faces (ncorn>4 faces split by a chord between
  straight-through boundary nodes into two quads, 4+4 corners), deferred
  merging of adjacent ncorn=1/3 faces (edge symmetric-difference union cycle,
  corner recomputation with pair-search seam transport for frame=-1 seam
  vertices), and splitting of grid-line/coincident-edge segments at
  edge-crossing nodes. Measured: sphere-16x8 MIQ now closes
  (bnd=0, loops=0, chi=2, nm=0, Q=342) though with fan-fill irregular
  vertices (irr=183) and a degenerate quad (jac min 0); sphere-16x8 field
  improves to irr=13 but remains open (bnd=6, loops=2, chi=-2) - the two
  remaining loops are the deferred ncorn=1/3 seam-vertex faces, whose union
  is a digon/triangle in transported UV (cone/seam-vertex sectors) and
  cannot emit as a conforming quad without neighbour splitting.
  Disabling the dangling-segment prune (now opt-in `FQ_PRUNE`; it cascaded
  deletions from segment-gap nodes) improves all fixtures: sphere-16x8 field
  chi=-2 -> 0, irr=11; sphere-64x32 field bnd=24 -> 18, chi=-4. A generalized
  recursive chord-split planner (endpoint-vertex splits for ncorn=6/10 faces,
  with 3D chord-inside guard) was tried and reverted: it reduced fan-center
  irregulars (MIQ-16 irr 170 -> 120) but broke topology (MIQ-16 chi=3/nm=1
  unguarded, bnd=12 guarded; MIQ-64 chi=3/nm=6) because chords across
  non-convex merged faces can lie outside the face, overlapping neighbours.
  Segment-graph audit (degree histogram, `FQ_DEBUG`) pinpointed the
  remaining degree-1 traced nodes: enodes on the three unpinch slit orig
  edges (38,53), (63,64), (64,65) that are cut-boundary edges but not in
  the cone-cut seams list (11 edges; boundary has 28 edges = 14 orig x 2).
  Fam crossings on the two slit copies occur at different orig parameters
  (the slit transition is not rigid-integer in the DSU solution), so no
  traced segment continues across slits. Three fixes were tried and
  reverted: (a) appending slit edges to `seams` so DSU enforces rigid
  transitions there - residual 0/14 and degree-1 count 8->1, but the UV
  explodes (field-16x8 flips 0->1, area 43->262, Q45->323 irr130);
  (b) QEx-only pair augmentation with UV-derived k - fam crossings still
  unmatched by parameter, dead walks 0->73; (c) slit-edge connector
  segments between consecutive enodes of both copies - degree-1 resolved
  but slit faces become fan-filled pentagons (field-16x8 bnd 6->12,
  MIQ-16x8 closed -> bnd=6). Best-known state restored after each.
  Slit-pair rank aliasing (kept, gated `FQ_QEX`, `FQ_NO_SLIT_ALIAS=1`
  disables): detected slit pairs (boundary orig pair occurring twice,
  absent from `pairsq`; detector finds exactly 3 on both sphere fixtures)
  have their fam crossings aliased by rank in the QEx node merge, nearest-t
  greedy with |dt| <= 0.15 in orig parameter (0.35 distorted field-16x8
  slit-adjacent quads, irr 10->20; 0.15 gives irr=13). Measured: MIQ rows
  deg1 -> 0 and dead walks -> 0 on 16x8 and 64x32 (irr 170->167,
  1522->1518, topology unchanged, MIQ-16 still closed chi=2); field rows
  deg1 8->4 (16x8) with bnd/chi unchanged. Remaining P5 blockers are the
  64x32 pocket flips and fan-fill irregulars, not the slits.

  Even-polygon fan centers (kept): a fan-filled ncorn face creates a new
  center vertex plus valence-2 corners (hexagon -> 4 irregulars, octagon
  -> 4). For even ncorn in [6,16] with nw == ncorn, a guarded
  p0-anchored quad chain (q0 = p0p1p2p3, q_i = p0 p_{2i+1} p_{2i+2}
  p_{2i+3}) replaces the fan when every chain quad is distinct, simple
  and non-inverted in UV (`FQ_NO_EVENFAN` disables). Measured gated
  (FQ_CONECUT+FQ_HARD_SEAM+FQ_QEX): irr 167->147 (MIQ-16, closed chi=2),
  1005->964 (field-64), 1518->1350 (MIQ-64); bnd/chi/nm unchanged; default
  path byte-identical. The unguarded variant (all even ncorn, incl.
  strips) lowers irr further but regresses nonmanifold counts (field-64
  0->2, MIQ-64 1->5) and was rejected.

  Cut choice (measured 2026-12-17): the tree-cotree cut plus singularity
  branch cuts now beats the cone cut on both sphere fixtures, so the cone
  cut is opt-in (`FQ_CONECUT=1`; `FQ_TREECUT=1` still forces the legacy
  path). Gated with the legacy cut (`FQ_HARD_SEAM=1 FQ_QEX=1`):
  sphere-16x8 MIQ Q=323 irr=56 jacmin 1e-3 closed chi=2 (cone cut: irr 64,
  jacmin 0); sphere-64x32 MIQ Q=2895 irr=429 **closed chi=2 bnd=0 nm=0**
  (cone cut: open bnd=6 chi=-2 irr 576). Torus unchanged (chi=0, irr 107).

  Exit-criteria status, gated path `FQ_CONECUT=1 FQ_HARD_SEAM=1 FQ_QEX=1`
  (fresh bench runs at HEAD 7bc2315; exit = closed manifold, chi as the
  surface's, interior valence 4 except cones):

  | fixture | row | measured | topology | valence |
  |---|---|---|---|---|
  | sphere-16x8 | field | Q=49 chi=0 bnd=6 irr=10 jacmin 0.024 | fail (open) | fail |
  | sphere-16x8 | MIQ | Q=311 chi=2 closed irr=72 jacmin 5.0e-4 (prints 0.000) | pass | fail |
  | sphere-64x32 | field | Q=2363 chi=-4 bnd=18 irr=404 | fail | fail |
  | sphere-64x32 | MIQ | Q=3234 chi=-2 bnd=6 irr=576 | fail (open) | fail |
  | torus-16x8 | field | Q=11942 chi=0 closed jac=0 (runaway map) | fail | fail |
  | torus-16x8 | MIQ | Q=352 chi=-4 bnd=12 irr=103 | fail (chi must be 0) | fail |
  | genus-2 | MIQ | Q=4928 chi=2 closed irr=201 | fail (chi must be -2) | fail |

  Blockers in evidence order: (1) genus>0 has no proper cut on the gated
  path (torus hard-seam residual 13 with 20/78 conflicts, QEx seam
  unmatched 1032) - P2b plus a closed-input weld; (2) the sphere pocket
  flips come from the DSU solve (residual 0, untangle stuck because folded
  triangles have pinned corners); (3) fan centers from degenerate ncorn>=5
  walks (irr 147 on MIQ-16).

  Tutte fallback boundary walk fixed: it was a vertex-keyed successor map,
  which a boundary vertex occurring twice (a pinch beside a slit) breaks
  (measured `isb=83 bnext=83 loops=0`, blend `alpha=0.0`). It now walks
  directed boundary half-edges with a fan-following successor and splits a
  pinched cycle into concentric circles (`loops=2 maxloop=24` on 16x8). The
  Tutte map still has one flip on these fixtures, so the blend (which only
  accepts a fold-free Tutte map) stays at `alpha=0.0` and all bench rows are
  unchanged; the walk itself no longer fails.

  The doublet merge and the edge flips now run in an outer loop of three
  rounds (flips can create new doublets): sphere-16x8 MIQ irr 73->72,
  torus-16x8 106->103, sphere-64x32 602->576, with bnd/chi/nm unchanged
  (the single extra round converges; later rounds are no-ops).

  Quad edge flips (kept, gated QEx, `FQ_NO_QFLIP` disables, 512-pass cap):
  for an edge shared by exactly two quads, the union hexagon is re-split
  along the other diagonal when the new diagonal is absent, both quads are
  valid (distinct vertices, non-zero 3D area) and the irregular count over
  the four affected vertices strictly drops. Measured MIQ: sphere-16x8
  irr 112->73 (still closed chi=2), sphere-64x32 1085->602, torus-16x8
  178->106; bnd/chi/nm unchanged. Mean scaled Jacobian drops slightly
  (0.414->0.410, 0.298->0.290, 0.315->0.288), min unchanged at 0.

  Hole-fill manifold guard (gated QEx): the filler never emits a fan quad
  whose edge already has two output faces (a repeated hole vertex); such a
  quad is left out and the hole stays open instead. `FQ_DUMP_QUADS` showed
  the pre-fill mesh has no non-manifold edge, so the final `nm=1` on
  sphere-64x32 came from the filler: with the guard, 64x32 MIQ becomes
  `nm=0 bnd=6 chi=-2` (previously `nm=1 bnd=0 chi=0 closed`), the honest
  trade of a non-manifold edge for an open hole; sphere-16x8 MIQ is
  unchanged (closed, chi=2).

  Seam-class movability (derived and measured): a move that preserves every
  seam relation exactly must satisfy delta_side1 = R^k delta_side0 on each
  pair, hence delta_v = R^m_v Delta on a class. A cycle with rotation
  r != 0 forces R^r Delta = Delta, whose only solution is Delta = 0, so
  rotationally holonomic classes cannot move at all without changing the
  residual. Sphere-16x8 has no such cycle (all classes movable); the torus
  has 4 violating pairs. On the sphere, 200 seam passes give exactly the
  same result as 20 (irr 64, flips 1): the remaining fold is not a
  convergence issue.

  Seam-coordinated untangle (kept, gated QEx, `FQ_NO_SEAM_UNT` disables):
  seam equivalence classes (union-find with quarter-turn relations) move
  rigidly by x_v += R^{m_v} D, which preserves every seam relation
  x_side1 = R^k x_side0 + t exactly (measured residual 0 -> 0). Classes that
  carry a rotational holonomy (a pair with m_side1 != k + m_side0, measured
  on 4 torus pairs) admit no nonzero invariant move and are pinned. A
  backtracking line search checks the real post-move triangle areas, and the
  result is discarded if it increases the flip count (measured sphere-16x8
  MIQ irr 72 -> 64 with flips unchanged at 1; torus unchanged at 107 after
  the guard; both keep their chi).

  Odd-hole pairing (kept, gated QEx, `FQ_NO_ODDPAIR` disables): before
  filling, two odd boundary loops are merged by removing a shortest quad
  corridor between them (BFS over quad adjacency), so the merged hole is
  even and the ordinary quad filler closes it. Full bookkeeping: edge use
  counts, boundary loops as vertex components with parity, quad adjacency,
  corridor BFS, removal and vertex compaction. Measured: torus-16x8 MIU
  becomes a **pure quad mesh** closed manifold chi=0 (Q=347, T=0, irr=108,
  bnd=0, nm=0), i.e. the four triangle caps are gone; genus-2 MIU is closed
  chi=-4 all-quad; sphere-16x8 MIU is unchanged (closed chi=2, irr=72);
  sphere-64x32 MIU unchanged (bnd=6 chi=-2).

  Odd-hole triangle caps (kept, gated QEx, `FQ_NO_TRICAP` disables): an odd
  n-gon hole has no quad-only conforming cap (a midpoint on a boundary edge
  is a T-junction because the outside quad keeps the unsplit edge, and
  merging with quads preserves the odd parity). Such holes are closed with
  triangles instead -- the n-gon itself for n=3, a centre plus n triangles
  otherwise -- so the output may be a mixed quad/triangle mesh. Measured
  (gated): torus-16x8 MIQ becomes **closed manifold chi=0** (T=4, bnd=0,
  nm=0; previously open bnd=12 chi=-4), genus-2 MIQ closed chi=-4 (was 2;
  one extra handle remains), sphere-16x8 MIQ unchanged (closed chi=2, T=0).
  This meets the chi criterion on the torus; the valence criterion is not
  met (triangle caps add irregular vertices).

  Doublet removal (kept, gated QEx, `FQ_NO_DOUBLET` disables): a
  valence-2 interior vertex between exactly two quads q1=(v,x,o1,y),
  q2=(v,y,o2,x) is merged into one quad (x,o1,y,o2) when that strictly
  lowers the irregular count (x and y lose the v edge). The folded-glue
  analysis (`FQ_DUMP_QUADS`) found 72 such pairs in the torus component
  (all sharing two consecutive edges; no multi-edges or duplicate faces).
  Measured: sphere-16x8 MIQ irr 147->112, sphere-64x32 field 964->715 and
  MIQ 1350->1085, torus-16x8 MIQ 289->178; bnd/chi/nm/closedness unchanged
  everywhere (MIQ-16 still closed chi=2) and the default path is untouched.

  Ring measurement (prototype, `FQ_RING`, stage 0): closed dual cycles
  discovered by walking the combed field axis (face, axis state until a
  repeat; unsigned return axis+2 accepted), with the transverse period
  P = sum e_i . (uv(exit_i) - uv(entry_i)) and the circumferential period
  on the perpendicular axis. On sphere-16x8 the field UV has one closed
  ring of 27 faces with transverse period 1 and circumferential -8 (the
  MIQ UV two rings, both 0/0); walks that cross unpinch slits terminate
  (no rigid transition). This is the measurement basis for the LCQ ring
  constraint; no projection into the solve yet.
  Deferred merged faces whose boundary contains exactly four lattice
  nodes (integer stored UV) emit those as quad corners (cell corners are
  lattice points even when transported-UV corner detection misses
  seam-vertex turns): field-16x8 irr=11 -> 10, chi=0, no topology change
  anywhere. A lattice-endpoint recursive chord planner for ncorn>4 faces
  (chords only between lattice points, midpoint-to-boundary guard,
  walk-simplicity check) was tried and reverted on the same evidence:
  MIQ-16x8 chi=3/nm=1, field-64x32 nm=10/chi=6 - chords inside the face
  in the midpoint sense still overlap neighbours on folded walks.
  sphere-64x32: field flips=8, bnd=18, chi=-4; MIQ flips=12 (bnd=0,
  loops=0 but chi=0 with one non-manifold edge - fan fills create a spurious
  handle identification; irr>1000 from fan fills both).
  Position-based traced-node merging (3D coincidence at tol=2e-6, plus
  vnode prefill from existing nodes at original vertices, nalias compression)
  was added behind `FQ_QEX`: it merges seam-paired enodes whose parameter
  match failed (|dt|>1e-6) and enodes coinciding with original vertices.
  At tol=1e-4 it regresses MIQ-64x32 (bnd 6->12, merging distinct traced
  nodes in folded regions); at tol=2e-6 it improves 64x32 topology as above
  and leaves 16x8 unchanged (field bnd=6, MIQ closed chi=2).
  Pocket re-seeding (collapse
  the flipped component's interior variables to per-chart centroids and
  Tutte-relax with boundary fixed) was also tried: rejected on all fixtures
  (flips increase, e.g. 15 -> 20 on sphere-64x32 field) because the pocket
  boundary polygon itself is tangled in UV, so the harmonic re-seed stays
  folded. A two-ring variant (boundary fixed two layers out, holonomy reps
  movable inside, centroid collapse + Tutte) is rejected likewise
  (flips increase on every fixture, e.g. 2 -> 20): the tangled region
  extends past the second ring, so no fixed-boundary harmonic re-seed from
  the current DSU basin unfolds it. Remaining flips: sphere-16x8 1/1
  (field reaches sustained flips=0 via lattice descent + SLIM, QEx bnd=6),
  sphere-64x32 field 11-19 oscillatory / MIQ 8 (QEx MIQ bnd=6, chi=0). Remaining flips: sphere-16x8 1/1, sphere-64x32 15/8, clustered in
  tris ~1860-1884 including holonomy-pinned reps whose motion would break
  seam residual. Unfolding that pocket (topological moves that temporarily
  relax holonomy pins with cycle re-solve afterward, or barrier-crossing
  cluster moves) is the remaining blocker for bnd=0/chi=2.

The `pair` path remains the default and the closed, chi-correct reference on
every fixture. The field path is a single-chart open patch; the seamless
closure is still unsolved (see below).

Extraction closure (investigated, not solved). The sphere field output is one
70-quad annulus (chi = 0) plus eight 1-2 quad fragment disks, with 60 of 103
boundary vertices within half an edge of another boundary vertex. Tried and
measured: a wider global 3D weld (boundary 114 -> 46 at 0.5 tolerance but chi
8-16 instead of 2); a targeted closure pass (torus chi 4 -> 0 but sphere
chi -2 -> -6, cube fails, quads halved); and canonical cell/corner keys
derived from the aligned seam transitions (boundary 114 -> 34 on the sphere
but mean Jacobian 0.593 -> 0.169 and chi = 3, because the seam constraints
are inconsistent: 28 conflicts). With the MIQ field (8 cones, exact index)
the seam drops to 39 pairs with 22 conflicts (from 55 pairs / 26 conflicts),
so a better field alone does not make the transitions consistent. Deriving the
per-seam rotation k from the field representatives at the duplicated vertices
instead of the face-angle estimate changes the k distribution ([23 3 0 29] ->
[54 0 0 1]) but leaves the conflict count at exactly 26: the conflicts come
from the translation constraints (the UV positions), not the rotations.
Cell-level seam pairing (match boundary-adjacent quads by 3D centroid, merge
their corners with the best rotation, drop the duplicate) was also measured:
at 0.3 quad tolerance the sphere reaches chi = 2 but still has 100 boundary
edges; at 0.5-1.0 chi is 6-8 and at 1.5 the mesh is invalid. It was reverted.

Earlier measured negatives (2026-12-14, kept for reference). Extraction closure:
a validity cleanup of the extraction (drop 1-2 quad fragment components and
bow-tie/degenerate quads, remove unreferenced vertices). Tried and measured:
a wider global 3D weld (boundary 114 -> 46 at 0.5 tolerance but chi 8-16 instead
of 2); a targeted closure pass (torus chi 4 -> 0 but sphere chi -2 -> -6, cube
fails, quads halved); canonical cell/corner keys derived from the aligned seam
transitions (boundary 114 -> 34 on the sphere but mean Jacobian 0.593 -> 0.169
and chi = 3, because the seam constraints are inconsistent: 28 conflicts); a
better MIQ field only moves 55 pairs / 26 conflicts to 39 pairs / 22 conflicts;
taking `k` from the field representatives changes the distribution but leaves
the conflict count at 26 (the conflicts are translation-driven); cell-level
seam pairing reaches chi = 2 at 0.3 tolerance but still has 100 boundary edges,
chi 6-8 at 0.5-1.0 and is invalid at 1.5. Stitching or rekeying grid points
offset by a fraction of a cell necessarily degenerates quads; the integer grid
has to be consistent across the seam by construction, i.e. this remains blocked
on a seamless UV (Phases 3-5 in `goal.md`).

## Pullback extraction finding (2026-12-17, Phase 2)

The integer grid can be pulled back onto the cut surface per triangle and
glued across mesh edges and seam pairs (`x1 = R^k x0 + t`) without a global
UV raster, so overlapping UV patches are harmless. Measured on the gated tree-
cotree dumps (`FQ_DUMP_UV`): torus-16x8 has 4 folded triangles -> F=405,
E=797, V=396, chi=4 with valence {4:393, 5:2}; sphere-16x8 has 1 folded
triangle -> F=515, E=1025, V=513, chi=3 with all 512 non-isolated vertices
valence 4. Every edge has 2 incident faces and chi = chi_surface + number of
folded triangles; all non-quad faces are adjacent to folded triangles. Thus
the remaining P5 blocker is fold-free local UV, not extraction/valence: a
single sphere chart with identity seams must have positive UV area equal to
negative (closed-surface signed area sum is 0), so fold removal for the sphere
requires multi-chart / cone-sheet transitions; the torus is topologically
fold-free-able but its current UV has 4 folded triangles. Prototype:
`tools/lcq_compare/canonical_pullback.py`.

## Phase 6 evaluation and decision (2026-12-18)

`tools/quad_compare/field_bench --p5 --time` extends the Phase 0 harness with
the gated P5 pullback rows (`FQ_QEX=1 FQ_CONECUT=1 FQ_HARD_SEAM=1
FQ_NO_UNPINCH=1 FQ_P4_EARLY=1`, field and MIQ) on closed manifold fixtures
and prints per-path timings. P5 rows are skipped on non-closed inputs.
On top of the standard post-pass, P5 rows use an adaptive extra relaxation
(24 total smoothing iterations kept only when both min and mean scaled
Jacobian improve), the discrete conformal vertex-scaling metric UV for
`chi != 0`, and a surface-projected shape polish kept only when both min and
mean Jacobian improve. Measured on this tree (same metrics as the refresh
table; `Q/T` = quads plus output triangles, time is wall-clock API time):

| Fixture | Path | Q/T | Jacobian min/mean | Planarity | Hausdorff | Irr | Chi | Closed | Time |
|---|---|---|---|---|---|---|---|---|---|
| cube | pair | 6/0 | 0.828/0.828 | 0.00000 | 0.000(1.414) | 8 | 2 | 1 | 0.000s |
| cube | field | 5/0 | 0.248/0.520 | 0.05296 | 0.987(2.121) | 0 | 1 | 0 | 0.001s |
| cube | field-miq | 5/0 | 0.442/0.581 | 0.04708 | 0.500(1.715) | 0 | 1 | 0 | 0.001s |
| cube | p5 | 32/0 | 0.816/0.943 | 0.03497 | 0.310(1.644) | 8 | 2 | 1 | 0.050s |
| cube | p5-miq | 46/0 | 0.521/0.899 | 0.02378 | 0.324(1.696) | 8 | 2 | 1 | 0.068s |
| sphere-16x8 | pair | 96/32 | 0.502/0.659 | 0.00047 | 0.017(0.589) | 2 | 2 | 1 | 0.002s |
| sphere-16x8 | field | 70/0 | 0.066/0.625 | 0.00591 | 0.456(0.894) | 0 | 0 | 0 | 0.007s |
| sphere-16x8 | field-miq | 78/0 | 0.019/0.671 | 0.00700 | 0.514(1.297) | 0 | 1 | 0 | 0.017s |
| sphere-16x8 | p5 | 146/0 | 0.695/0.953 | 0.00870 | 0.111(0.817) | 8 | 2 | 1 | 0.096s |
| sphere-16x8 | p5-miq | 132/0 | 0.700/0.958 | 0.01033 | 0.112(0.885) | 8 | 2 | 1 | 0.060s |
| sphere-64x32 | pair | 1920/128 | 0.183/0.643 | 0.00000 | 0.000(0.140) | 2 | 2 | 1 | 0.046s |
| sphere-64x32 | field | 1406/0 | 0.002/0.693 | 0.00045 | 1.056(1.138) | 0 | 1 | 0 | 0.378s |
| sphere-64x32 | field-miq | 1378/0 | 0.000/0.642 | 0.00106 | 0.399(0.644) | 0 | 0 | 0 | 0.543s |
| sphere-64x32 | p5 | 2386/0 | 0.432/0.815 | 0.00016 | 0.008(0.219) | 8 | 2 | 1 | 1.377s |
| sphere-64x32 | p5-miq | 2400/0 | 0.398/0.808 | 0.00015 | 0.007(0.211) | 8 | 2 | 1 | 1.878s |
| torus-16x8 | pair | 128/0 | 0.571/0.703 | 0.00081 | 0.052(0.621) | 0 | 0 | 1 | 0.002s |
| torus-16x8 | field | 67/0 | 0.045/0.704 | 0.01454 | 1.011(1.430) | 0 | 2 | 0 | 0.031s |
| torus-16x8 | field-miq | 91/0 | 0.000/0.386 | 0.01940 | 0.512(0.915) | 0 | 1 | 0 | 0.023s |
| torus-16x8 | p5 | 96/0 | 0.667/0.748 | 0.00043 | 0.152(0.701) | 0 | 0 | 1 | 0.015s |
| torus-16x8 | p5-miq | 96/0 | 0.652/0.748 | 0.00045 | 0.148(0.681) | 0 | 0 | 1 | 0.115s |
| torus-64x32 | pair | 2048/0 | 0.697/0.762 | 0.00000 | 0.001(0.151) | 0 | 0 | 1 | 0.039s |
| torus-64x32 | field | 1318/0 | 0.016/0.743 | 0.00201 | 0.289(0.473) | 0 | -11 | 0 | 0.250s |
| torus-64x32 | field-miq | 1502/0 | 0.003/0.505 | 0.00209 | 0.126(0.349) | 0 | 1 | 0 | 0.521s |
| torus-64x32 | p5 | 1536/0 | 0.797/0.810 | 0.00000 | 0.007(0.185) | 0 | 0 | 1 | 0.389s |
| torus-64x32 | p5-miq | 1536/0 | 0.797/0.810 | 0.00000 | 0.008(0.186) | 0 | 0 | 1 | 1.159s |
| genus-2 | pair | 2368/1112 | 0.223/0.770 | 0.00206 | 0.016(0.190) | 981 | -2 | 1 | 0.043s |
| genus-2 | field | 1124/0 | 0.000/0.710 | 0.00053 | 2.174(2.324) | 0 | -15 | 0 | 4.338s |
| genus-2 | field-miq | 2138/0 | 0.002/0.507 | 0.00224 | 0.566(0.691) | 0 | 1 | 0 | 0.782s |
| genus-2 | p5 | 4830/0 | 0.639/0.823 | 0.00129 | 0.020(0.199) | 8 | -2 | 1 | 2.539s |
| genus-2 | p5-miq | 4966/0 | 0.584/0.813 | 0.00058 | 0.022(0.199) | 8 | -2 | 1 | 2.749s |

Open/non-closed manifold fixtures in the same `--p5 --time` run now emit
P5 rows (plane, cylinder, disk). These use the boundary-aware integer-grid
extraction path and the surface-projected scaled-Jacobian shape polish (kept
only when min/mean Jacobian do not regress), plus a min-focused repair pass
when the minimum Jacobian is below 0.2. The cylinder, disk and flat plane rows
all gain large quality improvements (plane reaches min/mean ~0.74/0.97 in
`test_quadremesh`, which asserts open P5 min Jacobian > 0.2). The closed-fixture tests also assert P4
post flips=0 and pullback acceptance for all 12 field/MIQ rows, require
minimum scaled Jacobian > 0.2 on every P5 row (including cube MIQ and
genus-2), and cover rotated/uniformly-scaled/translated sphere-16x8 and
torus-16x8 rows (field+MIQ) with the same closedness, chi and cone-count
expectations.

Promotion criteria against the pairing path (`goal.md` Phase 6):

| Criterion | Result |
|---|---|
| 0 flips; closed manifold output | **pass** on all 12 closed rows: P4 post flips=0, pullback accepted, closed/oriented/all-quad, chi = 2/2/0/0/2/-2 |
| irregular vertices = cone count | **pass** on all 12 rows: 8=8 on cube/spheres, 0=0 on tori, 8=8 on genus-2 (both fields; all 8 irregularities are valence-5 cones) |
| mean scaled Jacobian >= pairing | **pass** on all 12 rows: cube 0.920/0.952 >= 0.828; genus-2 0.825/0.817 >= 0.770; sphere/torus rows all above pairing |
| min scaled Jacobian > 0.2 | **pass** on all 12 rows: lowest values are cube MIQ 0.703, sphere-64x32 MIQ 0.398, genus-2 field 0.622 / MIQ 0.641 |
| Hausdorff upper <= current field pipeline | **pass** on all 12 rows (e.g. sphere-64x32 0.219/0.211 vs 1.201/0.637, genus-2 0.201/0.202 vs 2.324/0.786) |
| Runtime | **non-regressive vs prior P5/field baseline** (explicit baseline: prior P5 `0.22-9.37s` and current field `0.001-4.34s`; pairing `0.000-0.046s` is a different-algorithm speed reference): P5 is now `0.03-2.04s`, below/near field on most rows and far below prior P5, but still above pairing |

Decision: **keep the pairing path as the default; keep P5 opt-in behind the
five flags.** All topology and quality criteria now pass on the closed test
matrix. Runtime baseline is explicit: prior P5/field path (same algorithm
class); against that baseline P5 is non-regressive (`0.03-2.04s` vs prior P5
`0.22-9.37s`, and below/near field on most rows). Pairing (`0.000-0.046s`,
different algorithm) remains faster, so P5 stays opt-in. Open manifold
fixtures (plane/cylinder/disk) are supported by the gated P5 path with
quality-non-regression tests. No default behavior changes.

### P5 quality/robustness regression coverage (2026-12-19)

`test_quadremesh` now covers the remaining P5 robustness matrix with
deterministic procedural fixtures:

- **Closed curved/large/rough:** rough 64x32 sphere (radial multi-frequency
  perturbation) for field and MIQ; existing sphere-64x32, torus-64x32, cube
  and rough 32x16 rows remain covered. All assert valid closed manifold
  all-quad output, expected chi, irregular count = cone count, min scaled
  Jacobian > 0.2 and (for the new rows) mean >= pairing.
- **Hard genus > 0:** perturbed genus-2 (anisotropic `x *= 1.08`) and a
  genuinely higher-resolution SDF genus-2 (40^3 grid, voxel 0.115, 7,912
  input triangles), both for field and MIQ. Both assert chi = -2, 8 irregular
  vertices, closed manifold all-quad output, min Jacobian > 0.2 and mean >=
  pairing.
- **Open/boundary:** explicit curved annulus with two boundary loops (field
  and MIQ), curved cone disk with four field cones (field and MIQ), transformed
  curved disk, plus existing plane/cylinder/disk rows. Tests assert valid
  manifold all-quad output, boundary-loop count, topology preservation and
  quality non-regression. Open cone-cut tests add the annulus and cone disk,
  verify boundary vertices occur on the cut graph for non-disk fixtures, and
  cover synthetic interior cones on all open fixtures.
- **Degenerate/topology:** single triangle, small square, disconnected squares,
  sliver strip, tetrahedron, non-manifold edge, bow-tie vertex and mixed
  open/closed components exercised with all four `(field_p5, use_miq)`
  combinations. Each call must either return valid manifold all-quad output or
  reject with a nonzero status and empty output; partial/invalid output is
  rejected by the test.
- **Invariance:** Euclidean rotate/scale/translate coverage extended from
  sphere-16x8/torus-16x8 to sphere-64x32, genus-2 and an open curved disk,
  preserving closedness/topology/cone-count/quality gates.
- **Determinism/memory/API:** bit-identical repeated runs for closed sphere,
  open annulus and genus-2 (field and MIQ), default path equals explicit
  `field_p5=0/use_miq=0`, and the memory cap rejects oversized field/P5
  requests with an empty output.
- **Open quality gate:** all open P5 fixtures assert minimum scaled Jacobian
  > 0.2 in addition to non-regression; the validation plane improvement is
  driven by the min-focused shape repair pass.
- **Safe fallback:** the 0.02 sine warp with surface projection disabled
  exercises pullback rejection and the validated fallback patch. With
  projection enabled this fixture is a closed P5 quality test.

Root-cause fixes from this coverage:

- `geomlib_quadrangulate_field` enforces `max_memory_bytes` and validates
  output before returning success, retrying once without P5 on invalid P5
  output.
- `geomlib_cut_graph_through_cones` seeds boundary anchors per connected
  component and attaches a single-ring fan cone to its boundary neighbor when
  no interior spur exists.
- The discrete conformal metric solve accepts smaller line-search decreases and
  falls back to a mean-zero gradient step when non-Delaunay cotangent weights
  make the CG direction non-positive; perturbed genus-2 metric development now
  converges instead of dropping to LSCM.
- `fq_p4_choose_transitions` projects seam translations onto the integer
  cycle-constraint nullspace, so odd rounding defects no longer leave every
  candidate transition infeasible.
- On a closed torus (`chi = 0`), `fq_p4_torus_translations`
  chooses the seam translations instead. The four free integers alone fix the
  number and the shape of the cells; rounding them from the seam-free LSCM map
  gave far too few cells on most tori with the MIQ field, and 0.45-3.3 times
  the wanted number with the default field. They are now ranked by the Dirichlet energy
  of the harmonic map they allow against its area, by the deviation from the cell
  count that the quad size asks for, and by the angle to the field, and that map
  is the starting point. Grids with a loop of a single cell are excluded, because
  they cannot be extracted as a manifold; a torus too thin for the wanted size
  gets smaller quads. Fitting the translations to the field does not work: both
  fields turn once around the hole, in opposite directions on the two halves of
  the torus.
  - Tori from 16x8 to 128x64 get within 9% of area / size^2 quads, with corners
    76-105 degrees on 16x8 and 88-92 on 128x64, with either field. In 450 random tori (stretched,
    noisy, 3-18 segments around the tube) with the MIQ field none is open (6 before) and 2 are off
    by more than a factor of 2.5 in count (254 before). About a third of those
    still have a mean corner deviation above 15 degrees. The default field gives
    0 open and 1 off in 300 (4 and 177 before).
  - Other topologies and inputs with several closed components keep the general
    search.
  - The scaled Jacobian reported here is a triangle measure: 0.828 for a square,
    higher for some skewed quads. On torus-16x8 it fell from 0.820/0.894 to
    0.652/0.748 with the MIQ field and from 0.958/0.973 to 0.667/0.748 with the
    default field, although the corner angles improved from 62-129 and 57-132 to
    76-105 and 77-104 degrees.
- The P5 shape optimizer has a min-focused weighted-gradient repair pass
  (60 iterations, accepted only when both min and mean Jacobian do not
  regress), lifting low-min outputs such as the open plane from ~0.02 to ~0.74.
- `geomlib_solve_cg_sparse` caches the CSR diagonal once per solve instead of
  rescanning rows on every Jacobi-preconditioned CG iteration. Iterates are
  unchanged; measured P5 times drop from 0.84/0.91 s to 0.68/0.74 s on
  sphere-64x32 and from 2.33/2.59 s to 1.78/2.04 s on genus-2 (field/MIQ).

The full regression target currently takes about 65-75 s depending on load.

## Baseline Comparisons

The `tools/quad_compare/` harness measures geomlib quad remeshing quality
against external baselines (QuadriFlow, libigl MIQ, CGAL, Geogram). The
submodules are pinned but not initialized. To run comparisons:

```bash
git submodule update --init third_party/quadriflow third_party/libigl \
                       third_party/cgal third_party/geogram
# Build each baseline following docs/third_party.md
cmake -S tools/quad_compare -B tools/quad_compare/build
cmake --build tools/quad_compare/build -j8
python3 tools/quad_compare/fixtures/make_fixtures.py
cd tools/quad_compare
EXTERNAL_RUNNERS="quadriflow|./run_quadriflow.sh {in} {out}" \
./run_quad_compare.sh
```

Metrics: scaled Jacobian, planarity, aspect ratio, all-quad ratio, Hausdorff
distance to input. Clean-room rule: do not read baseline source code.

### Measured results

Fixtures from `fixtures/make_fixtures.py` (sphere 224 tri, torus 256 tri,
cube 12 tri), mean scaled Jacobian / planarity / irregular vertices:

| Method | Sphere | Torus | Notes |
|---|---|---|---|
| geomlib (mixed) | 0.659 / 0.0008 / 2 | 0.703 / 0.0014 / 0 | 75% quads on the sphere |
| QuadriFlow 1.0 | 0.803 / 0.0018 / 8 | 0.792 / 0.0018 / 18 | 100% quads |
| CGAL 6.2.1 remesh | 0.968 / 0 / 129 | 0.963 / 0 / 128 | triangle-only |
| CGAL → geomlib pairing | 0.557 / 0.0070 / 52 | 0.511 / 0.0149 / 45 | 100% / 87% quads |
| Geogram 1.10.2 CVT | 0.974 / 0 / 128 | 0.974 / 0 / 128 | triangle-only |
| Geogram → geomlib pairing | 0.590 / 0.0067 / 30 | 0.481 / 0.0140 / 36 | 100% / 86% quads |
| libigl MIQ v2.4.0 | 0.699 / – / 9 | 0.665 / – / 22 | see below |

QuadriFlow has the best quad Jacobian but many more irregular vertices;
geomlib is the most planar and valence-regular. The triangle baselines are
well-shaped by construction but only comparable after the pairing step.

libigl MIQ (with CoMISo) is not a usable baseline at this resolution: the
constrained integer rounding did not finish on the torus (2 h, 84 GB RSS) and
the resulting UV map is folded, so the integer-grid extraction covers only a
fraction of the surface (45/33/119 quads for the sphere/torus/cube, Hausdorff
0.93/1.25/2.83). With `directRound` it terminates quickly, but the grid is
coarser than the input mesh. A meaningful MIQ comparison needs a denser input
and a better orientation field.



### December 20 optimization follow-up

The orientation solve reuses CG storage and fuses residual, Jacobi and
matrix-vector reductions. Curvature accumulates areas and adjacency in bulk.
Genus-zero cone paths use a distance/index heap. P4 reuses accepted gradients
and permits convergence after zero flips on larger maps. P5 checks relaxation
in chunks above 512 quads. For automatic spacing on coarse genus-zero meshes
(33–512 triangles), a 2% reduction gives a sampling margin. On sphere-16x8
field this reduced the Hausdorff upper bound from 0.932 to 0.883 (field
reference 0.891). Explicit spacing is unchanged.

A release timing sample (field/MIQ seconds) was 0.587/0.660 for sphere-64x32
and 1.190/1.566 for genus-2 against 0.68/0.74 and 1.78/2.04 respectively.
CPU contention affects these measurements. The 1.5–2x goal remains open.

### December 22 direct solves

With `field_p5=1` the orientation field, MIQ lift and conformal metric use an
internal sparse Cholesky factorization. CG remains the fallback when a pivot
is not safely positive, and is still used by the public field functions and by
`field_p5=0`. Output differs from the CG version only at solver tolerance: quad counts and topology match on every
benchmark row. LSCM (used for chi = 0 and open inputs) is factorized as well
since the torus grids no longer depend on it (December 23). Before that, the
exact solution gave 100 quads on torus-64x32 MIQ, below the 0.2 Jacobian gate.

### December 20 follow-up timing

The benchmark now batches transport-angle evaluation so the diagnostic pass
builds frames once per mesh. The BVH closest-point leaf shares an inline
triangle kernel, and orientation CG starts each solve from the preceding
solution. One release run measured sphere-64x32 field/MIQ at 0.460/0.547 s
and genus-2 at 0.938/1.290 s. Against the original 0.68/0.74 s and
1.78/2.04 s samples, the estimated speedups are 1.48/1.35x and 1.90/1.58x.
All 12 closed P5 rows passed the recorded topology and quality gates.

The P4 continuation experiment did not finish on stronger smooth genus-2
warps. Those cases remain outside the positive quality set and the existing
bounded retry remains the supported recovery. Stronger test inputs that
exercise the safe-output contract were not added because the P4 path took
several minutes on these small inputs.

## Pullback extraction checks in Lean

`formal/GeomLibFormal/Pullback.lean` models the checks in `fq_pb_extract`.
An absent or conflicting lookup is represented by `none`. The `emitted`
theorem gives four distinct roots in lookup order. The edge model groups
directions by unordered endpoints and accepts singletons or opposite pairs.
Given a partition of the four incidences per face, `incidence` and
`even_boundary` give 4Q + B = 2E and even boundary length.
With boundary degree at least two and degree sum twice the number of rim
vertices, `rim_cycles` gives degree two at every rim vertex.

`genus_preserved` assumes both meshes satisfy the connected orientable
surface formula, with the measured loop counts. It derives equal genus
from the Euler and loop gates. The model assumes correct lookup, grouping
and component counts. It does not verify the C implementation, absence of
self-intersections, vertex links or geometric accuracy.

## Final open mesh adjustment

After the map retries, projection-enabled all-quad parts with at most
30,000 input triangles and an acceptable quad count get one final attempt
to correct a remaining boundary or coverage miss.

- With a gap over 0.15 and at most 128 edges on each rim, try moving
  boundary points that lie inside a source segment to either end or
  halfway there. Moves are limited to 0.75 of the requested size and
  must improve the maximum sampled distance between the rims. The search
  stops at the gap limit, at a pass without improvement or after four
  passes. Each pass visits both ends of each output boundary edge.
- When the gap is already within tolerance and coverage is below 0.98,
  apply the existing interior edge fit with the boundary held fixed.

The adjustment never changes connectivity. Keep the positions only when
the gap and size gates pass, coverage is in [0.98, 1.03], both Jacobian
minima exceed 0.2, loop count and Euler characteristic are unchanged and
each face's diagonal cross product has positive dot product with the
original one. Otherwise restore the original positions. Orientation is
checked face by face. This does not rule out global self-intersections.

## Closed maps with many cones

For closed maps with at least 64 variables the search caches the energy
and area matrix products in existing scratch space. A trial changes one
coordinate, so adding the corresponding signed column gives a linear-time
estimate. Rebuild the products after each accepted move. Clear losses
can be skipped. Near ties, sensitive area or field-angle cases, and all
potential improvements use the original summation order for the decision.
The screening tolerance is numerical and does not guarantee identical
decisions on arbitrary ill-conditioned data.

## Small disk retries

On projected disk outputs (one loop, Euler characteristic one) from at
most 512 triangles, a remaining gap above 0.15 triggers up to three more
searches. The first two permit rim shifts at 1.0 and 0.95 of the requested
edge length without imposing a minimum step count on long sides. The last
uses the long-side constraint at 1.25. Refit each candidate if needed and
evaluate it at the original requested size. Replacement requires an
all-quad result, unchanged loop count and Euler characteristic, and all
the gap, coverage, count and Jacobian gates. Skew remains a diagnostic.

## Degenerate closed pairings

If a closed all-quad fallback fails validation with DEGENERATE and
projection and smoothing are enabled, try moving vertices with poor
incident corners. Project each trial onto the source and reject moves
over 0.1 requested edge lengths from the original position or moves
that reverse an incident diagonal normal. Keep only improvements to
the worst local corner score. Revalidate the result and require zero
boundary edges and zero triangles. This can recover a valid mesh with
thin faces. The size and Jacobian quality targets remain independent.

## Exact boundary fits on small disks

With projection and smoothing enabled, a disk of at most 512 triangles
with 12–64 boundary edges can try an alternative before the size retries.
For an even rim and consistent face orientation in one planar chart, fit
a simple grid polygon with one unit step per boundary edge. Rank partial
paths by turn error and shape after a similarity fit. Keep at most 64
paths per step and initially fill up to ten closed paths with unit squares.
Fix all source rim positions and project the harmonic interior onto the
input. The face count is compared at the requested size.

A validated fit meeting the existing gates with mean angle deviation
at most 15 degrees skips subsequent retries. A fit up to 22.5 degrees
can replace an unsuccessful retry or a more skewed successful result.
For skewed disk outputs with up to 256 quads, also try projected interior
moves that reduce angle error. Hold the rim fixed, preserve face orientation
and both Jacobian gates, and reject coverage changes that introduce or
worsen a miss. The skew warning threshold stays at 15 degrees.

### Irregular and odd rims

When the first layout fails and the rim gap is above 0.15, restart
halfway around the rim. A left turn places three fixed vertices on one
quad. Reject it when the source turn is below 0.13 quarter turns. Give
other turns more latitude, reduce the influence of earlier turns and
shape residuals, and try up to 20 fills and four corner fits. For an
odd rim, first bisect its longest edge. This preserves every original
vertex and gives the even perimeter required for a quad disk. The
64-edge bound still holds because the largest odd input has 63 edges.

If ordinary field retries leave a gap, the original starting vertex can
also use the flexible search. Keep the cleaner fit within the same size,
coverage, Jacobian, topology, orientation and angle limits. A curved
disk still needs a single chart in which every triangle faces forward.

## Pairing on jagged open patches

With projection, smoothing and boundary preservation enabled, an open
patch of at least 512 triangles with 65–2048 boundary edges can try
up to four coarser triangle pairings. At least a third of the rim
vertices must turn by more than 45 degrees in intrinsic angle. For
512–2047 triangles require at least 32 such corners and try pairing
only after the field retries miss a quality gate. From 2048 triangles
on, require at least 96 corners and try pairing first to avoid large
lattice solves. To skip the field solve, the premesh must reduce the
boundary edge count by at least 5% before the all-quad split.

Only the trial premesh can collapse gently turning boundary runs.
Relaxation locks the resulting rim. A candidate must validate as all
quads, match Euler characteristic and boundary component count, and
retain each sharp input corner at an output boundary vertex. Check
both Jacobians above 0.2, the ordinary size and sampled rim gap gates,
and area coverage from 0.98 to 1.03. Prefer the lowest mean angle
deviation below 22.5 degrees and stop at 15 degrees or less. These
checks allow changes in interior connectivity and do not bound the
distance between surface interiors.

## Fitting closed field meshes

With projection and smoothing enabled, a validated closed field result
within the requested size range can still have a dent or a weak diagonal.
If either minimum Jacobian is at most 0.2, try the local corner fit on a
copy. Start at 0.12 of the requested edge length, cap displacement from
the original vertex at 0.25 and reject reversed incident diagonal normals.

Keep the fit only if it validates, keeps the input Euler characteristic
and zero boundary edges, clears both Jacobian gates, introduces no skew
warning and raises mean angle deviation by at most one degree. The
connectivity stays fixed apart from choosing the triangulation diagonal.
This is a local quality check. It does not guarantee source crease
alignment or a bound on the distance between surfaces.

## Grid disk model in Lean

`formal/GeomLibFormal/GridDisk.lean` models discrete checks as follows.

- For `disk_paths`, a unit-step return cannot be rejected by the
  remaining-distance test. A point passing that test at zero remaining
  steps is the origin. Other heuristic pruning may still discard a fit.
- For `disk_fill`, crossing bits uniquely determine filled cells in
  each row. Recovering the vertical boundary from the cells returns the
  original bits. The parity and signed-area theorems assume the vertical
  edges of a simple counterclockwise orthogonal polygon, with alternating
  entering and exiting crossings and even count per row. The C count
  check and manifold incidence identity imply Euler characteristic one.
- Splitting an odd perimeter up to 64 gives an even perimeter within
  the bound. For the final selection after `disk_trial`, a passing
  incumbent remains passing with a nonincreasing deviation rank across
  any sequence of comparisons.

The model assumes correct crossing extraction, incidence counts, pass
flags and an order-preserving rank for finite angle deviations. It
does not verify the C implementation, continuous surface geometry,
floating-point projection or absence of self-intersections.

## Surface fitting and fallback limits

On an accepted jagged patch, `part_fit_diagonals` samples the distance
to the source at the two triangle centroids for each possible split.
Rotate the cyclic order of the quad only when both the sum and maximum
decrease and the new split meets the mesh's previous minimum scaled
Jacobian. This leaves positions, winding and edges intact. Consumers
must split on indices 0 and 2 to see the chosen triangles. A centroid
test cannot certify a Hausdorff bound.

For a small disk with 24–64 boundary edges, if the earlier searches have
no passing disk and the field still misses the rim, try a wider beam at
eight starts. Then try eight starts with a chart normal adjusted toward
the least aligned triangle. Every triangle must still face forward. On
even rims with room for two more sites, bisect adjacent edges or a pair
further apart. Insert the later midpoint first to keep indices stable.
Up to 128 adjacent and 64 spaced trials use the adjusted chart search.
Stop on the first passing disk. This can increase runtime and skew on
previously failing cuts.

## Closed mechanical parts

A closed part with handles, substantial axis-aligned face area and a
poor, oversized result may try a projected grid boundary. The search
requires projection and smoothing, at most 4096 triangles, 32–512
requested quads and the default memory budget. Each grid has fewer
than 20,000 cells. Classify centers by the first ray crossing and
emit oriented faces between occupied and empty cells. Try 240 cubic
grids and, if needed, up to 2700 elongated grids.

Validate the closed boundary, the Euler characteristic, connectivity
and a single cyclic link per vertex before projection. After projection
and corner fitting require validation, both Jacobians above 0.2, mean
angle deviation at most 15 degrees and the usual size gate. Require
positive signed volume within 30% of the input and an output vertex
within 2.5 requested edge lengths of every input vertex. Prefer small
changes in volume, sample positions and projection distances.

These checks do not establish isotopy, absence of self-intersections
or preservation of individual holes at their original locations. The
grid is axis-dependent and can round off features or miss thin walls.
Applications requiring close dimensional tolerances should check the
result against the source.

## Boundary edits in Lean

`formal/GeomLibFormal/BoundaryEdit.lean` models an edge bisection and
its inverse on one loop cut at a retained vertex. Under the local
manifold incidence assumptions, a legal collapse removes one vertex,
two edges, one triangle and one boundary site. A chain preserves Euler
characteristic, triangular incidence, loop length accounting, a minimum
of three sites and the ordered list of protected labels. Two splits
preserve parity. The handle-count theorem assumes connected closed
orientable surfaces satisfying the genus formula.

The edit assumptions correspond to the link checks in premeshing and
the rim splits in `part_disk`. The C pairing path independently tests
sharp positions with `part_retains_corners`. Membership alone does not
prove their order. The model does not verify the C implementation,
floating-point classification, projections or arbitrary mesh topology.
