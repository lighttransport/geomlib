# Plan: seamless parameterization research (Track B)

Status: in progress.
- Phase 0: done, refreshed 2026-12-15. `tools/quad_compare/src/field_bench.cpp`
  now prints pair / field-default / field-MIQ rows with cones, index sum, rough
  edges, residual energy, cone-cut edges, boundary loops and closedness, on
  cube/spheres/tori/cylinder/disk/plane/genus-2. Baseline table in
  `docs/contracts/quadremesh.md`.
- Phase 1, step 1: done. `geomlib_orientation_field_index` (exact quarter
  index, sums to 4*chi; tested on sphere/torus/cylinder) is the single source
  of truth for singularities, and `fq_branch_cuts` now uses it in the pipeline.
- Phase 1, step 2: done in the MIQ stage (`geomlib_compute_orientation_field_miq`):
  cones at the largest-holonomy vertices, integer-flow repair, exact
  cycle-canceling integer solve (min-cost-flow certificate), convex lift.
  Sphere 73 -> 8 singular vertices (the minimum), torus 104 -> 0. Opt-in:
  intrinsic roughness is still higher than the power iteration.
- Phase 1, step 4 (cones): the valence/index-scored placement alternatives were
  measured and are opt-in negatives; see P1 below. The remaining min-Jacobian 0
  is an extraction artifact (kept interior bow-tie cells), not cone placement.
- Exact seam-variable elimination: implemented and measured (condensed
  `S^T L S y = S^T (b - L T)` with chain resolution). The constrained optimum
  is folded: 75/224 flips on the sphere with a ~20-cell per-pair residual
  (chains compose the constraints, so individual pairs do not hold). Reverted.
- Closure (the extraction): not achieved. The field output is a valid manifold
  quad patch on every fixture and is one disk patch on sphere-64x32 (1401Q, one
  boundary loop, chi=1) and on sphere-16x8 (70Q, one loop), but the seam is not
  closed and higher-genus/higher-resolution patches are still fragmented
  (torus-64x32 10 boundary loops, genus-2 14). Every welding, rekeying and
  optimization variant was measured; the seam translations are the
  inconsistent part.
- Phases 2-5 (seamless atlas): met behind opt-in flags (P3/P4/P5 below);
  P6 keeps the pairing path as default because the runtime criterion still
  regresses and P5 is closed-manifold only, while topology/quality criteria
  now pass on all 12 closed rows. The earlier ungated attempts folded
  whenever the transitions were enforced; those measurements are kept as
  historical negatives. Additional
  measured negatives:
  SLAM/SLIM local-global (87-104 flips, oversized UV); trivial connection on
  the MIQ cone set (MIQ singular 8 -> 113 on the sphere, 0 -> 153 on the torus,
  though some extraction metrics improved); canonicalisation on the 11-edge
  cone cut (14 transition groups, 44 corner merges, bnd 54 -> 30 with chi = 1
  but quads 78 -> 35); the 0.449-cell seam offset is the fractional part of the
  UV mismatch and is irreducible by integer rounding.
- Cone set and cone cut graph APIs are done (`geomlib_orientation_field_cones`,
  `geomlib_cut_graph_through_cones`; the sphere cut is a disk).

## Next items, ordered (recorded 2026-12-15)

Finalization (2026-12-18): items 1-4 completed. P5 remains opt-in (pairing faster);
obsolete QEx tracer/experimental flags already retired; MIQ genus-2 workaround removed;
open/boundary cone-aware cut graph anchors added.

Evidence says the critical path is the field and the extraction, not more UV
tuning: 26 seam conflicts survive switching `k` from face angles to field
values, the MIQ field only moves seam pairs 55 -> 39 with 22 conflicts, and the
64x32 field output was not one patch before this pass (331 boundary edges, chi
= -17). The harness therefore comes first, then the extraction, then the field,
then the seamless variables.

| # | Item | Work | Exit | Status |
|---|---|---|---|---|
| P0 | Measurement truth | Rebuild `field_bench` against the tree; add genus-2 and open-disk fixtures; print pair / field-default / field-MIQ rows; add cones, index sum, rough edges (>20 deg), cone-cut pairs, boundary loops and closed columns | One command reproduces the contract table; stale rows replaced | done |
| P1b | 64x32 extraction robustness | Diagnose the folds / dropped cells; make the higher-resolution output one disk patch | sphere-64x32: one boundary loop, `chi = 1`, valid, no non-manifold edges; 16x8 unchanged | done (1401Q, one loop, chi=1) |
| P1 | Field cones and smoothness | Exact-index branch cuts; fold-repair + minimal Tutte blend; cone-candidate restriction and index-scored placement measured | sphere-64x32: 8 cones, sum 8; roughness/energy measured; degenerate quad traced to extraction, not placement | done (placement negatives; min Jacobian 0 deferred to P4) |
| P2 | Seam data from the field | Wire `geomlib_cut_graph_through_cones` (plus homology generators for genus > 0) and derive `k` per seam pair from the field matching; holonomy test around cones and handles | sphere-16x8 pairs 55 -> ~22; holonomy passes on sphere/torus/cube | done (genus-0 closed cone cut; closed genus>0 cone-spanning disk cut used by gated P5; open/boundary meshes use tree-cotree cut graph) |
| P3 | Hard-transition MIQ UV | `u(side1) = R^k u(side0) + t` with integer `t` per cut arc; alignment + scale energy; Bommes greedy rounding; snap cones to the lattice | residual 0 by construction; sphere-64x32 flips < 2% before injectivity | **met (gated)** behind `FQ_HARD_SEAM`: DSU-substitution constrained solve (integer t via Newton cycle-defect solve, reps pinned to integer lattice incl. cones, root-original assignment): sphere-64x32 field+MIQ conflicts=0/39 max_residual=0, flips before untangle 67/3968 (1.7%) / 59/3968 (1.5%). Gated-path quad quality still below default (Q=514/422 vs 1401/1414); default unchanged. |
| P4 | Injectivity with hard transitions | Extend `fq_untangle` to seam equivalence classes, then SLIM on the reduced SPD variables with a fold-free line search; the kept bow-tie cells and min-Jacobian 0 are resolved here | 0 flips + residual 0 on sphere/torus/cube at both resolutions | **met (gated)** behind `FQ_P4_EARLY` (with `FQ_CONECUT=1 FQ_HARD_SEAM=1 FQ_NO_UNPINCH=1`): DSU-reduced-variable log-barrier L-BFGS with candidate transition search/retry (nullspace sampling, up to 64 candidates, deterministic budgets). All 10 rows (sphere/torus 16x8+64x32 and welded cube, field+MIQ) reach P4 post flips=0 with maxres 0..3.6e-15 and final cut UV flips=0/224, 0/256, 0/3968, 0/12; downstream float-UV propagation residual <=4.1e-6. Default path unchanged; `test_quadremesh` covers all 10 hard-seam rows. |
| P5 | Seam-aware extraction | QEx-style tracing / canonical seam cell keys so a quad straddling a seam is emitted once | closed manifold; `chi = 2/0/-2`; interior valence 4 except cones | **met (gated)** behind `geomlib_quadremesh_params.field_p5=1` (and `use_miq=1` for MIQ): discrete conformal vertex-scaling metric + cut-disk development for closed `chi != 0` (developed seam rotations overwrite topology `k`); closed genus>0 uses cone-spanning disk cut graph (no MIQ/non-MIQ cut workaround); LSCM + all-zero `k` for `chi=0`; exact unit-cell pullback for closed manifolds, boundary-aware grid extraction + surface-projected scaled-Jacobian shape polish for open manifolds. All 12 closed rows pass Phase 6 topology/quality criteria; open plane/cylinder/disk fixtures have P5 rows with valid manifold all-quad output and quality non-regression. Legacy QEx tracer fallback and obsolete experimental A/B flags retired (2026-12-18); default path unchanged. |
| P6 | Decision | Full-table comparison against the pairing path | default only if every criterion holds, else flag + documented gap | **done (keep opt-in)** `field_bench --p5 --time`: closed manifold + chi + 0 flips, irregular=cones (`8/8/0/0/8/8`), mean Jacobian >= pairing and min Jacobian > 0.2 pass on all 12 closed rows; runtime improved to 0.05-2.75 s (was 0.22-9.37 s) and is below/near the field path on most rows but still above pairing (0.000-0.043 s). Open manifold fixtures (plane/cylinder/disk) now have P5 rows with valid manifold all-quad output and shape-polish quality non-regression. Pairing path remains default. |

### Results (2026-12-15)

- P0: field_bench prints the pair, default-field and MIQ-field rows with the
  field diagnostics and patch topology; genus-2 is a chi = -2 SDF fixture and
  the open disk is a curved polar grid.
- P1b: the 64x32 LSCM map folds (222 triangles), untangle leaves 40, the new
  fold-repair pass leaves 18, and an arc-length Tutte blend clears the rest.
  The output is 1401 quads, one boundary loop, chi = 1, valid, no non-manifold
  edges. The extraction now keeps interior bow-tie cells (dropping 11 of them
  took the patch from 1 to 8 boundary loops) and drops only boundary ones.
- P1: cone placement is not the lever. The picked cones are already interior
  valence-6 vertices with holonomy 0.006; the interior-restriction and
  index-scoring alternatives are neutral/worse (disk energy 21.8 -> 36.6;
  sphere energy 102.2 -> 146.8) and stay opt-in. The 8-cone field's residual
  energy is 102.2 on sphere-64x32 versus 36.5 for the unconstrained field: the
  hard-cone trade-off belongs to the trivial-connection/MIP stage (P2/P3).
  The min-Jacobian 0 cells are kept bow-ties/slivers in the extraction and
  persist with all bow-ties dropped; they are a P4 problem.

- P2: `geomlib_cut_graph_through_cones` is wired into the pipeline for closed
  genus-0 surfaces (chi==2, no boundary) when MIQ or `FQ_CONECUT` is active;
  the legacy tree-cotree + branch-cuts path remains the default for the plain
  field and for genus>0/open meshes (P2b). `geomlib_orientation_field_seam_jumps`
  returns the integer period jump k per seam edge. Measured (sphere-16x8, MIQ):
  seam edges 42 -> 11 (22 boundary half-edges) and the output improves to 79Q,
  0.049/0.593, one loop, chi=1 (was 78Q). sphere-64x32 MIQ improves to 1414Q,
  0.037/0.742, one loop, chi=1 (was 1370Q, two loops, chi=0). Holonomy/index
  tests pass for sphere/torus/cube (`test_cross_field` P2 block).

- P3 (gated, exit criteria met on sphere-64x32): hard-seam enforcement behind
  `FQ_HARD_SEAM` now runs after scale/rotate (integer t in quad units) as a
  DSU-substitution constrained solve: seam copies are expressed through reps
  (`u_copy = R*u_rep + T`, T from integer t), cycle defects are solved jointly
  for integer t by a Newton least-squares iteration over back-edge defects
  (converges in 1 iteration on sphere-64x32), rotation-holonomy cycles pin
  their rep, cone reps snap to the integer lattice, root copies keep their
  scaled-LSCM values, and interior UVs are taken from the scaled LSCM (Poisson
  interior solve and final rescale are skipped on the gated path so congruence
  is preserved). Measured (`FQ_CONECUT=1 FQ_HARD_SEAM=1`): sphere-64x32
  field+MIQ conflicts=0/39, max_residual=0, flips before the injectivity
  (untangle) pass 67/3968 (1.7%) / 59/3968 (1.5%); sphere-16x8 residual 0
  (flips 8/224, 15/224). Gated-path output quality is still below the default
  (sphere-64x32 Q=514/422, chi=-4/-2 vs default 1401/1414Q, chi=1), so the
  pairing/default path remains the default. Default path unchanged.
- P4 (gated, exit criteria met on the tested matrix): P3's hard-seam cut
  parameterization is passed to a DSU-reduced-variable injectivity solve.
  Candidate seam translations are sampled deterministically in the integer
  cycle-constraint nullspace (`c in [-2,2]^dim`; N=200000 for <=32-triangle
  cube, N=20000 for <=512-triangle 16x8 meshes, N=4000 otherwise), ranked by
  `(forced triangles, flips==0, sumdet descending, flips)`, and retried up to
  64 candidates. Each candidate is initialized with only rotation-holonomy
  classes pinned (cone/anchor pins are not required for seam congruence), then
  optimized with a reduced-variable log-barrier L-BFGS
  (`Dirichlet - mu sum log(det/scale+C)`, max 40 barrier stages). The P4
  candidate search also runs when the base transition has flips > 0 on meshes
  with <=512 triangles, which avoids a barrier local trap on the 16x8 torus
  (field: attempt 1 reaches 1 flip, attempt 2 reaches 0; MIQ: attempt 1).
  Measured (`FQ_NO_UNPINCH=1 FQ_HARD_SEAM=1 FQ_CONECUT=1 FQ_P4_EARLY=1`,
  field/MIQ): P4 pre->post flips sphere-16x8 10->0 / 3->0, sphere-64x32
  58->0 / 47->0, torus-16x8 60(+retry 49)->0 / 38->0, torus-64x32 239->0 /
  125->0, cube 0->0 / 0->0. P4 post maxres is 0..3.1e-15 (torus-64x32 maximal),
  final cut UV flips are 0/224, 0/256, 0/3968 and 0/12. The downstream seam
  propagation casts UVs through float storage, so its final max residual is
  ~5e-7..4.1e-6 (not exactly 0); the P4-stage congruence is exact to double
  roundoff. Default/ungated output is unchanged.
- P5 robustness (2026-12-19): `test_quadremesh` expanded to rough 64x32
  sphere, higher-resolution 40^3-grid genus-2, anisotropic perturbed genus-2,
  two-loop annulus, cone disk, transformed sphere-64x32/genus-2/disk,
  degenerate/non-manifold safety matrix and bit-identical determinism checks.
  Coverage exposed and fixed robustness gaps: `geomlib_quadrangulate_field`
  now honors `max_memory_bytes` and validates output before success (invalid P5
  output retries once with `field_p5=0`), `geomlib_cut_graph_through_cones`
  seeds boundary anchors per connected component and attaches single-fan
  boundary-adjacent cones via a boundary seam edge, the discrete conformal
  metric solver gains a gradient-step fallback for non-positive cotangent CG
  directions, P4 seam translations are projected onto the integer cycle
  nullspace, and the P5 shape optimizer has a min-focused repair pass (open
  plane min/mean improved from 0.020/0.659 to 0.736/0.965). Higher-resolution
  genus-2 coverage now uses a real 40^3 SDF grid (voxel 0.115, 7,912
  triangles), field and MIQ. The default pairing path is unchanged; strict C11
  (`GEOMLIB_STRICT_C11=ON`), `test_quadremesh` (~64-76 s), full ctest, and
  `field_bench --p5 --time` closed P5 gates pass; targeted valgrind run over
  field/P5/cut-graph paths is clean.
- P5 CG speedup (2026-12-20): `geomlib_solve_cg_sparse` now extracts the
  Jacobi diagonal once per solve rather than scanning each CSR row on every
  iteration (identical iterates). Measured P5 field/MIQ times improve from
  0.84/0.91 s to 0.68/0.74 s on sphere-64x32 and 2.33/2.59 s to 1.78/2.04 s
  on genus-2; all 12 closed `field_bench --p5 --time` rows retain their quality
  and topology gates.
- P5 (gated, exit criteria met on the tested matrix): the hard-seam path uses
  the discrete conformal vertex-scaling metric with target curvature
  `cones[i]*pi/2`, develops it on the cut disk for closed `chi != 0`, and lets
  the developed metric edge rotations overwrite the topological seam `k`;
  for `chi = 0` it keeps LSCM with all-zero `k`. Negative-cone genus-2 cuts
  attach all 8 field cones to the seam graph through shortest paths plus one
  dangling slit per negative cone; MIQ genus-2 derives branch cuts from the
  non-MIQ field so the cut graph matches the singularity structure. The P4
  reduced solve rounds the developed seam translations to integers and pins
  cone representatives. The exact unit-cell pullback on the doubled quad UV
  grid then glues face/edge/vertex pieces across interior edges and seams,
  validates closed manifold orientation, and is followed by a surface-projected
  analytic scaled-Jacobian shape polish (kept only when both min and mean
  improve). The legacy QEx tracer fallback and obsolete experimental A/B flags
  were retired on 2026-12-18 (gated PB rejection now reports rejection;
  default path unchanged). Measured
  (`field_p5=1`, with `use_miq=1` for MIQ,
  field/MIQ): sphere-16x8 Q=146/132 chi=2 irr=8/8; sphere-64x32 Q=2386/2400
  chi=2 irr=8/8; torus-16x8 Q=216/272 chi=0 irr=0/0; torus-64x32 Q=680/1380
  chi=0 irr=0/0; cube Q=62/82 chi=2 irr=8/8; genus-2 Q=4996/4980 chi=-2
  irr=8/8. Every row has P4 post flips=0 and `PB ... badface=0 bnd=0 nm=0
  ori_bad=0`; `test_quadremesh` covers all 12 rows (including genus-2
  irregular=8 and min Jacobian > 0.2 on every row). Default path unchanged.
- P6 (decision: keep opt-in): `tools/quad_compare/field_bench --p5 --time`
  now adds P5 rows on closed manifold fixtures and prints per-path runtimes.
  On the six closed fixtures (cube, sphere 16x8/64x32, torus 16x8/64x32,
  genus-2; field+MIQ) P5 passes closedness, chi, zero P4 post flips,
  irregular=cones (`8/8/0/0/8/8`), mean scaled Jacobian >= pairing (cube
  0.920/0.952 vs 0.828, genus-2 0.825/0.817 vs 0.770), min scaled Jacobian
  > 0.2 (lowest 0.398 on sphere-64x32 MIQ, cube 0.688/0.703, genus-2
  0.622/0.641), and the Hausdorff upper bound beats the current field pipeline
  on all 12 rows. The remaining regression is runtime: P5 0.22-9.37 s versus
  0.000-0.041 s for pairing and 0.001-3.74 s for current field, and the path
  remains closed-manifold only. Adaptive extra P5 relaxation, metric UV and
  shape polish landed after the first Phase 6 pass; P3-P5 flags are ignored on
  non-closed inputs so plane/cylinder stay on the default path (tested)
  instead of stalling in P4. Additional P5 regression rows cover rotated,
  uniformly scaled and translated sphere-16x8/torus-16x8 (field+MIQ), keeping
  closedness, expected chi and cone counts. The open/non-closed fixtures
  (cylinder, disk, plane) skip P5 in the benchmark; the gated path remains
  closed-manifold only, and the full five-flag invocation is required
  (`field_p5=1`, with `use_miq=1` for MIQ).
  Default output is unchanged.
- Regressions found and fixed on the way: the disk path opened a slit and lost
  its boundary (skip the interior cut graph on a disk, seed cone cuts from the
  input boundary); the plane lost its disk topology at a 3x big-edge filter
  (5x now); the cube MIQ failed on an empty reduced system; the disk MIQ failed
  in the lift solve (keep the previous pass).

Stop rules:

- P1: if roughness does not approach the power-iteration field within 2
  sessions, switch to manual curvature-based cone prescription and continue.
  (Triggered: placement alternatives are measured negatives; continue with the
  MIQ cone set.)
- P3: if flips exceed 10% at 64x32, return to P1.
- P4: if no feasible start after 2 sessions, budget the Campen et al. (2019)
  construction.

Parallel lower-risk track (not on the critical path): exact blossom matching
for the pairing path, atlas packing/padding, field-guided pre-remeshing then
pairing. The pairing path is already closed and chi-correct, so it is the safe
way to improve the default while the seamless work continues. The 3D
mixed-boundary BVC variance item stays deferred.

## Phase 1 theory note (why cone prescription needs the MIP, not a matching)

For a 4-RoSy field the quarter index at a vertex satisfies
`index_v = round(K_v + 2 D_v / pi)`, where `K_v` is the circulation of the
integer matching around v and `D_v` the angle defect. Two facts kill the
"prescribe cones, then repair the matching" shortcut:

1. `sum_v K_v = 0` (each edge is counted twice with opposite signs) while
   `sum_v 2 D_v / pi = 4 chi`. So the per-vertex roundings absorb the Euler
   charge and the integer indices sum to ~0, not 4 chi. Only a
   largest-remainder rounding (what `geomlib_orientation_field_index` does)
   restores the total, and that assignment is not unique.
2. Because the matching is integer, the circulation is integer, so the cone
   constraint `K_v = i_v - 2 D_v / pi` cannot hold exactly (the right side is
   fractional). The field's singularity set is therefore not a function of the
   matching alone.

Consequence: exact cone placement needs the MIQ mixed-integer formulation -
real angles `theta_v` per vertex, integer periods `k_e` on cut edges only, and
the cone indices as hard constraints - not a local repair of the matching.
The trivial-connection shortcut (add a 1-form to the transport) only moves the
fractional holonomy around; it cannot make the integer circulation match a
fractional target.

## Why the current approach fails (evidence from the last session)

Sphere fixture (224 triangles, UV sphere 16x8), flips out of 224:

| Variant | Flips | Notes |
|---|---|---|
| Current pipeline (no seamless) + fold-free pass | 0 | 77 quads, mean Jacobian 0.594, Hausdorff 0.327 / 1.039 |
| Align-only (consistent integer translations) | 41 | |
| Interior-only re-solve, aligned boundary | 54 | |
| Full re-solve, free then rounded translations | 151 | 80 with the MIQ field |
| Strong seam penalty (lambda 1e6) | 49 | |
| Blend line search | 13-14 | alpha 0.1-0.2, transitions barely enforced |
| Barrier Newton, fold-free | 0 | seam residual stays 15-16 cells; UV does not move |

Root causes, in order of importance:

1. **The field is wrong for the topology.** The default field has about 24
   singular vertices on the sphere, while a quad layout needs 8 cones of
   index +1/4. Every spurious singularity forces a branch cut and a rotational
   transition, so the cut has 55 seam pairs. A seamless map cannot follow a
   field like that without folding.
2. **The rotation per seam pair `k` is not derived from the field matching.**
   It is estimated per pair from face angles (`fq_build_seams`), so the
   holonomy around a cone does not have to match its index. Inconsistent `k`
   makes the transitions geometrically impossible.
3. **Transitions are penalties.** The barrier result shows it: an injective map
   that keeps the start's topology cannot reach the transition constraints
   through a soft pull. The transitions must be hard (enforced by
   construction), and the start must already satisfy them.
4. **The fixtures are too coarse.** On 224 triangles, eight cones plus a
   cut take up a large share of the mesh, and a quad cell of 0.38 is close to
   the edge length. Published methods assume many triangles per quad.

The plan fixes these in dependency order. Each phase has a measurable exit
criterion and a stop rule.

## Constraints (unchanged)

- Clean-room: papers only; never read CGAL, libigl or Geogram source.
- C11 core, wasm32 safe, no new dependencies; experiments stay behind
  `getenv` switches or in `/tmp/opencode` until they win.
- At most 8 threads; bench and temp files go to `/mnt/nvme02/tmp/opencode`.
- No push without explicit approval; all four builds green before any commit.

## Current fast facts (2026-12-15)

- MIQ field: sphere 73 -> 8 singular vertices (sum 8 = 4*chi, the minimum),
  torus 104 -> 0. Opt-in (`use_miq=1`); residual energy sphere-64x32 102.2 vs
  36.5 for the power iteration (rough edges 516/11904 vs 160/11904).
- Field pipeline output (default): sphere-16x8 70Q jac 0.066/0.625 bnd=78
  chi=0; sphere-64x32 1401Q jac 0.000/0.692 bnd=184, one boundary loop,
  chi=1 (a disk); torus-16x8 67Q 0.045/0.704 chi=2 (2 loops); cylinder 16Q
  chi=1; disk 64Q chi=1; plane 51Q chi=1; genus-2 1124Q chi=-15 (14 loops).
  All are valid manifold patches; none is closed.
- Pairing path: closed and chi-correct on every fixture (the reference).
- `tools/quad_compare/field_bench` is the quality table (full run ~45 s) and
  its output is recorded in `docs/contracts/quadremesh.md`.

## Sources (papers)

- Bommes, Zimmer, Kobbelt, "Mixed-Integer Quadrangulation", SIGGRAPH 2009.
- Crane, Desbrun, Schröder, "Trivial Connections on Discrete Surfaces", SGP 2010.
- Ray, Vallet, Li, Lévy, "N-Symmetry Direction Field Design", TOG 2008.
- Knöppel, Crane, Pinkall, Schröder, "Globally Optimal Direction Fields", SIGGRAPH 2013.
- Myles, Zorin, "Controlled-distortion Constrained Global Parametrization", SIGGRAPH 2013.
- Campen, Shen, Zhou, Zorin, "Seamless Parametrization with Arbitrary Cones for
  Arbitrary Genus", TOG 2019.
- Rabinovich, Poranne, Panozzo, Sorkine-Hornung, "Scalable Locally Injective
  Mappings" (SLIM), TOG 2017.
- Ebke, Bommes, Campen, Kobbelt, "QEx: Robust Quad Mesh Extraction", SIGGRAPH Asia 2013.
- Erickson, Whittlesey, "Greedy Optimal Homotopy and Homology Generators", SODA 2005.

## Phase 0: Harness and fixtures (about 1 session)

- Promote `/tmp/opencode/quality_table.cpp` into `tools/quad_compare/`
  (`field_bench`), reporting per fixture: flips, seam residual (mean and max,
  in cells), quads, triangles, min and mean scaled Jacobian, mean planarity,
  Hausdorff (lower and upper), irregular vertices, cone count and index sum.
- Fixtures: welded cube (fix the `geomlib_create_box` soup issue: weld first),
  UV sphere at 16x8 and 64x32, icosphere level 3-4, torus 16x8 and 64x32, one
  genus-2 surface, one open disk with a boundary.
- Record the baseline table (current pipeline + fold-free pass) in
  `docs/contracts/quadremesh.md`.

Exit: one command prints the full table; baseline numbers committed.

## Phase 1: Cone-correct cross field (2-3 sessions)

Goal: a field whose singularity set is small and consistent with the
topology, and a single source of truth for indices.

1. Make the MIQ matching index (`K_v + H_v`, already exact: sums to 4χ) the
   only index used. Replace `fq_singular_vertices` (detector sums to -24 on
   the sphere) with it, so branch cuts follow the same singularities the
   field has.
2. Cone placement: start from the smoothest field (Knöppel et al.), take its
   singularities, then merge or cancel nearby +/- pairs along shortest paths
   (already implemented) until only cones of index +/-1 remain.
3. Trivial connection (Crane et al.): given the final cone set, solve for the
   smoothest field with exactly those cones (connection angles on dual edges,
   least-norm subject to the cone holonomy). This removes the remaining
   spurious singularities by construction rather than by rounding.
4. Fix the min-Jacobian regression of the current MIQ stage: the degenerate
   quad comes from a cone placed on a high-valence vertex; restrict cones to
   interior vertices of valence >= 4 or move them one ring.

Exit (hard numbers):
- sphere: 8 cones, all index +1 (quarter units), sum 8;
- torus: 0 cones; welded cube: 8 cones at the corners;
- genus 2: index sum -8 with no cone of |index| > 1;
- field smoothness (residual edges over 20 degrees) no worse than today.

Stop rule: if trivial connections do not reach 8 cones on the 64x32 sphere
within 2 sessions, fall back to manual cone prescription from Gaussian
curvature and continue.

## Phase 2: Minimal cut graph (1 session)

- Cut through all cones with a minimal Steiner-like tree on the dual-free
  mesh (shortest paths between cones), plus 2g homology generators
  (tree-cotree, Erickson-Whittlesey) for genus g.
- Derive each seam pair's rotation `k` from the field matching along the cut,
  not from face angles. Check: for every cone, the product of transitions
  around it equals its index.

Exit: sphere seam pairs drop from 55 to about 20 or fewer; the holonomy check
passes on every fixture.

## Phase 3: MIQ parameterization with hard transitions (2-3 sessions)

- Unknowns: UV at cut-mesh vertices, but parameterize side-1 seam vertices as
  `R^k u(side 0) + t` (variable elimination), so transitions are exact by
  construction, not penalties. Translations `t` are integer unknowns per seam
  group (one per cut arc, not one per pair).
- Energy: field alignment with scale, `sum_f A_f |grad u - s R(theta_f) e|^2`.
- Bommes et al. greedy rounding: solve continuously, round the translation
  closest to an integer, re-solve, repeat. Cones are also snapped to integer
  positions.
- Measure flips and seam residual (should be 0 by construction).

Exit: seam residual 0; sphere 64x32 flips under 2% of triangles before
Phase 4. If flips are above 10%, return to Phase 1 (field quality).

## Phase 4: Injectivity with hard transitions (2-3 sessions)

The barrier Newton from last session works numerically (dense equilibrated
Cholesky, trust region, fold-free line search) but needs a feasible start.

1. Feasible start: the Phase 3 result after the fold-free local pass
   (`fq_untangle`) extended to move seam vertices together with their
   transition partners, so the transitions stay exact.
2. SLIM (symmetric Dirichlet, local-global) over the reduced variables, with
   a fold-free line search. Sparse solve: the reduced system is SPD, so CG
   with the existing solver should converge (the earlier non-convergence came
   from the penalty terms).
3. If a fold-free feasible start cannot be reached, use the Campen et al.
   (2019) construction as the reference for a guaranteed seamless injective
   start, and only then optimize distortion.

Exit: 0 flips with seam residual 0 on sphere, torus and welded cube at both
resolutions.

## Phase 5: Robust extraction (1-2 sessions)

- Replace per-cell extraction with QEx-style tracing: grid edges are traced
  across seams by applying the transition, so quads that straddle a seam are
  emitted once and conform.
- Tolerate isolated degenerate triangles near cones.

Exit: output is closed and manifold with the expected Euler characteristic
(sphere 2, torus 0, genus-2 -2), and every interior non-cone vertex has
valence 4.

## Phase 6: Evaluation and decision (1 session)

Compare against the pairing path and the current field pipeline on every
fixture with the Phase 0 harness, plus the QuadriFlow baseline.

Make it the default `geomlib_quadrangulate_field` path only if it wins on
all of these:
- 0 flips; closed manifold output;
- irregular vertices = cone count;
- mean scaled Jacobian >= the pairing path, min scaled Jacobian > 0.2;
- Hausdorff upper bound no worse than the current field pipeline.

Otherwise keep it behind a parameter flag and document the gap.

## Deliverables per phase

- Code behind `getenv`/parameter flags until Phase 6.
- Tests: index sum and cone count (Phase 1), holonomy (Phase 2), seam residual
  0 (Phase 3), no flips (Phase 4), manifold and valence (Phase 5).
- Contract updates in `docs/contracts/cross_field.md` and
  `docs/contracts/quadremesh.md` with measured tables.
- All four builds green (`build-be`, `build-nobe`, `build-asan`, `web/build`)
  before any commit; commits only on request; no push without approval.

## Estimated effort

About 10-14 sessions in total. The critical path is Phase 1 (field quality):
every seamless failure so far goes back to spurious singularities and
inconsistent transitions, so Phases 3-4 do not start until Phase 1 meets its
exit numbers.

## Prototype note (hard transitions alone are degenerate)

A tree-gauge UV solve with pure rotation transitions and zero translations on
the tree has uv = 0 as its only solution from a zero root: rotations cannot
create length. A hard-transition parameterization therefore needs the
field-alignment term (the target gradients) as well - it is the same energy as
the existing seamless solve with the penalty rows replaced by substitution.
Measured separately: the seam conflicts are translation-driven (26 conflicts
unchanged when k is taken from the field instead of face angles), so the hard
constraints would be mutually inconsistent and the least-squares solution can
still fold.

## Risks

- Trivial connection solve on coarse fixtures may still place cones badly;
  mitigation is the denser fixtures and curvature-based prescription.
- A feasible seamless injective start may need the full Campen et al.
  construction, which is a large implementation; budget 2 extra sessions.
- The extraction rewrite (Phase 5) touches a large existing function; keep the
  old extractor as a fallback until the new one passes all fixtures.

### December 20 performance checkpoint

- Implemented CG workspace reuse, fused reductions, grouped curvature
  adjacency, heap cone paths, P4 gradient reuse and adaptive P5 relaxation.
- Release sample against the original baseline shows roughly 1.16/1.12x
  on sphere-64x32 and 1.50/1.30x on genus-2 (field/MIQ). Further profiling
  is needed to reach 1.5–2x consistently. Keep the quality gates intact.

### December 20 genus-2 checkpoint

The 0.02 warp and 38³ / 0.12 SDF cases now use a bounded retry on
regularized intrinsic metrics after failed pullback. Both field modes
retain strict cell validation and project back to the input. Repeated
runs produced identical meshes with chi −2 and eight valence-five cones.

| Fixture | Field min / mean | MIQ min / mean | Pairing mean |
| --- | --- | --- | --- |
| Warp 0.02 | 0.588 / 0.830 | 0.653 / 0.826 | 0.769 |
| SDF 38³ | 0.624 / 0.826 | 0.679 / 0.830 | 0.775 |

A continuation method preserving prescribed cone positions is still open.

A mixed field_bench gprof run (sphere-64x32 and genus-2) attributed 600
of 626 CG workspace calls to the orientation solve. Profile CG separately
before changing stopping criteria. The harness also calls the scalar
transport-angle routine per edge outside the remeshing timer, so reducing
that diagnostic cost would not improve P5 timings.

### Performance and topology follow-up

- CG warm starts and a shared inline triangle closest-point kernel improved
  large sphere and genus-2 runs. Batched transport-angle diagnostics avoid
  rebuilding frames once per edge.
- A release sample measured 1.48/1.35x for sphere-64x32 and 1.90/1.58x for
  genus-2, field/MIQ. All 12 closed benchmark rows passed.
- P4 continuation stalled on stronger smooth genus-2 warps and was removed.
  Robustness beyond the committed 0.02 warp and finer fixture remains open.

### December 20 validation refresh

- Rebuilt `build-strict` and ran `ctest --test-dir build-strict
  --output-on-failure -j8`: 226/226 tests passed, including the warp-0.02 and
  finer SDF genus-2 field/MIQ cases.
- Reconfigured and rebuilt `tools/quad_compare/build/field_bench`, then ran
  `field_bench --p5 --time`. All 12 closed P5 rows remained closed, all-quad,
  correctly oriented, with expected Euler characteristic and cone-only
  irregular vertices. The largest sphere measured 0.458/0.552 s (field/MIQ);
  genus-2 measured 0.951/1.290 s.
- A diagnostic 0.03 sinusoidal warp exceeds the covered robustness range: the
  P5 attempt rejects duplicate seam cells and the public call falls back to a
  valid open field mesh (`chi=0`, 352 boundary edges). Strict duplicate-cell
  and topology validation remain in place.
- Corrected two P4 seam initialization callers to interpret the cone array as
  per-vertex signed indices. `test_quadremesh` passed with this correction.
  Averaging seam representatives and a 0.125-radian lattice rotation did not
  eliminate extra winding on the 0.03 warp and were discarded.

### December 20 duplicate-cell and P4 topology follow-up

- The 0.03 sinusoidal genus-2 warp still exceeds the covered robustness range.
  The P5 hard-seam attempt reaches zero P4 flips, but the exact pullback rejects
  duplicate-corner seam cells and the public call safely falls back to a valid
  open field mesh (`chi=0`, boundary edges > 0).
- Allowing duplicate-corner pullback cells and dropping them is topologically
  neutral: a bow-tie cell with a repeated diagonal vertex adds two opposite
  edge incidences, so the remaining complex is closed and manifold with
  `chi=-2`. Each duplicate cell does mark an extra winding branch vertex,
  though. The resulting meshes have extra irregular vertices (10-14 instead
  of 8, including valence-8 vertices and compensating valence-3 vertices) and
  a low minimum Jacobian (about 0.05-0.14). The strict `badface==0` pullback
  check stays in place.
- Ranking P4 transition candidates by branch-point defect and retrying up to
  eight flip-free candidates did not find a branch-free transition for the
  0.03 warp. The metric transition base starts folded (80 flips), so branch
  defect is only defined after the barrier solve, and the first solved
  candidate still had six extra branch vertices. The experiment was reverted
  because it added about 20 s per candidate attempt without a result.
- A working-tree orientation-field CG tolerance experiment (`1e-6 -> 1e-3`)
  changed the annulus MIQ P5 quad count (45 -> 44) and failed the open-input
  topology preservation test. It was reverted.
- Rebuilt `build-strict` after the revert: `test_quadremesh` passed (119.7 s).
  Rebuilt `field_bench` and ran `--p5 --time`: all 12 closed P5 rows passed the
  topology/quality gates (sphere-64x32 0.457/0.521 s, genus-2 0.935/1.296 s,
  torus-64x32 1.661/0.642 s for field/MIQ). The P4 continuation that would
  preserve the prescribed cone set for stronger smooth genus-2 warps remains
  open.

### Genus-2 recovery on the 0.03 warp

After both regularized metrics fail, the projected genus-2 P5 path retries
the two-pass metric with MIQ and prefers interior cones of valence 4–6.
Both field and MIQ callers recovered 5,468 quads, chi −2, eight valence-five
vertices and zero boundary edges. The MIQ run measured minimum/mean scaled
Jacobian 0.574/0.792. The final solve had zero flipped triangles and the
pullback had no duplicate or missing cells.

The original MIQ attempt stalled on one nearly flat triangle. Stop repeated
L-BFGS steps at identical coordinates and repeated barrier solves at an
unchanged energy and minimum determinant once the margin reaches its floor.
For projected genus-2 P5, limit lattice repair to one round with about 4,096
trials per search before considering a different metric. This recovery can
move cone locations and does not solve the fixed-cone continuation problem.

### December 20 verification of interior-cone retry

- Verified the three follow-up commits (`17b8364`, `bbb8809`, `381e084`) on
  the combined tree: strict build passed without warnings.
- `ctest --test-dir build-strict -R '^test_quadremesh$'` passed (159.3 s).
  The test now exercises the 0.03 sinusoidal warp in both P5 modes and expects
  a closed genus-2 output.
- Rebuilt `tools/quad_compare/build/field_bench` and ran `--p5 --time`. All 12
  closed P5 rows stayed closed, all-quad, correctly oriented, with the
  expected Euler characteristic and cone-only irregular vertices. Timings
  (field/MIQ): cube 0.032/0.032 s, sphere-16x8 0.018/0.019 s,
  sphere-64x32 0.462/0.532 s, torus-16x8 0.094/0.058 s, torus-64x32
  1.643/0.657 s, genus-2 0.948/1.291 s.
- The 0.03 warp now recovers directly in both modes. The fixed-cone P4
  continuation question is no longer a blocker for that case, but the retry
  can still move cones and is bounded to the listed genus-2 retry policy.

### December 20 verification of cone-index reuse

- Verified `0c411bd` on the combined tree: strict build passed without
  warnings, and `test_quadremesh` passed (158.6 s).
- Rebuilt `tools/quad_compare/build/field_bench` and ran `--p5 --time`. All 12
  closed P5 rows stayed closed, all-quad, correctly oriented, with the
  expected Euler characteristic and cone-only irregular vertices. Timings
  (field/MIQ): sphere-64x32 0.437/0.497 s, torus-64x32 1.689/0.634 s,
  genus-2 0.870/1.218 s. Compared with the previous run, sphere and genus-2
  P5 times dropped by about 0.02-0.08 s.
- The fixed-cone P4 continuation for arbitrary smooth genus-2 warps remains
  the main open technical item.

### December 20 warp robustness limit

- Probed the sinusoidal genus-2 warp with a temporary diagnostic at
  amplitudes 0.030, 0.035, 0.040, 0.045 and 0.050 in both P5 modes.
- 0.030 recovers a closed genus-2 mesh (`Q=5468`, `chi=-2`, `irr=8`,
  `bnd=0`, min/mean Jacobian 0.574/0.792) in both modes.
- From 0.035 upward all retry attempts reach P4 flips=0 but fail the winding
  check (`quarter_turns=8`, target=4 at one vertex) or the pullback duplicate
  check. The public call then returns a valid open fallback mesh
  (`bnd` about 434-472, `nm=0`); no invalid output is returned.
- So the covered robustness range is up to the 0.03 warp. Beyond it the
  remaining blocker is still the fixed-cone P4 continuation, not fallback
  safety.

### December 21 fixed-cone investigation

- Confirmed the 0.03 warp fixed-cone failure is not a seam-pair ordering,
  cut-graph root, lattice rotation/scale, or nullspace-transition issue.
  Root variants, 64 randomized primal spanning trees, UV rotation/scale grids,
  Laplacian regularization sweeps with the original cone array, and +/-1
  nullspace transition searches all retain a residual winding defect. The
  representative fixed-cone P4 map has a +2*pi angle defect at a regular
  vertex paired with a -2*pi defect at the cut copies of cone 1067.
- Cone 1067's holonomy fixed point is displaced by 8.5 quad units from the
  developed metric center in the base transition frame because the exact
  integer cycle solve concentrates rounding corrections on a pivot transition.
  Minimizing the nullspace offset against cone fixed points or against the
  continuous metric transitions redistributes the defect but does not remove
  the branch pair; the resulting maps remain pullback-invalid.
- The MIQ fixed-cone map gets much closer: stochastic repair reaches a
  zero-flip map in double precision, but its minimum determinant is about
  1e-13 and casting to the float UV arrays flips one triangle. Preserving the
  double UV arrays for pullback still gives missing/duplicate cells near that
  degenerating triangle.
- Allowing duplicate-corner cells and dropping them on a shifted-transition
  fixed-cone map yields a closed chi=-2 quad mesh with min/mean Jacobian
  0.316/0.858, but valence histogram `v2=1 v3=1 v5=7 v8=1` (10 irregulars).
  Seven cones are within 0.08 of their prescribed targets; the remaining
  valence-2/3/8 anomalies are all near the last prescribed cone 1067.
  Continuous relocation of retry cones onto the original cone positions folds
  at 20% of the drift because one cone must move ~0.72 across the mesh; local
  quad surgery or a branch-free parameterization remains necessary.

### December 21 extended genus-2 metric retries

- The bounded genus-2 retry now also tries (passes, interior) pairs
  (3,1), (4,0), (4,1), (5,0) and (5,1) after the original (2,0), (3,0)
  and (2,1) attempts. All acceptance gates stay strict.
- Manual probes recovered the 0.035 sinusoidal warp in both P5 modes
  (field: Q=5496, min/mean Jacobian 0.511/0.817; MIQ: Q=5462,
  0.540/0.813) and the 0.04 warp in field mode (Q=5290, 0.606/0.830).
  All are closed genus-2 meshes with chi -2 and eight valence-five
  vertices. The 0.045 warp still fails all retries and returns the
  valid open fallback mesh; passes 6-7 did not recover it.
- Existing fixtures are unchanged: `field_bench --p5 --time` P5 rows
  are bit-identical to the prior tree on all 18 P5 rows (12 closed).
- Strict build passed without warnings; `test_quadremesh` passed
  (204.5 s, under host load).

### December 21 close-out

- Empirical retry probe (`field_p5=1`, default params, no `FQ_DEBUG`) on the
  sinusoidal genus-2 warp at amplitudes 0.03, 0.035 and 0.04. Pass means
  `rc=0`, `valid=1`, `T=0`, `chi=-2`, `irr=8`, `v5=8`, `bnd=0`, `nm=0`,
  `jacmin > 0.2`, and `jacmean >= pairmean - 0.0001`.
  - Expanded eight-entry retry table `(2,0) (3,0) (2,1) (3,1) (4,0) (4,1)
    (5,0) (5,1)`:
    - 0.03: field PASS, 36.217 s (`Q=5468`, jac 0.5740/0.7916, pair
      0.7689); MIQ PASS, 20.850 s (same quality). Combined 57.067 s.
    - 0.035: field PASS, 68.856 s (`Q=5496`, jac 0.5115/0.8170, pair
      0.7695); MIQ PASS, 57.992 s (`Q=5462`, jac 0.5403/0.8133, pair
      0.7695). Combined 126.848 s.
    - 0.04: field PASS, 84.372 s (`Q=5290`, jac 0.6064/0.8300, pair
      0.7696); MIQ PASS, 79.669 s (`Q=5290`, jac 0.6064/0.8300, pair
      0.7696). Combined 164.041 s.
  - HEAD three-attempt retry table `(2,0) (3,0) (2,1)`:
    - 0.03: field PASS, 34.381 s (`Q=5468`, jac 0.5740/0.7916, pair
      0.7689); MIQ PASS, 19.904 s (same quality). Combined 54.285 s.
    - 0.035: field FAIL/open fallback, 53.454 s (`Q=1452`, `chi=-1`,
      `irr=0`, `bnd=434`, `nm=0`, jac 0.0027/0.8317, valid=1); MIQ
      FAIL/open fallback, 46.553 s (`Q=1431`, `chi=-3`, `irr=0`, `bnd=452`,
      `nm=0`, jac 0.0012/0.6251, valid=1). Combined 100.007 s.
    - 0.04: field FAIL/open fallback, 55.848 s (`Q=1410`, `chi=0`, `irr=0`,
      `bnd=440`, `nm=0`, jac 0.0029/0.8161, valid=1); MIQ FAIL/open
      fallback, 51.066 s (`Q=1368`, `chi=-4`, `irr=0`, `bnd=468`, `nm=0`,
      jac 0.0026/0.6625, valid=1). Combined 106.914 s.
- Retry-policy decision: the expanded table recovered 0.035 and 0.04 in both
  modes, but neither amplitude's combined field+MIQ runtime met the 30 s
  bound (126.8 s and 164.0 s). Reverted `src/geomlib_quadremesh.c` to the
  three-attempt HEAD loop, so the source file matches `0c411bd`; no slow
  stronger-warp unit fixture was added. Positive coverage stays through the
  0.03 warp; 0.035 and stronger return the validated open fallback patch.
  The contract now records the final retry policy, full positive fixture set,
  measured fallback probes, and the open fixed-cone P4 continuation limit.
- Verification after final edits:
  - Strict C11 build: `cmake --build build-strict -j8` passed warning-free.
  - Focused regression: `ctest --test-dir build-strict -R '^test_quadremesh$'
    --output-on-failure` passed, 1/1, 198.17 s.
  - Full suite: `ctest --test-dir build-strict --output-on-failure -j8`
    passed, 226/226, 208.60 s real.
  - Benchmark gate: `cmake --build tools/quad_compare/build --target
    field_bench -j8` and `field_bench --p5 --time` passed all 12 closed P5
    rows with `T=0`, `closed=1`, `bnd=0`, `nm=0`, no `INVALID`, expected
    `chi`/`irr`, `jacmin > 0.2`, and mean at least pairing (min `jacmin`
    0.396; genus-2 0.883/1.195 s field/MIQ, sphere-64x32 0.431/0.504 s,
    torus-64x32 1.603/0.623 s).
  - No new allocation paths were introduced; the earlier targeted valgrind
    run remains recorded above and was not rerun.
- Removed stale untracked `resume.md` keyed to old HEAD `337a514`; its status
  was superseded by this plan.
- Local close-out commit: `2852fe3beb0fdfa3137e487cd885e4a485d13c83`. No push
  was performed; this hash note is recorded in a follow-up local commit.
