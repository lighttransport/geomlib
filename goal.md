# Goal: improve quad remeshing on scans and CAD parts

## Remeshing speed after 82e8a62

Sampling the strict release build showed substantial time in
nearest-point queries and triangle quality evaluation. Skip extended
precision projections when the individual triangle box cannot beat
the current closest point. Stop on an exact hit. Calculate triangle
shape directly without the unused angle and radius statistics. Reuse
edge lengths for aspect, cache unchanged face scores during corner
fitting and stop testing a move once a face rules it out. For closed
grids reject a mismatched V minus F before sorting edges. Every closed
all-quad manifold must have E = 2F.

Compared the two strict release libraries linked with the same sweep
driver. Run `quad_sweep --off-stdin` sequentially with identical OFF
payloads, alternating which version runs first within each group. Use
child user CPU seconds for the entire process. The 65 small cases are
the GAP rows from `patches-turns.tsv` in index order. The larger groups
use the previous 15 cuts and the two completed cuts from index 12.

| Sample | Before | After | Reduction | Median before | Median after |
|---|---:|---:|---:|---:|---:|
| 65 difficult disks | 148.994 | 71.559 | 52.0% | 1.042 | 0.720 |
| 12 original CAD inputs | 10.889 | 8.527 | 21.7% | 0.188 | 0.142 |
| 15 cuts of 512–8192 faces | 19.639 | 16.303 | 17.0% | 0.695 | 0.382 |
| 16,384 faces | 7.067 | 3.828 | 45.8% | | |
| 65,536 faces | 40.183 | 17.348 | 56.8% | | |

All 94 paired rows matched after removing time. All 732 small cuts,
the 12 CAD inputs and 15 larger cuts matched prior hashes and quality
measurements, including sampled surface distances on the larger cuts.
The 408 hole cases and 960 untimed sweep rows matched byte for byte.
Strict, BE and no-BE passed 268 tests each. ASan passed 25 quadremesh
groups and WebAssembly passed 231 checks.

CAD row 6 was slower in the single run (16.6 to 28.5 ms). Over 20
additional alternating pairs its median changed from 24.25 to 24.55 ms.
The 262,144-face cut still exceeded the 120-second wall limit with
`--distance`, at 109,340 KiB peak RSS. No million-face speedup was
measured.

## Follow-up results from baseline f1e6b71 (2026-12-30)

### 1. Sampled surface fit

On the same 15 Fumane cuts, compare `patches-scaled.tsv` with
`patches-diagonals.tsv` using equal weight per patch. All 15 passed
again with the same six skew warnings. Mean sampled input-to-output
distance fell from 0.013759 to 0.011335 requested edge lengths (17.6%).
Reverse distance fell from 0.007803 to 0.005942 (23.9%). Both means
improved on every cut. The worst maxima remained 0.504 and 0.381.
Choosing splits on centroid error alone broke quality gates in the
first trial. Keeping the previous minimum scaled Jacobian fixed that.

### 2. Small cuts

Replaying the 732 inputs from `patches-turns.tsv` gave 612 passes, up
from 574. All 38 changes recovered previous misses. Gaps fell from 65
to 27, corner-loss cases from 41 to 21, coverage failures from 32 to 17,
size failures from 101 to 95, dents from 14 to 13 and Jacobian failures
from six to five. Skew warnings rose from 165 to 182. The external
report is `patches-tilt.tsv`.

A wider search alone recovered 11 of 65. The combined retry adjusts the
chart normal and bisects pairs of rim edges without deleting sharp turns.
It can take up to 208 extra trials on unresolved disks. The two generated
curved regressions had gaps 0.30 and 0.36. Both now have exact rims.

### 3. Mechanical parts

Comparing `sample-original.tsv` to `cad-grid.tsv`, all 11 valid results
remain valid and all five passes remain passes. Rows 0, 2 and 7 now pass
for 8/12 total. Their count ratios are 1.11, 0.92 and 1.12. Rows 3, 5
and 9 remain oversized with weak Jacobians. Row 11 remains invalid.
A first grid candidate had matching Euler characteristic and a pinched
vertex. Added explicit checks of every vertex link and connectivity.

Independently replayed the three changes with a temporary build checking
directed edges, vertex fans and signed volume per component. All retained
positive winding and the same handle counts. The new grid components
lost about 14%, 22% and 14% of volume respectively. The second component
of row 0 kept its old fit, already 43% below source volume. On row 2,
maximum sampled source distance rose from 0.267 to 2.134 edge lengths.
The quality gates measure mesh quality and topology. They cannot certify
dimensional accuracy or the location of individual features.

### 4. Scaling to a million triangles

Use the same pinned Fumane archive, supplied to `scan_sweep.py` at
indices 12, 0 and 488. Index 12 has 1,035,026 faces. Extract its cuts
with `scan(data, n)` and use the full face count to extract each intact
surface. Run each resulting OFF payload through
`quad_sweep --off-stdin --distance` under GNU time with a 120-second
timeout. Wall seconds and peak KiB include I/O and the measurement
pass. Some tests overlapped. Timeouts are censored observations.
The external report is `scale-million.tsv`.

| Input | Index | Triangles | Seconds | Peak KiB | Result |
|---|---:|---:|---:|---:|---|
| Cut | 12 | 16,384 | 29.66 | 11,676 | Size and scaled Jacobian |
| Cut | 12 | 65,536 | 108.53 | 30,820 | Dent and scaled Jacobian |
| Cut | 12 | 262,144 | 120.01 | 109,372 | Timeout |
| Whole | 0 | 16,264 | 3.77 | 37,720 | Pass |
| Whole | 488 | 59,276 | 18.86 | 130,112 | Pass |
| Whole | 12 | 1,035,026 | 120.26 | 2,120,912 | Timeout |

A first trial with the optimized library also timed out at both larger
sizes. The 16K and 65K cuts had identical hashes in that trial, with
7.44 and 44.68 seconds wall time. These are separate builds and loads.
Scaling beyond the original 15 cuts remains a runtime and quality issue.

### 5. Boundary edits in Lean and validation

The 22 modules checked by `formal/check.sh` passed with Lean 4.36.0,
including both generated table comparisons. See the quadremesh contract
for the local incidence and sharp-label assumptions in `BoundaryEdit`.
Strict, BE and no-BE each passed 268 tests, ASan passed 25 quadremesh
groups and wasm32 passed 231 smoke checks. The 408 hole cases and 960
untimed sweep rows matched the prior pinned results byte for byte.

## Goal prompt (five items completed 2026-12-30)

Verified through `6bfc6b9`. The 732 small cuts retained all 475 baseline
passes and gained 99, with 65 gaps remaining against a target below 80.
CAD passes rose from 3 to 5 with all 11 valid results retained. All 15
larger cuts passed after the follow-up. See the item results below for
the expanded corpus, retry timings, Lean assumptions and remaining issues.

Continue GeomLib from local baseline `6d3bd99`. Work through these five
items in order. Record a reproducible baseline, changes, negative trials
and remaining failures for each item. Commit each validated improvement
locally. Hold all pushes.

1. **Close more scan boundaries.** Classify the 164 GAP failures in
   `patches-grid.tsv` by where the fit fails. Target fewer than 80 on the
   same 732 patches, preserving the 475 existing passes. Handle irregular
   turns and curved patches. Test odd boundary lengths separately with a
   boundary split that makes the output rim even. Compare
   corner loss, skew, coverage, size, Jacobians and topology per patch.
2. **Improve CAD quality.** Preserve the 11 valid results and increase
   strict passes from 3 of 12. Investigate feature-aware sizing, sliver
   removal and constrained vertex moves. Check sharp-feature retention,
   source distance, winding and handles. Keep invalid inputs explicit.
3. **Expand validation.** Sample 512, 1024, 2048, 4096 and 8192 triangle
   patches, intact scans and additional public mechanical CAD parts.
   Record sources, licenses, sampling rules, bidirectional sampled surface
   distance, peak memory, wall time and failures including timeouts.
   Report artificial cuts and intact surfaces separately.
4. **Reduce retry cost.** Profile unresolved searches. Measure projection
   structure reuse and pruning against the same inputs, alternating old
   and new binaries on the 72-patch sample. Report total and median CPU
   time, quality changes and scaling on the larger cases.
5. **Extend Lean coverage.** Model grid path closure, filling a simple
   orthogonal polygon, Euler preservation and retry acceptance. State
   assumptions and identify the C checks they correspond to. Verify the
   changed modules and run `formal/check.sh`. Document any unproved link
   between the model and the implementation.

Keep the existing quality thresholds, pinned tests, C11 and wasm32
support. Use at most eight workers, no new dependencies, and keep
downloaded data and generated reports outside Git. Add small generated
regressions. Check the 408 hole cases, 960 sweep rows, strict, BE and
no-BE suites, ASan quadremesh groups and WebAssembly smoke checks after
runtime changes. See section 6 for project constraints.

## Previous goal: point-cloud reconstruction and test speed (done 2026-12-22)

Make every method of `geomlib_reconstruct_surface` return a correct surface on
clean input with default parameters, make normal estimation usable on 100,000
points, and cut the time of a full test run. Work through G1-G7 in order. Take
G8 only if at least 90 minutes remain. Reserve the last 40 minutes for G9.

Baseline (2026-12-22, `build-strict` library, evenly spaced points on a unit
sphere; a closed result has chi 2, 0 open edges and area 12.5):

| Case | Before | After |
|---|---|---|
| `geomlib_pointcloud_estimate_normals`, k=12 | 10k points 1.6 s, 30k 13.2 s (quadratic) | 10k 0.10 s, 30k 0.32 s, 100k 1.15 s; same bits |
| Marching cubes, 500 points, no normals | area 128.6, chi -640 (with normals: 12.53, chi 2) | chi 2, area within 2% of the run with normals |
| Ball pivoting, 500 points, with normals | 520 open edges, chi -145 | closed, chi 2, area 12.49 |
| Ball pivoting, 500 points, no normals | also 849 misoriented edges | the same |
| Alpha shape, 200 and 500 points | success with 0 triangles | closed, chi 2, area 12.37 and 12.49 |
| `geomlib_soup_to_mesh` | 10k points 0.3 s, 40k 4.5 s (quadratic) | 48k 0.04 s, 100k 0.11 s, 783k 1.3 s; same bytes |
| Slowest tests, release | `test_quadremesh` 173 s, `test_mcgp` 88 s, `test_remeshing` 45 s | longest group 45 s; whole suite about 95 s (was 175 s) |
| Slowest tests, ASan | `test_mcgp` 854 s, `test_remeshing` 411 s, `test_swept_volume` 399 s (`test_quadremesh` runs separately) | split into groups that run in parallel |

### Tasks

- **G1 (done) Split the slow tests** (30 min; first, because it shortens every later
  check). Let `test_quadremesh`, `test_mcgp` and `test_remeshing` run one named
  group of cases per process and register each group with ctest; no argument
  still runs everything. Split `test_swept_volume` too if it divides cleanly.
  Exit: the same checks run in total (count them before and after), and no
  registered release test takes over 60 s, unless one single case does.
  Result: 4 tests became 40 (`tests/test_groups.h`); all 3,176 checks still
  run. Longest: `test_remeshing.small_target`, one case, 45 s alone;
  `test_quadremesh` groups at most 31 s (was 173 s). A `.groups` test fails if
  a group is not registered.
- **G2 (done) Fast normal estimation** (30 min). Replace the all-pairs neighbor search
  in `geomlib_pointcloud_estimate_normals` with a spatial search (look at
  `geomlib_kdtree.h` first). Keep the neighbor choice, including the order of
  equal distances, so the normals stay bit-identical. Exit: identical output to
  the old code on random, grid, sphere, repeated-point, collinear and
  far-outlier clouds; 100k points under 2 s.
  Result: internal k-d tree; bit-identical on 540 clouds of 9 kinds; 10k points
  0.10 s, 30k 0.32 s, 100k 1.15 s. `geomlib_kdtree` was not usable: float
  distances, no order for ties, and an insertion sort makes its build quadratic. (The build is
  fixed since: 100k points 0.17 s.)
- **G3 (done) Marching cubes without normals** (20 min). It uses the unoriented
  `estimate_point_normal`; use the oriented estimator, then delete the old
  helper if nothing else needs it. Exit: sphere and torus clouds without
  normals give the right chi and an area within 5%; results with supplied
  normals unchanged.
  Result: the estimate is also turned outward (at each group's extreme point),
  which the implicit field needs. Sphere, torus, genus-2 and cube clouds match
  the results with normals within 2% of area; 17 clouds with normals are
  bit-identical to before. A flat open cloud still becomes a closed slab.
- **G4 (done) Ball pivoting** (60 min). Accepting every empty-ball triangle and then
  deleting faces on over-used edges tears holes. Pivot from a seed triangle
  over an advancing front (Bernardini et al. 1999), orient by the normals, and
  choose the automatic radius deterministically. Exit: sphere, torus and
  genus-2 clouds are closed with the right chi, with and without normals; the
  plane grid is one disk; all output is an oriented manifold.
  Result: met. The automatic mode uses five radii, because one ball either
  misses dense spots (genus-2: 66 unused points) or leaves gaps in sparse ones.
  50,000 points take 1.0 s with normals, 2.4 s without; 9,000 fuzz cases clean.
- **G5 (done) Alpha shape** (40 min). Find out why the default alpha gives an empty
  mesh. Fix the automatic alpha, and return an error instead of success when
  nothing is built. Exit: sphere clouds of 200, 500 and 5,000 points give a
  closed, outward surface with the default alpha; the coplanar case still
  returns `GEOMLIB_MESH_ERROR_DEGENERATE`.
  Result: met; genus-2, tori and cube close with the right topology too. A
  surface-only sample has tetrahedra as large as the shape, so no alpha near the
  spacing keeps any. The automatic mode now rolls a ball in from outside and keeps
  what it cannot reach, using the smallest ball that leaves no point bare. Built
  on `geomlib_delaunay3d`: 5,000 points 0.11 s; 12,000 fuzz cases clean. It skips
  points just below the surface (torus: 8%).
  At close-out the same check on the other methods found that they too reported
  success with 0 triangles on scattered, collinear or coincident points; all
  four now return `GEOMLIB_MESH_ERROR_DEGENERATE`.
- **G6 (done) Deterministic spacing** (15 min). `geomlib_pointcloud_get_stats` samples
  with `rand()`, so results depend on global state. Use a fixed, evenly spread
  sample. Exit: no `rand()` left in `src/`; repeated calls agree.
  Result: met.
- **G7 (done) Faster `geomlib_soup_to_mesh`** (25 min). Weld by a sorted or grid search
  with the same result as now, including which point represents a group. Exit:
  identical output to the old code on random soups with near-duplicates; 100k
  points under 0.5 s.
  Result: met with a hash grid. 10,000 random soups give the same bytes as the
  old code; 100k points 0.11 s (was 8.9 s), 783k points 1.3 s. Out-of-range
  indices now return an error instead of reading past the array.
- **G8 (stretch, done) Sharp features in ACVD** (75 min). `geomlib_remesh_acvd` rounds
  creases: a cube loses 4% of its area at 600 vertices. Keep crease vertices in
  crease clusters and corners fixed, as an opt-in parameter. Exit: cube area
  within 0.5% at 600 vertices, topology still always kept, default output
  unchanged. If it does not work within its time, record why and drop it.
  Result: met with `feature_angle`. A cube keeps its area to 1e-4 at 10 to 2,000
  vertices (default: 4% loss at 600); 720 warped boxes, cylinders, spheres and
  planes keep their topology; the default output has the same bytes as before.
- **G9 (done) Close-out** (40 min). Update the contracts, the README and this file, run
  the full verification, then run the `AGENTS.md` push audit and ask before
  pushing.
  Result: release suites 263/263 on strict, `build-be` and `build-nobe`; the whole
  ASan suite passes; WebAssembly smoke passes; no warnings; `field_bench` output
  unchanged apart from times. New contract:
  `docs/contracts/surface_reconstruction.md`. Pushing needs the user's approval.

### Working rules

- One local commit per task, each with its tests, after the release suites pass.
- Before fixing, reproduce the baseline number; after, record the new one here.
- Tests check topology, orientation, unused points and area, not only that
  triangles exist. That weaker check is what hid these bugs.
- Fuzz every rewritten function with random and broken input (repeated,
  collinear, non-finite, huge and tiny scales), in release and under ASan.
- If a task passes 1.5 times its estimate, commit what is correct, write down
  what is missing, and go on to the next.
- Per task: strict, `build-be`, `build-nobe` and `web/build` without warnings,
  the three release suites, the WebAssembly smoke test, and the affected tests
  under ASan. At close-out: the whole ASan suite, and `field_bench --p5 --time`
  output unchanged apart from times.

Not in this goal: the P5 continuation (R2, R3). Genus-2 warps of 0.035 and above no
longer need it (section 7).

## 1. Status summary

**Superseded for closed surfaces on 2026-12-23, see section 7.** Sections 1-5
describe the earlier P5 path; its seam search, retries and fold repair are gone, and
so is the `FQ_CONT_PEN` continuation (removed on 2026-12-24).
`geomlib_remesh_to_quads` (pairing) stays the default quad method: it is closed
and chi-correct everywhere and much faster than the field method.

| Phase | Item | Final state |
|---|---|---|
| P0 | Harness (`tools/quad_compare/field_bench`) | done: pair / field / MIQ / P5 rows, cones, index sum, rough edges, loops, closedness, `--p5 --time` |
| P1 | Cone-correct field | done: exact quarter index (`geomlib_orientation_field_index`); MIQ sphere 8 cones, torus 0; placement-scoring variants are negatives |
| P1b | 64x32 extraction | done: sphere-64x32 one disk patch (legacy field path) |
| P2 | Seam data from field | done: `geomlib_cut_graph_through_cones`, seam jumps from field matching; holonomy tests pass |
| P3 | Hard-transition UV | met (gated): DSU substitution, integer t via cycle-defect solve, residual 0 |
| P4 | Injectivity | met (gated): reduced-variable log-barrier L-BFGS + candidate transition search; 0 flips on all rows |
| P5 | Seam-aware extraction | met (opt-in): conformal metric + cut-disk development, exact unit-cell pullback, shape polish; all 12 closed rows closed/chi/irr=cones/jacmin>0.2/mean>=pairing; open plane/cylinder/disk/annulus valid all-quad |
| P6 | Decision | keep opt-in (runtime) |

## 2. Completed: P5 robustness hardening (2026-12-19 .. 12-21)

All seven coverage items of the previous goal are done, in `tests/test_quadremesh.cpp`:

1. Closed curved/rough: rough 64x32 sphere, transformed sphere-64x32 — gates pass.
2. Genus > 0: 40^3 SDF genus-2 (7,912 tris), anisotropic perturbed genus-2,
   0.02 and 0.03 sinusoidal warps, 38^3/0.12 SDF — chi -2, irr 8, field+MIQ.
3. Open/boundary: two-loop annulus, cone disk, boundary-adjacent cones,
   boundary anchors per component.
4. Degenerate/topology: sliver, tiny, disconnected, mixed boundary,
   non-manifold safety matrix — rejected or valid fallback, never invalid output.
5. Transform invariance: rotated/scaled/translated sphere-64x32, genus-2, disk.
6. Determinism: bit-identical repeated runs; targeted valgrind clean.
7. Opt-in API: `field_p5`/`use_miq` combos; default path unchanged.

Defects fixed: `max_memory_bytes` honored and output validated before success
(invalid P5 output retries with `field_p5=0`); per-component boundary anchors;
single-fan boundary cones attach via boundary seam edge; gradient-step fallback
in the conformal metric solver; P4 translations projected onto the integer
cycle nullspace; min-focused P5 shape repair; cone array treated as per-vertex
index in P4 init; excess-winding rejection before snapping genus-2 retries;
bounded genus-2 retry over regularized metrics `(2,0) (3,0) (2,1)`.

Covered robustness range: genus-2 sinusoidal warp up to 0.03. From 0.035 the
public call returns the validated open fallback mesh (`nm=0`, `bnd>0`).

## 3. Key measurements (latest, 2026-12-21)

- `field_bench --p5 --time`: 12 closed P5 rows pass (`T=0`, closed, `bnd=0`,
  `nm=0`, expected chi/irr, min jacmin 0.396). Field/MIQ times: sphere-64x32
  0.431/0.504 s, torus-64x32 1.603/0.623 s, genus-2 0.883/1.195 s.
- Genus-2 warps: 0.02 field 0.588/0.830, MIQ 0.653/0.826; SDF 38^3 field
  0.624/0.826, MIQ 0.679/0.830; 0.03 both 0.574/0.792 (Q=5468).
- Retry policy: the 8-entry table recovers 0.035 and 0.04 but costs 127/164 s
  combined field+MIQ, above the 30 s bound; the 3-entry table is kept.
- `FQ_CONT_PEN` fixed-cone continuation (opt-in prototype, uncommitted at merge
  time): two-phase barrier + angular-defect penalty, then half-integer cone
  lattice targets; up to 4 transition candidates previewed with a predicted
  min-Jacobian >= 0.2 gate. 0.035 warp: field Q=6660 0.244/0.861 (54 s), MIQ
  Q=4578 0.258/0.770 (42 s); closed, chi -2, irr 8.
- `test_quadremesh` ~160-200 s; full ctest 226/226.

## 4. Measured negatives (do not retry without new idea)

- Exact seam-variable elimination: folded (75/224 flips).
- SLAM/SLIM local-global: 87-104 flips, oversized UV.
- Trivial connection on MIQ cones: singular count explodes (8 -> 113).
- Canonicalisation on cone cut: quads 78 -> 35.
- Valence/index-scored cone placement: energy worse.
- Freeing cone rotation reps in P4: non-integer cone angles, seam residual 8-11.
- Boundary-locked / tangential-only open shape polish: min Jacobian < 0.2.
- Orientation-field CG tol 1e-3: changes annulus MIQ output.
- Expanded 8-entry retry table: too slow (see above).
- `FQ_CONT_ROUND` (rounded continuous translations): still 5 bow-tie cells.
- Dropping duplicate-corner pullback cells: closed but 10-14 irregulars, jacmin ~0.05.
- Seam-pair ordering, cut roots, random spanning trees, lattice rotation/scale:
  winding defect persists on 0.03+ fixed-cone maps.
- Exact blossom matching for the default pairing path (2026-12-22): see R8.

## 5. Completed and deferred tasks (R1-R12)

- **R1 (done) Land `FQ_CONT_PEN` safely**: clean the diff (dead code, unused fields,
  frees on all paths), keep it strictly behind the env switch, confirm default
  and default-P5 output bit-identical (`field_bench --p5 --time`). Commit locally.
- **R2 (deferred) Speed the continuation** (decision: keep opt-in; measured 2026-12-21, bound not met): field
  ~50 s / MIQ ~38 s on the 0.035 warp. Each transition candidate costs
  18-20 s of L-BFGS (14 penalty + 10 cone-lattice stages, ~450 its each;
  `atan2` in the angular-defect term ~36% of the profile); the candidate
  preview is only ~1.5 s. Negatives: per-stage cap 100/200 its makes both
  modes fall back (field 157-193 s); phase-1 tolerance 1e-3 saves 3-7 s but
  1e-1 breaks MIQ; deriving the third corner angle from the angle sum (2
  `atan2` instead of 3) flips MIQ to fallback - the MIQ recovery is sensitive
  to rounding. Reaching 30 s needs an algorithmic change (second-order /
  preconditioned solve per stage, or rejecting bad candidates before the
  continuation), not tuning. Debug prints are now gated on `FQ_DEBUG`.
  Candidate pre-rejection (2026-12-21, negative): on the 0.035 field run
  neither the search rank nor the misfit between candidate integer seam
  translations and the developed-metric translations predicts the final
  min Jacobian (lowest-misfit cand 11 -> 0.154, cands 15/8 fall back,
  cand 4/7 -> 0.210/0.253; first four 0.014/0.247/0.047/0.173). Misfits
  are up to ~16 quad units, which is why each continuation is long; the
  bad cells near a cone only appear at the end. A useful predictor would
  need cone-local information (e.g. cone-neighbourhood distortion after a
  short partial continuation).
  The continuation path does not print the `fq: P4 post flips=0` marker
  `run_p5_fixture` checks; emit it before adding a test.
- **R3 (deferred)** (blocked on R2) If R2 meets the bound: add a 0.035 warp field+MIQ test (closed,
  chi=-2, irr=8, jacmin>0.2, mean>=pairing) and consider enabling the
  continuation as the final P5 retry; otherwise keep opt-in and document.
- **R4 (done)** `FQ_CONT_PEN` on stronger warps (field/MIQ): 0.04 field
  Q=6424 0.256/0.748 (closed, but mean below pairing 0.770; 4th candidate,
  ~91 s), MIQ Q=4592 0.260/0.771 (~53 s); 0.045 field Q=6760 0.289/0.849
  (first candidate, ~26 s), MIQ falls back to the open patch (bnd=472,
  ~196 s). Table in `docs/contracts/quadremesh.md`.
- **R5 (done)** Update `docs/contracts/quadremesh.md` (FQ_CONT_PEN, range, limits).
- **R6 (done)** Memory check of the continuation (2026-12-21): valgrind
  (`--leak-check=full`) on a rough 16x8 sphere with `FQ_CONT_PEN=1` (field,
  continuation reject path): 0 errors, 0 bytes in use at exit. ASan+UBSan
  on the 0.035 warp, field (cand 0 rejected, cand 1 accepted) and MIQ:
  no memory errors or UB; the only leak was in the test fixture
  `make_genus2_fixture` (initialized output passed to
  `geomlib_sdf_extract_surface`, which owns a new mesh), now fixed.
- **R7 (done)** General P5 speedup (2026-12-22): internal sparse Cholesky
  (`src/geomlib_sparse_chol.c`, nested dissection, factor once) replaces CG
  for the orientation field, the MIQ lift and the conformal metric when
  `field_p5=1`; CG is the fallback and still serves every public entry point.
  Triplet assembly uses a stable radix sort. Over 14 sphere/torus/genus-2
  runs: 8.89 -> 7.31 s (1.22x), spheres 1.5-1.7x, genus-2 1.1-1.24x,
  torus-64x32 1.10/1.25x. Quad counts and topology are unchanged, Jacobians
  equal or slightly better, non-P5 `field_bench` rows identical.
  With `FQ_CONT_PEN` set P5 keeps CG: with the direct solves the 0.035 warp
  falls back in both modes. Its recoveries are tuned to those iterates.
  Negatives: closest-point hints and fused L-BFGS sweeps gave no measurable gain,
  paired SpMV rows about 5%; all dropped. (A direct LSCM solve first looked like a
  negative as well: it gave torus-64x32 MIQ 100 quads. Since `8c9b1e7` LSCM is
  solved directly everywhere, and torus grids no longer depend on it.)
- **R8 (done)** Exact matching for the default pairing path (2026-12-22),
  measured with a scratch exact solver (max cardinality, then min cost;
  60,000 small graphs match brute force, dual certificate on every mesh).
  Not adopted:
  - 9 `field_bench` meshes: same number of unpaired triangles; cost equal on
    8, 1.3% lower on genus-2, where 664 of the 1,112 unpaired triangles have
    no acceptable partner at all.
  - 5 smoothed isotropic meshes (1.1k-9.7k triangles): 1-7 more quads, cost
    1-3% lower, mean Jacobian -0.002..+0.007, matching 7-12x slower; 3.8 s vs
    0.11 s at 99k triangles.
  - Paying for fewer pairs (unpaired-triangle penalty 1.0) raises the mean
    Jacobian by 0.03-0.05 but about doubles the unpaired triangles; all-quad
    output gains at most 0.01.
- **R9 (done)** Default `max_matching_triangles` raised from 20,000 to 200,000
  (2026-12-22). Above the cap only greedy + 2-opt runs. Irregular 99k mesh,
  greedy vs augmented: unpaired 16.2% vs 1.6%, all-quad irregular vertices
  37,151 vs 22,995, matching 0.01 vs 0.11 s. Mixed-output mean Jacobian drops
  0.695 -> 0.555 (harder pairs are accepted), all-quad 0.745 -> 0.740.
  Searches now use a visit stamp instead of clearing an array per root, with
  identical output: worst case at 200k triangles 3.0 -> 0.45 s.
- **R10 (done)** `target_edge_length` was nearly a no-op in the pairing path:
  the public split / collapse / flip primitives do one operation per pass (by
  contract) and were called with 4 passes (unit cube, target 0.05: 12 -> 20
  triangles). Replaced by an internal full-sweep remesher
  (`src/geomlib_premesh.c`) that keeps creases and boundaries. On 14 cases
  (12-39k input triangles, up to 49k output) the mean edge is 0.86-1.01 of the
  target, chi and closedness are unchanged, every quad output is valid, and
  the slowest pre-remesh takes 0.9 s. Cube at 0.05: 6,144 triangles, exact
  volume.
- **R11 (done)** `geomlib_remesh_acvd` produced broken meshes (closed sphere at
  500 vertices: 2,622 open edges, chi -1583) because it discarded the input
  connectivity and rebuilt faces with the greedy point-cloud reconstruction.
  Replaced by clustering on the dense input mesh plus link-condition
  contraction. 14 cases (sphere, torus, genus-2, box soup, open meshes): chi
  always kept, no open or misoriented edges on closed input, exact vertex count
  unless the topology needs more; 80-100% of triangles pair into quads for
  targets of 100 vertices and up. 4,000 vertices take about 3 s.
- **R12 (done)** `GEOMLIB_SURFACE_GREEDY_PROJECTION` (`geomlib_surface.h`)
  fanned every point over all neighbors within 3 spacings, mixing near and far
  rings into overlapping triangles (500 even sphere points: 879 open edges, 124
  unused points). Replaced by localized Delaunay triangulation (Gopi et al.
  2000) with manifold-checked merging and hole closing. Sphere, torus, genus-2
  and cube clouds come out closed with the right chi, with given or estimated
  normals; 100,000 points take about 1.2 s with normals. Limit: points on a
  sharp edge that carry the exact normal of one side leave that edge open.

Verification: strict C11 build warning-free (`build-strict`), `test_quadremesh`,
full ctest, `field_bench --p5 --time` gates, `FQ_CONT_PEN=1` probe reproduces
the numbers above.

## 6. Constraints

- Clean-room: papers only; never read CGAL, libigl or Geogram source.
- C11 core, wasm32 safe, no new dependencies; experiments behind `getenv`
  switches until they win; never weaken validation gates.
- At most 8 threads; bench/temp files in the session scratch
  directory, never in the repository.
- Builds green (`build-be`, `build-nobe`, `build-asan`, `web/build`, strict)
  before commit; local commits only; no push without explicit approval.

### Theory note (cones need the MIP, not a matching repair)

For a 4-RoSy field, `index_v = round(K_v + 2 D_v / pi)`. Since `sum K_v = 0`
and `K_v` is integer while the target is fractional, cone placement cannot be
enforced by repairing the matching; it needs the mixed-integer formulation
(real angles, integer periods on cut edges, cone indices as hard constraints).

### Sources

Bommes et al. MIQ (2009); Crane et al. Trivial Connections (2010); Ray et al.
N-Symmetry Fields (2008); Knöppel et al. Globally Optimal Direction Fields
(2013); Myles & Zorin (2013); Campen et al. Seamless Parametrization with
Arbitrary Cones (2019); Rabinovich et al. SLIM (2017); Ebke et al. QEx (2013);
Erickson & Whittlesey (2005).

## 7. Closed quad meshes and slow functions (done 2026-12-23)

Closes the open list left by the work above. Details are in the contracts.

| Item | Before | After |
|---|---|---|
| Closed input to `geomlib_quadrangulate_field`, 168 `quad_sweep` runs without the random tori | 64 open or failed | all closed, right genus |
| Random tori with corners over 15 degrees off, of 600 | 32 (153 of 450 and 110 of 300 before `8c9b1e7`) | 7 |
| Quads on sphere-64x32, 1,414 wanted | 2,386 | 1,441 |
| 2D Delaunay, 8,000 points | 3.8 s | 0.03 s; 100,000 in 0.3 s |
| 2D Voronoi, 8,000 sites | 12 s | 0.02 s |
| Blue noise, sphere with 33,000 triangles | 123 s | 0.3 s, and the surface is covered |
| Atlas segmentation, 33,000 triangles | 5.4 s | 0.01 s |
| Anisotropic remeshing, edges of the wanted length, coarse sphere | 57% | 99.9% |
| Decimating a flat sheet of 131,000 triangles to 10% | 99 s | 1.1 s |
| Decimating a slightly tilted sheet: area against the input | 1.09 (3.18 at 50%) | 1.0000 |
| Orientation field on 5,600 random soups | 233 errors | none, at any size |

What explained the quad results:

- Triangle frames ignored z, so size and direction were wrong on tilted surfaces.
- The pullback makes four quads per UV cell, but the scale was set for one.
- Seam translations came from a random search that preferred large maps. All integer
  maps form a small lattice with quadratic energy and area, so the good ones can be
  listed instead.
- Cones have to satisfy a turning condition around every handle. Without it the best
  map on genus 2 folds, whatever the translations are. Moving the cones fixed that
  and made fold repair needless: in 91 traced runs it had never led to a result.

Negatives:

- Unfolding more than one map per field costs 9-18 s on tetrahedra and never won.
- Smoothing before the square fit rounds the corners of a cube, so the plain grid
  has to compete with it.

Open:

- Input with fewer than 6 quads wanted gets more than asked for. A tetrahedron falls
  back to pairing.
- Decimation with kept borders and a target below what they allow now runs down to
  that limit, so such results are coarser; `max_error` stops it earlier.
- A constraint between two lined-up rows of points takes quadratic time in the 2D
  triangulation (34 s for 100,000 points). `geomlib_refine2d` also refines outside
  a concave outline.
- `DISTORTION` atlas charts ignore connectivity and can fail to unfold.

## Quads that follow the boundary (2026-12-24)

Closes the first open item above. Parts with a boundary use the integer maps of the
closed method, with the boundary on grid lines. Details are in the contract.

| | Before | Now |
|---|---|---|
| Open sweep shapes that pass every measure, of 46 | 0 | 38 |
| Surface covered: tube / torus with a hole | 4-35% / 1-72% | 99.6% / 97.8% |
| Open sweep shapes with wrong topology | 11 | none |
| Code for open parts | 1,600 lines | replaced |

What mattered:

- Cones have to keep about a quad away from the boundary. Nearer ones get distance 0
  in the grid, and no unfolding can repair that.
- A cone needs its own energy near the boundary (diagonal of the inverse Laplacian),
  or it runs into it.
- Symmetric flat input needs a nudge of 1e-4 quads before the pullback.

Negatives:

- Refining the mesh does not remove folds from badly placed cones.
- Pairs of lattice steps never found a better map than single steps, at 7 times the cost.

Open:

- See the next section for jagged outlines.

## Jagged outlines (2026-12-24)

| | Before | Now |
|---|---|---|
| Open sweep shapes that pass every measure, of 46 | 38 | 42 |
| Torus with a jagged hole: gap / lost corners / irregular vertices | 0.78 / 2 / 4 | 0.12 / 0 / 0 |
| Its time | 2-10 s | 0.1 s |
| 12 such holes: gap up to 0.15 and Jacobian above 0.2 | 2 | 9 |
| Genus-2 shape with a hole: gap / lost corners / time | 1.07 / 16 / 5 s | 0.37 / 1 / 0.7 s |
| 408 random valid inputs with a Jacobian of 0.2 or less | 140 | 67 |

What mattered:

- Corners rounded one by one add false quarter turns, and with them irregular vertices
  next to the hole. Rounding them together was the main step.
- The scaled Jacobian depends on which vertex of a quad comes first, and does not see
  dents. The same quad got 0.04 and 0.40. `quad_sweep` now prints the corner measure.
- A cone with five quads on a vertex with four triangles makes folds.
- Unfolding can wrap a point twice without any fold.

Negatives:

- A higher weight on the side lengths (from 0.1) pulls the number of quads away from the
  target; in every attempt it made 15 of 575 random cases worse and 8 better.
- More distance between cones and the boundary (1.5 or 2 quads) did not help.

Open:

- The genus-2 shape: the quads cut two bends, and one corner of 235 degrees is taken as
  a bend.
- About 7% of the random valid inputs still have a dented quad.

## Time on hopeless inputs (2026-12-24)

Output is identical on 184 open and 772 closed sweep rows and 4,380 random inputs. The
work is counted in instructions, on 720 random inputs with a boundary.

| | Before | Now |
|---|---|---|
| All inputs | 806 G | 350 G |
| Valid inputs that end without good quads (67) | 353 G | 145 G (41%) |
| Slowest input | 22.7 G | 9.8 G |
| Fuzz seed 1046 | 4.6 s | 0.25 s |

What mattered:

- When to stop unfolding. In maps that open, the worst triangle grows in even steps
  through zero. In the others it only comes closer to flat. Stopping after 2 rounds
  without fewer folds lost 14 of 676 maps that open, after 3 rounds 7; the rule on the
  worst triangle lost none of 316 checked and leaves a quarter of the wasted rounds.
- A map search step that updates its sums, for outlines with many corners.
- A sample of 142 maps was too small to choose the rule: it showed no loss at 2 rounds.

## Tetrahedron (2026-12-24)

It takes 0.04 s instead of 1 s (3-5 s before the limits on unfolding), 0.15 G instead of
3.7 G instructions, with the same 12 quads from pairing. The same holds for target sizes
down to a quarter of its edge; finer ones were fast already.

- Each corner turns by 180 degrees and needs two cones. They sit on neighbouring vertices,
  and at so few quads every map puts both on one grid point. The two triangles on the
  edge between them can never open, so the map is no longer unfolded.
- Open: with more quads per edge both cones would have room, and the quads could be better
  than those from pairing.

## Open surfaces and the 408-hole corpus (2026-12-27)

The lattice side-walk bug (a cone-to-cone side stopped on its first arc) had
made every lattice search fail on strongly jagged holes and fall back to pairing.
Fixed in `cc277d9`: over our 80 seeded random jagged holes, 12 quads were under a
Jacobian of 0.2 (worst 0.024), now none (worst 0.214, mean deviation at most 8.5
degrees). The same generator over 408 seeds leaves 6 (worst 0.049, all pairing
fallbacks), 25 with a quad whose corner measure is at most 0.2, 187 above the
gap limit, 105 below the cover limit and 2 over the count-ratio limit.

- The pinned-unfold attempt ran on an eight-fold map of `four-round-holes` that
  never opened (9 rounds, 600 iterations each), taking 6.9 s where its earlier
  map took 0.36 s. Capping pinned unfold at four folds (`FQ_PIN_MAX_FOLDS` 4;
  `torus-hole`'s map has four folds and opens in 32 iterations) restores 0.36 s
  and leaves all 46 open sweep rows bit-identical.
- Negative: also requiring a dent-free result to end the plan search (as
  `part_try_maps` does per map) reduced dented inputs from 25 to 11 of 408 (5 to
  1 of 80), but moved random-jagged seed 49 from gap 0.14, which passes, to 0.16,
  above its 0.15 test gate. Reverted; the per-map dent gate stays.

Steps 1-4 and 6 of the 2026-12-26 plan were already landed before this session
(needle closest point `57781a9`, CGLS scale invariance `867bb45`, CDT lined-up
rows `89645b2`, refine2d inside polygon `c3a6765`, DISTORTION charts `016d45d`)
and pass their tests; the 100k lined-up CDT still builds in 1.40 s.

## Open-surface dent gate (2026-12-27)

A clear folded corner (`min_corner_jacobian < -0.02`) no longer ends the open plan
search; mild rim creases are still accepted. Over the 408 seeded jagged holes the
dented inputs drop from 25 to 22 and cover failures from 105 to 104, with no new flags
and no open-sweep change; seed 41 goes from corner -0.248, jacobian 0.324 to corner
0.550, jacobian 0.479. Requiring `min_corner_jacobian > 0.2` at that stop (as
`part_try_maps` does per map) had reduced dents to 11 but moved seed 49 from gap 0.14
to 0.16 above its test gate, so the threshold stays at -0.02.

## Open-surface fallback polish (2026-12-27)

Results with a quad under a scaled Jacobian of 0.2 get extra Laplacian steps (2, 5,
10, 15) with boundary vertices locked, keeping the best candidate when its Jacobian
is higher. Over the 408 seeded jagged holes, low-Jacobian inputs drop from 6 to 3
(worst 0.049; their maximum mean deviation drops from 18.3 to 13.1 degrees), dented
inputs drop from 22 to 21, and gap/cover/ratio counts are unchanged; open and closed
sweeps have no changed rows. Seeds 94, 188 and 221 rise from 0.119, 0.142 and 0.115 to
0.225, 0.273 and 0.268; seeds 168, 266 and 383 stay under 0.2 (0.142, 0.188, 0.049).
- Negative: also trying relaxation with the boundary free lifts seed 266 to 0.220
  (2 low-Jacobian inputs, 20 dented) but moves the boundary enough to add gap flags
  187 -> 189 and cover flags 104 -> 106 (seed 168 gap 0.00 -> 0.74 and cover
  0.986 -> 0.974; seed 383 cover 0.983 -> 0.977). Reverted; boundary stays locked.

Interior corner moves (`part_open_corners` with boundary fixed) then lift seeds
168 and 266 above the gate (0.142 -> 0.387, 0.188 -> 0.364): the 408 corpus had 1
low-Jacobian input left (seed 383, 0.049, collapsed rim corner) and 20 dented, with
gap/cover/ratio unchanged; max mean deviation 13.1 degrees.

- Negative: guarding boundary corner moves against piling onto another vertex (min
  spacing 0.125/0.2/0.25 quad) raises seed 383 from jac 0.049 to 0.154/0.238/0.238;
  0.2-0.25 also raise seed 49 gap 0.14 -> 0.16 (above its 0.15 test gate) and add
  gap/cover flags on the 408 corpus (187/104 -> 190/108); 0.125 keeps seed 383 under
  0.2 (gap 186, cover 105, 1 low-jac, 18 dented). A guarded rerun compared after the
  boundary-locked Laplacian still picks guarded maps for seeds 139 and 367 whose
  unguarded results improve more (seed 139: 0.304 and gap 0.13 vs 0.269 and gap 1.29;
  seed 367: cover 0.975 vs gap 0.76). Reverted.

## Collapsed rim boundary edge (2026-12-28)

A boundary edge under 0.05 quad is treated as collapsed onto a rim corner: the free
endpoint is moved along its rim edge to 0.2 quad, then interior corner moves run with
the rim fixed; the move is kept only when the minimum scaled Jacobian clears 0.2 and
the corner measure does not fall. Seed 383 goes from Jacobian 0.049, corner -0.050 to
 0.208, 0.022. Over 408 seeds: 0 low-Jacobian inputs (worst 0.208), 20 dented (worst
 corner -0.327), gap/cover/ratio still 187/104/2, max mean deviation 13.1 degrees;
 open/closed sweeps still have 0 changed rows and seed 49 is unchanged.

## Open cover retry (2026-12-28)

An open result covering less than 0.98 of the input area, with room under the 1.33
count ratio, retries once with a quad 5% smaller. The retry is kept when it covers
more, stays above a scaled Jacobian of 0.2 and stays under the ratio limit. Over 408
seeded jagged holes, flagged inputs drop from 236 to 204: cover failures 104 -> 31,
gap failures 187 -> 182 (worst gap 2.22 -> 1.47), dented inputs 20 -> 24, with 0
low-Jacobian and 2 ratio flags. Seed 6 goes from cover 0.978 to 0.980 (gap 0.12,
Jacobian 0.399) and is a test case. Open and closed sweep rows are unchanged (0 diffs).

- Negative: a global 10% larger `want` drops the first 80 holes' flagged inputs
  44 -> 39 and cover failures 20 -> 8, but pushes seed 49's gap from 0.14 to 0.16
  (above its 0.15 test gate) and `genus2-hole` gap from 0.11 to 0.19; reverted.
- Negative: raising `FQ_LATTICE_UNEVEN` from 0.05 to 0.2 makes the first 80 holes
  worse (gap 34 -> 39, cover 20 -> 21); reverted.
- Negative: snapping every rim vertex instead of only bends moves the first 80 holes
  to gap 36 / cover 18 (was 34 / 20); reverted.
- Negative: a corner-preservation gate on open map acceptance did not change seed 64
  (the lost-corner case), because the boundary-classification corners all matched;
  reverted.
 - Negative: collapsing one interior edge of the Moebius input before pairing gives
 ratio 1.326 with all quads, but boundary-locked relaxation reaches only Jacobian
  0.220 and deviation 11.9 degrees, below the quality test (>0.5, <5); reverted.

## Cover retry strengthened (2026-12-28)

The first cover retry used a quad 5% smaller (0.95). With the exact rim distance
used by `quad_sweep` (both endpoints and the midpoint of every boundary edge), it
left 31 cover flags of 408. Retrying with a quad 10% smaller (0.90) instead gives,
on the 408-seed corpus: 2 cover flags (was 31), 170 gap flags (was 184), 19 dented
inputs (was 24), 0 low-Jacobian and 2 ratio flags; worst cover 0.977 -> 0.979,
worst gap 1.97 unchanged, max mean deviation 13.1 unchanged. On the first 80 seeds:
cover 6 -> 0, gap 36 -> 32, dented 4 -> 3, max mean deviation 8.9 -> 8.5 degrees.
Open and closed sweep rows are unchanged. Seed 17 (previously gap 0.48, cover 0.980)
is added as a regression case; with the smaller retry it has gap 0.10, cover 0.984.
- Factor 0.92 gives cover 0 on 80 seeds (gap 33, dent 4); factor 0.88 gives the same
  80-seed counts as 0.90 but pushes some retries to ratio 1.33, so 0.90 is kept.
- Gap retry (10% smaller quad when a boundary edge > 1.5 quads): gap 170 -> 134 and
  dented 19 -> 17, but regressed 3 clean seeds to GAP and broke genus2-hole
  (cover 0.988 -> 0.989, gap 0.11 -> 0.16). Reverted; a retry that ignores gap
  cannot be kept without per-result gap measurement.
- Fan-triangulation of long boundary edges (split quad into 3 triangles via
  midpoint): produced degenerate quads (jac 0.000, cover 0.974, gap 1.33).
  Reverted. Non-conforming triangulation is not viable.
- Conforming red-green refinement of long boundary edges (new function
  `geomlib_quadmesh_refine_long_boundary`): runs but does not reduce gap
  (seed 2 gap 0.32/1.33, cover 0.979; with rim projection of midpoints
  still gap 362, cover 167, dent 25). The red-green split creates triangles
  that don't resolve the chord and harm coverage. Both functions were removed.

## Gap residual attempts (2026-12-28, negatives)

Two lattice-side nudges were tried on the 408-seed corpus and reverted because
they did not improve the gap count without regressions:

- Raising the cone-to-cone side floor to `ceil(lengeo)` for bent sides with
  geometric length > 2.0 (hard floor in `lattice_lengths`): gap 170 -> 164 but
  dented 19 -> 20, cover 2 -> 5, and 17 previously clean seeds became GAP.
- Soft version: apply the same floor only as an effective minimum in the
  second (bent) search's `small` term, plus a matching bent penalty:
  gap 170 -> 176, cover 2 -> 1, dent unchanged.

Both changed map selection enough to regress clean seeds. The gap residual
likely needs a different mechanism (local boundary-edge refinement with quad
conformity, or per-seed instrumentation) rather than a global lattice nudge.

## Measured gap retry (2026-12-28)

The floor on side lengths works when only results with a measured gap get it.
`geomlib_fq_open_part` now measures the distance of the boundaries like the sweep does.
Above 0.15 quads it searches again with at least `ceil(length)` steps on every side
longer than 1.5 quads, then once more with a quad 10% smaller. A retry replaces the
result only when its gap is smaller, the topology is the same, and no other measure
(both Jacobians, cover, count ratio) falls below its gate or gets worse below it.

| 408 random jagged holes | Before | After |
|---|---|---|
| Gap over 0.15 | 170 | 29 |
| Dented | 19 | 14 |
| Cover / ratio / low Jacobian | 2 / 2 / 0 | 2 / 2 / 0 |
| Inputs with any flag | 177 | 39 |
| Wall time on 8 threads | 25 s | 48 s |

No input gained a flag and no gap grew. Seeds 4, 354 and 372 (gaps 0.75, 1.47 and 1.25)
are test cases.
- Rounding the floor to nearest instead of up leaves 33 gaps (40 s); not used.
- Loops were recognized by a smallest length of exactly 3, which a side of 2 to 3 quads
  also gets with the floor. They now have their own marker (`lenloop`), which alone
  changes no output.

## Bends in order and more sizes (2026-12-28)

The 29 gaps left by the measured retry had three causes:
- 11 had a retry that closed the gap but just missed another gate: cover of 0.975 to
  0.9797, or too many quads (ratio 1.34 to 1.89).
- About 10 had a 40 to 60 degree bend next to a corner without a vertex, with the same gap
  at every size. The side had enough vertices, but each bend took the nearest one within
  half a quad, and none was left for the last bend.
- The rest had no map that is both close and good.

The retry now also tries 0.95 and 1.05 times the size, and `rim_shift` gives the vertices
of a side to its bends in order with the least movement.

| 408 random jagged holes | First retry | Now |
|---|---|---|
| Gap over 0.15 | 29 | 11 |
| Dented | 14 | 13 |
| Cover / ratio / low Jacobian | 2 / 2 / 0 | 2 / 2 / 0 |
| Inputs with any flag | 39 | 21 |
| Wall time on 8 threads | 48 s | 58 s |

No input gained a flag and no gap grew. Seeds 236 and 157 are test cases.
- The new sizes alone leave 21 gaps.
- Trying the four sizes without `rim_shift` first and then with it leaves the same 11
  inputs and doubles the searches; only the second half is kept.
- Size 1.10 only helped seed 383, with a Jacobian of 0.201; `rim_shift` fixes it better.
- Left: 57, 102, 111, 133, 176, 202, 252, 288, 324, 367, 391. In 288 and 367 the gap closes
  but the cover stays at 0.9797 and 0.9767 at best among the closed ones. In 57, 102, 111,
  176, 202, 252 and 324 closer maps have flat or folded corners, or there are none.
  133 is no closer than 0.82, and 391 stays at 0.16.

## Sides that run past their corner (2026-12-29)

Seven of the 11 gaps left had one cause, which no size or polish could repair. In every
result with a folded corner, one rim corner that asks for 3 quads had 1, and the rim
vertex next to it had 4 instead of 2. The map is at fault: a side runs past its corner and
comes back. All triangles stay positive, so it does not count as a fold, and the
extraction is faithful to it. `part_straighten` now spreads the vertices of such sides by
their distance on the surface, also across seams, and the unfold with the rim held still
repairs the triangles next to them (1 or 2 each, all opened).

| 408 random jagged holes | Before | Now |
|---|---|---|
| Gap over 0.15 | 11 | 4 |
| Dented | 13 | 5 |
| Cover / ratio / low Jacobian | 2 / 2 / 0 | 1 / 2 / 0 |
| Inputs with any flag | 21 | 12 |

No input gained a flag and no gap grew. Seeds 252 and 102 (with a seam) are test cases.
- Walking sides only up to the seams fixes 4 of the 7 (111, 176, 202, 252).
- Going on to every map of every plan until one closes the gap fixes only seed 391 and
  takes 8 to 37 s per input; not used.
- Sizes 0.85, 0.925, 0.975 and 1.025 fix none of the 11; not used.
- Left: 133 (no map closer than 0.82), 288 and 367 (closed, but cover 0.9797 and 0.9767),
  and 391 (0.16).

### Dents without a gap

The last five dented inputs (49, 59, 155, 270, 376) have the same defect: the map each took
has one side that runs past its corner. Their gap is below 0.15, so they were never searched
again. A dented result (corner Jacobian at most 0.2) now enters the same retry, and with the
gap closed a retry counts when its worst corner is better and the gap stays closed.

| 408 random jagged holes | Before | Now |
|---|---|---|
| Gap over 0.15 | 4 | 4 |
| Dented | 5 | 0 |
| Cover / ratio / low Jacobian | 1 / 2 / 0 | 1 / 2 / 0 |
| Inputs with any flag | 12 | 7 |

No input gained a flag and no gap over 0.15 grew. The worst corners go from about 0 to
0.35-0.38. Four take the first retry; 49 takes the one with quads 10% smaller, because the
first covers only 0.9795. Seed 59 is a test case.
- Such a side does not always dent a quad: seed 5 has one and is clean. The first search
  therefore still does not straighten.

### Cover and count (2026-12-29)

The three flags left besides gaps were results that the retry did not look at. On 168 and 266
no map gives quads, and pairing makes 1.34 and 1.35 times the wanted number. On 316 the retry
stopped once the gap was closed, with cover 0.979. The retry now goes on until gap, worst
corner, cover (0.98) and count (0.75-1.33) are all in order, and the first of them that is
off has to get better.

| 408 random jagged holes | Before | Now |
|---|---|---|
| Gap over 0.15 | 4 | 4 |
| Dented / low Jacobian | 0 / 0 | 0 / 0 |
| Cover | 1 | 0 |
| Ratio | 2 | 0 |
| Inputs with any flag | 7 | 4 |

- 168 finds a map with quads 10% smaller (count 1.24), 316 closes at 5% smaller (cover
  0.9806), and 266 stays on pairing with quads 5% larger (count 1.21).
- 266 is slow: about 3.5 times as long as before, because every size fails on all maps first.
- 168 no longer ends on the fallback, so seed 188 with quads 6% larger now covers its interior
  corner moves (worst quad 0.190 without them, 0.360 with them).
- The size still matters: 168 asked for quads 2% or 4% smaller keeps too many quads.

### Unfolding stops at rounding level (2026-12-29)

Unfolding maps took two thirds of the time on the 408 holes. On seed 266 the solver took
46,000 steps but 495,000 energy evaluations: 432,000 were line search steps rejected after it
had converged, when the best step left promised about 1e-13 on an energy of 185. Each
iteration then halved the step some 30 times, up to the limit of 600 iterations. It now stops
when a step promises less than 1e-15 of the energy terms (`FQ_UNFOLD_ROUNDING`).

| Alone, 8 threads for the corpus | Before | Now |
|---|---|---|
| 408 random jagged holes | 63 s | 34 s |
| Seed 266 | 16.6 s | 5.7 s |
| Seed 26 | 10.6 s | 5.1 s |
| Seed 256 | 7.8 s | 3.0 s |

Flags and quad counts are the same on all 408. Seven inputs (64, 207, 232, 274, 314, 362, 372)
differ by up to 0.003 in a Jacobian: rounding already decided them.
- Factors of 5e-16, 3e-16 and 1.5e-16 are slower (39, 45 and 53 s) and still move 6, 5 and 7
  inputs, some more (218 gets other quad counts); not used.
- Rejecting steps outside the barrier before the full evaluation saves nothing: only 257 of
  the rejected steps are outside.
- Giving up on a map sooner is not safe: maps that open need up to 10 rounds, and look like
  those that never do until the last ones.

### Field quads in the web module (2026-12-29)

`quadrangulateField(mesh, targetEdgeLength)` exposes `geomlib_quadrangulate_field` with the
same summary as `remeshToQuads`, plus positions and quad indices. Five smoke checks cover it
(231 in all). Built with emscripten 7.0.5, the 24 `test_quadremesh` groups pass and the 408
random jagged holes give the same rows as the native build.

### Round parts of the rim (2026-12-29)

On seed 391 the rim turns by 18 degrees at each of three vertices in a row. None is a bend
(more than 20 degrees), so none got a quad vertex, and one edge of 1.71 quads cut across the
curve. `rim_shift` now also takes a bend wherever the turns since the last one add up to more
than 20 degrees, if the side has enough vertices for them.

| 408 random jagged holes | Before | Now |
|---|---|---|
| Gap over 0.15 | 4 | 3 |
| Any other flag | 0 | 0 |

391 closes to 0.12 at the wanted size. 14, 57 and 111 now also succeed at the wanted size
instead of a smaller one. Among the clean inputs, 33 gaps shrink and 15 grow, by at most 0.04
and to at most 0.12. All 960 sweep rows are the same. Seed 391 is a test case.
- Adding up to 30 degrees gives the same on the four gap seeds; 45 leaves 391 open (0.20).
- Left: 288 and 367 close the gap (0.06-0.12) but cover at most 0.9797 and 0.9768; 133 is no
  closer than 0.82 at any size.

### Web demo sizing (2026-12-29)

The camera and renderer now use the canvas container size from the first frame.
In Chrome at 1280 × 800 the sphere went from 208 × 271 to 270 × 272 pixels.
At twice the pixel density it measured 542 × 543. Neither changed on a resize
event at the same window size. Shrinking the window to 1000 pixels now shrinks
the canvas from 980 to 700 and keeps all 300 pixels of controls visible.
At 1440 × 900 the sphere measured 304 × 306 and 608 × 611 respectively.
Orbit and wireframe worked, and field remeshing gave 406 quads with no boundary
edges. The strict C11 WebAssembly build passed all 231 smoke checks.

### Fitting edge midpoints on curved parts (2026-12-29)

On two holes a retry followed the rim but lost too much area inside it. When no
size closes the gap within the gates, keep the retry that missed only cover by
the least. Holding the rim still, move each interior vertex by the mean error
of its edge midpoints against the surface and project it back.

| Seed | Gap before → after | Retry cover before → after | Steps | Min scaled Jacobian before → after | Mean angle deviation before → after |
|---|---|---|---|---|---|
| 288 | 0.200 → 0.083 | 0.9797 → 0.980137 | 3 | 0.406 → 0.360 | 3.5° → 4.8° |
| 367 | 0.755 → 0.121 | 0.9768 → 0.980007 | 29 | 0.314 → 0.400 | 8.3° → 6.2° |

Stop at the first step with enough cover and check all gates again. A trial
with a fixed weight of 1/8 per incident face edge on 288 kept raising cover
but lowered the worst corner to 0.111 after 32 steps. The final fit averages
by valence and takes at most 32 steps. Both seeds are now test cases.
The other 406 rows stayed the same, leaving only seed 133 flagged for gap.
All 960 sweep rows matched. The three release suites passed 268 tests each
and the sanitizer build passed all 25 quad remeshing tests. WebAssembly
matched the native results on both seeds and passed all 231 smoke checks.

### Balancing an inward turn (2026-12-29)

On seed 133 a turn of −139.7° rounded to −2 quarter turns. The sum of −5
instead of 4χ = −4 required a cone inside the torus. The maps with enough
steps on long sides did not unfold, and keeping only sharp corners cut across
the teeth. Dropping the side floor but letting the rim shift still left a
gap of 0.44.

When the gap survives the retries, try a single quarter turn in place of
the half turn if it is unique and that change balances the sum. With no
cone, the pinned unfold opened the map at the requested size. The gap fell
from 1.129 to 0.038, cover went from 0.9826 to 0.9838 and the minimum scaled
Jacobian from 0.352 to 0.390. Mean angle deviation rose from 4.2° to 4.9°.

Seed 133 is now a regression case. All 408 seeds pass, the other 407 rows
were unchanged and all 960 sweep rows matched. WebAssembly matched the
native row for 133 and passed all 231 smoke checks. All three release suites
passed 268 tests each and all 25 sanitizer groups passed.

### Fewer passes over the unfold history (2026-12-29)

Energy and gradient evaluations accounted for 30–41% of CPU time on three
slow holes. Each L-BFGS history update now accumulates the next dot product
while the updated coordinate is in hand. The initial scaling is saved when
the history pair is accepted and reset when the history is cleared. The
summation order, history length and stopping tests stay the same.

| Seed | Before (CPU s) | After (CPU s) | Reduction |
|---|---:|---:|---:|
| 26 | 8.21 | 7.62 | 7.2% |
| 256 | 4.81 | 4.44 | 7.6% |
| 266 | 9.00 | 8.41 | 6.5% |

These are mean user CPU seconds for four paired runs, one version on each
hardware thread of a single core, swapping threads after each run. Alternating
unpinned wall times were noisy, with a slower median on 26 and 266. The
paired figures measure CPU time under contention.
All 408 seed reports and 960 sweep rows matched. WebAssembly passed 231
smoke checks and matched native on 26, 256, 266, 133, 288 and 367.
All four native builds were warning-free. Each release suite passed 268 tests
and all 25 sanitizer groups passed.

### Open remeshing models (2026-12-30)

Core Lean now covers the pairing fallback order and MIXED emission counts,
unit lattice updates and cost descent, accumulated rim turns and available
slots, balancing a unique half turn, and cut counts and pruning. A separate
proof shows that fusing the history update and dot product gives the same
vector and sum for identical scalar operations in the same order.
The contract records the assumptions, including exact lattice arithmetic
and spanning trees for the cut. All 19 files and both generated tables
passed `formal/check.sh` with Lean 4.37.1.

### Independent open meshes (2026-12-30)

`quad_sweep --holdout 10000` runs one rotated mesh per PCG stream seed with
14–21 grid divisions. All 10,000 outputs validated and kept their topology.
The three sheet families (disk, one hole and two holes) passed all checks
on 2,500 inputs each. Of 2,500 punched tori, 1,147 passed the principal gates.
The flags overlap. There were 1,322 cover failures, 209 gaps, 30 count
failures, 17 dents and one low Jacobian. Additional diagnostics found 43
cases with missing corners, 4 with mean deviation above 15° and 29 matching
the pairing counts. No gate changed on the original 960 sweep rows and all
their hashes matched.

Cover failed on 812 of 826 tori with fewer than 1,000 triangles and 10 of
769 with at least 1,400. The median, P95, P99 and maximum remeshing times
were 0.142, 3.675, 10.948 and 55.338 seconds with eight workers sharing a
busy host. The slowest was torus 120. Timings exclude measurement of the
output. Check the per-family distributions with `summarize_holdout.py`.

### Unfold profiling and optimization

On the ten slowest holdout cases the 188 unfold calls took 54.57 CPU
seconds. No two calls had identical input hashes. Folded outcomes consumed
37.27 seconds, but an early cutoff risks losing recoverable cases. Kept
the search and iteration limits. Used the known zero of the upper
triangular frame and a direct gradient scatter for free, unrotated
triangles. This removes one double per triangle from the unfold scratch.

Compared two runs per binary with exchanged CPU affinity on sibling
threads. The sum of user CPU seconds across each pair changed as follows.

| Torus | Before | After |
| --- | ---: | ---: |
| 120 | 31.71 | 30.31 |
| 6964 | 21.22 | 20.06 |
| 8316 | 19.57 | 18.92 |
| 612 | 13.13 | 12.55 |

These four slow cases saved 4.4% in aggregate with byte-identical untimed
rows. The experiment does not estimate speedup over all inputs.

Four builds were warning-free. Strict, BE and no-BE passed 268/268 each,
ASan passed 25/25 quadremesh groups and WebAssembly passed 231 checks.
All 408 original hole measurements, 960 untimed sweep rows and the 159
holdout rows in shard 0 of 63 matched their pre-change baselines after
excluding timing. The 10,000-case statistics above predate this optimization.

### Pullback extraction in core Lean

`Pullback.lean` proves distinct emitted roots in lookup order, opposite
interior direction cancellation, the edge incidence identity, even
boundary length and degree two under the rim degree assumptions. Equal
Euler characteristic and loop count imply equal genus conditional on the
connected orientable surface formula. See the contract for assumptions
about the C data structures. All 20 files and both generated tables passed
`formal/check.sh` with Lean 4.37.1.

### External field remeshing survey

The pinned Fumane Cave archive and Prusa MK3 sources and commands are
in `tools/quad_compare/README.md`. The archive passed its published MD5
and all 732 ZIP members were read (92,029,530 source triangles). Data
and per-case TSVs stay outside Git.

- All 732 edge-connected 128-triangle patches validated. Only 127 passed
  all quality gates. Overlapping misses comprised 483 GAP, 176 SIZE,
  92 COVER, 23 DENT and 7 JACOBIAN. The cuts introduce artificial
  boundaries. These results cannot be extrapolated to intact scans.
- All 28 intact scans up to 12,000 triangles passed the closed checks.
  Two larger whole scans also passed at 55,230 and 100,088 triangles.
  Reproduce with `--whole-max 101000 --parts 732` and `--part 165` or
  `--part 279`. Those two runs took 6.48 and 14.71 seconds. The closed
  checks omit surface distance. No full-resolution claim for the rest.
- Nine of twelve whole CAD parts validated and three passed the quality
  gates. Six missed both Jacobian minima and four also missed size.
  In sorted filename order, indices 5 and 9 returned DEGENERATE despite
  paired oriented input edges. Index 5 (1,412 triangles, Euler -20)
  timed out at 120 seconds and returned DEGENERATE after 124.49 seconds
  on an isolated 300-second retry. Index 11 returned INVALID and had
  three edges with four incidences after exact STL welding.

Prioritize the patch boundary gap and a bounded failure path for the
slow CAD case. Retain both the coverage and quality gates.

### Final boundary and interior adjustment on open parts

For unresolved gaps, try moving a free rim vertex along its own source
segment and retain only a full repair. For a good rim with insufficient
coverage, try the existing interior edge fit on the selected result.
Both adjustments preserve connectivity and check each face against its
original normal. See the contract for search limits and acceptance rules.
Trying this slide on rejected candidates as well gave no additional
passes among the 483 flagged patches, so that extra work was removed.

The new procedural tests exercise a jittered grid (gap 0.19 to 0.10,
49 quads) and a 36 by 18 punched torus (coverage 0.97927 to 0.98007,
593 quads). The tests check the field options, Euler characteristic,
loops, size, coverage, boundary gap, corner retention and validation.

- All 732 Fumane patches were rerun. All validated and passes rose from
  127 to 181. There were 51 gap repairs and three coverage repairs.
  Remaining overlapping flags include 432 GAP, 176 SIZE, 89 COVER,
  23 DENT and 7 JACOBIAN.
- Reran the 1,337 synthetic cases with GAP or COVER in the original
  10,000-case report. Of these, 343 passed all gates, including 339
  previously flagged for coverage and four for gap. The other 8,663
  cases were outside this targeted run.
- All changed rows in both comparisons passed, retained the same quad
  count, Euler characteristic and loop count, and lost no extra corners.
  Per-case results are in `patches-refit.tsv` and `torus-refit.txt`
  next to the original local data. No thresholds changed.

Strict, BE and no-BE each passed 268/268 tests, ASan passed 25/25
quadremesh groups and WebAssembly passed 231 checks. All 408 original
hole measurements and all 960 untimed sweep rows matched the baseline.

### Closed CAD search cost

On a closed CAD part with 1,412 triangles and Euler characteristic -20,
both field choices scored integer maps with 200 variables. Caching the
two matrix products for each accepted map reduces the cost of rejecting
a trial. The solver still verifies promising moves with the original
cost function. The full 254-line debug trace matched in the before and
after runs. Elapsed time dropped from 123.66 to 3.34 seconds. This is one
case, not a worst-case time bound.

A five-hole plate now exercises the fast path. Five- and six-hole plates
kept the same output hashes in local comparisons. Timings changed from
3.48 to 0.18 and 6.71 to 0.30 seconds in exploratory runs. All twelve
CAD results in `cad-fast.tsv` matched the prior untimed results including
the isolated retry. Nine validated and three passed all quality gates.
The expensive case still returns DEGENERATE. Disabling smoothing did
not fix its extremely thin fallback quads. The other two rejected parts
also remain unresolved.

### Small disk retries on scan patches

Shifting vertices to bends without forcing extra steps along every long
side recovered 96 of 432 gap misses. A coarser constrained retry recovered
another 20. Compare against the original request and accept only a full
pass. The new jittered grid test drops the gap from 0.28 to 0.13.
Direct triangle pairing left unmatched faces in most cases. A trial
that split a boundary quad at a missing bend on its two incident source
edges recovered only seven single-step cases. Neither alternative shipped.

All 732 scan patches validated. Passes rose from 181 to 297 with 116
changed hashes and no regressions on the gates. Of those changes, 57
changed quad count and 45 kept more corners. None lost extra corners.
Skew warnings appeared on 18 and cleared on two. Remaining overlapping
misses were 316 GAP, 175 SIZE, 71 COVER, 20 DENT and 7 JACOBIAN.
The local report is `patches-shift.tsv`.

On every sixth original gap miss in index order (72 patches), alternating
the execution order of the two binaries, total user CPU time increased
from 10.98 to 15.26 seconds. Median per-process user time rose from 0.110
to 0.158 seconds. The extra retries are limited to unresolved small disks.

With both the CAD and disk changes, all 408 original hole cases and
960 untimed sweep rows matched. Four builds compiled without warnings.
Strict, BE and no-BE passed 268/268 tests each. ASan passed 25 quadremesh
groups and WebAssembly passed 231 checks.

### Degenerate closed CAD fallback

Two of the twelve CAD inputs failed validation on thin paired quads.
Disabling smoothing and changing target length did not reliably repair
both. Small projected moves with a displacement cap and a local winding
check recover both without changing connectivity. A generated five-hole
plate with a strip of width 1e-7 reproduces the failure and now validates
with Euler characteristic -8.

The local comparison of `cad-fast.tsv` and `cad-repaired.tsv` changed
only those two rows. Both are closed and all-quad, with Euler
characteristics -20 and -12 and minimum scaled Jacobians 0.009 and
0.024. Both still miss size, skew and Jacobian targets. Eleven inputs
validate and three pass the quality gates. The remaining rejected input
has three nonmanifold edges incident to four faces each.

### Exact disk rims and shorter retries

For small consistently facing disks, a bounded search for a simple grid
polygon can reproduce every input boundary edge. Turn error alone
produced skewed fits. Ranking by partial shape as well as turns, fitting
the interior and stopping early on a clean fit reduced both skew and
retry cost. The generated grid at seed 2 had a normalized gap of 0.25.
The new fit has zero gap and keeps all 32 rim edges.

On the same 732 artificial scan cuts, comparing `patches-shift.tsv`
with `patches-grid.tsv` outside Git, all results validated. Passes on
the existing size, coverage, topology, gap and Jacobian checks rose
from 297 to 475. Requiring every corner too gives 291 to 473. No prior
pass was lost and no patch lost additional corners. Of 316 gap misses,
152 became passes and 164 remain. Other overlapping misses are 129 SIZE,
48 COVER, 14 DENT and 7 JACOBIAN.

Mean reported angle deviation across patches fell from 15.65 to 13.33
degrees. Skew warnings fell from 390 to 179. There were 22 new warnings,
all on previous failures, and 233 cleared. Requiring both all corners
and no skew warning in addition to the gates gives 176 to 380 passes.

On the same 72-patch retry sample (every sixth gap miss from
`patches-refit.tsv`), alternating execution order against 211b639
after all test jobs completed, total user CPU time dropped from
17.02 to 12.01 seconds (29%). Median per-process user CPU time fell
from 182 to 99 ms. This measures the full CLI on retry-heavy patches.

All 408 original hole measurements and 960 untimed sweep rows matched
byte for byte. All four builds compiled without warnings. Strict, BE
and no-BE each passed 268/268 tests. ASan passed all 25 quadremesh
groups and WebAssembly passed 231 smoke checks.

### Item 1 investigation — remaining scan gaps (2026-12-30)

Replayed all 164 GAP rows from `patches-grid.tsv` through a temporary
instrumented build of `6d3bd99`. Every output hash matched. All input
rims were even (30–46 edges). In a triangulated manifold, 3F equals
twice the number of interior edges plus the boundary count, so a
128-face single-loop patch cannot exercise the odd-rim case.

Classify by the furthest check reached by any candidate, counting each
patch once. These are search outcomes, not proofs of infeasibility.

| Last rejection | Patches |
|---|---:|
| Inconsistent facing in the single planar chart | 30 |
| No closed path survived the bounded grid search | 40 |
| Poor corner with three fixed rim positions | 62 |
| Reversed quad diagonal normal | 4 |
| Mesh validation, topology or Jacobian limits | 10 |
| Coverage | 12 |
| After choosing a fill and relaxing the interior | 6 |

Three independent runs starting the rim at floor(kB/4) for k = 1, 2, 3
and B boundary edges passed on 20, 17 and 17 of the misses respectively,
35 distinct patches in total. Even selecting the best run per patch leaves
129 gaps. The trials used only the failing subset. No runtime change was
adopted. Next, test whether rejecting impossible fixed corners while
expanding paths preserves useful alternatives within the beam, then
compare against a bounded restart on the full corpus.

### Item 1 result — flexible rim turns

On the 164 remaining misses, pruning small fixed turns alone recovered
22. A wider beam recovered 28. Allowing larger turn errors elsewhere
and reducing drift and shape weights recovered 90 from the opposite
starting vertex alone. Using both starts recovered 99. Only clean fits
can skip ordinary field retries. An odd rim gets a midpoint on its
longest edge. The new generated 129-triangle curved disk test goes from
gap 0.35 and one missing corner to zero gap and all corners retained.

Across 732 patches, `patches-grid.tsv` to `patches-turns.tsv`, passes
rose from 475 to 574 with no regression and no extra corner loss.
All 732 validated. Requiring all corners too gives 473 to 573, and
requiring no skew warnings as well gives 380 to 462. Of 140 changed
hashes, 99 recovered previous GAP failures. Overlapping misses are
65 GAP, 32 COVER, 101 SIZE, 14 DENT and 6 JACOBIAN. Skew warnings fell
from 179 to 165 with 17 new warnings on previous failures. Mean angle
deviation fell from 13.33 to 13.10 degrees. A single planar chart
still excludes some highly curved inputs.

### Item 2 result — closed field meshes with poor corners

The 0.1 displacement cap for collapsed pairings left a dent on both
near-target CAD field meshes. A cap of 0.25 requested edge lengths
and a starting step of 0.12 recovered both on a copy. Require both
Jacobian gates and a validated closed mesh with the original Euler
characteristic. A generated stretched two-hole plate improves from
0.127 to 0.251 minimum scaled Jacobian.

Of 12 CAD inputs, 11 still validate. Quality passes increase from 3
to 5. Only rows 1 and 8 changed. Their minimum scaled Jacobians go from
0.085 and 0.097 to 0.285 and 0.350. Mean angle deviations change from
13.6° and 16.1° to 13.5° and 16.5°. Neither acquired a new warning.
The six oversized pairings still fail quality and one input is invalid.

On these two parts, maximum sampled crease distances to the output
stay at 1.265 and 2.199 requested edge lengths. Mean crease distances
change from 0.26385 and 0.15516 to 0.26321 and 0.15564. Reverse sampled
maxima change from 0.520 and 1.032 to 0.511 and 1.032. Samples measure
proximity only. The remaining distance and skew errors warrant further
feature-aware sizing work.

After both runtime changes, all 408 original hole measurements and
960 untimed sweep rows matched byte for byte. All four builds were
warning-free. Strict, BE and no-BE passed 268/268 tests each. ASan
passed 25/25 quadremesh groups and WebAssembly passed all 231 checks.

A separate direct pairing trial on the six oversized inputs used all
combinations of 30°, 45° and 60° feature thresholds with 1.5, 2, 2.5,
3 and 4 times the requested edge length before splitting. None of the
90 trials validated within the size gate. The smallest valid ratio
was 2.29. The default feature threshold and sizing remain unchanged.

### Item 3 result — larger inputs and distance measurements

Added opt-in `--distance` measurements to the external sweep. The
known planar square reports zero error both ways. Linux memory figures
use VmHWM before the distance pass. Discarded initial ru_maxrss figures
that included the archive reader's footprint. See the quad_compare
README for sampling and commands. The external `sample-*.tsv` files
contain all individual results.

The source is the same Fumane archive (Zenodo 6362150, CC BY 4.0).
Test indices 0, 244 and 488 at each patch size, then the first three
whole scans under 12,000 triangles in archive order (39, 57 and 93).
Extra CAD inputs are Prusa STL ranks 13–18 by byte size, same revision
and GPL v2 license file as the original sample. Verified the six files
against upstream Git blob IDs. Each process had a 120-second timeout.
These are small samples, with concurrent jobs. Time and memory ranges
describe completed valid cases only. Distances are maxima of vertex
and triangle-centroid samples in requested edge lengths.

| Input | Valid / total | Quality passes | Timeouts | Seconds | Peak KiB | Input to output | Output to input |
|---|---:|---:|---:|---:|---:|---:|---:|
| 512 | 3/3 | 0 | 0 | 4.06–10.86 | 10764 | 0.404 | 0.187 |
| 1024 | 3/3 | 0 | 0 | 0.99–30.42 | 16252 | 0.316 | 0.116 |
| 2048 | 2/3 | 0 | 1 | 2.72–56.42 | 28252 | 0.244 | 0.217 |
| 4096 | 2/3 | 0 | 1 | 6.83–105.81 | 50392 | 0.424 | 0.198 |
| 8192 | 1/3 | 0 | 2 | 8.62 | 8328 | 0.506 | 0.291 |
| Whole scans | 3/3 | 3 | 0 | 2.13–4.00 | 29252 | 0.698 | 0.451 |
| Additional CAD | 6/6 | 0 | 0 | 3.33–37.43 | 12676 | 0.405 | 0.177 |

Nine of the eleven completed artificial cuts missed size and the other
two missed gap. All six extra CAD inputs missed size and both Jacobian
minima. The 2048-face cut at index 0 completed once in 111.76 seconds
during instrumentation and timed out on the final run. Keep the timeout
in the comparison. A single completed 8192-face row cannot establish
memory scaling.

### Item 4 result — retry cost

On every sixth original gap miss from `patches-refit.tsv` (72 patches),
alternating execution order against `6d3bd99` with other test jobs
finished, total CLI user CPU time fell from 11.15 to 9.86 seconds
(11.6%). Median per process fell from 95 to 72 ms. Clean fits skip
later solves. On a separate paired run, disabling only the fixed-turn
pruning changed 61 passes to 60 and 20 skew warnings to 19. Totals
were 11.99 seconds with pruning and 11.92 without, so the timing
evidence supports a speedup only for the combined search.

On the remaining 65 gap misses a single-input experiment reusing the
first projection index cut index builds from 994 to 130 and index
construction CPU time from 119 to 17 ms. Output hashes matched.
Total user time changed from 32.56 to 33.57 seconds under concurrent
load. Index construction was under 0.4% of the original total. Dropped
the cache experiment.

### Item 5 result — Lean grid disk invariants

`formal/GeomLibFormal/GridDisk.lean` checked with Lean 4.36.0. The
full `formal/check.sh` passed including the generated table comparisons.
See the quadremesh contract for assumptions and limits. All five items
have results. Open problems include large-patch timeouts, oversized CAD
pairings and the remaining 65 small-patch gaps.

### Follow-up — jagged scan cuts and CAD sizing

Against 45c3ba6, try a coarser premesh with gentle boundary collapses
before pairing. See the quadremesh contract for eligibility and gates.
An initial trial before every field solve from 512 triangles up changed
two successful reference results and raised their skew. Keep successful
field fits on smaller inputs. Requiring at least 5% premesh rim reduction
on large inputs also restored the original 5.8-degree result on a
synthetic toothed grid where removing one edge led to 15.0 degrees.
On the generated 648-triangle curved regression the prior gap was 0.55
with 37 lost corners. The new gap is 0.02 with none lost.

Repeated the 15 artificial Fumane cuts from item 3 with the same indices,
120-second timeout and `quad_sweep --off-stdin --distance`. All 15 now
pass the existing gates, up from zero with four timeouts. Six have skew
warnings. Coverage was 0.994–0.999, count ratio 0.80–1.32, worst sampled
rim gap 0.11 and minimum scaled Jacobian 0.205. All kept the sharp
corners. The table reports a sequential run after the test jobs ended.

| Triangles | Skew warnings | Seconds | Peak KiB | Input to output | Output to input |
|---|---:|---:|---:|---:|---:|
| 512 | 3 | 3.10–8.57 | 10676 | 0.179 | 0.121 |
| 1024 | 2 | 1.17–17.22 | 16172 | 0.239 | 0.151 |
| 2048 | 1 | 0.17–0.79 | 5984 | 0.310 | 0.242 |
| 4096 | 0 | 0.98–1.44 | 6828 | 0.504 | 0.277 |
| 8192 | 0 | 1.32–3.40 | 8328 | 0.461 | 0.381 |

The external report is `patches-scaled.tsv`. A repeat under load had
identical hashes and distance measurements. On the 11 rows with a
completed baseline, maximum sampled input-to-output distance increased
on seven and output-to-input on nine. The worst output-to-input distance
rose from 0.291 to 0.381 requested edge lengths. These are artificial
cuts. Neither intact scan accuracy nor a general speedup follows.

The 732 small cuts and 12 original CAD results matched after stripping
times. All 408 hole cases and 960 untimed sweep rows matched. Strict,
BE and no-BE each passed 268 tests, ASan passed 25 quadremesh groups
and wasm32 passed 231 smoke checks.

### Follow-up — rejected CAD trials

On the six oversized original CAD rows (0, 2, 3, 5, 7, 9), scaling
the integer map target by 0.8, 0.9, 1.1, 1.2 and 1.3 missed size on
all 30 runs. Quadric simplification before pairing, targeting triangle
counts of 0.38, 0.44 and 0.50 times the requested quad count, met size
on 15 of 18 runs. All 18 still failed both Jacobian checks after fitting.
Kept neither change. CAD sizing and the 65 small gaps remain open.

### Completion check — winding and handles

Replayed the 12 original STL inputs with a temporary instrumented
`quad_sweep --off-stdin --distance` linked to the strict build. All
output hashes matched `sample-original.tsv`. Use `cad-repaired.tsv` for
the three-pass baseline and `cad-fitted.tsv` for the five-pass result.
For `patches-scaled.tsv`, include the cut triangle count in the case
key because each source appears at five sizes.

Split each output quad along diagonal 0–2. For each valid input and
output, check that directed triangle edges are unique and that walking
the incident triangles around each vertex gives one closed cycle. Group
vertices by edge connectivity. For each component compare the sign of
the signed volume and the genus computed as `1 - (2V - F)/4` for a
closed triangulation. All 12 components across the 11 valid cases kept
positive signed volume and the same genus. Row 0 has two components of
genus one. Rows 1–10 each have one component with genus 2, 2, 4, 0, 11,
0, 3, 2, 7 and 1 respectively. Row 11 still returns error 2. These
checks do not exclude geometric self-intersections.

### Orientation matrix and open smoothing (2026-12-30)

Compared with 1eac33e using the same optimized native build and cached
OFF inputs. The orientation solve now assembles sorted CSR rows directly
from the vertex adjacency after seeding. It keeps repeated triangle-edge
weights, skips self edges and frees adjacency and normals before solving.
On 1,035,026 triangles the complete direct orientation solve produced
byte-identical directions for all 517,515 vertices. Peak process RSS fell
from 2,474,964 to 1,805,876 KiB (27%). Solve CPU time was 198.9 vs 195.4 s.
This measures orientation alone. A 22 CPU second sample overstated the
memory reduction because the factor continued to grow after sampling.

Open pairing reuses the source surface index. Relaxation continues through
iterations 2, 5, 10 and 15 with a single trial position buffer, keeping the
best positions independently. Jagged rim trials discard impossible face
counts before smoothing and shrink the corner list after filtering.

| Input triangles | CLI user seconds before / after | Peak KiB before / after |
| ---: | ---: | ---: |
| 16,384 | 5.79 / 3.94 | 11,584 / 11,012 |
| 65,536 | 25.92 / 17.70 | 30,492 / 31,304 |
| 262,144 | 111.49 / 78.53 | 108,648 / 103,776 |

One paired run per cut alongside tests. All non-timing fields matched,
including hashes and existing quality warnings. Memory did increase on
the middle cut. Timing depends on machine load and these cuts exercise
the pairing fallback, so the reductions need not apply to other meshes.

### Shared Cholesky column patterns (2026-12-30)

For a column whose elimination-tree parent is the next column, the
parent's pattern contains all rows below the child's diagonal. Equal
lengths after removing the diagonal imply equal patterns. Store that
suffix once and update the consecutive rows of the diagonal block
directly during numeric factorization. Keep the permutation, arithmetic
order and double precision. The extra offset costs one size_t per
column, so a diagonal matrix uses more storage.

Direct orientation on cached OFF meshes compared with 65a0c9c. CPU
seconds cover the solve including assembly, excluding file I/O. Peak
RSS covers the process. All direction buffers matched byte for byte.

| Triangles | CPU seconds before / after | Peak KiB before / after |
| ---: | ---: | ---: |
| 65,536 | 3.035 / 2.480 | 82,020 / 64,088 |
| 262,144 | 22.168 / 16.137 | 375,804 / 285,352 |
| 1,035,026 | 195.441 / 117.765 | 1,805,876 / 1,340,468 |

The two cuts ran in pairs during regression testing. An earlier trial
with less contention measured 2.783 / 1.679 and 20.233 / 12.596 seconds.
The intact mesh used separate runs with the same driver and optimized
build settings. These are stage measurements, not whole remesh timings.

### Block updates, ordering and coherent projections (2026-12-30)

Compared against 7ac2a25. The numeric Cholesky step solves groups of four
consecutive columns in the same supernode, then applies the four updates
to each shared destination in order. This saves three gathers and scatters
per destination on the sparse tail. Short groups use the existing kernel.
Nested dissection skips the second adjacency scan when consecutive BFS
entries have identical external neighbors. This uses the inverse permutation
workspace before it is populated and leaves the permutation and fill unchanged.

On the intact 1,035,026-triangle OFF input the repeated orientation comparison
took 108.05 vs 84.75 CPU seconds and 1,340,196 vs 1,340,116 KiB peak RSS.
All 517,515 directions matched byte for byte. Other tests ran concurrently.
The combined build also took 98.65 seconds during a rebuild. The blocked
kernel alone measured 78.66 seconds on the intact scan and 8.74 on the
262,144 cut. The isolated ordering stage on the intact scan measured
4.12 and 4.08 vs 3.29 and 3.29 CPU seconds. Gains depend on contention.

Two alternatives lost on the 262,144 cut. Using layers derived from distance
to both ends took 9.28 seconds and 293,828 KiB. Removing one peripheral sweep
took 9.50 seconds and 288,800 KiB, against 8.74 and 285,400 KiB for the
blocked kernel with original ordering. Neither alternative was retained.

During relaxation each vertex reuses its previous triangle as a BVH upper
bound, stored in the ring construction scratch. Walk the nearer child
directly and defer the farther one. A hint cannot win a tie ahead of the
ordinary traversal. Projecting the seed twice lost on the smallest cut,
so reuse its point when the traversal reaches that triangle.

| Open cut triangles | CLI user seconds before / after | Peak KiB before / after |
| ---: | ---: | ---: |
| 16,384 | 4.12 / 3.89 | 10,808 / 11,008 |
| 65,536 | 18.25 / 17.15 | 31,344 / 31,112 |
| 262,144 | 81.48 / 75.71 | 103,816 / 103,712 |

One simultaneous pair per cut alongside the test suites. Every non-timing
field matched. Wall time varied, including 24.81 vs 25.66 seconds for the
middle cut. Peak memory on the smallest cut rose by 200 KiB.

The full intact scan remesh reached the 1,200-second wall limit after
1,023.95 user seconds and a peak of 1,507,224 KiB so far. It emitted no
mesh, leaving end-to-end quality and final memory use unmeasured.

### Complete million-triangle remesh (2026-12-30)

The 1,035,026-triangle closed scan timed out after 1,200 wall seconds at
c70592e. On the same OFF input, the optimized strict native sweep with
`--off-stdin` completed the remesh in 205.74 seconds (207.42 for the
process, 182.42 user seconds, peak RSS 1,507,220 KiB). A second final build
run with distance sampling and debug logging took 267.00 remeshing seconds
under heavier load. Both returned hash ff2d93eb050967d0. The baseline has
no final mesh or completion time, so no exact speedup is available.

- Field-index construction on the saved 517,515 directions took 150.56 vs
  1.45 CPU seconds with byte-identical indices. For more than 16 units
  of charge, sort fractional remainders once, breaking ties by vertex ID.
  This uses a larger temporary record. Rounding alone was insufficient.
  All eight maps failed extraction and the MIQ retry was still repairing
  the field at the 900-second trial limit.
- The first map lost two corners because the polygon area calculation
  subtracted large UV products. Accumulating relative to the cell origin
  recovered both. No topology or quality threshold changed. A translated
  four-triangle fan reproduces the failure in the earlier implementation.
- Removed segment unions with no consumer, reused flattened parent storage
  for cell links and searched sorted half-edges for seam partners. First-map
  replay, including loading, went from 5.09 user seconds and 598,424 KiB
  (invalid) to 3.61 and 369,584 KiB (valid). Peak RSS for the entire pipeline
  was essentially unchanged from the earlier partial run.

The first map now passes. It gives 392,454 quads for 392,544 requested,
zero triangles, zero boundary edges, Euler characteristic 2, eight irregular
vertices, minimum scaled Jacobian 0.474, minimum corner Jacobian 0.675 and
mean angle deviation 0.2 degrees. Sampled mean / maximum distances in mean
input edge lengths were 0.0141 / 1.1131 forward and 0.0074 / 0.8346 reverse.
The sampled crease maximum was 1.1131. These are samples, not error bounds.

All 408 regression rows, 732 patches, 12 CAD rows and 15 larger distance
rows matched excluding timing and RSS. In the 960-case sweep, 13 outputs
changed on cubes, spheres, genus-two shapes and an ellipsoid. Different
accepted maps sometimes changed counts and lowered minimum Jacobians
(e.g. 0.691 to 0.637). All changed rows passed the gates and reproduced
exactly on rerun.

### Paired orientation and shared cone solve (2026-12-30)

The previous full scan profile spent 70 CPU seconds on orientation
factorization and solves. Each 2 by 2 rotation block represents a single
complex entry. For direct orientation with at least 4,096 vertices, verify
the block form and solve a Hermitian positive-definite system, retaining
the real Cholesky and CG fallbacks. The factor on the million-triangle
scan has 33,511,049 complex entries vs 129,745,015 real entries. The
numeric step batches four columns with a shared tail. The standalone
orientation comparison matched all 1,552,545 float components. Different
arithmetic order can change rounding on other meshes.

Using the same complex solver for lattice maps changed the selected map
to 392,662 quads and reduced the minimum scaled Jacobian from 0.474 to
0.472. Keep the real lattice solve. Accumulate its diagonal in triangle
order and release the CSR matrix before solving the basis vectors. The
closed cone stage now solves for the final potential before releasing its
factor, saving a second factorization of the same 517,514-row matrix.
Postpone building the original surface index until map extraction.

The strict, backend-enabled and backend-disabled builds passed 268 tests
each. All 27 selected sanitizer tests and 231 WebAssembly checks passed.
The 408 and 960 generated comparisons, 732 scan patches, 12 CAD rows
and 15 larger samples matched the previous revision excluding time and
RSS. The full scan retained hash ff2d93eb050967d0 and all reported
distances, including a maximum of 1.113082 input edge lengths on creases.
The distance run during concurrent tests measured 154.39 seconds for
remeshing, with a process peak of 1,027,596 KiB.

After testing finished, ran the two optimized native binaries sequentially
on the same 1,035,026-triangle OFF input with `--off-stdin`. The baseline
018aa5c ran first. Remesh wall time fell from 154.94 to 103.75 seconds
(33%), process user time from 151.38 to 101.39 seconds and peak RSS from
1,507,756 to 1,027,608 KiB (32%). All non-timing fields matched, including
392,454 quads, zero triangles, Euler characteristic 2 and no boundary
edges. These are single runs on this scan. The earlier 205.74-second
measurement used a different load and is excluded from the speedup.

### Packed orientation and lattice systems on the intact scan

Assemble the orientation matrix directly in complex CSR and release it
before power iteration. Rebuild the real system if the packed path fails.
Use the same Hermitian solver for lattice maps with at least 262,144
degrees of freedom when both coordinates of every variable are free.
Each quarter turn contributes a signed real or imaginary coefficient.
For at least 131,072 complex unknowns, reducing the dissection leaf
size from 32 to 8 cut orientation factor entries from 33,511,049 to
32,029,650. On glibc, returning freed assembly buffers to the OS reduced
the measured process peak from 900,632 to 811,272 KiB in instrumented
runs. Other allocators may retain more memory. Large projection passes
use up to eight workers while face sums keep their original order.

The earlier packed lattice experiment with 32-entry leaves reduced the
minimum scaled Jacobian. With smaller leaves, the chosen map changed
from 392,454 to 392,478 quads (target 392,544), hash 211a24e2d4ae2898.
Both have Euler characteristic 2, eight irregular vertices, no boundary
and no triangles. Minimum scaled Jacobian improved from 0.474 to 0.480,
mean scaled Jacobian fell from 0.827 to 0.825, minimum corner Jacobian
rose from 0.675223 to 0.853812 and minimum angle rose from 65 to 70 degrees.

| Distance in input edge lengths | 6aa1a75 | Packed |
| --- | ---: | ---: |
| Input maximum | 1.113082 | 1.033509 |
| Output maximum | 0.834641 | 0.798264 |
| Input mean | 0.014096 | 0.014096 |
| Output mean | 0.007438 | 0.007441 |
| Crease maximum | 1.113082 | 0.927408 |
| Crease mean | 0.190966 | 0.187704 |

Strict, backend-enabled and backend-disabled builds each passed 268 tests.
All 27 selected sanitizer tests and 231 WebAssembly checks passed. The
408 and 960 generated comparisons, 732 scan patches, 12 CAD cases and
15 larger samples matched the prior results excluding time and RSS.

In sequential native runs under a 2 GiB address-space limit on Fumane
index 12 (1,035,026 triangles, OFF via standard input, no distance pass),
wall time including I/O fell from 111.62 to 73.05 seconds and peak RSS
from 1,026,968 to 811,396 KiB. Process user time increased from 108.34
to 111.45 seconds with parallel projection. These are single runs.

### CPU multigrid experiment and shared assembly

The <35 s and <400 MiB targets remain open. The default solver stays
direct. Set `FQ_SOLVER=mg` to try double precision aggregation multigrid
with PCG for packed orientation, closed cone placement and packed
lattice systems. Unset, `direct` and `auto` use the existing direct
selection. `FQ_PROFILE=1` prints stage wall times, Linux process peak
RSS in KiB and iterative solve residuals. Coarse solves use Cholesky.
The prototype uses unsmoothed star aggregates, frame transport and
symmetric Gauss-Seidel. It runs the numerical cycles serially.

Assembly now shares sorted CSR patterns between the cone and packed
lattice systems. Retain only cut-adjacent weights for the basis solves.
Eligible closed surfaces reconstruct ranked maps on demand in one
UV/offset buffer. The open path keeps all candidates for later comparisons.

On intact Fumane index 12 the initial cone limit of 128 iterations
left a relative residual of 2.14e-9 against 1e-10. At 160 iterations the
first lattice solve reached 8.57e-7 against 1e-11 and required direct
recovery. Raising the caps to 192 and 384 respectively allowed all
50 orientation, 17 cone and 12 lattice solves to converge without
recovery. True residuals are checked at least every eight iterations.

| Experimental stage | Wall seconds | Cumulative peak KiB |
| --- | ---: | ---: |
| Orientation | 157.50 | 342716 |
| Cones and graph | 206.08 | 352576 |
| Cut | 2.03 | 368588 |
| Lattice | 507.32 | 465844 |
| Surface index | 1.31 | 465844 |
| Pullback and polish | 14.98 | 715772 |

The complete experimental run took 892.28 s including I/O, overlapping
some tests. It produced 392,364 quads, zero triangles, Euler characteristic
2, no boundary, eight irregular vertices, minimum scaled Jacobian 0.481,
mean 0.824 and hash ad331fe44516fe90. The changed result still needs
distance and corner validation before promotion. Prioritize reducing
lattice iterations and separating the pullback allocations from the
basis and projection index. The iterative path remains experimental.

The default path matched the pre-change binary on 960 generated cases,
408 holdouts, 732 scan patches, 15 larger samples and 12 CAD fixtures.
The 27 focused tests passed in strict, backend-enabled, backend-disabled
and sanitizer builds. All 231 WebAssembly smoke checks passed.

A separate direct run took 73.31 s including I/O and peaked at 794,756
KiB, retaining hash 211a24e2d4ae2898. The previous 73.05 s / 811,396 KiB
run was on the same input. Treat the timing difference as noise. The
direct peak now occurs in orientation.

### Pullback without a directed adjacency graph

Track parent-to-child quarter turns in the cell disjoint sets. On union
the rotation from root A to root B is the rotation from A to its piece,
plus the seam turn, minus the rotation from B to its piece, modulo four.
Each cell origin supplies the translation. Path compression accumulates
turns and the first piece still determines corner order. The debug
inconsistency count now counts conflicting cycle closures. Bucket half
edges by smaller endpoint before local sorting, use checked 32-bit list
indices and release piece data before topology validation. Build the
closed surface projection index after successful extraction.

Three alternating standalone replays of the same Fumane index 12 cut,
UVs and seam pairs gave median wall time 3.12 to 2.42 s and median
peak RSS 369,724 to 149,128 KiB versus ab2aeba, including replay I/O.
Vertex and quad buffers matched byte for byte. The separate full direct
runs took 71.50 and 71.64 s including I/O, peaking at 794,900 and
794,768 KiB during orientation. Both produced hash 211a24e2d4ae2898.
No measurable end-to-end improvement yet. The full iterative run has
not been repeated with this change.

All 25 remeshing tests passed in each of four native configurations,
including rotated seams in both triangle orders. All 231 WebAssembly
checks passed. Results matched on 960 generated cases, 408 holdouts,
732 patches, 15 larger samples and 12 CAD fixtures.

### 2026-12-31: orientation power iteration cap

Reduced the fixed 50-iteration power loop in `orientation_field` to 25 iterations.
Fumane index 12: orientation wall 21.29 -> 17.11 s, total 73.01 -> 66.47 s,
peak unchanged ~795 MiB, hash unchanged 211a24e2d4ae2898, quality unchanged.
Full strict suite 268/268 passed. Added FQ_PROFILE orientation timing and
FQ_ORIENT_DUMP operator/RHS capture.

### 2026-12-31: spatial nested dissection experiment (negative)

Prototype coordinate-bisection ordering in `chol_order_spatial`, gated by
`FQ_CHOL_SPATIAL=1`. On Fumane index 12 it increased factor entries from
32.0 M to 77.2 M and orientation wall from 17.1 to 59.1 s. Hash unchanged.
The following redesign removes this experiment.

### Four-thread closed-surface proxy experiment (2026-12-31)

On the intact Fumane member 12, `FQ_PROXY=8` reduces 1,035,026 triangles
to 129,378. It keeps the full input edge length and area for the requested
392,544 quads. The reduced mesh supplies the orientation, cones, cut,
lattice and pullback. The cut, basis and proxy are released before indexing
the original surface for projection.

Check directed vertex links and connectedness before and after reduction.
Pin crease vertices and collapse independent short edges with link and
normal checks. Keep a compact vertex-to-face incidence table between
batches. On the large test the orientation factor shrank from 32,029,650
to 3,395,385 entries. The default direct solver remains available.

Fitting now reuses vertex counts, the incidence table and closest-triangle
hints. Workers compute independent fitted squares, then vertices gather
the contributions in face order. Geometry-only scores avoid rebuilding
topology at every checkpoint. On the proxy path, stop the global fit when
gains are small, then improve deficient fans on the original surface and
reduce triangle centroid errors near ridges. Validate the complete mesh
before accepting it. Check the output triangle centroids against the
original surface, then use a spatial hash to verify coverage of source
vertices, triangle centroids and protected crease samples. A missed
topology, density, shape or coverage gate discards the candidate and
runs the ordinary field path. The separate distance run uses independent
closest-point queries to measure all six distance statistics.

Five sequential strict Release `--off-stdin` processes with at most four
CPU workers and a 2 GiB address-space guard used the following resources.
Each run includes the coverage check. Other applications were active on
the Ryzen 5 2400G with four CPU threads available and boost off. No other
GeomLib validation jobs overlapped these five runs.

| Run | Wall seconds, including OFF I/O | Peak KiB |
| --- | ---: | ---: |
| 1 | 19.481 | 200964 |
| 2 | 19.738 | 200972 |
| 3 | 18.951 | 201008 |
| 4 | 19.658 | 201120 |
| 5 | 24.094 | 201184 |

The median was 19.658 s and the maximum peak was 196.47 MiB. Both
the stretch target (35 s, 400 MiB) and research target (20 s, 256 MiB)
passed on this run set. One run exceeded 20 seconds. The
sixth run with distance sampling returned the same hash as the five
timed runs, without recovery. Use `tools/quad_compare/bench_million.py`
to repeat the measurement.

One subsequent full-resolution direct run with the same executable
took 116.46 s and peaked at 734,440 KiB (717.23 MiB) during orientation.
It reproduced the earlier reference hash. Host load varied, so this
single run is useful for confirming output and memory use. A precise
speedup estimate would require paired trials under controlled load.

| Metric | Packed direct reference | One-eighth proxy |
| --- | ---: | ---: |
| Quads | 392478 | 392600 |
| Minimum / mean scaled Jacobian | 0.480 / 0.825 | 0.487541 / 0.828737 |
| Minimum corner Jacobian | 0.853812 | 0.806949 |
| Mean angle deviation in degrees | 0.2 (rounded) | 0.268897 |
| Input maximum / mean | 1.033509 / 0.014096 | 1.097441 / 0.013627 |
| Output maximum / mean | 0.798264 / 0.007441 | 0.795352 / 0.007540 |
| Crease maximum / mean | 0.927408 / 0.187704 | 0.929377 / 0.185392 |
| Mesh hash | `211a24e2d4ae2898` | `27304a0fc234ddb0` |

Both outputs have Euler characteristic two, eight irregular vertices,
zero boundary edges and zero triangles. The proxy clears the 1.10 input
maximum by only 0.002559 input edge lengths. Before the local ridge
pass, input, output and crease maxima were 1.126224, 0.926987 and
1.012774. Uncorrected one-sixteenth solves with zero, one and two
subdivision rounds missed the distance gates.

The spatial ordering prototype has been removed. It could index real
matrix rows beyond the vertex coordinates and requeue an unsplit block.
In a controlled 960-case comparison, the global 25-step cap changed
132 rows and added one narrow-torus warning. Keep 25 only for large
packed closed field solves. Public, real fallback and MIQ solves use
50. Diagnostic captures now distinguish `.packed` and `.real` files.

The first trial kept the proxy opt-in. Of four other large intact scans, member 304
passed with 274,961 quads. Members 608 and 450 failed before the
coverage check. Member 584 met the shape gates but missed a crease by
1.349568 edge lengths. The coverage check now rejects it. The same check
rejects a quarter-size proxy on member 12 with a crease error of 1.043595.
Three smaller intact scans near 65,536 faces (574, 614 and 194) rejected
the proxy and reproduced the respective direct hashes on recovery. These
attempts cost time, so enabling the proxy for all scans would penalize
inputs that require recovery.

Compared with the 50-step reference, four of 960 generated rows changed
with no new flags. All 408 jagged-boundary holdouts were clean. The
direct path matched on 732 scan patches, 15 larger cuts and 12 CAD
fixtures, excluding timing and memory fields.

All 268 strict C11 tests passed. The 39 focused and related tests
passed with both optional backends enabled and with both disabled.
All 27 focused tests passed under ASan and UBSan with leak detection.
The sanitized full-scale proxy
also returned the same hash with no recovery. The strict C11 WebAssembly
build with Emscripten 7.0.5 passed all 231 smoke checks.

### Automatic field selection for scenes (2026-12-31)

The field solver now tries the one-eighth proxy automatically on suitable
closed components. `FQ_PROXY=auto` is equivalent to leaving it unset.
`FQ_PROXY=0` retains full-resolution solving. Explicit divisors still bypass
the automatic screen for experiments. They retain all final quality checks.

Use the original scene's requested edge length throughout. A single clean
shell takes the shortcut before component extraction. For mixed inputs,
group face numbers in input order once and reuse the vertex remap. Only
reset entries touched by a component. This avoids rescanning every face
and resetting every vertex for each part. Open sheets, handles and smaller
components follow the original solver. A rejected proxy is never tried
again on the unchanged shell.

Estimate the target count Q from the component's area. Require Q at
least 131,072 and between one quarter and one half of the input triangle
count. A second check measures the mean squared change in adjacent unit
normals in the directed link traversal, before any collapse. Cap it at
`2 * (1 - cos(5.5 degrees)) * min(1, Q / 262144)`. These empirical
thresholds predict an opportunity to save time. The actual acceptance
criteria are unchanged.

- In 12 generated sphere and ellipsoid trials with 65,536 through 802,816
  triangles, the six finer cases passed the proxy gates. The six coarser
  trials missed the 0.3 degree limit. The automatic size screen separates
  these two groups.
- All 14 rough single-shell scans tested with a rejected forced proxy
  skipped the solve under automatic selection. The internal screen took
  0.12 to 0.72 s in those loaded runs, excluding CLI parsing. On member
  98 the automatic and disabled modes produced hash `dee711e9fcb7a134`.
- An initial limit of 0.01 admitted the 868,034-triangle component of
  member 446. It failed during fitting and needed a full solve. The
  tighter limit skips it in 0.54 s and reproduces the recovery hash
  `898bfa5c704ae599`. The direct result still has JACOBIAN and DENT
  warnings. Automatic selection cannot fix those defects.
- Member 304 passed alone and with an interleaved open square. The mixed
  result had 274,962 quads, Euler characteristic three, four boundary
  edges, one boundary loop and no lost corners.
- A 409,600-triangle sphere passed alone but its reindexed mixed-scene
  counterpart initially missed the angle limit at 0.321918 degrees.
  When the square score plateaus within 20% above the limit, continuing
  the existing fitting schedule before discarding the hints brought it
  to 0.293733 degrees. The closed test group covers that scene.

On the same machine with other compiler jobs active, the strict Release
automatic benchmark took 28.451, 32.320, 25.753, 26.729 and 28.155 s.
Median wall was 28.155 s and the highest peak was 201,124 KiB (196.41 MiB).
This run set passed the stretch target and the research memory target.
It missed the research time target. All six processes selected the
one-eighth proxy without recovery. The distance run reproduced the
earlier hash and all six distance values.

A subsequent pair on the same binary took 27.69 s wall and 20.70 s
CPU with `FQ_PROXY=8`, then 25.84 s wall and 20.83 s CPU with automatic
selection. Both returned `27304a0fc234ddb0`. This single pair gives a
rough comparison under contention. It cannot establish a speed difference.

All 27 focused strict tests passed. The closed group also passed after
adding the mixed sphere fixture and the extra fit check, both in strict
Release and under ASan and UBSan with leak detection. All 72 generated
closed rows matched the preceding build. All 231 WebAssembly smoke checks
passed.

### Direct shell repair and automatic selection checks (2026-12-31)

Fumane member 446 contains a large closed component and a separate
eight-triangle component. At the shared edge length, pairing the latter
left nearly coincident vertices. If a convex octahedron spans less than
half the requested edge and its six-quad result fails a Jacobian check,
the solver tries its dual. It keeps one point on each input face and
checks orientation, topology and shape before replacement. The new
synthetic test reverses the winding and adds a disconnected sheet.

On 446 the minimum scaled Jacobian improved from 0.024509 to 0.238741
and the minimum corner Jacobian from 0.152949 to 0.528568. The total
remained 326,666 quads, no triangles or boundary and Euler characteristic
four. The tiny component trades some length for shape. Its input maximum
grew from about 0.015 to 0.214 requested edges. The scene maxima of
3.356562, 1.653240 and 3.057135 for input, output and crease samples
remain above the proxy limits. Both components used the direct solver.

Additional cases used the existing thresholds without retuning them.
Fumane numbers below are zero-based ZIP indices. The comparison commands
are in `tools/quad_compare/README.md`.

- Member 304 passed alone and with an interleaved open square. Both used
  the proxy for the shell. The mixed result retained four boundary
  edges, one loop, all corners and Euler characteristic three.
- Member 501 skipped the proxy on normal variation. Member 611 tried it,
  rejected the map and recovered. Its 170,918 quads, distance metrics
  and hash `253d2c4a258b19fc` matched the direct reference.
- The automatic screen alone skipped members 311, 524, 674, 705 and
  716 on normal variation. A forced one-eighth solve on 584 still
  failed the final coverage check. These probes stopped before the
  direct solve.
- The genus-one member 717 took the direct path. Its hash
  `2e2cddd4344bf3d8` matched the previous direct solver but the output
  covered only about 2.5% of the source area and missed input points by
  up to 288.66 edge lengths. Forcing pairing in a separate experiment
  reduced the maximum to 0.468 but left a minimum scaled Jacobian below
  0.001 even after fitting. This case still needs a better map.
- A 409,600-triangle sphere stretched by 1.65 along one axis took the
  proxy and returned 135,548 quads with mean angle deviation 0.242987
  degrees. For a unit sphere of the same resolution, explicit edge
  lengths 0.013 and 0.0074 requested about 74,356 and 229,476 quads.
  Both skipped the proxy on density and completed with the direct solver.
- All 18 Prusa STL rows matched both the previous build and explicit
  direct mode after removing time and RSS. Seventeen validated, including
  some size and shape warnings. Row 11 of the first set remains invalid.
- Independent data came from the [Stanford 3D Scanning Repository](https://graphics.stanford.edu/data/3Dscanrep/)
  at the Stanford Computer Graphics Laboratory. Armadillo skipped the
  proxy on normal variation. Bunny was open. The full direct runs on
  both reached the 150-second limit under load. Armadillo reduced to
  10,000 and 65,536 triangles with the topology-preserving reducer
  completed with size and shape warnings. The lower-resolution Bunny
  reconstructions tested contained duplicate faces and nonmanifold
  edges and failed validation. For both original models, patches of
  512 and 2,048 triangles grown from the middle face by edge adjacency
  validated with a single boundary loop, no lost corners and at least
  99.2% area coverage. Both small patches warned on skew. The larger
  Bunny patch also warned on size and skew.

### Two-way ridge fitting (2026-12-31)

The previous fit measured only the distance of output triangle centroids
to the input. On member 12 several source vertices on a sharp ridge were
more than one requested edge away. Before fitting, the solver now queries
the output face bins for source vertices beyond 0.85 edges. Each nearby
face gets at most one target, the worst uncovered vertex assigned to it.
Up to six local passes minimize the larger of the centroid error and 0.8
times the target error. Positions are projected back to the input. A
fresh coverage pass still checks the full set of input vertices, triangle
centroids and protected crease samples.

The automatic benchmark on member 12 produced 392,600 quads, Euler
characteristic two, eight irregular vertices and no triangles or boundary.
All six processes used the one-eighth proxy without recovery and returned
`4fb21950c7ae4f03`. Minimum and mean scaled Jacobians stayed at 0.487541
and 0.828737. Minimum corner Jacobian was 0.806949 and mean angle
deviation was 0.268900 degrees.

| Sample distance in requested edges | Previous maximum | New maximum | Limit |
| --- | ---: | ---: | ---: |
| Input to output | 1.097441 | 0.999149 | 1.10 |
| Output to input | 0.795352 | 0.799005 | 0.85 |
| Creases | 0.929377 | 0.866073 | 1.00 |

The five strict Release runs took 32.675, 31.826, 31.403, 30.156 and
33.365 seconds wall. At 31.826 seconds median and 201,168 KiB peak
(196.45 MiB), the run passed the stretch target and the research memory
target. It missed the 20-second research target. Other compiler jobs
shared the four CPU threads throughout the benchmark.

All 27 focused strict C11 tests passed. The basic, degenerate, API,
memory and closed tests passed under ASan and UBSan with leak detection.
The strict WebAssembly build passed all 231 smoke checks.

### Full-resolution memory and release validation (2026-12-31)

The full-resolution orientation solve now refines the graph separators
for Hermitian systems with at least 131,072 unknowns. Each move preserves
separation without enlarging the separator. The factor on Fumane member
12 dropped from 32,029,650 to 27,102,035 complex entries. The lattice
solve retains the original ordering. Refining both orders changed the
selected map, reduced the minimum corner Jacobian to 0.797461 and raised
the maximum input distance to 1.235721. That variant failed the existing
quality gates.

After symbolic factorization, the consuming solver packs the lower
triangle in reverse elimination order. It releases the original CSR
matrix and shrinks the packed buffer as factorization advances. If the
temporary packing allocation fails, it can still read the original CSR
rows. For the lattice, only rotated seams introduce imaginary coefficients.
Marking the affected columns and their elimination-tree ancestors lets
the remaining columns store one double per entry. Both coordinates of
the right-hand side still use double precision.

The same strict C11 Release driver ran the complete 1,035,026-triangle
input with `FQ_PROXY=0 FQ_PROFILE=1`, `--off-stdin --distance` and the
2 GiB virtual-memory guard. GNU time measured the whole process.

| Direct solve | Peak KiB | Peak MiB | Mesh hash |
| --- | ---: | ---: | --- |
| Before the solver changes | 734,508 | 717.29 | `211a24e2d4ae2898` |
| Streamed rows only | 724,180 | 707.21 | `211a24e2d4ae2898` |
| Orientation refinement and compact lattice columns | 572,652 | 559.23 | `211a24e2d4ae2898` |

The final run saved 158.06 MiB (22.0%). All non-timing, non-memory fields
matched, including 392,478 quads, zero triangles or boundary edges, Euler
characteristic two and eight irregular vertices. Minimum and mean scaled
Jacobians were 0.480320 and 0.824961. Minimum corner Jacobian was 0.853812.
Maximum input, output and crease distances were 1.033509, 0.798264 and
0.927408 edge lengths. Wall times were 130.62 s before and 245.65 s
after, with substantial changes in concurrent test and compiler load.
These individual runs measure memory and fidelity. They cannot establish
a speed change.

#### Release checks

Strict C11 Release, Release with LightRT and TinyVDB disabled, and
Release with both enabled each passed 268 of 268 CTest cases. The two
cache tests ran separately in each configuration. The executable hashes
matched the final builds and the combined test names matched the CTest
manifests. All three builds and the sanitizer build were warning-free.

The new sparse factor regression solves disconnected grids with a known
complex solution and a few rotated edges. It exercises both orderings
above the 131,072-unknown threshold. With the original order, the packed
and full complex solves agree exactly. Both orders recover the known
solution to within 1e-12. A separate local test used linker wrappers to
deny the row buffer allocation, then to deny every shrinking reallocation.
Both cases preserved the solution and released the input arrays.

All 27 remeshing, cross-field and sparse factor tests passed under ASan
and UBSan with leak detection. The sanitized automatic run on member 12
used the one-eighth proxy without recovery and reproduced the mesh hash
and all six distance statistics. The strict C11 WebAssembly build passed
all 231 smoke checks. Lean 4.37.1 checked all 22 formalization files and
both generated C tables matched.

All 960 generated rows were byte-identical with timing disabled. The
408 jagged-boundary cases raised no flags. Excluding memory and time,
all 768 external comparisons matched the prior results. These included
732 small Fumane patches, 15 larger cuts, three small intact scans and
18 CAD fixtures. One CAD fixture still returned the same validation
error. These comparisons check for regressions and include cases with
existing quality warnings.

Three more automatic runs reproduced the earlier route, hash and sampled
distances. On member 446 the screen skipped the proxy and peak RSS fell
from 618,964 to 479,600 KiB. Its sharp-feature error remains. Member 611
rejected the proxy and recovered through the direct path, with peak RSS
down from 282,288 to 222,404 KiB. The mixed scene with member 304 and
an open square accepted the proxy on the closed component.

#### Final automatic benchmark

With the other GeomLib checks finished, the four-thread CPU-only
benchmark on member 12 took 26.828, 19.920, 21.297, 19.590 and 21.088 s.
The **21.088 s median** and **196.64 MiB maximum timed RSS** (201,356 KiB)
passed the 35 s and 400 MiB stretch target. The one-minute host load
average fell from 11.48 to 8.26 over the run. All five runs and the
separate distance check used the one-eighth proxy without recovery,
returning 392,600 quads and hash `4fb21950c7ae4f03`. All topology,
density, shape and distance gates passed. The maximum input, output and
crease distances were unchanged at 0.999149, 0.799005 and 0.866073.

#### Optional performance follow-up

Consistent sub-20-second processing on the automatic path is an optional
research task. It is outside the release criteria. Keep the four-thread
CPU-only setup, five timed runs, separate distance run and current
quality gates. Record concurrent load when reporting a timing change.

### Handle coverage, CAD repair and scan performance (2026-12-31)

#### Closed surfaces

A periodic map on a genus-one input can reproduce the Euler characteristic
while concentrating nearly all the grid on a small handle. Compare the
polished area with the input area. Below half, discard the map and retry
with seven positive and seven negative unit cones. The placement solver
now carries each cone's sign as it moves and accounts for opposite signs
in the interaction energy and loop periods. Preserve the ordinary solve
for small targets. Four coarse torus rows regressed when the retry was
allowed without enough room for the 14 singularities.

For large direct field meshes with moderate corner distortion, refresh
the reverse-distance targets during ridge fitting. In addition to the
tangent directions, sample along the three coordinate axes to reach
steep features. Project every trial to the source and check all incident
faces. The automatic proxy still uses its original limits.

| Fumane member | 717 | 446 |
| --- | ---: | ---: |
| Triangles | 400,000 | 868,042 |
| Requested / actual quads | 154,685 / 154,861 | 326,913 / 326,666 |
| Euler characteristic | 0 | 4 |
| Minimum scaled Jacobian | 0.402931 | 0.238741 |
| Minimum corner Jacobian | 0.225283 | 0.500394 |
| Previous maximum input distance | 288.660632 | 3.356562 |
| Maximum input distance | 0.907226 | 0.845649 |
| Maximum output distance | 0.639657 | 0.638537 |
| Maximum crease distance | 0.840723 | 0.845486 |

Both whole scenes have zero triangles and no boundary edges in the
output. On 446 the minimum corner Jacobian fell from 0.528568 while
the scaled minimum held. Distances are sampled in requested edge lengths.
Neither result is a proxy benchmark.

#### CAD

The original row 11 has one triangle stored three times, twice in one
winding and once reversed. The field driver retains a majority winding
for stacked duplicates and keeps both sides of a balanced pair. Ordinary
duplicate removal keeps its existing orientation-sensitive behavior.
The repaired mesh has 704 triangles. A separate run with the redundant
faces removed before import returned the same hash, `f3b7ebb06f260a43`.
Its Euler characteristic is -22. Comparing directly to the nonmanifold
706-triangle soup still produces topology and boundary warnings.

The last grid search on small axis-aligned components now varies all
three pitches independently. Candidates must pass the count, shape,
topology and volume tests, plus source-vertex and output-centroid checks.
Extra CAD row 1 dropped from 2,562 to 1,648 quads, still above 619
requested. Maximum input, output and crease distances rose from
0.049523, 0.078759 and 0.058702 to 0.728916, 0.405478 and 0.860148.
The other 16 CAD rows matched the previous results excluding time and
memory. All 18 runs return meshes. Ten still miss size and scaled
Jacobian checks, including the repaired case.

#### Large Stanford scans

MIQ now finds the nearest deficit by searching from the surplus vertex.
Finishing the first matching breadth-first layer preserves the source
tie break. The cycle search reuses the spanning tree, caches lengths and
screens candidates using tree path sums. Contenders still use the full
cycle calculation. The old and new MIQ direction arrays agreed byte for
byte on two 2,048-triangle patches and the 10,000-triangle Armadillo.

Both intact inputs had previously reached the 150-second timeout under
load. In the shared validation run Armadillo took 64.93 seconds wall
including distance sampling. Both lattice attempts failed. Pairing gave
174,008 quads with Euler characteristic two and maximum input distance
0.448884. The minimum scaled and corner Jacobians were 0.000015 and
-0.689975. The shape and skew warnings remain.

Bunny took 6.09 seconds wall including sampling. A stricter match with
the rim locked produced 27,489 quads for 26,417 requested. It preserved
all five loops and all sharp corners, with 99.3% area coverage and no
reported boundary gap. Minimum scaled and corner Jacobians were 0.226
and 0.23. Maximum input and output distances were 0.492244 and 0.274232.
The four CPU threads were shared, so these times establish completion
under the previous timeout. They are single observations.

#### Checks for the scan changes

All 27 focused strict C11 tests passed. The complete 960-row generated
sweep matched the previous solver byte for byte after the coarse torus
guard. All 231 WebAssembly smoke checks passed. Eight focused ASan and
UBSan tests passed with leak detection on the build preceding the
coarse-target guard. The automatic distance run on the million-triangle
member 12 retained 392,600 quads, hash `4fb21950c7ae4f03` and all six
sampled distances without fallback. This was a single validation run.

### Closed pairing retries and scan density

The full-resolution reference after fitting and choosing diagonals had
64 Armadillo quads below the 0.2 corner threshold. The worst face had
one vertex incident to two quads and three vertices incident to four
each. Its corner score was -0.167034. Normal probes and extra fitting
sweeps each reproduced the original hash. A fresh match with tighter
angle constraints changed connectivity and cleared the dent. Only large
closed pairings with a poor Jacobian go through this second solve. The
candidate must validate, retain the Euler characteristic, have no rim,
meet the count and shape limits and pass sampled distance checks.

| Armadillo | Before retry | After retry |
| --- | ---: | ---: |
| Quads for 138,353 requested | 174,008 | 153,536 |
| Minimum scaled Jacobian | 0.276987 | 0.259100 |
| Minimum corner Jacobian | -0.167034 | 0.305932 |
| Mean angle deviation | 9.593091 | 9.790442 |
| Irregular vertices | 20,909 | 27,585 |
| Maximum input distance | 0.453733 | 0.452384 |
| Maximum output distance | 0.362682 | 0.353604 |
| Maximum crease distance | 0.453733 | 0.452384 |

For small closed mechanical parts the repair first tries the existing
block search. An oversized pairing with a poor Jacobian can then retry
edge collapse along creases. Both trials retain the original dihedral
threshold. A trial must reduce the count, improve both minimum Jacobians
and angle deviation, retain the mean scaled Jacobian or improve it,
and pass topology and distance checks. Sample all source triangle edges
for this check. An oversized grid now skips to the next pitch instead
of terminating the search. That change alone reproduced all 18 CAD
rows excluding time and memory.

On CAD row 5 the 1,412 input triangles give a mean edge of 5.852 model
units. Of 803 edges with a dihedral above 45 degrees, 739 are shorter
than that length. The bounding box measures 10 by 17.91 by 39.5 units.
A uniform pitch near the requested length leaves fewer than two cells
across the narrow dimension on a part with Euler characteristic -20.

The stricter scan pairing returns Armadillo hash `1f3aee38de840dd5`.
The two pairing attempts add work. One run took 41.51 seconds wall
including distance checks. The stricter match raises the number of
irregular vertices and reduces the minimum scaled Jacobian while keeping
it above the threshold. Bunny retained hash `eeac79f948b9acd5`.

For CAD, preserve the dihedral feature threshold and permit collapse along
a crease at turns below 45 degrees, subject to the existing link and
orientation checks. Require a smaller all-quad result with the same Euler
characteristic and no boundary, improved minimum scaled and corner
Jacobians, equal or better mean scaled Jacobian and lower mean angular
error. Check each output triangle centroid against the input and sample
the source vertices, triangle centers and all edge midpoints in reverse.
Retain the original if any test fails. A second trial at three times the
requested pitch added no accepted results on the 18 rows and was removed.

| CAD row | Requested | Before | After | Minimum scaled | Minimum corner | Maximum input error before and after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 322 | 1,028 | 934 | 0.266553 | 0.268235 | 0.259553 to 0.879209 |
| 5 | 92 | 1,516 | 1,372 | 0.009570 | 0.011693 | 0.076596 to 0.517752 |
| 9 | 291 | 1,412 | 1,372 | 0.286192 | 0.283649 | 0.095875 to 0.779102 |

Rows 3 and 9 cleared both Jacobian warnings. Row 5 still has poor
elements. The other 15 rows matched their previous mesh hashes.
Across 18 inputs, ten size warnings, eight scaled Jacobian warnings,
seven corner warnings and nine skew warnings remain. The largest
source errors on the three changed rows coincide with crease errors.
The pitch increase costs feature fidelity even though the measured
distances stay within the existing limits.

The final strict Release executable reproduced the scan and CAD
measurements above. All 960 generated cases matched the pre-retry
baseline byte for byte with timing off. The focused strict C11 suite
passed 27/27, including the closed shell and open boundary tests.

## UV atlas and texture baking (2026-12-31)

Goal: take a clean mesh to a low-poly mesh with UVs and baked maps. `tools/asset_bench`
measures atlases on generated shapes, `tests/asset_fixtures.h` holds the shapes and an
independent UV check. `stretch99`: 99% of the area is stretched less than this (largest of
s1 and 1/s2 at one common scale). `cover` is true UV area, not chart boxes.

### Baseline at cbe4bc2

LSCM charts packed with MaxRects, 1024 texels. `normals` is the default segmentation.

| Shape | Mode | Triangles | Charts | Seam / diagonal | stretch99 | Mirrored | Overlapping texels | Cover | Time |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| bevel_box | normals | 44 | 6 | 6.56 | 1.13 | 0 | 0 | 58.8% | 0.00 s |
| genus2 | normals | 9,152 | 71 | 19.04 | 1.58 | 0 | 0 | 37.1% | 0.03 s |
| shell | normals | 30,984 | 56 | 14.22 | 127 | 5,833 | 0 | 47.5% | 0.20 s |
| scan_patch | normals | 7,304 | 57 | 6.92 | 1.53 | 0 | 0 | 30.8% | 0.03 s |
| blob | normals | 17,224 | 24 | 8.42 | 1.16 | 0 | 0 | 46.9% | 0.07 s |
| noisy_blob | normals | 32,722 | 335 | 36.13 | > 1e6 | 10,688 | 4,442 | 14.1% | 0.30 s |
| noisy_blob | planar | 32,722 | 495 | 52.60 | 149 | 2,804 | 1,209 | 30.7% | 0.48 s |
| noisy_fine | normals | 133,182 | 510 | 46.74 | > 1e6 | 48,031 | 22,209 | 22.5% | 2.19 s |

Noisy shapes fragment, collapse and overlap. Mirrored counts include whole charts that the
harmonic fallback turned over.

### Charts under a stretch limit, SLIM maps, packed shapes

`geomlib_atlas_params_quality()`, 1024 texels, 4 texels of padding, stretch limit 2. No shape
has mirrored triangles, overlapping texels or charts closer than the padding.

| Shape | Charts | Seam / diagonal | stretch99 | Cover | Time |
|---|---:|---:|---:|---:|---:|
| bevel_box | 4 | 5.54 | 1.03 | 63.5% | 0.25 s |
| genus2 | 5 | 7.79 | 1.32 | 38.0% | 0.69 s |
| shell | 2 | 3.68 | 1.68 | 51.3% | 2.38 s |
| scan_patch | 1 | 0.00 | 1.11 | 64.0% | 0.14 s |
| blob | 2 | 2.26 | 1.50 | 54.3% | 1.35 s |
| noisy_blob | 2 | 6.36 | 1.42 | 49.2% | 5.61 s |
| noisy_fine | 12 | 17.27 | 1.34 | 46.0% | 64.06 s |

Fewer charts, shorter seams and more cover than the baseline on every shape. The cost is time:
5 to 30 times the default on dense meshes, mostly trial maps of large charts. Open: genus2
gains only 0.9 points of cover, and tubes need two charts because charts have no inner seams.

Negative: starting SLIM again from the Tutte map when a trial failed never saved a chart.

### Baking

Noisy blob, 31,030 triangles, to a quad mesh of 2,206 triangles, 512 texels: 2 charts, no
misses. Normals differ from the source by 6.89 degrees without the map, 0.27 with it.

## Repair of broken meshes (2027-01-01)

Goal: a closed, oriented, manifold mesh without self-intersections from generated or scanned
input. `tests/broken_fixtures.h` holds ten broken shapes and an independent check;
`asset_bench --repair` measures.

### Baseline at fde9b98

`mesh` is `geomlib_repair_mesh` with hole filling, `wrap` is `geomlib_alpha_wrap` at 128.
Good is one part, the wanted Euler characteristic and no defect. No shape gets there.

| Shape | mesh: parts | open edges | crossing pairs | wrap: parts (volume), time |
|---|---:|---:|---:|---|
| overlap | 2 | 0 | 406 | 4 (0.55 of 2.3), 8.3 s |
| hidden | 3 | 0 | 0 | 6 (0.92 of 4.2), 8.2 s |
| double_wall | 2 | 0 | 0 | 2, 9.0 s |
| flipped | 1, inside out | 0 | 0 | 2 (0.77 of 4.2), 9.9 s |
| gaps | 8 | 1,236 | 0 | 2, 9.9 s |
| tjunctions | 1 | 112 | 188 | 2, 0.8 s |
| holes | 1 | 212 | 0 | 1, Euler -4, 9.8 s |
| crumbs | 31 | 0 | 9 | 10, 8.8 s |
| handle | 2 | 0 | 76 | 6, 9.4 s |
| cad | 3 | 0 | 40 | 8, 2.0 s |

The wrap has an inner shell on nearly every shape, so its volume is that of a thin skin.

### Results

`geomlib_make_clean_mesh` (surface repair, 64-cell grid if needed, isotropic remesh with
target 0.15 and error 0.005) returns every shape clean, with the wanted parts and Euler
characteristic. Only overlap, handle and cad, whose parts cross, use the grid.

| Volumetric repair, 4 threads, about 100,000 triangles | Time | Working memory |
|---|---:|---:|
| wrap, 256 cells (target: 10 s) | 6.0 s | 47.8 MiB |
| winding, 256 cells | 6.3 s | 28.0 MiB |
| wrap, 512 cells (target: 1 GiB) | 19.6 s | 191 MiB |
| winding, 512 cells | 25.3 s | 118 MiB |

- **Remesh**, torus of radii 1 and 0.25: asked for an error of 0.01 it reaches 0.0070 with
  2,596 faces; asked for 0.002, 0.0017 with 13,648. Smallest angle 29 degrees or more.
- **End to end**: broken blob, 67,524 faces after cleaning, 2,378 after quads, 2 charts, no
  overlaps, no bake misses.
- **Box edges**: off by at most 0.014 cells on five of six grids. At 48 cells one corner
  tip that no grid line passes is cut by 0.155 cells, above the target of 0.1. Letting sharp
  vertices leave their cell by a whole cell instead of a half changed nothing.
- **Found on the way**: faces hanging by a corner became flat pillows when holes were filled,
  and rims that touch themselves crossed after remeshing. Both are fixed in surface repair.
  It can still leave crossing fills on coarse rims (a ball of 4,132 faces: 2 pairs); the grid
  then takes over.
- **Changes to the plan**: hash sets of nodes and cells instead of 8x8x8 blocks. Instead of
  projecting back to the input, vertices are placed from the input's own faces and backed off
  where faces cross.

## Surfaces from points and splats (2027-01-01)

Goal: a closed, manifold mesh from scanned points or Gaussian splats, ready for cleaning, atlas
and bake. `tests/scan_fixtures.h` samples shapes with an exact distance; `asset_bench --scan`
measures. PLY and GLB go through `scripts/convert_asset.py`; reading them in C is deferred.

### Baseline at c14c431

20,000 points per shape, estimated normals, 64 cells, distances in cells. `poisson` is
`geomlib_reconstruct_poisson`, `cubes` the marching cubes of `geomlib_reconstruct_surface`.

| Shape and capture | poisson | cubes |
|---|---|---|
| ball, even | mean 0.01, right | mean 0.01, right |
| ball, uneven | mean 2.65, worst 18 | mean 0.01, right |
| torus, uneven | hole lost, 33 cells of it missing | mean 0.02, right |
| pair, uneven | one ball lost | mean 0.02, right |
| ball, noise | mean 0.06, right | 81 parts instead of 1 |
| box, outliers | mean 0.18, right | 71 parts, 46 s |
| plate, even | 222 open edges | 2 parts instead of 1 |
| plate, sheets | 258 open edges, Euler -24 | 28 parts |
| box, splats | mean 2.5, Euler -2 | not measured |
| plate, splats | mean 0.52, 5 cells off at worst | not measured |

The converter takes 6.9 s and 865 MB for a million splats with all their color terms.

### Preparation and screened Poisson

Same clouds, estimated normals, `min_cell` 3 times the reported noise, screening 1 for noise and
splats, else 4. All 40 cases are closed, manifold, free of crossings, with the right parts and
Euler characteristic. Mean distance from the true shape with 64 cells, in shape units:

| Capture | screened, five shapes | `geomlib_reconstruct_poisson` |
|---|---|---|
| even | 0.0003 to 0.0011 | 0.0004 to 0.0087 |
| uneven | 0.0005 to 0.0017 | 0.0085 to 0.0911 |
| noise of 0.01 | 0.0018 to 0.0027 | 0.0014 to 0.0035 |
| splats | 0.0010 to 0.0020 | 0.0007 to 0.0035 |

- **Not met**: on ball, pair and torus with noise, and ball and pair as splats, the dense solver
  is closer by up to 0.0004, about a hundredth of a cell. It smooths more, which round shapes like.
- **A million points**, torus, depth 9, 4 threads: 12.9 s to prepare and 10.4 s to solve, 489 MB
  in all (targets: 60 s, 2 GiB). With noise 15.5 and 3.6 s, at depth 6.
- **Changes to the plan**: trilinear instead of quadratic elements, a 27 instead of 125 node
  stencil.
- **Found on the way**: the vote on the outside compared both sides of the surface, which says
  nothing; it passed by luck of the samples. It now adds them. Signs also twisted along rims of
  thin plates. Over 6 shapes, 5 captures and 15 samples each, 446 of 450 clouds now have 98 %
  of normals outward; the other four are a sharp pocket seen by few splats.
- Outliers that link up among themselves, and splat floaters that became groups of points,
  built junk surfaces. Both are dropped by how they fill space, and splats before sampling.

### One call, with colors

`geomlib_mesh_from_points` and `geomlib_mesh_from_splats`, 20,000 points or 15,000 splats, then
quads, atlas and a 256 texel color bake, on all five shapes: clean meshes with the right topology,
no UV overlaps, at most 0.007 % bake misses, baked colors within 0.0032 of the true ones on
average (allowed: 0.03).

### Real data

Public files, not kept in the repository: the ten raw range scans of the Stanford bunny joined by
their alignment, and from a public MIT-licensed set a splat capture, a colored cloud of a room,
and two photogrammetry meshes.

| Input | Result |
|---|---|
| bunny, 362,272 raw points | one closed part, 317,496 faces, 8 s; vertices of the reference mesh lie 0.03 mm away (median), 0.21 mm at 99 % |
| the same to low poly | 24,318 faces, 9 charts, no overlaps, no bake misses |
| splats of a shoe in a room, 105,144 | whole scene: a blob; cropped to the shoe, depth 8: detailed, but Euler -860; depth 6: Euler 4 in 4 parts, coarse |
| room, 1,561,688 points, trimmed | open sheets in 33 s; over 110 s before the fix below |
| open photogrammetry sheet in 158 patches | surface repair: one part, one rim; through the grid: a shell with hundreds of tunnels |
| scanned object with 351 crossings | clean through the grid, Euler -134 |

- **Fixed**: nearest-neighbor searches far from all points pruned by single planes and visited
  much of the tree: 1,288 us each for the vertices of the room, now 14 us with tight boxes per
  node. Same results to the bit, no more memory than before.
- **Added**: `crop` and `region`, as captures hold whole scenes.
- **Open**: small tunnels from noisy splats and from wrapping rough open sheets keep meshes from
  becoming low poly. Removing tunnels below a given size would fix both.

## Tunnels, textured simplification, exact cutting (2027-01-01)

Goal: noisy captures that can become low-poly, levels of detail that share a texture, and
crossing parts merged with their edges intact.

### Small tunnels and open scans

- `geomlib_remove_tunnels` cuts along short loops that do not split the surface. A ball with 50
  small rings returns to genus 0 in two rounds; a torus keeps its hole until asked.
- Real splats at depth 8, 350,516 faces, 477 tunnels (four threads):

  | Loops up to | Removed | Blocked | Time |
  |---|---|---|---|
  | 0.1 (10 cells) | 409 (86%) | 18 | 4.1 s |
  | 0.2 (20 cells) | 459 (96%) | 81 | 16.8 s |

  The target was 30 s. Testing the whole mesh for crossings after each pass took most of the
  first 20 and 49 s; now only faces near cuts are tested. Skipping vertices far from any tunnel
  gives the same result to the bit.
- The default for points is 10 cells, as 20 cells is about 6 across, which may be a wanted
  hole. So the 90% that was asked for needs 20 cells on that capture.
- A real mesh repaired through the grid: 62 of 69 tunnels removed (90%), then 28,104 faces, 82
  charts, no overlaps, 0.0013% misses.
- Remeshing was dropped because about 90 pairs of 150,000 faces crossed in tight folds.
  Smoothing around them clears all in one round on these files. In a slit narrower than twice
  `max_error` it does not help, and the remeshed result is dropped as before.
- The splat capture still is not low-poly: 151,874 faces and 1,991 charts at 0.1% error, since its
  surface is rough all over. No overlaps, 0.012% misses, one flipped UV face.
- `keep_open`: an open sheet of 158 patches stays one part with one rim, 15,090 faces, 25 charts.

### Simplification with UVs

- `geomlib_make_lods`: levels of detail whose vertices are a subset of the input, so a baked
  texture fits all of them. 109,000 faces to all levels in 1.1 s (target 10 s).
- Atlases of the fixtures at 50, 25 and 10% of the faces: no folds or overlaps, same charts,
  texture shift of at most 3.6 of 4 allowed texels. Mean color error at 10%, against plain
  simplification with UVs looked up afterwards:

  | Shape | Input | With UVs | Plain |
  |---|---|---|---|
  | Blob, 24,234 faces | 0.0020 | 0.0025 | 0.0411 |
  | Double torus, 16,416 | 0.0024 | 0.0035 | 0.0992 |
  | Shell, 30,984 | 0.0022 | 0.0024 | 0.0231 |
  | Open patch, 5,564 | 0.0011 | 0.0013 | 0.0013 |

- Price: mean distance to the surface is 15, 20 and 46% above `geomlib_decimate_qem` at 50, 25
  and 10% of the blob, as vertices stay where they are.
- The beveled box, 44 faces, keeps them all: every vertex is a corner.

### Exact cutting

- `geomlib_mesh_cut` and `geomlib_resolve_crossings`: crossing points as fractions of 512-bit
  integers, so nothing is decided by rounding. Boxes in ten positions (crossing, flush, touching,
  equal, nested) have the exact volume for all three operations.
- 20,000 random pairs, three in four on a coarse grid so that faces touch and coincide: all
  60,000 results closed, volumes add up to 2e-8, and 30 points each are on the right side by an
  independent solid angle sum. The test runs the first 1,000 (`GEOMLIB_CUT_TRIALS` for more).
- Two blobs of 118,400 faces: 1.4 to 1.6 s on one thread (target 10 s), 4,940 faces cut, no crossings.
- Negative: rounding to float makes faces cross again in 5.6% of the random results, where solids
  nearly touch. They are counted, and smoothed over in `geomlib_make_clean_mesh`.
- `allow_cut` there is off by default, unlike planned: an existing test wants crossing shapes to
  go through the grid. With it, the three shapes that needed the grid come out clean without it,
  the boxes with 124 faces. Decision (2027-01-02): keep `allow_cut` off by default and keep the
  pinned `test_clean_mesh` expectation of grid repair; callers that want exact cutting opt in.

### Optional smoothing before remeshing

- On the cropped splat capture at depth 8, remove tunnels up to 20 cells, then smooth the
  same 354,568-face surface. Use target length 2% and remeshing error 0.1% of each input
  diagonal, then a 2048 quality atlas. Distances below are from output vertices to the
  original post-tunnel triangles, as a percentage of the original diagonal. They include
  smoothing and remeshing and sample only one direction.

| Passes | Faces | Parts | Charts | Flips | RMS distance | p99 | Maximum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 151,874 | 3 | 1,991 | 1 | 0.00322 | 0.00003 | 0.16324 |
| 1 | 139,662 | 3 | 1,590 | 1 | 0.01288 | 0.03668 | 0.14435 |
| 2 | 135,288 | 2 | 1,617 | 0 | 0.02450 | 0.06566 | 0.16667 |
| 4 | 129,514 | 2 | 1,362 | 0 | 0.04500 | 0.10797 | 0.27331 |

- Try one pass for this capture. The top view still separates the laces that blend together
  at depth 6. The remeshed surface keeps Euler characteristic -26. All four results were
  clean without grid repair and had no UV overlaps. Smoothing stays off by default.
- Local orientation checks alone let sheets cross. Grid repair then produced 38 to 41
  components. Restoring vertices of intersecting faces avoided that fallback. The guarded
  one-pass filter took 8.8 s. Wall times for remeshing / atlas in pass order were 42.9 / 156,
  38.4 / 397, 40.5 / 297 and 20.9 / 145 s under varying concurrent load. These runs compare
  geometry only and do not establish a speedup.

### Packed UV winding

A sliver in a 347-face chart reversed at the page offset. Check the actual float transform,
try up to 32 smaller representable scales, then split and repack if necessary. On the one-pass
139,662-face reconstruction the chart count stays 1,590 and flips fall from one to zero with
zero overlaps. The small fixed-density regression fails before the fix and passes afterwards.

### Atlas solve time

 SLIM changes only the matrix values. Reuse the factor storage and ordering and recover the
 elimination tree from the first subdiagonal entries. The 139,662-face atlas took 88.5 s
 versus 112.7 s in the comparison run (118.2 s earlier), with bit-identical final UVs.
 Wall times vary with load. Sparse Cholesky, SLIM and atlas quality tests pass.

### Atlas cost profile on a comparable simplified mesh

The real capture scratch folder was gone, so `asset_bench --shape noisy_fine --mode
quality` (133,182 faces, comparable to the 139,662-face simplified mesh) was profiled
instead. Five runs (some with timing prints) took 61.6 to 62.3 s. Output stayed at 12
charts, seam 17.27, stretch99 1.34, cover 46.0%, zero flips, zero overlapping texels
and zero padding violations.

- Stage split (61.78 s total): segment 52.26 s (84.5%), parameterize 7.99 s (12.9%),
  normalize 0.005 s, bitmap pack 1.50 s (2.4%), winding/apply/stats 0.02 s.
- MERGE segmentation: growth 0.037 s, trim 0.006 s, merge loop 52.77 s over 2 rounds
  (92 parts, 88 joins). Only 11 trial maps ran: 3 passed and 8 failed, costing 52.75 s.
- Flatten calls: trial maps took 57.60 s SLIM + 8.42 s LSCM; final charts took 16.48 s
  SLIM + 2.64 s LSCM summed over four workers (7.8 s wall).
- SLIM internals over 53 calls and 292 iterations: Cholesky 46.30 s (15.32 s in 53
  initial factorizations, 31.35 s in 239 refactors), pattern build 6.25 s, solve 2.98 s,
  assemble 2.89 s; boundary, rest shapes and line search under 0.8 s.
- Rejected faster trial variants: 6 SLIM trial iterations took 32.87 s and 9 took
  42.03 s, but both produced 47 charts, seam 25.83 and cover 45.2% (still zero flips
  and overlaps). Raising the 9-iteration trial margin from 0.9 to 0.95 did not change
  the 47-chart result. The 12-iteration trials are needed for the merged charts to pass
  the boundary check. `test_atlas_quality`, `test_atlas` and `test_slim` pass.

### Smoothing small parts

At four passes, limiting components below 64 vertices to one pass preserves all three
remeshed parts and Euler -26 with 129,610 faces, 1,364 charts, no flips or overlaps, and visible
lace separation. The old four-pass result lost a part. The p99 distance to the original remains
0.108% of the diagonal, so one pass still suits closer fits. Three discarded trials modulating
the step by normal coherence raised chart counts to 2,161, 1,754 and 2,019 respectively.
The patch, island and open scan tests pass.

### Rounded cut outputs

On 20,000 pairs (60,000 operations), generated points retried at quarter, half and whole
grid steps reduced outputs with crossings from 3,375 to 2,582 (5.63% to 4.30%). The worst
normalized volume discrepancy stayed 1.9e-8. All closure and winding probes passed. Allowing
a relative volume change of 1e-6 instead of 1e-7 reduced the count to 2,463 but increased
the worst discrepancy to 2.1e-8. All six cut and cleanup checks pass.

### Sharp pocket normals

Limit the eight-neighbor average to unsigned axes within 30 degrees of the central splat.
All 90 splat clouds (six shapes, three densities, five seeds) exceed 98% outward normals,
including all 15 pocket captures, worst 98.94% versus 76.33%. Four failing cases are now
pinned. A 60 degree cutoff still missed one pocket, as did continuous squared-dot weighting.
Point preparation and end-to-end splat tests pass.

### Preserving regular loops

An opt-in circularity test protects the torus with a round cross section at a length limit
of 2.0 and cuts its flattened counterpart at the same limit. Size-only mode still removes
all 50 test rings. This is a geometric heuristic, so round defects may also survive and
narrow designed slots may still close. Tunnel and cleanup checks pass.

### Open scan orientation

For single-view scans without signed normals, pass the scanner position to choose one sign
per linked patch. The 5,000-point terrain test faces either scanner throughout. Running
asset_bench with trim 1.6 and target length 0.1 gives a disk with 136 boundary edges on both
sides, projected signed area -4.699 from below and +4.699 from above. Invalid viewpoints
are refused. A scan without a viewpoint or supplied signs remains ambiguous.

### Noisy splat axes

Always applying the 30-degree filter raised the real capture from 477 to 647 tunnels,
155,378 simplified faces and 2,199 charts. Only 42% of its adjacent axes agree within
30 degrees versus 86% to 94% for the pocket captures. Enable the cutoff at 75% agreement.
All 450 synthetic captures now have at least 98% outward normals. The real one-pass
reconstruction returns to 477 tunnels before cleanup, 139,662 faces after remeshing,
1,590 charts, zero flips and overlaps, and 0.0052% bake misses.

### Residual intersections

On the same 60,000 operations, bounded edge collapse lowered flagged outputs from 2,582 to
1,428 (2.38%). The worst volume discrepancy stayed 1.9e-8. Closure and winding checks passed.
The checked APIs reject residual crossings and keep the count. The detector now has an
explicit error path for failed searches. Eight focused topology, repair and cut tests pass.

#### Float crossing diagnostics

Baseline on the unmodified tree: 1,428 of 60,000 operations flagged after rounding
(2.38%), normalized volume error 1.9e-8, 930 touching outputs. The 20 first flagged
operations yielded 694 crossing pairs: 257 (37.0%) share no vertex, 420 (60.5%) share one
vertex, 17 (2.4%) share two vertices; 162 (23.3%) have nearly coplanar faces. Earliest
flagged cases: op 0 at trials 22, 24, 28, 80; op 1 at 22, 85, 414, 529; op 2 at 24, 28,
80, 153.

The guarded retry now keeps the valid trial with the fewest crossing pairs, then runs up
to 512 local evaluations per operation: internal diagonal flips inside one arrangement
cell, then one- or two-ULP nudges of generated crossing points. Every accepted move must
strictly lower the pair count and keep the same closure, part, crowded/pinched and 1e-7
relative-volume gates. On the same 60,000 operations flagged outputs fell from 1,428 to
1,401 (2.34%); the worst normalized volume error stayed 1.9e-8, 927 outputs touch along
edges, and closure, winding and volume additivity checks passed. The four baseline-flagged
cases cleared and pinned are trials 1430/1, 2594/2, 3545/2, and 9814/0. All four native
configuration builds were warning-free, the strict mesh_cut, clean_mesh and local groups
plus the ASan mesh_cut groups passed, and no gate was relaxed.

### Residual intersections, wider repair

- On the same 60,000 operations, allowing diagonal flips between nearly coplanar faces
  (normals within 1e-12) and searching generated-point nudges by magnitude up to eight
  ULPs reduced flagged outputs from 1,401 to 1,260 (2.10%), total crossing pairs in the
  first 2,000 trials from 1,648 to 1,321, and flagged cases there from 136 to 127. The
  worst normalized volume error stayed 1.9e-8, 927 outputs touch along edges, and closure,
  winding and volume additivity checks passed.
- Remaining crossings often involve faces whose vertices are all input vertices (132 of
  1,321 pairs in the first 2,000 trials), which the repair cannot move because input
  vertices keep their coordinates. Flipping or nudging cannot remove those residuals.
  Trial 81/0 and 529/1 cleared and are pinned in `test_local`.
- The 20,000-trial random run took 86.7 s versus 47.1 s before the wider search; the
  default 1,000-trial run and the other cut groups passed. A local edge-collapse pass was
  rejected: collapsing longer edges cleared 24 of 136 flagged cases in the first 2,000
  trials but changed geometry enough to fail the winding probe (trial 12,890/0), and
  limiting collapse to 1e-6 of the diagonal cleared only 2 cases.

### Multi-view scanner origins

`geomlib_prepare_params` now has `point_viewpoints`, one finite scanner origin per
input point, borrowed for the call. The group sign vote uses each point's own origin;
a uniform array matches `viewpoint` bitwise. On coarse multiscale clouds each coarse
point uses the origin of its nearest fine point. Supplying both `viewpoint` and
`point_viewpoints`, or a non-finite origin, is refused. AUTO still keeps supplied
normals. Tests cover rotated disconnected open patches facing opposite scanners and
noisy disconnected patches on the coarse path; the full `test_point_prepare` suite
passed on strict C11, the no-backend build and ASan/UBSan; `test_mesh_from_points`
and `test_screened_poisson` passed on strict. The default positive-dominant-axis
convention and the single viewpoint path are unchanged.

### Selective tunnel protection, exact box overlap

Protection previously tested the bounding box of the loop and its incident faces, so a
box in an empty corner of that box spared the cut. It now tests the incident triangles
with `geomlib_triangle_aabb_overlap` after the same bounding-box reject. A tilted torus
with a box in an empty AABB corner is cut; a box around one of two adjacent handles
leaves the other removable; a flattened irregular slot is protected by its box even with
`preserve_regular` on, and cut without the box; a protected handle survives
`geomlib_make_clean_mesh` remeshing with chi 0 while the unprotected one is cut before
remeshing. Non-finite boxes are refused. The tunnel tests passed on strict C11, the
no-backend build and ASan/UBSan; the cleanup tests passed on strict and no-backend.

### Selective tunnel protection

With two identical handles and regular-loop protection off, a box around the
left one kept its vertices bitwise unchanged and the right one was removed.
The tunnel, cleanup and open reconstruction checks passed. Two repeated
`--protect-tunnel` boxes also passed both scanner-side CLI checks on 5,000
terrain samples. Bounds include every face incident to the cut, so nearby
cuts may also be skipped. Protection applies only during tunnel removal.

### Default side for open sheets

After sign propagation, groups with area-weighted mean normal length above
0.75 use the positive dominant axis when the scanner position is absent.
The 5,000-point terrain faces up and has projected signed area +4.699 after
reconstruction. The vertical sheet faces +X in both input orders while AUTO
retains supplied -X normals. This convention depends on the coordinate frame.
All 450 synthetic captures retained at least 98% outward normals. All four
builds were warning-free. The 32-part quad sweep matched byte for byte and
none of the 408 seeds gained a flag.
