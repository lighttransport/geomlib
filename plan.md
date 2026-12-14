# Plan: seamless parameterization research (Track B)

Status: in progress.
- Phase 0: done. `tools/quad_compare/src/field_bench.cpp` + baseline table in
  `docs/contracts/quadremesh.md`.
- Phase 1, step 1: done. `geomlib_orientation_field_index` (exact quarter
  index, sums to 4*chi; tested on sphere/torus/cylinder) is the single source
  of truth for singularities.
- Phase 1, step 2: done in the MIQ stage (`geomlib_compute_orientation_field_miq`):
  cones at the largest-holonomy vertices, integer-flow repair, exact
  cycle-canceling integer solve (min-cost-flow certificate), convex lift.
  Sphere 73 -> 8 singular vertices (the minimum), torus 104 -> 0. Opt-in:
  intrinsic roughness is still higher than the power iteration.
- Exact seam-variable elimination: implemented and measured (condensed
  `S^T L S y = S^T (b - L T)` with chain resolution). The constrained optimum
  is folded: 75/224 flips on the sphere with a ~20-cell per-pair residual
  (chains compose the constraints, so individual pairs do not hold). Reverted.
- Closure (the extraction): not achieved. The field output is a valid manifold
  quad patch on all fixtures (plane included, via a Tutte fallback), but the
  seam is not closed and chi of the patch is not yet consistent. Every welding,
  rekeying and optimization variant was measured; the seam translations are
  the inconsistent part.
- Phases 2-6 (seamless atlas): not achieved. The seamless UV solve folds
  whenever the transitions are enforced.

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
