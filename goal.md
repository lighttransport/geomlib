# Goal: Harden P5 quad-remesh quality and robustness

**Budget:** 8 hours wall-clock (`max_duration_seconds: 28800`).

**Starting point:** repository `main` at `17c0d12` (P5 opt-in via
`geomlib_quadremesh_params.field_p5` / `use_miq`; default pairing path stays
default; working tree clean).

## Objective

Improve confidence and robustness of the opt-in P5 quad-remeshing path by
covering the remaining quality/robustness gaps with deterministic procedural
fixtures, fixing any correctness or robustness defects those tests expose, and
documenting any explicitly unsupported behavior. Preserve existing behavior
and quality gates; do not weaken validation to make cases pass.

## Required coverage and checks

1. **Closed curved/large/rough meshes**
   - Add closed fixtures beyond the existing sphere-64x32, rough sphere-32x16,
     torus-64x32, cube, and genus-2 rows: higher-resolution and perturbed/noisy
     spheres, stronger curvature/bump variation, and a higher-resolution closed
     genus-0 mesh.
   - Verify P5 (field and, where applicable, MIQ) remains closed, manifold,
     all-quad, has the expected Euler characteristic, irregular-vertex count
     equals cone count, minimum scaled Jacobian > 0.2, and mean scaled Jacobian
     is not worse than the pairing path. Record deterministic thresholds rather
     than relying on an exact quad count or layout.

2. **Hard genus > 0 fixtures**
   - Add higher-resolution genus-2 and a differently shaped/perturbed genus-2
     (or another handle-body fixture if stable and fast) to exercise the
     cone-spanning disk cut graph.
   - Verify `chi = -2`, closed manifold all-quad output, irregular count equals
     cone count, manifold validation, and Jacobian gates. Keep fixtures fast
     enough for the normal unit-test target.

3. **Open/boundary cases**
   - Expand beyond the current plane/cylinder/disk coverage: multiple boundary
     components or an annulus/cylinder-like open surface with multiple loops;
     a disk with an interior cone; boundary-adjacent cones; and boundary
     vertices on the cut graph.
   - Verify valid manifold all-quad output, expected boundary-loop/Euler
     behavior, no non-manifold edges, and quality non-regression where the P5
     path is valid. For inputs where P5 explicitly declines/falls back, assert
     the documented safe behavior rather than accepting invalid output.

4. **Degenerate and topology edge cases**
   - Cover sliver/thin triangles, very small triangle counts, disconnected
     components, mixed boundary inputs, and non-manifold inputs.
   - Non-manifold/invalid inputs must be rejected or safely handled according
     to the existing contract; never emit invalid quad output or crash.
   - Keep default-path behavior unchanged on these fixtures.

5. **Transform invariance**
   - Extend rotated / uniformly scaled / translated coverage from the current
     small sphere and torus to genus-2 and at least one larger closed fixture
     and one open fixture.
   - Check topology, manifoldness, cone/irregular count, and quality gates under
     transforms; avoid brittle exact-output comparisons.

6. **Determinism and memory behavior**
   - Add repeated-run determinism checks for representative closed, open, and
     genus-2 P5 fixtures (and MIQ where enabled), asserting identical validated
     topology/quality and deterministic output for identical inputs.
   - Exercise larger/rough fixtures through the existing allocation paths; look
     for leaks or unbounded growth (e.g. under sanitizers/valgrind if available)
     and keep runtime reasonable for ctest. Do not add memory limits that make
     the suite flaky.

7. **Opt-in API regression coverage**
   - Ensure tests and docs exercise `geomlib_quadremesh_params.field_p5` and
     `use_miq` combinations on representative closed/open/genus-0/genus-2
     fixtures, and confirm default (`field_p5 = 0`) output/behavior is unchanged.
   - Update `docs/contracts/quadremesh.md` and `plan.md` (and public API docs if
     needed) with the expanded coverage, fixed defects, and any remaining
     unsupported/degenerate limitations.

## Implementation constraints

- Use deterministic procedural meshes generated in tests/bench harness; no
  large binary assets or external dependencies.
- Follow existing test structure in `tests/test_quadremesh.cpp` and benchmark
  fixtures in `tools/quad_compare/src/field_bench.cpp`.
- Fix root causes of robustness defects while preserving the default pairing
  path and existing P5 quality/topology guarantees. Do not merely skip failing
  fixtures; either fix them or assert/document the explicit safe rejection or
  fallback contract.
- Maintain strict C11 compatibility and warning-free compilation of touched C
  code. Keep tests deterministic and within reasonable ctest runtime.
- Local commits only. Do not push without completing the repository push audit
  and receiving explicit user approval.

## Suggested 8-hour timebox

- **0:00-1:00** — Inventory existing fixtures/tests, reproduce baseline, define
  deterministic fixture generators and acceptance helpers.
- **1:00-3:00** — Closed/curved/rough high-resolution fixtures and genus > 0
  robustness; fix exposed defects.
- **3:00-4:30** — Open/boundary, multiple-loop and interior-cone cases; fix or
  document safe fallbacks.
- **4:30-5:45** — Degenerate/topology edge cases and non-manifold rejection.
- **5:45-6:45** — Transform invariance, determinism, and memory checks.
- **6:45-7:30** — Opt-in API/default-path regression tests; update docs and
  plan.
- **7:30-8:00** — Full strict build, `test_quadremesh`, full ctest, review diff,
  make local commits, and summarize findings/limitations.

## Completion criteria

- New deterministic regression coverage exists for every item above, with
  clear pass/fail assertions and no flaky or tolerance-free exact-output checks.
- Any defects found are fixed with root-cause changes, or explicitly documented
  as unsupported with safe rejection/fallback behavior.
- Strict C11 build succeeds warning-free; `test_quadremesh` and the full ctest
  suite pass.
- `field_bench --p5 --time` (or the relevant expanded harness mode) reports
  quality/topology gates still passing on the existing matrix; default path
  remains unchanged.
- `docs/contracts/quadremesh.md` and `plan.md` reflect the new coverage and any
  remaining limitations.
- Work is committed locally with a clean working tree; nothing is pushed.
- Final report lists fixtures added, defects fixed, measurements/quality
  results, and remaining known limitations.
