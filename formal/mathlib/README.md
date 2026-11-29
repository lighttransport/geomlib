# Mathlib workspace — global arccosine bounds

This directory is a **separate, optional** Lean development that depends on
Mathlib. It is deliberately outside the mathlib-free checked core
(`formal/GeomLibFormal/`) and is **not** run by `formal/check.sh`.

`GlobalAcos.lean` provides the first milestone of the global error-bound plan
(see `../GLOBAL_ACOS.md`):

- `CI` — sound centered-interval arithmetic (`mem_add`, `mem_mul`);
- `CI.horner` / `CI.horner_sound` — sound interval evaluation of a polynomial;
- the exact float32 arccosine polynomial factor `P` (`c0..c6`, `coeffs`, `P`);
- `P_pos`, `P_lt_two` — **global** positivity and `< 2` of `P` on `[0, 1]`;
- `g_bounds` — **global** range of `sqrt (1 - x) * P x` on `[0, 1]`;
- `G` / `G_error_reduction` — the full model with the `x < 0` reflection, and
  a proof that its error equals the error of `g` at `|x|` (via `Real.arccos_neg`);
- `arccos_mem`, `abs_sub_le_of_intervals` — monotonicity enclosure of
  `Real.arccos` and a generic interval error-combination lemma;
- `G_error_lt_two` — **global** bound `|G x - arccos x| < 2` on `[-1, 1]`;
- `g_error_anchor` / `G_error_anchor` — anchor-partition bound `≤ 11/10`
  (improving `<2`), using the exact `arccos` values `π/2, π/3, 0` at
  `0, 1/2, 1`, interval enclosures of `P` on each half, and rational
  `√(1/2)` bounds;
- `g_one`, `g_error_one`, `g_nonneg`, `sqrt_one_sub_antitone` — endpoint and
  monotonicity facts used as anchors when the final partition bound treats
  `x = 1` (where the `arccos` derivative is singular but the error is exactly
  `0`).

`GlobalAcosSharp.lean` attacks the `1e-6` bound in the regularized variable
`s = sqrt(1 - x)`, where the arccos singularity disappears. It proves the
structural half of a grid certificate:

- the **exact derivative identity** `e'(s) = H(s)/((2-s²)(R(s)+S(s)))`, from
  the polynomial factorization `H = (2-s²)(R-S)(R+S)` (`H_factor`, `S_sq`);
- `R(s) ≥ 1` on `[0,1]` (a degree-12 polynomial bound, `R_ge_one`), hence the
  denominator `R + S ≥ 2` (`den_ge_two`);
- the Lipschitz corollary `|e'| ≤ |H|` when the denominator is `≥ 1`
  (`eprime_abs_le`) and the exact anchors `e 0 = 0`, `e 1 = P 0 - π/2`
  (`e_zero`, `e_one`).

`GlobalAcosBound.lean` **closes** the `1e-6` bound as a whole-interval statement
in the regularized variable `s = sqrt(1 - x)`. It is `sorry`-free and proves:

- `HasDerivAt efn (R(s) − 2/√(2−s²)) s` and `Continuous efn` (`hasDerivAt_efn`,
  `continuous_efn`);
- `H_abs_le`: `|H(s)| ≤ 1.5e-4` on `[0,1]` (eight center-shifted `nlinarith`
  cells on `H(s) = (2−s²)R(s)² − 4`);
- `eprime_bound2`: `|e'(s)| ≤ 7.5e-5` (numerator `H`, denominator `≥ 2`);
- `efn_lipschitz`: `|e(y) − e(x)| ≤ 7.5e-5·|y−x|`, by the mean value theorem;
- `arccos_grid`: `arccos(1−(k/N)²) = 2·arctan(k/√(2N²−k²))`;
- per-node bounds `|efn(k/64)| ≤ 4e-7` for `k = 0..64`. Direct nodes (`z =
  k/√Q ≤ 1/2`) use the Maclaurin partial sum + geometric tail
  (`arctan_tail_bound`). Band nodes (`z > 1/2`, `Q = 2N²−k²`) use the π/4 shift
  `arctan z = π/4 + arctan w`, `w = (z−1)/(1+z)`, with `w` bracketed by rationals,
  the monotone `arctan`, and the alternating Taylor tail
  (`arctan_tail_abs`) — deliberately avoiding rationalising `w` into `ℚ(√Q)`,
  whose coefficients blow up (`r1 ~ 1e24` for the `k ≈ N` nodes);
- nearest-node interpolation (`exists_nearest`, `1/128` spacing) and

```
theorem efn_global_le : ∀ s, 0 ≤ s → s ≤ 1 → |efn s| ≤ 1/1000000
theorem g_arccos_global_le (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    |g x - Real.arccos x| ≤ 1/1000000
```

The grid tables are generated; the emitted values are plain rational literals
closed by `norm_num`/`nlinarith`.

These are proved for whole intervals, not sampled.

`ArcsinEnclosure.lean` proves the half-angle reduction

```
Real.arccos x = 2 * Real.arcsin (Real.sqrt ((1 - x) / 2))
```

for `x ∈ [-1, 1]`, and that on `[0, 1]` the reduced argument is `≤ 1/√2`, so the
arcsin Maclaurin series converges geometrically (ratio `≤ 1/2`). This is the
basis for a short certified `arcsin` enclosure with a proven remainder.

`ArctanEnclosure.lean` proves the **certified `arctan` tail bound**: for
`|z| ≤ 1/2`, the error after `N` Maclaurin terms is at most
`(1/2)·(1/4)^N / (1 − 1/4)` (`arctan_tail_bound`, built on the term bound
`term_abs_le`, `Real.hasSum_arctan`, and a geometric majorant via
`norm_tsum_le_tsum_norm` / `Summable.tsum_le_tsum`).

On top of that it proves:
- `arctan_reflect`: `arctan z = π/4 − arctan((1−z)/(1+z))` on `[0,1]`;
- `arccos_eq_two_mul_arctan`: `arccos x = 2·arctan(√((1−x)/(1+x)))` on `[0,1]`;
- `arccos_enclosure_1e6_all` (and `arccos_enclosure_3e6_all`): **for every
  `x ∈ [-1,1]`, `arccos x` is within `1e-6` (resp. `3e-6`) of an explicit
  computable center** — a global, whole-interval certified enclosure; `π` is
  bounded via `Real.pi_gt_d6`/`pi_lt_d6`.

This is a certified `arccos` evaluation engine. The sharp bound *for the mesh
approximation itself* is proved in `GlobalAcosBound.lean`
(`g_arccos_global_le`), built on this file.

## Building

The package pins Lean 4.36 and Mathlib v4.36 (matching `../lakefile.lean`):

```
cd formal/mathlib
lake exe cache get      # fetch precompiled Mathlib (large download)
lake build
```

Building Mathlib from source is very long; prefer the cache.

### Local validation note

On the machine where this was authored, a prebuilt Mathlib **v4.35.0** was
available and the file was type-checked through that environment:

```
cd <a-project-with-built-mathlib>
lake env lean /path/to/geomlib/formal/mathlib/GlobalAcos.lean
```

The file uses only API that is stable across v4.35/v4.36 (`Real.arccos`,
`abs_mul`, `mul_le_mul`, `Real.sqrt_le_iff`, …). Building the pinned v4.36
workspace above is the authoritative check.

## The global `1e-6` bound

The `11/10` whole-interval bound (`G_error_anchor`) is superseded for the
*sharp* question by `GlobalAcosBound.lean`, which proves

```
g_arccos_global_le : ∀ x ∈ [0,1], |g x - Real.arccos x| ≤ 1/1000000
```

whole-interval and `sorry`-free. It is **not** a dense-`decide` sampling of up
to a million points: it is a real-analytic Lipschitz argument on the exact
derivative `e'(s) = H(s)/((2-s²)(R(s)+S(s)))`, bounding `|e'| ≤ 7.5e-5` and
pinning `|e|` on a 65-point grid whose per-node values are exact rational
arithmetic, then interpolating. The per-node tables are generated; see the
`GlobalAcosBound.lean` header and `GLOBAL_ACOS.md`.
