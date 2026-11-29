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

What remains is the numeric table, now known to be *mechanical*: `max|H|` is
`1.4591e-4` (four `nlinarith` cells certify it in seconds, verified), and each
`e(s_k)` value is exact rational arithmetic — at a grid point `s = k/N` the
arctan argument is `k/√q` with `q = 2N²-k²` an integer, and
`(k/√q)^(2n+1) = (k^(2n+1)/q^n)/√q` (`arctan_term_closed`), so every partial
sum is `R/√q` with `R` rational and `|e(s_k)| ≤ c` reduces to `lo² ≤ q ≤ hi²`
comparisons. Concretely: 4 `H`-cells plus ~46 grid values give
`|e| ≤ 1.947e-7 + L/(2N) < 1e-6` with `L = 7.30e-5`; the grid lemmas are a
generated table of `norm_num`-closable rational facts, not further mathematics.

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

This is a certified `arccos` evaluation engine. The remaining step toward a
sharp bound *for the mesh approximation itself* is a numeric interval
comparison of `g(x)` against these centers over a fine partition.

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

## Remaining step

The global bound on the *polynomial model itself* is `≤ 11/10`
(`G_error_anchor`, improving the earlier `< 2`). Tightening it to a small `ε`
needs a numeric interval comparison of `g(x)` against certified `Real.arccos`
enclosures over a fine partition of `[0, 1]`. The certified `arccos` evaluation
engine already exists in `ArctanEnclosure.lean`
(`arccos_enclosure_1e6_all`, `arccos_enclosure_3e6_all`: every `x ∈ [-1, 1]`
enclosed to `1e-6`, resp. `3e-6`); the reflection reduction,
`Real.arccos_le_arccos` monotonicity enclosure, and the interval-combination
lemma are in place.

`GLOBAL_ACOS.md` records a *measured* feasibility study of the remaining
partition step: the polynomial really is a `~2e-7` approximation of `arccos`,
but the error oscillates at that scale, so a partition is mandatory, and the
centered-interval radius shrinks only linearly in the cell count — reaching a
`1e-6` radius needs on the order of `10^5`–`10^6` kernel-checked evaluations.
That is a computational proof (generated data plus `decide`), a distinct and
sizable effort rather than a short lemma. The lemmas added above are the
endpoint/monotonicity scaffolding such a proof builds on.
