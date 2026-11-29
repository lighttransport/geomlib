# Global arccosine error bound — status and plan

## What is verified today (core Lean, mathlib-free)

- `GeomLibFormal/TangentApprox.lean`: the float32 arccosine approximation
  `fastAcos` is within `1e-6` of `Float32.acos` on dense grids of 20 001,
  100 001 and **1 000 001** points (`decide +native`), plus endpoint, clamp,
  range and reflection identities.
- `GeomLibFormal/TangentAlgebra.lean`: the whole tangent algebra is proved for
  **all integers** (UV gradients, Gram–Schmidt, cross product).
- `formal/gen_tangent_acos.lean` emits
  `include/geomlib/generated/tangent_acos_table.h`; `tests/test_tangent.cpp`
  reproduces all 2049 entries **bit-for-bit**, and a 200 001-point scan against
  `acosf` observes a maximum error of `4.77e-7`.

### Mathlib workspace (optional) — first two milestones done

`formal/mathlib/GlobalAcos.lean` (separate, Mathlib-dependent, not run by
`check.sh`) implements the verified interval foundation and proves, globally:

- `CI` — sound centered-interval arithmetic (`mem_add`, `mem_mul`);
- `CI.horner_sound` — sound interval-Horner polynomial evaluation;
- `P_pos`, `P_lt_two` — the polynomial factor `P` is positive and `< 2` on `[0,1]`;
- `g_bounds` — `sqrt (1 - x) * P x` has a global range on `[0,1]`;
- `G` / `G_error_reduction` — full model with the `x < 0` reflection, and that
  its error equals the error of `g` at `|x|` (via `Real.arccos_neg`);
- `arccos_mem`, `abs_sub_le_of_intervals` — `arccos` monotonicity enclosure and
  a generic interval error-combination lemma;
- `G_error_lt_two` — **global** `|G x - arccos x| < 2` on `[-1, 1]`;
- `g_error_anchor` / `G_error_anchor` — **global** `|G x - arccos x| ≤ 11/10`
  on `[-1, 1]`, sharpening `< 2` via an anchor partition at the exact values
  `arccos(1/2) = π/3` and `arccos(1) = 0`, interval enclosures of the polynomial
  factor on each half, and rational `√(1/2)` bounds.

These are whole-interval facts, not samples. Tightening `≤ 11/10` to a small
`ε` needs a numeric interval comparison of `g(x)` against certified `arccos`
enclosures on a fine partition; the certified `arccos` evaluation engine itself
is already proved in `ArctanEnclosure.lean` (`arccos_enclosure_1e6_all`,
`arccos_enclosure_3e6_all`), described below.

## Why a *global* proof is not expressible in the core

Core Lean (the toolchain the checked files use) has no `Real`, no
`Real.acos`, and no transcendental functions. The intended statement

    ∀ x ∈ [-1, 1], |fastAcos x - Real.acos x| ≤ 1e-6

cannot even be *stated* without mathlib. This is a deliberate design choice of
the repository: checked files are mathlib-free (`formal/GeomLibFormal/*.lean`
are run with plain `lean` by `formal/check.sh`).

Additional blocking finding: the core prelude (`Init`) and the shipped `Std`
library also lack `abs` and the generic ordered-ring lemmas (`abs_mul`,
`mul_le_mul`, `mul_le_mul_of_nonneg_left`, …); those live in Mathlib. So even
the *interval-arithmetic core* cannot be built in the checked mathlib-free files
without first reimplementing a sizeable ordered-algebra library. This makes the
global-bound development unambiguously a mathlib effort.

## Environment note

`formal/lakefile.lean` requires mathlib `v4.36.0`. The prebuilt mathlibs on
this machine are `v4.35.0`
(`tinyobjloader/formal/.lake/packages/mathlib`,
`tinyvdbio/lean/.lake/packages/mathlib`) and are version-incompatible.
Building mathlib `v4.36.0` from source is a large, long-running task.

## Design for a verified global bound (optional mathlib development)

A realistic route is a *verified interval certificate*, separating exact
computation from the analytic interface:

1. **Exact rational interval arithmetic** — `Interval := Rat × Rat` with
   kernel-checked soundness lemmas for `+`, `-`, `*`, and `sqrt` enclosures via
   `lo^2 ≤ z ≤ hi^2`.
2. **Partition** `[-1, 1]` into `N` subintervals. On each, enclose
   `(1 - x) * P(x)^2` with interval Horner evaluation; bound
   `sqrt (1 - |x|)` from the squared enclosure; reflect the sign branch with
   `pi - r`.
3. **Reference `acos`** — on `[x₀, x₁]`, use monotonicity
   (`acos x ∈ [acos x₁, acos x₀]`) together with rational endpoint enclosures
   produced by an independent high-precision generator (a *trusted analytic
   input*, exactly like golden vectors, but with global coverage rather than
   sampling).
4. **Cover** the partition and take the maximum interval width; conclude
   `|fastAcos x - acos x| ≤ ε` on the whole interval.

The only non-kernel-checked inputs are (3) the monotonicity of `Real.acos` and
the endpoint enclosures; everything else is exact rational arithmetic checked
by Lean. With mathlib, steps (1)–(4) can be stated against `Real.acos`.

Suggested location: `formal/mathlib/GlobalAcos.lean`, excluded from
`formal/check.sh` (which globs `formal/GeomLibFormal/*.lean`) and built only in
the optional mathlib workspace.

### Measured feasibility of steps (2)–(4)

A concrete numerical study (scripts simulated the exact `CI` arithmetic Lean
uses) shows why this is a sizable project rather than a small addition:

- The shipped `sqrt(1-x)·P(x)` really is a `~1e-7` approximation of `arccos`
  (max error `1.95e-7`, attained at `x = 0`), and in the regularised variable
  `s = sqrt(1-x)` the error is `s·h(s)` with `|h| ≤ 1.95e-7`; the residue
  `P(1) - sqrt(2) = 1.18e-7` sets the scale. So `1e-6` is a true statement
  about the polynomial — it is *not* an artifact of the table generator.
- But the error **oscillates** (`d/dx (g - arccos)` changes sign repeatedly at
  the `1e-7` scale): it is a minimax fit, so endpoint comparisons cannot bound
  it. A partition is genuinely required.
- The existing proof style (exact anchors plus range separation) converges only
  like `O(1/sqrt(N))`: `N = 1024` cells still give a bound of `4.4e-2`.
- The centered-interval radius of the degree-6 `P` over a cell is `O(1/N)`:
  `1.3e-4` at `N = 1024`. Reaching a `1e-6` radius by shrinking cells alone
  needs on the order of `10^5`–`10^6` kernel-checked Horner evaluations, plus a
  certified `arccos` enclosure per cell. That is a real computational proof
  (data generation + `decide`/`native_decide` over a dense table), not a short
  lemma.

### Status: the `1e-6` whole-interval bound is now **proved**

The `11/10` whole-interval bound is proved in closed form in the mathlib-free
core. The `1e-6` figure is also now a genuine whole-interval real-analytic
statement, proved in the mathlib workspace (`GlobalAcosBound.lean`):

```
theorem g_arccos_global_le (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    |g x - Real.arccos x| ≤ 1/1000000
```

and, in the regularised variable, `efn_global_le : ∀ s ∈ [0,1], |efn s| ≤ 1e-6`.
The proof is `sorry`-free and uses only kernel-checked `norm_num`/`nlinarith`/
`linear_combination` plus the Mathlib real-analysis library. Sketch:

* In `s = sqrt(1-x)` (so `x = 1-s²`), `e(s) = g(1-s²) - arccos(1-s²)`, whose
  derivative is `e'(s) = R(s) - 2/√(2-s²) = H(s)/((2-s²)(R(s)+S(s)))`.
* `|H| ≤ 1.5e-4` on `[0,1]` (eight center-shifted `nlinarith` cells) and the
  denominator is `≥ 2`, so `|e'| ≤ 7.5e-5`; by the mean value theorem `e` is
  `7.5e-5`-Lipschitz.
* On the `65`-point grid `k/64`, `|e(k/64)| ≤ 4e-7`. Direct nodes (`z = k/√Q ≤
  1/2`) use the Maclaurin partial sum and the geometric tail. The remaining
  ("band") nodes with `z > 1/2` use `arctan z = π/4 + arctan w`, `w = (z-1)/(1+z)`;
  `w` is bracketed by rationals, `arctan` is monotone, and the alternating tail
  of the Taylor series of `arctan w` is tiny — no rationalisation of `w` into
  `ℚ(√Q)`, which would blow up the coefficients.
* Nearest grid point is within `1/128`; hence `|e(s)| ≤ 4e-7 + 7.5e-5/128 < 1e-6`.

The grid tables are generated (rational `√Q` brackets, per-node data, `sqrt`
lemmas); the emitted values are plain rational literals verified by `norm_num`.

## Recommendation

Keep the core mathlib-free and retain the dense certificate + bit-exact
refinement as the shipped runtime guarantee. The optional mathlib development
that closes the `1e-6` interval statement is now done (`GlobalAcosBound.lean`).
