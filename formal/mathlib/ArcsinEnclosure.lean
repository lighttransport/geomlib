/-
  GeomLibFormal (Mathlib workspace) — half-angle reduction for certified
  arccosine evaluation.

  For `x ∈ [-1, 1]`, `arccos x = 2 * arcsin (sqrt ((1 - x) / 2))`. On `[0, 1]`
  the argument `sqrt ((1 - x) / 2)` lies in `[0, 1/√2]`, so the Maclaurin
  series of `arcsin` converges geometrically there. This is the reduction that
  makes a certified `arccos` enclosure feasible with a short series.

  Not part of the mathlib-free core; see `README.md` for how to build.
-/
import Mathlib

noncomputable section

namespace GeomLib.ArcsinEnclosure

/-- Half-angle reduction: `arccos x = 2 * arcsin (sqrt ((1 - x) / 2))` on
    `[-1, 1]`. -/
theorem arccos_eq_two_mul_arcsin_sqrt {x : ℝ} (hx1 : -1 ≤ x) (hx2 : x ≤ 1) :
    Real.arccos x = 2 * Real.arcsin (Real.sqrt ((1 - x) / 2)) := by
  set θ := Real.arccos x
  have hθ0 : 0 ≤ θ := Real.arccos_nonneg x
  have hθπ : θ ≤ Real.pi := Real.arccos_le_pi x
  have hcosθ : Real.cos θ = x := Real.cos_arccos hx1 hx2
  have hcos2 : Real.cos θ = 2 * Real.cos (θ / 2) ^ 2 - 1 := by
    have h := Real.cos_two_mul (θ / 2)
    rwa [show 2 * (θ / 2) = θ by ring] at h
  have hsin2 : Real.sin (θ / 2) ^ 2 = (1 - x) / 2 := by
    have hs := Real.sin_sq (θ / 2)
    nlinarith [hcos2, hs, hcosθ]
  have hsin0 : 0 ≤ Real.sin (θ / 2) :=
    Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith)
  have hsqrt : Real.sqrt ((1 - x) / 2) = Real.sin (θ / 2) := by
    rw [← hsin2, Real.sqrt_sq_eq_abs, abs_of_nonneg hsin0]
  rw [hsqrt]
  have hlo : -(Real.pi / 2) ≤ θ / 2 := by linarith
  have hhi : θ / 2 ≤ Real.pi / 2 := by linarith
  rw [Real.arcsin_sin hlo hhi]
  ring

/-- On `[0, 1]` the reduced argument is at most `1/√2`, so the arcsin series
    ratio is bounded by `1/2`. -/
theorem sqrt_half_le_inv_sqrt_two {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    Real.sqrt ((1 - x) / 2) ≤ 1 / Real.sqrt 2 := by
  rw [Real.sqrt_le_iff]
  constructor
  · positivity
  · rw [div_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
    have hx2 : x ≤ 1 := h1
    nlinarith [h0]

end GeomLib.ArcsinEnclosure
