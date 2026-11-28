/-
  GeomLibFormal (Mathlib workspace) — certified arctan enclosure.

  `term z n = (-1)^n * z^(2n+1) / (2n+1)` is the Maclaurin term of `arctan`.
  For `|z| ≤ 1/2` we prove that the tail after `N` terms is bounded by the
  shifted geometric series `(1/2) * (1/4)^N / (1 - 1/4)`. This gives a rigorous,
  computable enclosure of `arctan z` (the numeric engine for the global
  arccosine bound).
-/
import Mathlib

noncomputable section

open Finset

namespace GeomLib.ArctanEnclosure

/-- Maclaurin term of `arctan`. -/
def term (z : ℝ) (n : ℕ) : ℝ := (-1) ^ n * z ^ (2 * n + 1) / (2 * n + 1)

/-- Term magnitude is bounded by a geometric sequence for `|z| ≤ 1/2`. -/
lemma term_abs_le {z : ℝ} (hz : |z| ≤ 1 / 2) (n : ℕ) :
    |term z n| ≤ (1 / 2) * (1 / 4) ^ n := by
  have hb : (1 : ℝ) ≤ 2 * (n : ℝ) + 1 := by
    exact_mod_cast (show 1 ≤ 2 * n + 1 by omega)
  have hpos : (0 : ℝ) < 2 * (n : ℝ) + 1 := by linarith
  have h1 : |term z n| ≤ |z| ^ (2 * n + 1) := by
    unfold term
    rw [abs_div, abs_mul, abs_pow, abs_pow]
    have hone : (|(-1 : ℝ)|) ^ n = 1 := by simp
    rw [hone, one_mul, abs_of_pos hpos]
    exact div_le_self (pow_nonneg (abs_nonneg z) _) hb
  have h2 : |z| ^ (2 * n + 1) ≤ (1 / 2 : ℝ) ^ (2 * n + 1) :=
    pow_le_pow_left₀ (abs_nonneg z) hz _
  have h3 : (1 / 2 : ℝ) ^ (2 * n + 1) = (1 / 2) * (1 / 4) ^ n := by
    rw [show 2 * n + 1 = 2 * n + 1 by ring, pow_add]
    rw [show (1 / 2 : ℝ) ^ (2 * n) = ((1 / 2 : ℝ) ^ 2) ^ n by rw [pow_mul]]
    norm_num
    ring
  calc |term z n| ≤ |z| ^ (2 * n + 1) := h1
    _ ≤ (1 / 2) ^ (2 * n + 1) := h2
    _ = (1 / 2) * (1 / 4) ^ n := h3

/-- Certified tail bound: for `|z| ≤ 1/2`, after `N` Maclaurin terms the
    remaining error is at most `(1/2) * (1/4)^N / (3/4)`. -/
theorem arctan_tail_bound {z : ℝ} (hz : |z| ≤ 1 / 2) (N : ℕ) :
    |Real.arctan z - ∑ n ∈ Finset.range N, term z n|
      ≤ (1 / 2) * (1 / 4) ^ N * (1 - 1 / 4)⁻¹ := by
  have hz1 : ‖z‖ < 1 := by
    rw [Real.norm_eq_abs]
    linarith
  have h : HasSum (fun n => term z n) (Real.arctan z) := by
    simpa [term] using Real.hasSum_arctan hz1
  have hshift : HasSum (fun n => term z (n + N))
      (Real.arctan z - ∑ n ∈ Finset.range N, term z n) := by
    rw [hasSum_nat_add_iff N]
    simpa [sub_add_cancel] using h
  have hr0 : (0 : ℝ) ≤ 1 / 4 := by norm_num
  have hr1 : (1 / 4 : ℝ) < 1 := by norm_num
  have hgeo : Summable (fun n : ℕ => (1 / 4 : ℝ) ^ (n + N)) :=
    (summable_nat_add_iff N).mpr (summable_geometric_of_lt_one hr0 hr1)
  have hg : Summable (fun n : ℕ => (1 / 2 : ℝ) * (1 / 4) ^ (n + N)) :=
    hgeo.mul_left (1 / 2)
  have hbound : ∀ n, ‖term z (n + N)‖ ≤ (1 / 2 : ℝ) * (1 / 4) ^ (n + N) := by
    intro n
    rw [Real.norm_eq_abs]
    exact term_abs_le hz (n + N)
  have hF : Summable (fun n => term z (n + N)) := Summable.of_norm_bounded hg hbound
  have hFnorm : Summable (fun n => ‖term z (n + N)‖) := hF.norm
  have h1 : ‖Real.arctan z - ∑ n ∈ Finset.range N, term z n‖
      ≤ ∑' n, ‖term z (n + N)‖ := by
    rw [← hshift.tsum_eq]
    exact norm_tsum_le_tsum_norm hFnorm
  have h2 : (∑' n, ‖term z (n + N)‖)
      ≤ ∑' n, (1 / 2 : ℝ) * (1 / 4) ^ (n + N) :=
    Summable.tsum_le_tsum hbound hFnorm hg
  have hclosed : (∑' n : ℕ, (1 / 2 : ℝ) * (1 / 4) ^ (n + N))
      = (1 / 2) * (1 / 4) ^ N * (1 - 1 / 4)⁻¹ := by
    have hfun : (fun n : ℕ => (1 / 4 : ℝ) ^ (n + N))
        = fun n => (1 / 4) ^ N * (1 / 4) ^ n := by
      funext n
      rw [pow_add, mul_comm]
    calc (∑' n : ℕ, (1 / 2 : ℝ) * (1 / 4) ^ (n + N))
        = (1 / 2) * (∑' n : ℕ, (1 / 4 : ℝ) ^ (n + N)) := by rw [tsum_mul_left]
      _ = (1 / 2) * ((1 / 4) ^ N * (∑' n : ℕ, (1 / 4 : ℝ) ^ n)) := by
            rw [hfun, tsum_mul_left]
      _ = (1 / 2) * ((1 / 4) ^ N * (1 - 1 / 4)⁻¹) := by
            rw [tsum_geometric_of_lt_one hr0 hr1]
      _ = (1 / 2) * (1 / 4) ^ N * (1 - 1 / 4)⁻¹ := by ring
  calc ‖Real.arctan z - ∑ n ∈ Finset.range N, term z n‖
      ≤ ∑' n, ‖term z (n + N)‖ := h1
    _ ≤ ∑' n, (1 / 2 : ℝ) * (1 / 4) ^ (n + N) := h2
    _ = (1 / 2) * (1 / 4) ^ N * (1 - 1 / 4)⁻¹ := hclosed

/-! ### Reflection and arccos reduction -/

/-- Reflection identity reducing a large arctangent to a small one:
    `arctan z = π/4 - arctan ((1 - z)/(1 + z))` for `z ∈ [0, 1]`. -/
theorem arctan_reflect {z : ℝ} (hz0 : 0 ≤ z) (_hz1 : z ≤ 1) :
    Real.arctan z = Real.pi / 4 - Real.arctan ((1 - z) / (1 + z)) := by
  have h1z : (0 : ℝ) < 1 + z := by linarith
  have hzw : z * ((1 - z) / (1 + z)) < 1 := by
    have heq : z * ((1 - z) / (1 + z)) = (z * (1 - z)) / (1 + z) := by ring
    rw [heq, div_lt_one h1z]
    nlinarith
  have hsum : (z + (1 - z) / (1 + z)) / (1 - z * ((1 - z) / (1 + z))) = 1 := by
    rw [div_eq_one_iff_eq]
    · field_simp
      ring
    · nlinarith [hzw]
  have h := Real.arctan_add hzw
  rw [hsum, Real.arctan_one] at h
  linarith

/-- On `[0, 1]`, `arccos x = 2 * arctan (sqrt ((1 - x)/(1 + x)))`. -/
theorem arccos_eq_two_mul_arctan {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    Real.arccos x = 2 * Real.arctan (Real.sqrt ((1 - x) / (1 + x))) := by
  set z := Real.sqrt ((1 - x) / (1 + x)) with hzdef
  have h1x : (0 : ℝ) < 1 + x := by linarith
  have hq0 : 0 ≤ (1 - x) / (1 + x) := div_nonneg (by linarith) (by linarith)
  have hz2 : z ^ 2 = (1 - x) / (1 + x) := Real.sq_sqrt hq0
  have hz0 : 0 ≤ z := Real.sqrt_nonneg _
  have hcos2 : Real.cos (2 * Real.arctan z) = x := by
    rw [Real.cos_two_mul, Real.cos_arctan]
    have hsq : (1 / Real.sqrt (1 + z ^ 2)) ^ 2 = 1 / (1 + z ^ 2) := by
      rw [div_pow, one_pow, Real.sq_sqrt (by positivity)]
    rw [hsq, hz2]
    field_simp
    ring
  have h2φ0 : 0 ≤ 2 * Real.arctan z := by
    have := Real.arctan_nonneg.mpr hz0
    linarith
  have h2φπ : 2 * Real.arctan z ≤ Real.pi := by
    have := Real.arctan_lt_pi_div_two z
    linarith
  rw [← hcos2]
  rw [Real.arccos_cos h2φ0 h2φπ]

/-! ### Certified enclosures -/

/-- Geometric tail radius after `N` terms. -/
def tailErr (N : ℕ) : ℝ := (1 / 2) * (1 / 4) ^ N * (1 - 1 / 4)⁻¹

/-- Rational approximation of `π/4` (`0.7853982`). -/
def qPi4 : ℝ := 7853982 / 10000000

theorem qPi4_close : |qPi4 - Real.pi / 4| ≤ 1 / 4000000 := by
  unfold qPi4
  rw [abs_le]
  constructor <;> nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

/-- Certified `arctan` enclosure for all `z ∈ [0, 1]`: there is a computable
    center within `tailErr N + 1e-6`. -/
theorem arctan_enclosure_le (N : ℕ) {z : ℝ} (hz0 : 0 ≤ z) (hz1 : z ≤ 1) :
    ∃ S : ℝ, |Real.arctan z - S| ≤ tailErr N + 1 / 4000000 := by
  by_cases hhalf : z ≤ 1 / 2
  · refine ⟨∑ n ∈ Finset.range N, term z n, ?_⟩
    have h : |Real.arctan z - ∑ n ∈ Finset.range N, term z n| ≤ tailErr N :=
      arctan_tail_bound (z := z) (by rwa [abs_of_nonneg hz0]) N
    have hpos : (0 : ℝ) ≤ 1 / 4000000 := by norm_num
    linarith
  · have hzg : (1 / 2 : ℝ) ≤ z := le_of_lt (not_le.mp hhalf)
    have h1z : (0 : ℝ) < 1 + z := by linarith
    set w := (1 - z) / (1 + z) with hwdef
    have hw0 : 0 ≤ w := div_nonneg (by linarith) (by linarith)
    have hwle : w ≤ 1 / 3 := by
      rw [hwdef, div_le_iff₀ h1z]
      nlinarith
    have hwabs : |w| ≤ 1 / 2 := by
      rw [abs_of_nonneg hw0]
      linarith
    have hwbound : |Real.arctan w - ∑ n ∈ Finset.range N, term w n| ≤ tailErr N :=
      arctan_tail_bound hwabs N
    have hreflect : Real.arctan z = Real.pi / 4 - Real.arctan w :=
      arctan_reflect hz0 hz1
    refine ⟨qPi4 - ∑ n ∈ Finset.range N, term w n, ?_⟩
    rw [hreflect]
    have hrewrite : Real.pi / 4 - Real.arctan w - (qPi4 - ∑ n ∈ Finset.range N, term w n)
        = (Real.pi / 4 - qPi4) - (Real.arctan w - ∑ n ∈ Finset.range N, term w n) := by
      ring
    rw [hrewrite]
    have htri : |(Real.pi / 4 - qPi4)
        - (Real.arctan w - ∑ n ∈ Finset.range N, term w n)|
        ≤ |Real.pi / 4 - qPi4|
          + |Real.arctan w - ∑ n ∈ Finset.range N, term w n| := by
      have h := abs_sub_le (Real.pi / 4 - qPi4) 0
        (Real.arctan w - ∑ n ∈ Finset.range N, term w n)
      simp only [sub_zero, zero_sub, abs_neg] at h
      exact h
    have hqpi : |Real.pi / 4 - qPi4| ≤ 1 / 4000000 := by
      rw [abs_sub_comm]; exact qPi4_close
    linarith [htri, hqpi, hwbound]

/-- Certified `arccos` enclosure for all `x ∈ [0, 1]`: some computable center
    lies within `2 * (tailErr N + 1e-6)`. -/
theorem arccos_enclosure_le (N : ℕ) {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    ∃ S : ℝ, |Real.arccos x - S| ≤ 2 * (tailErr N + 1 / 4000000) := by
  have h1x : (0 : ℝ) < 1 + x := by linarith
  set z := Real.sqrt ((1 - x) / (1 + x)) with hzdef
  have hz0 : 0 ≤ z := Real.sqrt_nonneg _
  have hz1 : z ≤ 1 := by
    rw [hzdef, Real.sqrt_le_iff]
    refine ⟨by norm_num, ?_⟩
    rw [div_le_iff₀ h1x]
    linarith
  obtain ⟨S, hS⟩ := arctan_enclosure_le N hz0 hz1
  refine ⟨2 * S, ?_⟩
  rw [arccos_eq_two_mul_arctan h0 h1]
  have hrewrite : 2 * Real.arctan z - 2 * S = 2 * (Real.arctan z - S) := by ring
  rw [hrewrite, abs_mul]
  have h2 : |(2 : ℝ)| = 2 := by norm_num
  rw [h2]
  linarith [hS]

/-- Concrete global enclosure on `[0, 1]` with `N = 12`: `arccos x` is within
    `3e-6` of an explicit computable center. -/
theorem arccos_enclosure_3e6 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    ∃ S : ℝ, |Real.arccos x - S| ≤ 3 / 1000000 := by
  obtain ⟨S, hS⟩ := arccos_enclosure_le 12 h0 h1
  refine ⟨S, le_trans hS ?_⟩
  unfold tailErr
  norm_num

/-- Global certified `arccos` enclosure on all of `[-1, 1]` (via reflection). -/
theorem arccos_enclosure_3e6_all {x : ℝ} (hx : -1 ≤ x) (hx1 : x ≤ 1) :
    ∃ S : ℝ, |Real.arccos x - S| ≤ 3 / 1000000 := by
  by_cases hneg : x < 0
  · have hxpos : 0 ≤ -x := by linarith
    have hxpos1 : -x ≤ 1 := by linarith
    obtain ⟨S, hS⟩ := arccos_enclosure_3e6 hxpos hxpos1
    refine ⟨Real.pi - S, ?_⟩
    have hcos : Real.arccos x = Real.pi - Real.arccos (-x) := by
      have := Real.arccos_neg (-x)
      simpa using this
    rw [hcos]
    have hsub : Real.pi - Real.arccos (-x) - (Real.pi - S)
        = -(Real.arccos (-x) - S) := by ring
    rw [hsub, abs_neg]
    exact hS
  · exact arccos_enclosure_3e6 (not_lt.mp hneg) hx1

/-- Concrete `1e-6` enclosure on `[0, 1]` with `N = 12`. -/
theorem arccos_enclosure_1e6 {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    ∃ S : ℝ, |Real.arccos x - S| ≤ 1 / 1000000 := by
  obtain ⟨S, hS⟩ := arccos_enclosure_le 12 h0 h1
  refine ⟨S, le_trans hS ?_⟩
  unfold tailErr
  norm_num

/-- Global `1e-6` certified `arccos` enclosure on `[-1, 1]`. -/
theorem arccos_enclosure_1e6_all {x : ℝ} (hx : -1 ≤ x) (hx1 : x ≤ 1) :
    ∃ S : ℝ, |Real.arccos x - S| ≤ 1 / 1000000 := by
  by_cases hneg : x < 0
  · have hxpos : 0 ≤ -x := by linarith
    have hxpos1 : -x ≤ 1 := by linarith
    obtain ⟨S, hS⟩ := arccos_enclosure_1e6 hxpos hxpos1
    refine ⟨Real.pi - S, ?_⟩
    have hcos : Real.arccos x = Real.pi - Real.arccos (-x) := by
      have := Real.arccos_neg (-x)
      simpa using this
    rw [hcos]
    have hsub : Real.pi - Real.arccos (-x) - (Real.pi - S)
        = -(Real.arccos (-x) - S) := by ring
    rw [hsub, abs_neg]
    exact hS
  · exact arccos_enclosure_1e6 (not_lt.mp hneg) hx1

end GeomLib.ArctanEnclosure
