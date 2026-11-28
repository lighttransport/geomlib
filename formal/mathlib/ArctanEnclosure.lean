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

end GeomLib.ArctanEnclosure
