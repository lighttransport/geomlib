/-
  GeomLibFormal (Mathlib workspace) — verified interval core and global
  bounds for the fast-arccosine polynomial.

  This file is deliberately **outside** the mathlib-free checked core
  (`formal/GeomLibFormal/`). It requires Mathlib and is not run by
  `formal/check.sh`. See `formal/mathlib/README.md` for how to build it.

  Proved here (global, not sampled):
  * a sound centered-interval arithmetic core (`CI`);
  * a sound interval-Horner evaluator;
  * the polynomial factor P of the arccosine approximation is positive and
    bounded on all of `[0, 1]`;
  * the approximation `sqrt (1 - x) * P x` lies in a global range on `[0, 1]`.
-/
import Mathlib

noncomputable section

namespace GeomLib.GlobalAcos

/-- Centered interval `[c - r, c + r]` with `r ≥ 0`. -/
structure CI where
  c : ℝ
  r : ℝ
  hr : 0 ≤ r

/-- Membership in a centered interval. -/
def CI.mem (A : CI) (x : ℝ) : Prop := |x - A.c| ≤ A.r

def CI.ofPoint (a : ℝ) : CI := ⟨a, 0, le_refl 0⟩

theorem CI.mem_ofPoint (a : ℝ) : (CI.ofPoint a).mem a := by
  simp [CI.mem, CI.ofPoint]

/-- The interval `[0, 1]` as a centered interval. -/
def CI.unit : CI := ⟨1 / 2, 1 / 2, by norm_num⟩

theorem CI.mem_unit {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : CI.unit.mem x := by
  show |x - 1 / 2| ≤ 1 / 2
  rw [abs_le]
  constructor <;> linarith

/-- Sum of centered intervals. -/
def CI.add (A B : CI) : CI :=
  ⟨A.c + B.c, A.r + B.r, add_nonneg A.hr B.hr⟩

theorem CI.mem_add {A B : CI} {x y : ℝ} (hx : A.mem x) (hy : B.mem y) :
    (A.add B).mem (x + y) := by
  show |x + y - (A.c + B.c)| ≤ A.r + B.r
  rw [show x + y - (A.c + B.c) = (x - A.c) + (y - B.c) by ring]
  exact (abs_add_le _ _).trans (add_le_add hx hy)

/-- Product of centered intervals. -/
def CI.mul (A B : CI) : CI :=
  ⟨A.c * B.c,
   |A.c| * B.r + |B.c| * A.r + A.r * B.r,
   add_nonneg
     (add_nonneg (mul_nonneg (abs_nonneg _) B.hr) (mul_nonneg (abs_nonneg _) A.hr))
     (mul_nonneg A.hr B.hr)⟩

theorem CI.mem_mul {A B : CI} {x y : ℝ} (hx : A.mem x) (hy : B.mem y) :
    (A.mul B).mem (x * y) := by
  have hx' : |x - A.c| ≤ A.r := hx
  have hy' : |y - B.c| ≤ B.r := hy
  show |x * y - A.c * B.c| ≤ |A.c| * B.r + |B.c| * A.r + A.r * B.r
  rw [show x * y - A.c * B.c
        = (x - A.c) * B.c + A.c * (y - B.c) + (x - A.c) * (y - B.c) by ring]
  have hA : |(x - A.c) * B.c + A.c * (y - B.c) + (x - A.c) * (y - B.c)|
      ≤ |(x - A.c) * B.c + A.c * (y - B.c)| + |(x - A.c) * (y - B.c)| :=
    abs_add_le _ _
  have hB : |(x - A.c) * B.c + A.c * (y - B.c)|
      ≤ |(x - A.c) * B.c| + |A.c * (y - B.c)| := abs_add_le _ _
  rw [abs_mul, abs_mul] at hB
  rw [abs_mul] at hA
  have h1 : |x - A.c| * |B.c| ≤ A.r * |B.c| :=
    mul_le_mul_of_nonneg_right hx' (abs_nonneg _)
  have h2 : |A.c| * |y - B.c| ≤ |A.c| * B.r :=
    mul_le_mul_of_nonneg_left hy' (abs_nonneg _)
  have h3 : |x - A.c| * |y - B.c| ≤ A.r * B.r :=
    mul_le_mul hx' hy' (abs_nonneg _) A.hr
  calc |(x - A.c) * B.c + A.c * (y - B.c) + (x - A.c) * (y - B.c)|
      ≤ |(x - A.c) * B.c + A.c * (y - B.c)| + |x - A.c| * |y - B.c| := hA
    _ ≤ (|x - A.c| * |B.c| + |A.c| * |y - B.c|) + |x - A.c| * |y - B.c| := by
          exact add_le_add hB (le_refl _)
    _ ≤ (A.r * |B.c| + |A.c| * B.r) + A.r * B.r := by
          exact add_le_add (add_le_add h1 h2) h3
    _ = |A.c| * B.r + |B.c| * A.r + A.r * B.r := by ring

/-- Interval Horner evaluation, coefficients in ascending order. -/
def CI.horner : List ℝ → CI → CI
  | [], _ => CI.ofPoint 0
  | a :: as, X => (CI.ofPoint a).add (X.mul (CI.horner as X))

/-- Soundness of interval Horner: it encloses the polynomial value. -/
theorem CI.horner_sound (coeffs : List ℝ) (X : CI) (x : ℝ) (hx : X.mem x) :
    (CI.horner coeffs X).mem (coeffs.foldr (fun a acc => a + x * acc) 0) := by
  induction coeffs generalizing X with
  | nil => simp [CI.horner, CI.mem, CI.ofPoint]
  | cons a as ih =>
      have hmul : (X.mul (CI.horner as X)).mem
          (x * as.foldr (fun a acc => a + x * acc) 0) :=
        CI.mem_mul hx (ih X hx)
      have hadd := CI.mem_add (CI.mem_ofPoint a) hmul
      simpa [CI.horner, List.foldr_cons] using hadd

/-! ### Exact arccosine-approximation polynomial (float32 coefficients) -/

def c0 : ℝ := 13176793 / 8388608
def c1 : ℝ := -3600117 / 16777216
def c2 : ℝ := 11910123 / 134217728
def c3 : ℝ := -13079357 / 268435456
def c4 : ℝ := 7180469 / 268435456
def c5 : ℝ := -2956115 / 268435456
def c6 : ℝ := 9669553 / 4294967296

/-- Coefficient list in ascending order. -/
def coeffs : List ℝ := [c0, c1, c2, c3, c4, c5, c6]

/-- The polynomial factor `P(x)`. -/
def P (x : ℝ) : ℝ := coeffs.foldr (fun a acc => a + x * acc) 0

/-- Interval enclosure of `P` over `[0, 1]`. -/
def PUnit : CI := CI.horner coeffs CI.unit

/-- The lower endpoint of the enclosure is positive (exact rational check). -/
theorem PUnit_lower : 0 < PUnit.c - PUnit.r := by
  norm_num [PUnit, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
    CI.ofPoint, CI.unit]

/-- The upper endpoint of the enclosure is below 2. -/
theorem PUnit_upper : PUnit.c + PUnit.r < 2 := by
  norm_num [PUnit, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
    CI.ofPoint, CI.unit]

/-- `P` is positive on the whole interval `[0, 1]` (global, not sampled). -/
theorem P_pos {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : 0 < P x := by
  have hm : PUnit.mem (P x) := by
    have := CI.horner_sound coeffs CI.unit x (CI.mem_unit h0 h1)
    simpa [PUnit, P] using this
  have h := (abs_le.mp hm).1
  linarith [PUnit_lower]

/-- Global upper bound `P x < 2` on `[0, 1]`. -/
theorem P_lt_two {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : P x < 2 := by
  have hm : PUnit.mem (P x) := by
    have := CI.horner_sound coeffs CI.unit x (CI.mem_unit h0 h1)
    simpa [PUnit, P] using this
  have h := (abs_le.mp hm).2
  linarith [PUnit_upper]

/-! ### Global range of the approximation on `[0, 1]` -/

/-- The approximation `g(x) = sqrt(1 - x) * P(x)` is nonnegative and bounded
    by `PUnit.c + PUnit.r` for every `x ∈ [0, 1]`. -/
theorem g_bounds {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    0 ≤ Real.sqrt (1 - x) * P x ∧ Real.sqrt (1 - x) * P x ≤ PUnit.c + PUnit.r := by
  have hP := P_pos h0 h1
  have hm : PUnit.mem (P x) := by
    have := CI.horner_sound coeffs CI.unit x (CI.mem_unit h0 h1)
    simpa [PUnit, P] using this
  have hPle : P x ≤ PUnit.c + PUnit.r := by
    have h := (abs_le.mp hm).2
    linarith
  have hs0 : 0 ≤ Real.sqrt (1 - x) := Real.sqrt_nonneg _
  have hs1 : Real.sqrt (1 - x) ≤ 1 := by
    rw [Real.sqrt_le_iff]
    exact ⟨by norm_num, by linarith⟩
  exact ⟨mul_nonneg hs0 hP.le,
    by simpa using mul_le_mul hs1 hPle hP.le zero_le_one⟩

/-! ### Full model with negative-argument reflection -/

/-- Nonnegative-argument approximation `g(x) = sqrt(1 - x) * P(x)` on `[0,1]`. -/
def g (x : ℝ) : ℝ := Real.sqrt (1 - x) * P x

/-- The full approximation, including the `pi - r` reflection for `x < 0`. -/
def G (x : ℝ) : ℝ := if x < 0 then Real.pi - g (-x) else g x

/-- The error of the full model equals the error of `g` at `|x|` (all `x`). -/
theorem G_error_reduction (x : ℝ) :
    abs (G x - Real.arccos x) = abs (g (abs x) - Real.arccos (abs x)) := by
  by_cases hneg : x < 0
  · have hG : G x = Real.pi - g (-x) := by simp [G, hneg]
    have habs : abs x = -x := abs_of_neg hneg
    have hcos : Real.arccos x = Real.pi - Real.arccos (-x) := by
      have := Real.arccos_neg (-x)
      simpa using this
    have hsub : (Real.pi - g (-x)) - (Real.pi - Real.arccos (-x))
        = -(g (-x) - Real.arccos (-x)) := by ring
    have hfin : g (-x) - Real.arccos (-x) = g (abs x) - Real.arccos (abs x) := by
      simp [habs]
    calc abs (G x - Real.arccos x)
        = abs ((Real.pi - g (-x)) - (Real.pi - Real.arccos (-x))) := by
            simp only [hG, hcos]
      _ = abs (g (-x) - Real.arccos (-x)) := by simp only [hsub, abs_neg]
      _ = abs (g (abs x) - Real.arccos (abs x)) := by simp only [hfin]
  · have hnonneg : 0 ≤ x := not_lt.mp hneg
    have hG : G x = g x := by simp [G, not_lt.mpr hnonneg]
    have habs : abs x = x := abs_of_nonneg hnonneg
    simp only [hG, habs]

/-- Monotonicity enclosure of `arccos` on `[a, b]`. -/
theorem arccos_mem {a b x : ℝ} (hax : a ≤ x) (hxb : x ≤ b) :
    Real.arccos b ≤ Real.arccos x ∧ Real.arccos x ≤ Real.arccos a :=
  ⟨Real.arccos_le_arccos hxb, Real.arccos_le_arccos hax⟩

/-- Combining two interval enclosures bounds the difference. -/
theorem abs_sub_le_of_intervals {u v cg ca rg ra : ℝ}
    (hg : abs (u - cg) ≤ rg) (ha : abs (v - ca) ≤ ra) :
    abs (u - v) ≤ rg + abs (cg - ca) + ra := by
  have h2 : abs (ca - v) = abs (v - ca) := abs_sub_comm _ _
  have hstep : abs ((u - cg) + (cg - ca) + (ca - v))
      ≤ (abs (u - cg) + abs (cg - ca)) + abs (ca - v) := by
    calc abs ((u - cg) + (cg - ca) + (ca - v))
        ≤ abs ((u - cg) + (cg - ca)) + abs (ca - v) := abs_add_le _ _
      _ ≤ (abs (u - cg) + abs (cg - ca)) + abs (ca - v) :=
            add_le_add (abs_add_le _ _) (le_refl _)
  calc abs (u - v) = abs ((u - cg) + (cg - ca) + (ca - v)) := by
        rw [show u - v = (u - cg) + (cg - ca) + (ca - v) by ring]
    _ ≤ (abs (u - cg) + abs (cg - ca)) + abs (ca - v) := hstep
    _ = (abs (u - cg) + abs (cg - ca)) + abs (v - ca) := by rw [h2]
    _ ≤ (rg + abs (cg - ca)) + ra :=
          add_le_add (add_le_add hg (le_refl _)) ha

/-- **Global error bound (coarse):** the full approximation differs from
    `Real.arccos` by less than `2` everywhere on `[-1, 1]`. A genuine
    whole-interval bound from the reflection reduction, the global range of
    `g`, and `arccos ∈ [0, π/2]`; tightening it requires certified `arccos`
    enclosures on a partition. -/
theorem G_error_lt_two {x : ℝ} (hx : -1 ≤ x) (hx1 : x ≤ 1) :
    abs (G x - Real.arccos x) < 2 := by
  rw [G_error_reduction x]
  have hxabs0 : 0 ≤ abs x := abs_nonneg x
  have hxabs1 : abs x ≤ 1 := by
    rw [abs_le]; exact ⟨hx, hx1⟩
  obtain ⟨hg0, hgU⟩ := g_bounds hxabs0 hxabs1
  have hg0' : 0 ≤ g (abs x) := hg0
  have hgU' : g (abs x) ≤ PUnit.c + PUnit.r := hgU
  have hC2 : PUnit.c + PUnit.r < 2 := PUnit_upper
  have ha0 : 0 ≤ Real.arccos (abs x) := Real.arccos_nonneg _
  have haU : Real.arccos (abs x) ≤ Real.pi / 2 := Real.arccos_le_pi_div_two.mpr hxabs0
  have hpi2 : Real.pi / 2 < 2 := by linarith [Real.pi_lt_four]
  rw [abs_lt]
  constructor <;> linarith

/-! ### Anchor-partition global bound (≤ 11/10)

  Using exact `arccos` values at `0`, `1/2`, `1` (i.e. `π/2`, `π/3`, `0`) and
  interval enclosures of `P` on `[0,1/2]` and `[1/2,1]`, we sharpen the global
  approximation-error bound from `< 2` to `≤ 11/10`. -/

/-- Centered interval for `[a, b]` with `a ≤ b`. -/
def CIof (a b : ℝ) (h : a ≤ b) : CI := ⟨(a + b) / 2, (b - a) / 2, by linarith⟩

theorem CIof_mem {a b x : ℝ} (h : a ≤ b) (hax : a ≤ x) (hxb : x ≤ b) :
    (CIof a b h).mem x := by
  show |x - (a + b) / 2| ≤ (b - a) / 2
  rw [abs_le]
  constructor <;> linarith

def PLeft : CI := CI.horner coeffs (CIof 0 (1 / 2) (by norm_num))
def PRight : CI := CI.horner coeffs (CIof (1 / 2) 1 (by norm_num))

theorem PLeft_pos : 0 < PLeft.c - PLeft.r := by
  norm_num [PLeft, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
    CI.ofPoint, CIof]
theorem PRight_pos : 0 < PRight.c - PRight.r := by
  norm_num [PRight, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
    CI.ofPoint, CIof]

theorem P_mem_left {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1 / 2) : PLeft.mem (P x) := by
  have := CI.horner_sound coeffs (CIof 0 (1 / 2) (by norm_num)) x
    (CIof_mem (by norm_num) h0 h1)
  simpa [PLeft, P] using this

theorem P_mem_right {x : ℝ} (h0 : 1 / 2 ≤ x) (h1 : x ≤ 1) : PRight.mem (P x) := by
  have := CI.horner_sound coeffs (CIof (1 / 2) 1 (by norm_num)) x
    (CIof_mem (by norm_num) h0 h1)
  simpa [PRight, P] using this

theorem sqrt_half_ge : (707 / 1000 : ℝ) ≤ Real.sqrt (1 / 2) := by
  rw [Real.le_sqrt (by norm_num) (by norm_num)]
  norm_num

theorem sqrt_half_le : Real.sqrt (1 / 2) ≤ (708 / 1000 : ℝ) := by
  rw [Real.sqrt_le_iff]
  constructor <;> norm_num

theorem arccos_half : Real.arccos (1 / 2) = Real.pi / 3 := by
  have h := Real.arccos_cos (x := Real.pi / 3)
    (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  rwa [Real.cos_pi_div_three] at h

/-- Farthest-corner interval bound. -/
theorem abs_sub_le_interval {u v L H l h : ℝ} (hL : L ≤ u) (hH : u ≤ H)
    (hl : l ≤ v) (hh : v ≤ h) : |u - v| ≤ max (H - l) (h - L) := by
  rw [abs_le]
  constructor
  · have h1 : v - u ≤ h - L := by linarith
    have h2 : v - u ≤ max (H - l) (h - L) := le_trans h1 (le_max_right _ _)
    linarith
  · have h1 : u - v ≤ H - l := by linarith
    exact le_trans h1 (le_max_left _ _)

theorem g_error_left {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1 / 2) :
    |g x - Real.arccos x|
      ≤ max (PLeft.c + PLeft.r - Real.pi / 3)
          (Real.pi / 2 - (707 / 1000) * (PLeft.c - PLeft.r)) := by
  have hP := P_mem_left h0 h1
  have hPl : PLeft.c - PLeft.r ≤ P x := by linarith [(abs_le.mp hP).1]
  have hPh : P x ≤ PLeft.c + PLeft.r := by linarith [(abs_le.mp hP).2]
  have hsq_le : Real.sqrt (1 - x) ≤ 1 := Real.sqrt_le_one.mpr (by linarith)
  have hsq_ge : (707 / 1000 : ℝ) ≤ Real.sqrt (1 - x) := by
    have hmono : Real.sqrt (1 / 2) ≤ Real.sqrt (1 - x) := Real.sqrt_le_sqrt (by linarith)
    linarith [sqrt_half_ge]
  have hg_ge : (707 / 1000) * (PLeft.c - PLeft.r) ≤ g x := by
    have hm := mul_le_mul hsq_ge hPl (le_of_lt PLeft_pos) (Real.sqrt_nonneg _)
    simpa [g] using hm
  have hg_le : g x ≤ PLeft.c + PLeft.r := by
    have hm := mul_le_mul hsq_le hPh (le_of_lt (P_pos h0 (by linarith))) zero_le_one
    simpa [g, mul_one] using hm
  have harccos_ge : Real.pi / 3 ≤ Real.arccos x := by
    rw [← arccos_half]
    exact Real.arccos_le_arccos h1
  have harccos_le : Real.arccos x ≤ Real.pi / 2 := by
    rw [← Real.arccos_zero]
    exact Real.arccos_le_arccos h0
  exact abs_sub_le_interval hg_ge hg_le harccos_ge harccos_le

theorem g_error_right {x : ℝ} (h0 : 1 / 2 ≤ x) (h1 : x ≤ 1) :
    |g x - Real.arccos x|
      ≤ max ((PRight.c + PRight.r) * (708 / 1000)) (Real.pi / 3) := by
  have hP := P_mem_right h0 h1
  have hPh : P x ≤ PRight.c + PRight.r := by linarith [(abs_le.mp hP).2]
  have hPpos : 0 < P x := P_pos (by linarith) h1
  have hsq_le : Real.sqrt (1 - x) ≤ (708 / 1000 : ℝ) := by
    have hmono : Real.sqrt (1 - x) ≤ Real.sqrt (1 / 2) := Real.sqrt_le_sqrt (by linarith)
    linarith [sqrt_half_le]
  have hsq_ge : 0 ≤ Real.sqrt (1 - x) := Real.sqrt_nonneg _
  have hg_ge : 0 ≤ g x := by
    have hm := mul_nonneg hsq_ge hPpos.le
    simpa [g] using hm
  have hg_le : g x ≤ (PRight.c + PRight.r) * (708 / 1000) := by
    have hm := mul_le_mul hsq_le hPh hPpos.le (by norm_num : (0:ℝ) ≤ 708 / 1000)
    have hc : (708 / 1000 : ℝ) * (PRight.c + PRight.r)
        = (PRight.c + PRight.r) * (708 / 1000) := by ring
    rw [hc] at hm
    simpa [g] using hm
  have harccos_ge : 0 ≤ Real.arccos x := Real.arccos_nonneg x
  have harccos_le : Real.arccos x ≤ Real.pi / 3 := by
    rw [← arccos_half]
    exact Real.arccos_le_arccos h0
  have h := abs_sub_le_interval hg_ge hg_le harccos_ge harccos_le
  simpa using h

theorem g_error_anchor {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) :
    |g x - Real.arccos x| ≤ 11 / 10 := by
  by_cases hx : x ≤ 1 / 2
  · refine le_trans (g_error_left h0 hx) ?_
    apply max_le
    · have hPhi : PLeft.c + PLeft.r ≤ (15842 : ℝ) / 10000 := by
        norm_num [PLeft, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
          CI.ofPoint, CIof]
      nlinarith [hPhi, Real.pi_gt_d6]
    · have hlo : (1030 : ℝ) / 1000 ≤ (707 / 1000) * (PLeft.c - PLeft.r) := by
        norm_num [PLeft, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
          CI.ofPoint, CIof]
      have hpi : Real.pi / 2 ≤ (15708 : ℝ) / 10000 := by nlinarith [Real.pi_lt_d6]
      linarith
  · have hx2 : (1 / 2 : ℝ) ≤ x := le_of_lt (not_le.mp hx)
    refine le_trans (g_error_right hx2 h1) ?_
    apply max_le
    · have hPhi : (PRight.c + PRight.r) * (708 / 1000) ≤ (108 : ℝ) / 100 := by
        norm_num [PRight, coeffs, c0, c1, c2, c3, c4, c5, c6, CI.horner, CI.mul, CI.add,
          CI.ofPoint, CIof]
      linarith
    · have hpi : Real.pi / 3 ≤ (105 : ℝ) / 100 := by nlinarith [Real.pi_lt_d6]
      linarith

theorem G_error_anchor {x : ℝ} (hx : -1 ≤ x) (hx1 : x ≤ 1) :
    |G x - Real.arccos x| ≤ 11 / 10 := by
  rw [G_error_reduction x]
  have h0 : 0 ≤ |x| := abs_nonneg x
  have h1 : |x| ≤ 1 := by rw [abs_le]; exact ⟨hx, hx1⟩
  exact g_error_anchor h0 h1

/-! ### Endpoint and monotonicity facts for the final `1e-6` step

  These are the reusable pieces the measured feasibility note in
  `GLOBAL_ACOS.md` identifies: the right endpoint vanishes exactly, and the
  model is nonnegative there, so the error tends to zero as `x → 1`. They let a
  future partition proof treat `x = 1` as an exact anchor instead of a
  singularity. -/

/-- The model vanishes at `x = 1`. -/
theorem g_one : g 1 = 0 := by
  unfold g
  rw [show (1 : ℝ) - 1 = 0 by ring, Real.sqrt_zero, zero_mul]

/-- The error at the right endpoint is exactly zero. -/
theorem g_error_one : |g 1 - Real.arccos 1| = 0 := by
  rw [g_one, Real.arccos_one, sub_zero, abs_zero]

/-- `g` is nonnegative on `[0,1]`. -/
theorem g_nonneg {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : 0 ≤ g x := by
  have hP := P_pos h0 h1
  exact mul_nonneg (Real.sqrt_nonneg _) hP.le

/-- `sqrt (1 - x)` is antitone on `[0,1]`. -/
theorem sqrt_one_sub_antitone {a b : ℝ} (_ha : 0 ≤ a) (hab : a ≤ b) (_hb : b ≤ 1) :
    Real.sqrt (1 - b) ≤ Real.sqrt (1 - a) := by
  apply Real.sqrt_le_sqrt
  linarith

end GeomLib.GlobalAcos
