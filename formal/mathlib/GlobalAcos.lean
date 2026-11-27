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

end GeomLib.GlobalAcos
