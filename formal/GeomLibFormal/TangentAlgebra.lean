import Init.Omega

/-!
  GeomLibFormal — universal tangent algebra.

  Core-Lean only (mathlib-free; uses the standard `Init.Omega` tactic). These
  identities hold for all integers, complementing the bounded-domain checks in
  `TangentSpace.lean`. They cover the scalar UV-gradient algebra: cyclic and
  mirror behaviour of the signed UV area, recovery of the affine derivative,
  and the fact that the gradient numerators solve the UV linear system.
-/

set_option maxHeartbeats 4000000

namespace GeomLibFormal.TangentAlgebra

/-- Signed UV area of the triangle with edge differences. -/
def det2 (s1 t1 s2 t2 : Int) : Int := s1 * t2 - s2 * t1

/-- u-gradient numerator with base vertex 0. -/
def sdirNum (t1 t2 a b : Int) : Int := t2 * a - t1 * b

/-- v-gradient numerator with base vertex 0. -/
def tdirNum (s1 s2 a b : Int) : Int := s1 * b - s2 * a

/-- Discharge polynomial identities over `Int`: unfold the local definitions,
    distribute, normalise scalar products, then finish the remaining
    linear-in-monomials goal with `omega`. -/
macro "int_ring" : tactic =>
  `(tactic| (simp only [det2, sdirNum, tdirNum, Int.sub_eq_add_neg, Int.mul_add,
      Int.add_mul, Int.neg_mul, Int.mul_neg, Int.neg_add, Int.neg_neg,
      Int.mul_comm, Int.mul_left_comm, Int.mul_assoc, Int.add_assoc, Int.add_comm,
      Int.add_left_comm] <;> omega))

/-- Cyclic relabelling preserves the signed UV area (universal). -/
theorem det2_cyclic (u0 v0 u1 v1 u2 v2 : Int) :
    det2 (u1 - u0) (v1 - v0) (u2 - u0) (v2 - v0)
      = det2 (u2 - u1) (v2 - v1) (u0 - u1) (v0 - v1) := by
  int_ring

/-- The same, expressed with base at the third vertex (universal). -/
theorem det2_cyclic_third (u0 v0 u1 v1 u2 v2 : Int) :
    det2 (u1 - u0) (v1 - v0) (u2 - u0) (v2 - v0)
      = det2 (u0 - u2) (v0 - v2) (u1 - u2) (v1 - v2) := by
  int_ring

/-- Swapping the two edge vectors negates the signed UV area (universal). -/
theorem det2_swap_neg (s1 t1 s2 t2 : Int) :
    det2 s1 t1 s2 t2 = -det2 s2 t2 s1 t1 := by
  int_ring

/-- Cyclic relabelling preserves the u-gradient numerator (universal). -/
theorem sdir_cyclic (t1 t2 a b : Int) :
    (-t1) * (b - a) - (t2 - t1) * (-a) = sdirNum t1 t2 a b := by
  int_ring

/-- Cyclic relabelling preserves the v-gradient numerator (universal). -/
theorem tdir_cyclic (s1 s2 a b : Int) :
    (s2 - s1) * (-a) - (-s1) * (b - a) = tdirNum s1 s2 a b := by
  int_ring

/-- Mirroring the u coordinate negates the signed UV area (universal). -/
theorem det2_sneg (s1 t1 s2 t2 : Int) :
    det2 (-s1) t1 (-s2) t2 = -det2 s1 t1 s2 t2 := by
  int_ring

/-- Mirroring the u coordinate negates the v numerator (universal). -/
theorem tdir_sneg (s1 s2 a b : Int) :
    tdirNum (-s1) (-s2) a b = -tdirNum s1 s2 a b := by
  int_ring

/-- For an affine coordinate map `x = ca*u + cb*v` (base at the origin), the
    u numerator recovers `ca * det` (universal). -/
theorem uv_deriv_u (u1 v1 u2 v2 ca cb : Int) :
    v2 * (ca * u1 + cb * v1) - v1 * (ca * u2 + cb * v2)
      = ca * det2 u1 v1 u2 v2 := by
  int_ring

/-- Likewise the v numerator recovers `cb * det` (universal). -/
theorem uv_deriv_v (u1 v1 u2 v2 ca cb : Int) :
    u1 * (ca * u2 + cb * v2) - u2 * (ca * u1 + cb * v1)
      = cb * det2 u1 v1 u2 v2 := by
  int_ring

/-- The numerator pair solves the first UV mapping equation, cross-multiplied
    by the determinant (universal). -/
theorem uv_system_first (s1 t1 s2 t2 a b : Int) :
    s1 * sdirNum t1 t2 a b + t1 * tdirNum s1 s2 a b = a * det2 s1 t1 s2 t2 := by
  int_ring

/-- The numerator pair solves the second UV mapping equation (universal). -/
theorem uv_system_second (s1 t1 s2 t2 a b : Int) :
    s2 * sdirNum t1 t2 a b + t2 * tdirNum s1 s2 a b = b * det2 s1 t1 s2 t2 := by
  int_ring

/-! ### Universal vector cores -/

/-- Dot product on triples. -/
def dot3 (a b : Fin 3 → Int) : Int := a 0 * b 0 + a 1 * b 1 + a 2 * b 2

/-- The dot product is commutative (universal). -/
theorem dot3_comm (a b : Fin 3 → Int) : dot3 a b = dot3 b a := by
  simp only [dot3]
  int_ring

/-- Factored distributivity underlying the Gram-Schmidt sum (universal). -/
theorem sum_orth (A B n0 n1 n2 t0 t1 t2 : Int) :
    (A * t0 - B * n0) * n0 + (A * t1 - B * n1) * n1 + (A * t2 - B * n2) * n2
      = A * (t0 * n0 + t1 * n1 + t2 * n2)
        - B * (n0 * n0 + n1 * n1 + n2 * n2) := by
  int_ring

/-- Universal core of Gram-Schmidt orthogonality: the projection removes
    exactly the normal component, so the two cross terms cancel. -/
theorem gs_orthogonal_factored (T N : Fin 3 → Int) :
    dot3 N N * dot3 T N - dot3 N T * dot3 N N = 0 := by
  rw [dot3_comm N T]
  int_ring

/-- The cross product is anticommutative (universal, componentwise). -/
theorem cross_anticommutative (a0 a1 a2 b0 b1 b2 : Int) :
    (a1 * b2 - a2 * b1) = -(b1 * a2 - b2 * a1) ∧
    (a2 * b0 - a0 * b2) = -(b2 * a0 - b0 * a2) ∧
    (a0 * b1 - a1 * b0) = -(b0 * a1 - b1 * a0) := by
  refine ⟨?_, ?_, ?_⟩ <;> int_ring

end GeomLibFormal.TangentAlgebra
