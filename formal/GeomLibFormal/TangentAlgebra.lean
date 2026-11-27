import Init.Omega

/-!
  GeomLibFormal — universal tangent algebra.

  Core-Lean only (mathlib-free; uses the standard `Init.Omega` tactic). These
  identities hold for all integers, complementing the bounded-domain checks in
  `TangentSpace.lean`. They cover the scalar UV-gradient algebra (cyclic and
  mirror behaviour of the signed UV area, affine derivative recovery, and the
  UV linear system) and the full Gram-Schmidt vector identities (orthogonality,
  squared norm, linearity, fixed point and idempotence). The vector proofs use
  a structured reflection: unfold only the outer dot product, apply a verified
  distributive lemma, then close the small scalar residual with `int_ring`.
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

/-! ### Universal Gram-Schmidt identities

  The proofs below unfold only the *outer* `dot3` (by `rfl`, keeping the inner
  products `dot3 N N` and `dot3 N T` opaque), apply the verified distributive
  lemma `sum_orth`/`sum_sq`, then finish the small scalar residual with
  `int_ring`. This avoids the exponential blow-up of a naive polynomial
  normalizer and makes the vector identities hold for all integers. -/

/-- Gram-Schmidt projection. -/
def gs (T N : Fin 3 → Int) : Fin 3 → Int :=
  fun i => dot3 N N * T i - dot3 N T * N i

def vadd (a b : Fin 3 → Int) : Fin 3 → Int := fun i => a i + b i
def vsmul (k : Int) (a : Fin 3 → Int) : Fin 3 → Int := fun i => k * a i

/-- Scalar linearity of the dot product (universal). -/
theorem dot3_smul (k : Int) (a b : Fin 3 → Int) :
    dot3 a (vsmul k b) = k * dot3 a b := by
  simp only [dot3, vsmul]
  int_ring

/-- Additivity of the dot product (universal). -/
theorem dot3_add (a b c : Fin 3 → Int) :
    dot3 a (vadd b c) = dot3 a b + dot3 a c := by
  simp only [dot3, vadd]
  int_ring

/-- Expansion of the squared Gram-Schmidt sum (universal). -/
theorem sum_sq (A B n0 n1 n2 t0 t1 t2 : Int) :
    (A * t0 - B * n0) * (A * t0 - B * n0)
      + (A * t1 - B * n1) * (A * t1 - B * n1)
      + (A * t2 - B * n2) * (A * t2 - B * n2)
      = A * A * (t0 * t0 + t1 * t1 + t2 * t2)
        - (A * B + A * B) * (t0 * n0 + t1 * n1 + t2 * n2)
        + B * B * (n0 * n0 + n1 * n1 + n2 * n2) := by
  int_ring

/-- The Gram-Schmidt result is orthogonal to the normal (universal). -/
theorem gs_orthogonal (T N : Fin 3 → Int) : dot3 (gs T N) N = 0 := by
  have h : dot3 (gs T N) N
      = (dot3 N N * T 0 - dot3 N T * N 0) * N 0
      + (dot3 N N * T 1 - dot3 N T * N 1) * N 1
      + (dot3 N N * T 2 - dot3 N T * N 2) * N 2 := rfl
  rw [h, sum_orth (dot3 N N) (dot3 N T) (N 0) (N 1) (N 2) (T 0) (T 1) (T 2)]
  change dot3 N N * dot3 T N - dot3 N T * dot3 N N = 0
  rw [dot3_comm N T]
  int_ring

/-- Squared norm of the projection (universal). -/
theorem gs_norm_sq (T N : Fin 3 → Int) :
    dot3 (gs T N) (gs T N)
      = dot3 N N * (dot3 T T * dot3 N N - dot3 T N * dot3 T N) := by
  have h : dot3 (gs T N) (gs T N)
      = (dot3 N N * T 0 - dot3 N T * N 0) * (dot3 N N * T 0 - dot3 N T * N 0)
      + (dot3 N N * T 1 - dot3 N T * N 1) * (dot3 N N * T 1 - dot3 N T * N 1)
      + (dot3 N N * T 2 - dot3 N T * N 2) * (dot3 N N * T 2 - dot3 N T * N 2) := rfl
  rw [h, sum_sq (dot3 N N) (dot3 N T) (N 0) (N 1) (N 2) (T 0) (T 1) (T 2)]
  change dot3 N N * dot3 N N * dot3 T T
      - (dot3 N N * dot3 N T + dot3 N N * dot3 N T) * dot3 T N
      + dot3 N T * dot3 N T * dot3 N N
      = dot3 N N * (dot3 T T * dot3 N N - dot3 T N * dot3 T N)
  rw [dot3_comm N T]
  int_ring

/-- Componentwise additivity of the projection (universal). -/
theorem gs_add_component (T U N : Fin 3 → Int) (i : Fin 3) :
    gs (vadd T U) N i = gs T N i + gs U N i := by
  have h : gs (vadd T U) N i
      = dot3 N N * (vadd T U) i - dot3 N (vadd T U) * N i := rfl
  rw [h, show (vadd T U) i = T i + U i from rfl, dot3_add,
      show gs T N i = dot3 N N * T i - dot3 N T * N i from rfl,
      show gs U N i = dot3 N N * U i - dot3 N U * N i from rfl]
  int_ring

/-- Additivity of the projection (universal). -/
theorem gs_add (T U N : Fin 3 → Int) :
    gs (vadd T U) N 0 = gs T N 0 + gs U N 0 ∧
    gs (vadd T U) N 1 = gs T N 1 + gs U N 1 ∧
    gs (vadd T U) N 2 = gs T N 2 + gs U N 2 :=
  ⟨gs_add_component T U N 0, gs_add_component T U N 1, gs_add_component T U N 2⟩

/-- Componentwise homogeneity of the projection (universal). -/
theorem gs_smul_component (k : Int) (T N : Fin 3 → Int) (i : Fin 3) :
    gs (vsmul k T) N i = k * gs T N i := by
  have h : gs (vsmul k T) N i
      = dot3 N N * (vsmul k T) i - dot3 N (vsmul k T) * N i := rfl
  rw [h, show (vsmul k T) i = k * T i from rfl, dot3_smul,
      show gs T N i = dot3 N N * T i - dot3 N T * N i from rfl]
  int_ring

/-- Homogeneity of the projection (universal). -/
theorem gs_smul (k : Int) (T N : Fin 3 → Int) :
    gs (vsmul k T) N 0 = k * gs T N 0 ∧
    gs (vsmul k T) N 1 = k * gs T N 1 ∧
    gs (vsmul k T) N 2 = k * gs T N 2 :=
  ⟨gs_smul_component k T N 0, gs_smul_component k T N 1, gs_smul_component k T N 2⟩

/-- Componentwise fixed point for already-orthogonal tangents (universal). -/
theorem gs_of_orthogonal_component (T N : Fin 3 → Int) (i : Fin 3)
    (h : dot3 T N = 0) : gs T N i = dot3 N N * T i := by
  have hNT : dot3 N T = 0 := by rw [dot3_comm N T]; exact h
  have hg : gs T N i = dot3 N N * T i - dot3 N T * N i := rfl
  rw [hg, hNT]
  int_ring

/-- The projection fixes already-orthogonal tangents up to `|N|^2` (universal). -/
theorem gs_of_orthogonal (T N : Fin 3 → Int) (h : dot3 T N = 0) :
    gs T N 0 = dot3 N N * T 0 ∧
    gs T N 1 = dot3 N N * T 1 ∧
    gs T N 2 = dot3 N N * T 2 :=
  ⟨gs_of_orthogonal_component T N 0 h, gs_of_orthogonal_component T N 1 h,
   gs_of_orthogonal_component T N 2 h⟩

/-- Componentwise idempotence of the projection (universal). -/
theorem gs_idempotent_component (T N : Fin 3 → Int) (i : Fin 3) :
    gs (gs T N) N i = dot3 N N * gs T N i := by
  have hNG : dot3 N (gs T N) = 0 := by
    rw [dot3_comm N (gs T N)]
    exact gs_orthogonal T N
  have hg : gs (gs T N) N i
      = dot3 N N * gs T N i - dot3 N (gs T N) * N i := rfl
  rw [hg, hNG]
  int_ring

/-- Idempotence of the projection up to `|N|^2` (universal). -/
theorem gs_idempotent (T N : Fin 3 → Int) :
    gs (gs T N) N 0 = dot3 N N * gs T N 0 ∧
    gs (gs T N) N 1 = dot3 N N * gs T N 1 ∧
    gs (gs T N) N 2 = dot3 N N * gs T N 2 :=
  ⟨gs_idempotent_component T N 0, gs_idempotent_component T N 1,
   gs_idempotent_component T N 2⟩

/-! ### Universal cross-product identities -/

/-- Cross product on triples. -/
def cross3 (a b : Fin 3 → Int) : Fin 3 → Int := fun i =>
  match i.val with
  | 0 => a 1 * b 2 - a 2 * b 1
  | 1 => a 2 * b 0 - a 0 * b 2
  | _ => a 0 * b 1 - a 1 * b 0

/-- 3x3 determinant (scalar triple product). -/
def det3vec (a b c : Fin 3 → Int) : Int :=
  a 0 * (b 1 * c 2 - b 2 * c 1)
  - a 1 * (b 0 * c 2 - b 2 * c 0)
  + a 2 * (b 0 * c 1 - b 1 * c 0)

/-- A cross product is orthogonal to its first factor (universal). -/
theorem cross_orthogonal_left (a b : Fin 3 → Int) :
    dot3 (cross3 a b) a = 0 := by
  have h : dot3 (cross3 a b) a
      = (a 1 * b 2 - a 2 * b 1) * a 0
      + (a 2 * b 0 - a 0 * b 2) * a 1
      + (a 0 * b 1 - a 1 * b 0) * a 2 := rfl
  rw [h]
  int_ring

/-- A cross product is orthogonal to its second factor (universal). -/
theorem cross_orthogonal_right (a b : Fin 3 → Int) :
    dot3 (cross3 a b) b = 0 := by
  have h : dot3 (cross3 a b) b
      = (a 1 * b 2 - a 2 * b 1) * b 0
      + (a 2 * b 0 - a 0 * b 2) * b 1
      + (a 0 * b 1 - a 1 * b 0) * b 2 := rfl
  rw [h]
  int_ring

/-- The scalar triple product equals the 3x3 determinant (universal). -/
theorem triple_product (a b c : Fin 3 → Int) :
    dot3 (cross3 a b) c = det3vec a b c := by
  have h : dot3 (cross3 a b) c
      = (a 1 * b 2 - a 2 * b 1) * c 0
      + (a 2 * b 0 - a 0 * b 2) * c 1
      + (a 0 * b 1 - a 1 * b 0) * c 2 := rfl
  rw [h]
  show (a 1 * b 2 - a 2 * b 1) * c 0
      + (a 2 * b 0 - a 0 * b 2) * c 1
      + (a 0 * b 1 - a 1 * b 0) * c 2
      = a 0 * (b 1 * c 2 - b 2 * c 1)
        - a 1 * (b 0 * c 2 - b 2 * c 0)
        + a 2 * (b 0 * c 1 - b 1 * c 0)
  int_ring

end GeomLibFormal.TangentAlgebra
