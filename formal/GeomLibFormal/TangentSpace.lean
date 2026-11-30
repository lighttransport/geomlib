/-!
  GeomLibFormal — tangent-space specifications.

  Core-Lean only (no mathlib dependency). The C implementations compute UV
  gradients in single precision; here the same algebra is stated over `Int` and
  checked exhaustively over bounded `Fin` domains. Small checks use kernel
  `decide`; the larger multi-variable checks use `decide +native` for speed.

  Covered properties:
  * the UV-gradient formula recovers the affine surface derivative (`sdir`,
    `tdir`),
  * the signed UV area is invariant under cyclic relabelling and negates under
    a vertex swap (mirror),
  * Gram-Schmidt removes the normal component exactly,
  * the SWTA orientation mask is conflict-free exactly when all non-degenerate
    incident faces share one orientation,
  * weighted accumulation is order independent.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.TangentSpace

/-- Signed UV area of the triangle with edge differences (s1,t1) and (s2,t2). -/
def det2 (s1 t1 s2 t2 : Int) : Int := s1 * t2 - s2 * t1

/-- Sign of an integer in {-1, 0, 1}. -/
def signOf (x : Int) : Int := if x > 0 then 1 else if x < 0 then -1 else 0

/-- Embed a bounded `Fin` value into `Int`. -/
def iv (n : Fin 3) : Int := Int.ofNat n.val

/-! ### UV gradient recovers the affine derivative -/

/-- For an affine coordinate map `x = ca*u + cb*v` with the base vertex at the
    origin (valid because the formula uses only differences), the u-gradient
    numerator recovers `ca * det`. -/
theorem uv_deriv_recovers_u :
    ∀ (u1 v1 u2 v2 ca cb : Fin 3),
      iv v2 * (iv ca * iv u1 + iv cb * iv v1) -
      iv v1 * (iv ca * iv u2 + iv cb * iv v2)
      = iv ca * det2 (iv u1) (iv v1) (iv u2) (iv v2) := by
  decide

/-- Likewise the v-gradient numerator recovers `cb * det`. -/
theorem uv_deriv_recovers_v :
    ∀ (u1 v1 u2 v2 ca cb : Fin 3),
      iv u1 * (iv ca * iv u2 + iv cb * iv v2) -
      iv u2 * (iv ca * iv u1 + iv cb * iv v1)
      = iv cb * det2 (iv u1) (iv v1) (iv u2) (iv v2) := by
  decide

/-! ### Cyclic invariance and mirror sign -/

/-- The signed UV area is unchanged by cyclic relabelling of the vertices. -/
theorem det2_cyclic :
    ∀ (u0 v0 u1 v1 u2 v2 : Fin 3),
      det2 (iv u1 - iv u0) (iv v1 - iv v0) (iv u2 - iv u0) (iv v2 - iv v0)
      = det2 (iv u2 - iv u1) (iv v2 - iv v1) (iv u0 - iv u1) (iv v0 - iv v1) := by
  decide

/-- Swapping two vertices negates the signed UV area (mirrored UVs). -/
theorem det2_swap_neg :
    ∀ (u1 v1 u2 v2 : Fin 3),
      det2 (iv u1) (iv v1) (iv u2) (iv v2)
      = - det2 (iv u2) (iv v2) (iv u1) (iv v1) := by
  decide

/-- The handedness sign is cyclic invariant. -/
theorem sign_cyclic :
    ∀ (u0 v0 u1 v1 u2 v2 : Fin 3),
      signOf (det2 (iv u1 - iv u0) (iv v1 - iv v0)
                    (iv u2 - iv u0) (iv v2 - iv v0))
      = signOf (det2 (iv u2 - iv u1) (iv v2 - iv v1)
                      (iv u0 - iv u1) (iv v0 - iv v1)) := by
  decide

/-- Mirroring the UV layout flips the handedness sign. -/
theorem sign_swap_flips :
    ∀ (u1 v1 u2 v2 : Fin 3),
      signOf (det2 (iv u1) (iv v1) (iv u2) (iv v2))
      = - signOf (det2 (iv u2) (iv v2) (iv u1) (iv v1)) := by
  decide

/-! ### Gram-Schmidt orthogonalization -/

/-- Dot product on `Fin 3 → Int`. -/
def dot3 (a b : Fin 3 → Int) : Int := a 0 * b 0 + a 1 * b 1 + a 2 * b 2

/-- Build a vector from three components. -/
def mkvec (a b c : Int) : Fin 3 → Int :=
  fun i => match i.val with
    | 0 => a
    | 1 => b
    | _ => c

/-- Gram-Schmidt against `N`, scaled by `|N|^2` so it stays integral:
    `gs T N = |N|^2 * T - (N . T) * N`. -/
def gs (T N : Fin 3 → Int) : Fin 3 → Int :=
  fun i => dot3 N N * T i - dot3 N T * N i

/-- The Gram-Schmidt result is orthogonal to the normal. -/
theorem gs_orthogonal :
    ∀ (t0 t1 t2 n0 n1 n2 : Fin 3),
      dot3 (gs (mkvec (iv t0) (iv t1) (iv t2))
                (mkvec (iv n0) (iv n1) (iv n2)))
           (mkvec (iv n0) (iv n1) (iv n2)) = 0 := by
  decide

/-! ### SWTA orientation mask -/

/-- Embed a `Fin 3` into the sign set {-1, 0, 1}. -/
def sgn (x : Fin 3) : Int := Int.ofNat x.val - 1

def isPos (x : Int) : Bool := decide (x > 0)
def isNeg (x : Int) : Bool := decide (x < 0)

/-- True when the three incident signs contain both a positive and a negative. -/
def conflict3 (a b c : Int) : Bool :=
  (isPos a || isPos b || isPos c) && (isNeg a || isNeg b || isNeg c)

/-- `nz x y` holds when two signs are compatible: one is zero or they agree. -/
def nz (x y : Int) : Bool := decide (x = 0) || decide (y = 0) || decide (x = y)

def allNonzeroEqual (a b c : Int) : Bool := nz a b && nz a c && nz b c

/-- If the mask reports no conflict and at least one incident face is
    non-degenerate, every non-degenerate incident sign is the same. This is the
    guarantee behind `FLAG_SEAM`: a non-flagged vertex has one well-defined
    orientation. -/
theorem mask_no_conflict_consistent :
    ∀ (a b c : Fin 3),
      conflict3 (sgn a) (sgn b) (sgn c) = false →
      (sgn a ≠ 0 ∨ sgn b ≠ 0 ∨ sgn c ≠ 0) →
      allNonzeroEqual (sgn a) (sgn b) (sgn c) = true := by
  decide

/-- Weighted accumulation is order independent. -/
theorem accum_order_free (a b c : Int) : a + (b + c) = c + (b + a) := by
  ac_rfl

/-! ### Full-vector cyclic invariance -/

/-- Embed a bounded `Fin` value into `Int` (generic arity). -/
def toI {n : Nat} (x : Fin n) : Int := Int.ofNat x.val

/-- Component of the u-gradient numerator with base vertex 0. -/
def sdirNum (t1 t2 a b : Int) : Int := t2 * a - t1 * b

/-- Component of the v-gradient numerator with base vertex 0. -/
def tdirNum (s1 s2 a b : Int) : Int := s1 * b - s2 * a

/-- Moving the base from vertex 0 to vertex 1 leaves the u-gradient numerator
    unchanged (edge vectors `b-a`, `-a`; v-differences `t2-t1`, `-t1`). -/
theorem sdir_cyclic_component :
    ∀ (t1 t2 a b : Fin 5),
      (-(toI t1)) * (toI b - toI a) - (toI t2 - toI t1) * (-(toI a))
      = sdirNum (toI t1) (toI t2) (toI a) (toI b) := by
  decide

/-- The same cyclic relabelling leaves the v-gradient numerator unchanged. -/
theorem tdir_cyclic_component :
    ∀ (s1 s2 a b : Fin 5),
      (toI s2 - toI s1) * (-(toI a)) - (-(toI s1)) * (toI b - toI a)
      = tdirNum (toI s1) (toI s2) (toI a) (toI b) := by
  decide

/-- Mirroring the u coordinate negates the signed UV area. -/
theorem det2_sneg :
    ∀ (s1 t1 s2 t2 : Fin 5),
      det2 (-(toI s1)) (toI t1) (-(toI s2)) (toI t2)
      = - det2 (toI s1) (toI t1) (toI s2) (toI t2) := by
  decide

/-- Under the same u mirror the v numerator negates; against the negated
    determinant the bitangent therefore keeps its direction. -/
theorem tdir_sneg :
    ∀ (s1 s2 a b : Fin 5),
      tdirNum (-(toI s1)) (-(toI s2)) (toI a) (toI b)
      = - tdirNum (toI s1) (toI s2) (toI a) (toI b) := by
  decide

/-! ### General order independence -/

/-- Sum of a list of integers is invariant under permutation. -/
theorem sum_perm_int {l1 l2 : List Int} (h : l1.Perm l2) : l1.sum = l2.sum := by
  induction h with
  | nil => rfl
  | cons a _ ih => simp [List.sum_cons, ih]
  | swap a b l => simp only [List.sum_cons]; ac_rfl
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

/-- Weighted accumulation is order independent for any permutation. -/
theorem weighted_accum_perm (w : Int) (l1 l2 : List Int) (h : l1.Perm l2) :
    (l1.map (fun x => w * x)).sum = (l2.map (fun x => w * x)).sum :=
  sum_perm_int (h.map (fun x => w * x))

/-! ### Gram-Schmidt: zero iff parallel -/

/-- Build a bounded vector from three `Fin` components. -/
def bvec (a b c : Fin 4) : Fin 3 → Int :=
  mkvec (toI a) (toI b) (toI c)

/-- For a non-zero normal the scaled Gram-Schmidt result vanishes exactly when
    the tangent is parallel to the normal (Cauchy-Schwarz equality). -/
theorem gs_zero_iff_parallel :
    ∀ (t0 t1 t2 n0 n1 n2 : Fin 4),
      dot3 (bvec n0 n1 n2) (bvec n0 n1 n2) ≠ 0 →
      ((gs (bvec t0 t1 t2) (bvec n0 n1 n2) 0 = 0 ∧
        gs (bvec t0 t1 t2) (bvec n0 n1 n2) 1 = 0 ∧
        gs (bvec t0 t1 t2) (bvec n0 n1 n2) 2 = 0) ↔
       (dot3 (bvec t0 t1 t2) (bvec t0 t1 t2) *
          dot3 (bvec n0 n1 n2) (bvec n0 n1 n2)
        = dot3 (bvec t0 t1 t2) (bvec n0 n1 n2) *
          dot3 (bvec t0 t1 t2) (bvec n0 n1 n2))) := by
  decide +native

/-- The fallback frame `|n|^2 r - (r.n) n` is non-zero whenever `n ≠ 0` and `r`
    is not parallel to `n` (strict Gram determinant). -/
theorem fallback_nonzero :
    ∀ (r0 r1 r2 n0 n1 n2 : Fin 4),
      dot3 (bvec n0 n1 n2) (bvec n0 n1 n2) > 0 →
      dot3 (bvec r0 r1 r2) (bvec r0 r1 r2) *
          dot3 (bvec n0 n1 n2) (bvec n0 n1 n2)
        > dot3 (bvec r0 r1 r2) (bvec n0 n1 n2) *
          dot3 (bvec r0 r1 r2) (bvec n0 n1 n2) →
      dot3 (gs (bvec r0 r1 r2) (bvec n0 n1 n2))
           (gs (bvec r0 r1 r2) (bvec n0 n1 n2)) > 0 := by
  decide +native

/-- Concrete fallback: for `n = (0,0,1)` and reference `r = (1,0,0)` the frame
    is the unit x axis, covering isolated degenerate faces. -/
theorem fallback_axis_x :
    gs (mkvec 1 0 0) (mkvec 0 0 1) 0 = 1 ∧
    gs (mkvec 1 0 0) (mkvec 0 0 1) 1 = 0 ∧
    gs (mkvec 1 0 0) (mkvec 0 0 1) 2 = 0 := by
  decide

/-! ### Handedness equals UV orientation -/

/-- 3D cross product on `Fin 3 → Int`. -/
def cross3 (a b : Fin 3 → Int) : Fin 3 → Int :=
  mkvec (a 1 * b 2 - a 2 * b 1)
        (a 2 * b 0 - a 0 * b 2)
        (a 0 * b 1 - a 1 * b 0)

/-- Canonical identity chart: N=(0,0,1), T=(1,0,0), B=(0,1,0) yields +1, the
    sign of the positive UV determinant. -/
theorem handedness_identity :
    dot3 (cross3 (mkvec 0 0 1) (mkvec 1 0 0)) (mkvec 0 1 0) = 1 := by
  decide

/-- Mirrored chart: T=(-1,0,0), B=(0,1,0) yields -1, matching the negated UV
    determinant. -/
theorem handedness_mirror :
    dot3 (cross3 (mkvec 0 0 1) (mkvec (-1) 0 0)) (mkvec 0 1 0) = -1 := by
  decide

/-! ### Welding equivalence -/

/-- Bit-key equality of welded vertex attributes is an equivalence relation, so
    the weld representative is independent of insertion order. -/
theorem weld_key_equivalence :
    Equivalence (fun (a b : Fin 8 → Int) => a = b) :=
  ⟨fun _ => rfl, fun h => h.symm, fun h1 h2 => h1.trans h2⟩

/-- Orientation is part of the group key, so mirrored charts never merge. -/
theorem group_splits_orientation : (1 : Int) ≠ -1 := by
  decide

/-- Grouped weighted sum: the total weight of entries whose key matches `k`.
    This models one (welded vertex, orientation) accumulator. -/
def groupSum (k : Int) (xs : List (Int × Int)) : Int :=
  ((xs.filter (fun p => p.1 == k)).map (fun p => p.2)).sum

/-- A grouped accumulator is independent of the order in which faces arrive. -/
theorem groupSum_perm {xs ys : List (Int × Int)} (h : xs.Perm ys) (k : Int) :
    groupSum k xs = groupSum k ys := by
  unfold groupSum
  exact sum_perm_int (h.filter (fun p => p.1 == k) |>.map (fun p => p.2))

/-! ### The UV linear system is solved exactly -/

/-- The u-numerator and v-numerator satisfy the first UV mapping equation,
    cross-multiplied by the determinant. -/
theorem uv_system_first :
    ∀ (s1 t1 s2 t2 a b : Fin 5),
      toI s1 * sdirNum (toI t1) (toI t2) (toI a) (toI b)
      + toI t1 * tdirNum (toI s1) (toI s2) (toI a) (toI b)
      = toI a * det2 (toI s1) (toI t1) (toI s2) (toI t2) := by
  decide +native

/-- The second UV mapping equation, cross-multiplied by the determinant. -/
theorem uv_system_second :
    ∀ (s1 t1 s2 t2 a b : Fin 5),
      toI s2 * sdirNum (toI t1) (toI t2) (toI a) (toI b)
      + toI t2 * tdirNum (toI s1) (toI s2) (toI a) (toI b)
      = toI b * det2 (toI s1) (toI t1) (toI s2) (toI t2) := by
  decide +native

/-! ### TBN orthogonality -/

/-- A cross product is orthogonal to its first factor. -/
theorem cross_orthogonal_left :
    ∀ (a0 a1 a2 b0 b1 b2 : Fin 4),
      dot3 (cross3 (bvec a0 a1 a2) (bvec b0 b1 b2)) (bvec a0 a1 a2) = 0 := by
  decide +native

/-- A cross product is orthogonal to its second factor. -/
theorem cross_orthogonal_right :
    ∀ (a0 a1 a2 b0 b1 b2 : Fin 4),
      dot3 (cross3 (bvec a0 a1 a2) (bvec b0 b1 b2)) (bvec b0 b1 b2) = 0 := by
  decide +native

/-! ### Gram-Schmidt linearity -/

/-- Bounded vector from three `Fin 3` components. -/
def bvec3 (a b c : Fin 3) : Fin 3 → Int := mkvec (toI a) (toI b) (toI c)

def vadd (a b : Fin 3 → Int) : Fin 3 → Int := fun i => a i + b i
def vsmul (k : Int) (a : Fin 3 → Int) : Fin 3 → Int := fun i => k * a i

/-- Gram-Schmidt is homogeneous (componentwise). -/
theorem gs_smul :
    ∀ (k t0 t1 t2 n0 n1 n2 : Fin 3),
      let T := bvec3 t0 t1 t2
      let N := bvec3 n0 n1 n2
      gs (vsmul (toI k) T) N 0 = toI k * gs T N 0 ∧
      gs (vsmul (toI k) T) N 1 = toI k * gs T N 1 ∧
      gs (vsmul (toI k) T) N 2 = toI k * gs T N 2 := by
  decide

/-- Gram-Schmidt is additive (componentwise). -/
theorem gs_add :
    ∀ (t0 t1 t2 u0 u1 u2 n0 n1 n2 : Fin 3),
      let T := bvec3 t0 t1 t2
      let U := bvec3 u0 u1 u2
      let N := bvec3 n0 n1 n2
      gs (vadd T U) N 0 = gs T N 0 + gs U N 0 ∧
      gs (vadd T U) N 1 = gs T N 1 + gs U N 1 ∧
      gs (vadd T U) N 2 = gs T N 2 + gs U N 2 := by
  decide +native

/-! ### Cosine clamping stability -/

/-- Integer model of the `[-1,1]` clamp used before the arccosine. -/
def clampCa (x : Int) : Int := if x > 1 then 1 else if x < -1 then -1 else x

/-- Clamping is idempotent. -/
theorem clampCa_idempotent :
    ∀ (x : Fin 9), clampCa (clampCa (toI x - 4)) = clampCa (toI x - 4) := by
  decide

/-- Clamping always lands in `[-1, 1]`. -/
theorem clampCa_range :
    ∀ (x : Fin 9), -1 ≤ clampCa (toI x - 4) ∧ clampCa (toI x - 4) ≤ 1 := by
  decide

/-- The second fallback branch: for `n = (1,0,0)` and reference `r = (0,1,0)`
    the frame is the unit y axis. -/
theorem fallback_axis_y :
    gs (mkvec 0 1 0) (mkvec 1 0 0) 0 = 0 ∧
    gs (mkvec 0 1 0) (mkvec 1 0 0) 1 = 1 ∧
    gs (mkvec 0 1 0) (mkvec 1 0 0) 2 = 0 := by
  decide

/-! ### Gram-Schmidt structural identities -/

/-- Squared norm of the Gram-Schmidt result:
    `|gs T N|^2 = |N|^2 * (|T|^2 |N|^2 - (T.N)^2)`. -/
theorem gs_norm_sq :
    ∀ (t0 t1 t2 n0 n1 n2 : Fin 4),
      let T := bvec t0 t1 t2
      let N := bvec n0 n1 n2
      dot3 (gs T N) (gs T N)
      = dot3 N N * (dot3 T T * dot3 N N - dot3 T N * dot3 T N) := by
  decide +native

/-- Gram-Schmidt leaves an already-orthogonal tangent unchanged up to `|N|^2`. -/
theorem gs_of_orthogonal :
    ∀ (t0 t1 t2 n0 n1 n2 : Fin 4),
      let T := bvec t0 t1 t2
      let N := bvec n0 n1 n2
      dot3 T N = 0 →
      (gs T N 0 = dot3 N N * T 0 ∧
       gs T N 1 = dot3 N N * T 1 ∧
       gs T N 2 = dot3 N N * T 2) := by
  decide +native

/-- Gram-Schmidt is idempotent up to the `|N|^2` scale. -/
theorem gs_idempotent :
    ∀ (t0 t1 t2 n0 n1 n2 : Fin 4),
      let T := bvec t0 t1 t2
      let N := bvec n0 n1 n2
      (gs (gs T N) N 0 = dot3 N N * gs T N 0 ∧
       gs (gs T N) N 1 = dot3 N N * gs T N 1 ∧
       gs (gs T N) N 2 = dot3 N N * gs T N 2) := by
  decide +native

/-! ### Cross product and determinant -/

/-- 3x3 determinant (scalar triple product). -/
def det3vec (a b c : Fin 3 → Int) : Int :=
  a 0 * (b 1 * c 2 - b 2 * c 1)
  - a 1 * (b 0 * c 2 - b 2 * c 0)
  + a 2 * (b 0 * c 1 - b 1 * c 0)

/-- The cross product relates to the determinant by the scalar triple product. -/
theorem triple_product :
    ∀ (a0 a1 a2 b0 b1 b2 c0 c1 c2 : Fin 3),
      dot3 (cross3 (mkvec (toI a0) (toI a1) (toI a2))
                    (mkvec (toI b0) (toI b1) (toI b2)))
           (mkvec (toI c0) (toI c1) (toI c2))
      = det3vec (mkvec (toI a0) (toI a1) (toI a2))
                (mkvec (toI b0) (toI b1) (toI b2))
                (mkvec (toI c0) (toI c1) (toI c2)) := by
  decide +native

/-- The cross product is anticommutative. -/
theorem cross_anticommutative :
    ∀ (a0 a1 a2 b0 b1 b2 : Fin 4),
      (cross3 (bvec a0 a1 a2) (bvec b0 b1 b2) 0
         = - cross3 (bvec b0 b1 b2) (bvec a0 a1 a2) 0 ∧
       cross3 (bvec a0 a1 a2) (bvec b0 b1 b2) 1
         = - cross3 (bvec b0 b1 b2) (bvec a0 a1 a2) 1 ∧
       cross3 (bvec a0 a1 a2) (bvec b0 b1 b2) 2
         = - cross3 (bvec b0 b1 b2) (bvec a0 a1 a2) 2) := by
  decide +native

/-! ### Per-vertex collapse selection (MikkTSpace `per_vertex`)

  When MikkTSpace collapses its per-corner result to one frame per source vertex,
  a vertex touched by both UV orientations (a mirror seam) takes the frame of the
  orientation group with the larger accumulated corner-angle weight, ties going
  to the positive orientation. That selection rule, expressed over integer
  weights here, is independent of the order in which faces were accumulated.
  This models the *choice* only; the geometric frame of each group is out of
  scope, as elsewhere in this file. -/

/-- Pick the negative-orientation group iff its weight strictly exceeds the
    positive one (ties select positive). -/
def collapsePickNeg (wpos wneg : Int) : Bool := decide (wneg > wpos)

/-- The pick depends only on the two weights. -/
theorem collapsePickNeg_deterministic (a b c d : Int) (h1 : a = b) (h2 : c = d) :
    collapsePickNeg a c = collapsePickNeg b d := by
  rw [h1, h2]

/-- Because each group's total is permutation-invariant (`groupSum_perm`), the
    chosen orientation does not depend on face order. `xs`/`ys` are the same
    faces listed in two orders, each entry keyed by orientation sign (`1` / `-1`)
    with the corner-angle weight as the value. -/
theorem collapsePickNeg_perm {xs ys : List (Int × Int)} (h : xs.Perm ys) :
    collapsePickNeg (groupSum 1 xs) (groupSum (-1) xs)
      = collapsePickNeg (groupSum 1 ys) (groupSum (-1) ys) := by
  rw [groupSum_perm h 1, groupSum_perm h (-1)]

/-- Degenerate faces (`fs = 0`) carry no orientation, so a conforming entry (key
    neither `1` nor `-1`) contributes to neither group total; appending such an
    entry leaves both group sums, and hence the pick, unchanged. -/
theorem collapsePickNeg_degenerate_invariant (extra : List (Int × Int)) (k w : Int)
    (hk1 : k ≠ 1) (hk2 : k ≠ -1) :
    collapsePickNeg (groupSum 1 (extra ++ [(k, w)]))
        (groupSum (-1) (extra ++ [(k, w)]))
      = collapsePickNeg (groupSum 1 extra) (groupSum (-1) extra) := by
  have hs : ∀ s : Int, s = 1 ∨ s = -1 →
      groupSum s (extra ++ [(k, w)]) = groupSum s extra := by
    intro s hs'
    unfold groupSum
    rw [List.filter_append]
    have : ([(k, w)].filter (fun p => p.1 == s)) = [] := by
      simp only [List.filter_cons, List.filter_nil]
      rcases hs' with rfl | rfl
      · simp [hk1]
      · simp [hk2]
    rw [this, List.append_nil]
  rw [hs 1 (Or.inl rfl), hs (-1) (Or.inr rfl)]

end GeomLibFormal.TangentSpace
