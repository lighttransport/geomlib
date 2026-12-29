/-!
  GeomLibFormal — quad remeshing: unfold and pairing invariants.

  Core-Lean only (no mathlib). The models follow the integer arithmetic of the
  open-surface lattice path:

  * `fq_rot_vec` (`src/geomlib_quad_internal.h`) and `lattice_rot`
    (`src/geomlib_quadfield_lattice.c`) turn a vector by a quarter turn;
  * `fq_unfold_uv` (`src/geomlib_quadfield_solve.c`) reconstructs a vertex
    position from its unknown, its quarter turns and its offset;
  * `part_unfold` (`src/geomlib_quadfield_part.c`) pins the points of the
    boundary loop during unfolding: both dof components become -1 and the
    offset becomes the current UV, and `fq_unfold_eval` zeroes the gradient
    where dof is -1, so the unknown stays 0;
  * `lattice_lengths` (`src/geomlib_quadfield_lattice.c`) sums the side
    vectors of the arcs on a loop, so a loop's length is the sum of its sides';
  * `part_pairing` turns triangles into quads two at a time.

  Covered properties:
  * quarter turns form a group action of `Z/4` on the integer plane, preserve
    the determinant and have inverses;
  * a pinned loop vertex keeps its UV through any number of update steps;
  * any linear step count of a loop vector equals the sum over its sides;
  * the Moebius strip's 576 triangles give 288 quads with none left over, and
    287 quads or fewer leave at least two triangles.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.QuadRemesh

abbrev V2 := Int × Int

/-- Quarter turns, `k` taken mod 4, as in `fq_rot_vec` and `lattice_rot`. -/
def rot2 (k : Nat) (v : V2) : V2 :=
  match k % 4 with
  | 0 => v
  | 1 => (-v.2, v.1)
  | 2 => (-v.1, -v.2)
  | _ => (v.2, -v.1)

/-- `rot2` depends on `k` only through `k % 4`. -/
theorem rot2_mod (k : Nat) (v : V2) : rot2 k v = rot2 (k % 4) v := by
  simp [rot2]

/-- A quarter turn by zero leaves a vector alone. -/
theorem rot2_zero (v : V2) : rot2 0 v = v := by
  rfl

/-- Two quarter turns add up. -/
theorem rot2_comp (a b : Nat) (v : V2) : rot2 a (rot2 b v) = rot2 (a + b) v := by
  have ha : a % 4 = 0 ∨ a % 4 = 1 ∨ a % 4 = 2 ∨ a % 4 = 3 := by omega
  have hb : b % 4 = 0 ∨ b % 4 = 1 ∨ b % 4 = 2 ∨ b % 4 = 3 := by omega
  rw [rot2_mod a (rot2 b v), rot2_mod b v, rot2_mod (a + b) v, Nat.add_mod a b 4]
  rcases ha with h | h | h | h <;> rcases hb with h' | h' | h' | h' <;>
    (rw [h, h']; simp [rot2]) <;>
    cases v with
    | mk x y => simp <;> omega

/-- `4 - k % 4` quarter turns undo `k` quarter turns. -/
theorem rot2_inv (k : Nat) (v : V2) : rot2 (4 - k % 4) (rot2 k v) = v := by
  rw [rot2_comp, rot2_mod (4 - k % 4 + k) v]
  have h : (4 - k % 4 + k) % 4 = 0 := by omega
  rw [h]
  rfl

/-- A quarter turn keeps the determinant of two vectors. -/
theorem rot2_det (k : Nat) (u v : V2) :
    (rot2 k u).1 * (rot2 k v).2 - (rot2 k u).2 * (rot2 k v).1 = u.1 * v.2 - u.2 * v.1 := by
  have hk : k % 4 = 0 ∨ k % 4 = 1 ∨ k % 4 = 2 ∨ k % 4 = 3 := by omega
  rw [rot2_mod k u, rot2_mod k v]
  rcases hk with h | h | h | h <;> (rw [h]; simp [rot2]) <;>
    cases u with
    | mk u1 u2 => cases v with
      | mk v1 v2 =>
        simp [Int.neg_mul, Int.mul_neg, Int.sub_eq_add_neg, Int.add_comm]

/-! ### Unfolding with the boundary loop pinned -/

/-- Reconstruction of `fq_unfold_uv`: an unknown `var >= 0` moves by its quarter turns
    and offset; a fixed vertex (`var < 0`) stays at its offset. -/
def unfoldUV (var : Int) (rot : Nat) (off z : V2) : V2 :=
  if var ≥ 0 then ((rot2 rot z).1 + off.1, (rot2 rot z).2 + off.2) else off

/-- `geomlib_fq_unfold` initialises each unknown as `rot⁻¹ (uv - off)`. -/
def initZ (rot : Nat) (off uv : V2) : V2 :=
  rot2 (4 - rot % 4) (uv.1 - off.1, uv.2 - off.2)

/-- A quarter turn of the zero vector is the zero vector. -/
theorem rot2_zero_vec (k : Nat) : rot2 k ((0 : Int), 0) = (0, 0) := by
  have hk : k % 4 = 0 ∨ k % 4 = 1 ∨ k % 4 = 2 ∨ k % 4 = 3 := by omega
  rcases hk with h | h | h | h <;> (rw [rot2_mod k ((0 : Int), 0), h]; simp [rot2])

/-- The initial unknown of a pinned vertex is zero: its offset is its current UV. -/
theorem initZ_pinned (rot : Nat) (uv : V2) : initZ rot uv uv = (0, 0) := by
  unfold initZ
  have h : (uv.1 - uv.1, uv.2 - uv.2) = ((0 : Int), 0) := by simp
  rw [h, rot2_zero_vec]

/-- A pinned loop vertex (both dof components -1, offset set to its current UV) keeps
    its UV. -/
theorem pinned_keeps_uv (rot : Nat) (uv : V2) : unfoldUV 0 rot uv (initZ rot uv uv) = uv := by
  rw [initZ_pinned]
  simp [unfoldUV, rot2_zero_vec]

/-- One gradient update of the unknowns, `z - a * g` (any step length `a`). -/
def stepZ (a : Int) (z g : V2) : V2 := (z.1 - a * g.1, z.2 - a * g.2)

/-- `n` gradient updates whose gradient component is zeroed at a fixed dof. -/
def runSteps : Nat → (Nat → Int) → V2 → V2
  | 0, _, z => z
  | n + 1, a, z => runSteps n a (stepZ (a n) z ((0 : Int), 0))

/-- A fixed dof stays at zero unknown through any number of updates, since
    `fq_unfold_eval` zeroes its gradient. -/
theorem frozen_unknown_stays_zero (n : Nat) (a : Nat → Int) : runSteps n a ((0 : Int), 0) = (0, 0) := by
  induction n generalizing a with
  | zero => rfl
  | succ m ih =>
    simp only [runSteps]
    have hstep : stepZ (a m) ((0 : Int), 0) ((0 : Int), 0) = (0, 0) := by simp [stepZ]
    rw [hstep]
    exact ih a

/-- A loop vertex pinned by `part_unfold` keeps its UV through any number of update
    steps: its unknown starts at zero and every gradient there is zeroed. -/
theorem pinned_keeps_uv_steps (n : Nat) (a : Nat → Int) (rot : Nat) (uv : V2) :
    unfoldUV 0 rot uv (runSteps n a (initZ rot uv uv)) = uv := by
  rw [initZ_pinned, frozen_unknown_stays_zero n a, ← initZ_pinned]
  exact pinned_keeps_uv rot uv

/-! ### Side lengths of a lattice loop -/

/-- Integer vector addition for lattice length vectors. -/
def vadd (u v : V2) : V2 := (u.1 + v.1, u.2 + v.2)

/-- Sum of a list of length vectors; the empty sum is the zero vector. -/
def vsum : List V2 → V2
  | [] => (0, 0)
  | x :: xs => vadd x (vsum xs)

/-- Vector addition is associative. -/
theorem vadd_assoc (a b c : V2) : vadd (vadd a b) c = vadd a (vadd b c) := by
  cases a with
  | mk a1 a2 => cases b with
    | mk b1 b2 => cases c with
      | mk c1 c2 => simp [vadd] <;> omega

/-- The sum of two concatenated lists. -/
theorem vsum_append (l1 l2 : List V2) : vsum (l1 ++ l2) = vadd (vsum l1) (vsum l2) := by
  induction l1 with
  | nil => simp [vsum, vadd]
  | cons x xs ih =>
    simp only [List.cons_append, vsum]
    rw [ih, vadd_assoc]

/-- A step count is a linear functional on length vectors (a lattice basis row
    dotted with the lattice point). -/
def dot (b x : V2) : Int := b.1 * x.1 + b.2 * x.2

/-- The step count of a sum is the sum of the step counts. -/
theorem dot_vadd (b u v : V2) : dot b (vadd u v) = dot b u + dot b v := by
  cases b with
  | mk b1 b2 => cases u with
    | mk u1 u2 => cases v with
      | mk v1 v2 =>
        simp [dot, vadd, Int.mul_add]
        omega

/-- The step count of a list sum is the sum of the step counts. -/
theorem dot_vsum (b : V2) : ∀ l : List V2, dot b (vsum l) = (l.map (dot b)).sum
  | [] => by simp [vsum, dot]
  | x :: xs => by
    simp only [vsum, dot_vadd, List.map, List.sum_cons]
    rw [dot_vsum b xs]

/-- `lattice_lengths` sums the arcs' vectors into their loop and into each side; a
    loop's step count is therefore the sum of its sides' step counts. -/
theorem loop_steps_are_side_sum (b : V2) (sides : List (List V2)) :
    dot b (vsum sides.flatten) = (sides.map (fun s => dot b (vsum s))).sum := by
  induction sides with
  | nil => simp [vsum, dot]
  | cons s ss ih =>
    rw [List.flatten_cons, vsum_append, dot_vadd, List.map, List.sum_cons, dot_vsum b s, ih]

/-! ### Pairing counts -/

/-- A quad made by pairing takes two triangles: `T = 2q + t`. -/
def PairingCount (T q t : Nat) : Prop := T = 2 * q + t

/-- With every triangle paired, the quad count is half the triangle count. -/
theorem pairing_all_quads {T q : Nat} (h : PairingCount T q 0) : T = 2 * q := by
  unfold PairingCount at h
  omega

/-- The Moebius strip is a 48 x 6 grid of cells, two triangles each. -/
theorem moebius_triangles : 48 * 6 * 2 = 576 := by decide

/-- The Moebius strip with every triangle paired has 288 quads. -/
theorem moebius_all_quads {q : Nat} (h : PairingCount 576 q 0) : q = 288 := by
  unfold PairingCount at h
  omega

/-- Fewer than 288 quads leave at least two triangles unpaired. -/
theorem moebius_short_leaves_triangles {q t : Nat} (h : PairingCount 576 q t) (hq : q ≤ 287) :
    2 ≤ t := by
  unfold PairingCount at h
  omega

/-- The Moebius strip's size gate: `want = area / size² = 216.37`, so 288 quads (the
    all-quad pairing) give `ratio = 288 / want = 1.331`, over the 1.33 gate. -/
theorem moebius_size_gate_fails {q want100 : Nat} (hq : 288 ≤ q) (hw : want100 ≤ 21654) :
    10000 * q > 133 * want100 := by
  omega

/-- No pairing of the Moebius strip passes both the all-quad requirement and the 1.33
    size gate: `q ≤ 287` leaves at least two triangles, and `q ≥ 288` is over the size
    gate (`want = 216.37`). -/
theorem moebius_no_pass {q t : Nat} (h : PairingCount 576 q t) :
    (288 ≤ q ∧ 10000 * q > 133 * 21637) ∨ 2 ≤ t := by
  unfold PairingCount at h
  omega

/-! ### Fusing an L-BFGS update with the following dot product

Each row gives the current coordinate, the update direction and the next
history coordinate. `update` includes the fixed coefficient of this sweep.
`accum` takes the running sum, history coordinate and updated coordinate.
Both operations are arbitrary deterministic functions. No associativity or
distributivity assumption is needed, even for rounded operations. -/

section
variable {α : Type} (update : α → α → α) (accum : α → α → α → α)

def twoPass (s : α) (rows : List (α × α × α)) : List α × α :=
  let tmp := rows.map fun (x, y, z) => (update x y, z)
  (tmp.map Prod.fst, tmp.foldl (fun a p => accum a p.2 p.1) s)

def updateDot (s : α) : List (α × α × α) → List α × α
  | [] => ([], s)
  | (x, y, z) :: rows =>
    let u := update x y
    let (rest, dot) := updateDot (accum s z u) rows
    (u :: rest, dot)

theorem updateDot_eq_twoPass (s : α) (rows : List (α × α × α)) :
    updateDot update accum s rows = twoPass update accum s rows := by
  induction rows generalizing s with
  | nil => rfl
  | cons row rows ih =>
    obtain ⟨x, y, z⟩ := row
    simp only [updateDot, ih]
    rfl

end
end GeomLibFormal.QuadRemesh
