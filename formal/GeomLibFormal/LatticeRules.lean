/-!
  GeomLibFormal — boundary lattice rules: step minimums and bend penalties.

  Core-Lean only (no mathlib). Step counts of lattice sides are exact integers, so
  the branch tests of `lattice_open_cost` and `lattice_bent_penalty`
  (`src/geomlib_quadfield_lattice.c`) are modeled on `Int`:

  * `smallTerm m x` — the `10.0 * small` term: a side whose signed length `x` is
    below its minimum `m` pays `m - x`, otherwise nothing. Minimums are 1 for an
    arc between corners and 3 for a whole loop (`lattice_lengths`);
  * `loopMinActive b` — `lattice_loop_bends`: a loop with 4 to 249 bends gets a
    `loopmin` of `b` steps (`nb > 3 && nb < 250`);
  * `loopPenalty w b x` — the loop term: `w * (b - |x|)^2` when `|x| < b`, else 0,
    with weight `FQ_LATTICE_LOOP_WEIGHT = 5`;
  * `bentSidePenalty w x` — the short bent side term: `w * (2 - |x|)^2` when
    `2|x| < 3` (`|x| < 1.5`), else 0; for an integer side count that is one quad
    or less;
  * `sqSum ds` — the `even` side-length term (`uneven = Σ (|x_l| - lengeo_l)^2`).

  Consequences proved here: every penalty is non-negative and is zero exactly when
  its rule is met. A loop with `b` bends (4 ≤ b ≤ 249) pays nothing exactly when
  `|x| ≥ b`: any map with fewer steps is penalised. A short bent side pays nothing
  exactly when `|x| ≥ 2`: a side with one quad or zero is penalised. The squared
  side-length mismatch is zero exactly when every side matches its geometric
  length.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.LatticeRules

/-- Absolute value on `Int`. -/
def iabs (x : Int) : Int := if x < 0 then -x else x

theorem iabs_nonneg (x : Int) : 0 ≤ iabs x := by
  unfold iabs
  split <;> omega

theorem iabs_zero_iff (x : Int) : iabs x = 0 ↔ x = 0 := by
  unfold iabs
  split <;> omega

/-- `0 ≤ x * x` for integers (no library lemma in core). -/
theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  have h : 0 ≤ x ∨ x < 0 := by omega
  rcases h with h | h
  · exact Int.mul_nonneg h h
  · have hp : 0 ≤ (-x) * (-x) := Int.mul_nonneg (by omega) (by omega)
    have he : (-x) * (-x) = x * x := by
      rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rwa [he] at hp

theorem sq_pos_iff (x : Int) : 0 < x * x ↔ x ≠ 0 := by
  constructor
  · intro h h0
    rw [h0] at h
    have h0' : (0 : Int) * 0 = 0 := by simp
    rw [h0'] at h
    omega
  · intro hne
    have h : 0 ≤ x ∨ x < 0 := by omega
    rcases h with h | h
    · exact Int.mul_pos (by omega) (by omega)
    · have hp : 0 < (-x) * (-x) := Int.mul_pos (by omega) (by omega)
      have he : (-x) * (-x) = x * x := by
        rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
      rwa [he] at hp

/-! ### Step minimums -/

/-- `10.0 * small` term of `lattice_open_cost`: `m - x` when `x < m`, else 0. -/
def smallTerm (m x : Int) : Int :=
  if x < m then m - x else 0

theorem smallTerm_nonneg (m x : Int) : 0 ≤ smallTerm m x := by
  unfold smallTerm
  split <;> omega

theorem smallTerm_eq_zero_iff (m x : Int) : smallTerm m x = 0 ↔ m ≤ x := by
  unfold smallTerm
  split
  · rename_i h
    constructor <;> omega
  · rename_i h
    have hm : m ≤ x := by omega
    simp [hm]

/-- `lattice_lengths`: an arc between corners needs at least one step, a whole loop
    at least three (`lenmin` is 1 for sides and 3 for loops). -/
def arcMin : Int := 1
def loopMin : Int := 3

theorem loop_needs_three (x : Int) (h : smallTerm loopMin x = 0) : 3 ≤ x := by
  have h' := (smallTerm_eq_zero_iff loopMin x).mp h
  exact h'

/-- `lattice_loop_bends` gives a loop a step minimum only for `nb > 3 && nb < 250`. -/
def loopMinActive (b : Nat) : Prop := 3 < b ∧ b < 250

theorem loopMinActive_bounds {b : Nat} (h : loopMinActive b) : 4 ≤ b ∧ b ≤ 249 := by
  unfold loopMinActive at h
  omega

theorem loopMinActive_of_bounds {b : Nat} (h1 : 4 ≤ b) (h2 : b ≤ 249) : loopMinActive b := by
  unfold loopMinActive
  omega

/-! ### Bend penalties -/

/-- Loop term of `lattice_bent_penalty` (`FQ_LATTICE_LOOP_WEIGHT = 5`): a loop short
    of its bend minimum `b` pays `w * (b - |x|)^2`. -/
def loopPenalty (w b x : Int) : Int :=
  if iabs x < b then w * (b - iabs x) * (b - iabs x) else 0

theorem loopPenalty_nonneg (w b x : Int) (hw : 0 ≤ w) : 0 ≤ loopPenalty w b x := by
  unfold loopPenalty
  split
  · rename_i h
    have he : 0 ≤ b - iabs x := by omega
    have h1 : 0 ≤ (b - iabs x) * (b - iabs x) := sq_nonneg _
    have h2 : 0 ≤ w * ((b - iabs x) * (b - iabs x)) := Int.mul_nonneg hw h1
    rw [Int.mul_assoc]
    exact h2
  · omega

/-- A loop with bend minimum `b` pays nothing exactly when it has at least `b`
    steps: any map that leaves fewer steps than bends is penalised. -/
theorem loopPenalty_eq_zero_iff (w b x : Int) (hw : 0 < w) :
    loopPenalty w b x = 0 ↔ b ≤ iabs x := by
  unfold loopPenalty
  split
  · rename_i hlt
    have he : b - iabs x ≠ 0 := by omega
    have hsq : 0 < (b - iabs x) * (b - iabs x) := (sq_pos_iff _).mpr he
    have hpos : 0 < w * (b - iabs x) * (b - iabs x) := by
      have h2 : 0 < w * ((b - iabs x) * (b - iabs x)) := Int.mul_pos hw hsq
      rw [Int.mul_assoc]
      exact h2
    constructor <;> intro h <;> omega
  · rename_i hge
    have h : b ≤ iabs x := by omega
    simp [h]

theorem loopPenalty_pos_of_short (w b x : Int) (hw : 0 < w) (h : iabs x < b) :
    0 < loopPenalty w b x := by
  have hnn := loopPenalty_nonneg w b x (by omega)
  have hne : loopPenalty w b x ≠ 0 := by
    intro h0
    have hge := (loopPenalty_eq_zero_iff w b x hw).mp h0
    omega
  omega

/-- Short bent side term of `lattice_open_cost` and `lattice_bent_penalty`: the C
    test `|x| < 1.5` is `2 * |x| < 3`; for an integer step count that is one quad
    or zero. -/
def bentSidePenalty (w x : Int) : Int :=
  if 2 * iabs x < 3 then w * (2 - iabs x) * (2 - iabs x) else 0

theorem bentSidePenalty_nonneg (w x : Int) (hw : 0 ≤ w) : 0 ≤ bentSidePenalty w x := by
  unfold bentSidePenalty
  split
  · rename_i h
    have he : 0 ≤ 2 - iabs x := by omega
    have h1 : 0 ≤ (2 - iabs x) * (2 - iabs x) := sq_nonneg _
    have h2 : 0 ≤ w * ((2 - iabs x) * (2 - iabs x)) := Int.mul_nonneg hw h1
    rw [Int.mul_assoc]
    exact h2
  · omega

/-- A bent side pays nothing exactly when it gets at least two quads. -/
theorem bentSidePenalty_eq_zero_iff (w x : Int) (hw : 0 < w) :
    bentSidePenalty w x = 0 ↔ 2 ≤ iabs x := by
  unfold bentSidePenalty
  split
  · rename_i hlt
    have he : 2 - iabs x ≠ 0 := by omega
    have hsq : 0 < (2 - iabs x) * (2 - iabs x) := (sq_pos_iff _).mpr he
    have hpos : 0 < w * (2 - iabs x) * (2 - iabs x) := by
      have h2 : 0 < w * ((2 - iabs x) * (2 - iabs x)) := Int.mul_pos hw hsq
      rw [Int.mul_assoc]
      exact h2
    constructor <;> intro h <;> omega
  · rename_i hge
    have h : 2 ≤ iabs x := by omega
    simp [h]

theorem bentSidePenalty_pos_of_one (w x : Int) (hw : 0 < w) (h : 2 * iabs x < 3) :
    0 < bentSidePenalty w x := by
  have hnn := bentSidePenalty_nonneg w x (by omega)
  have hne : bentSidePenalty w x ≠ 0 := by
    intro h0
    have hge := (bentSidePenalty_eq_zero_iff w x hw).mp h0
    omega
  omega

/-! ### Squared side-length mismatch (`even` term) -/

/-- Sum of squared side-length residuals (`uneven` in `lattice_open_cost`). -/
def sqSum (ds : List Int) : Int := (ds.map (fun d => d * d)).sum

theorem sqSum_nil : sqSum [] = 0 := by simp [sqSum]

theorem sqSum_cons (d : Int) (rest : List Int) : sqSum (d :: rest) = d * d + sqSum rest := by
  simp [sqSum]

theorem sqSum_nonneg (ds : List Int) : 0 ≤ sqSum ds := by
  induction ds with
  | nil => rw [sqSum_nil]; omega
  | cons d rest ih =>
    rw [sqSum_cons]
    have hd : 0 ≤ d * d := sq_nonneg d
    omega

/-- The squared mismatch is zero exactly when every side matches its geometric
    length. -/
theorem sqSum_eq_zero_iff (ds : List Int) : sqSum ds = 0 ↔ ∀ d ∈ ds, d = 0 := by
  induction ds with
  | nil => simp [sqSum]
  | cons d rest ih =>
    rw [sqSum_cons]
    have hd : 0 ≤ d * d := sq_nonneg d
    have hr : 0 ≤ sqSum rest := sqSum_nonneg rest
    constructor
    · intro h x hx
      have hd0 : d = 0 := by
        have hz : d * d = 0 := by omega
        rcases Int.mul_eq_zero.mp hz with h1 | h1 <;> exact h1
      have hr0 : sqSum rest = 0 := by omega
      rcases List.mem_cons.mp hx with rfl | hx'
      · exact hd0
      · exact (ih.mp hr0) x hx'
    · intro h
      have hd0 : d = 0 := h d (by simp)
      have hr0 : sqSum rest = 0 := ih.mpr (fun x hx => h x (by simp [hx]))
      rw [hd0, hr0]
      simp

/-! ### Floor of long sides and the gap retry

Lengths and measures are integers in thousandths (1500 is 1.5 quads). -/

/-- `lattice_lengths` with `floor_sides`: a side longer than 1.5 quads needs its length
    rounded up in steps, any other side one step. -/
def sideFloor (geo : Nat) : Nat :=
  if 1500 < geo then (geo + 999) / 1000 else 1

theorem sideFloor_pos (geo : Nat) : 1 ≤ sideFloor geo := by
  unfold sideFloor
  split <;> omega

/-- A long side that meets its floor has steps of at most one quad on average. -/
theorem sideFloor_covers (geo : Nat) (h : 1500 < geo) : geo ≤ 1000 * sideFloor geo := by
  unfold sideFloor
  rw [ite_eq_left h]
  omega

/-- The floor asks for less than one step more than the length. -/
theorem sideFloor_tight (geo : Nat) (h : 1500 < geo) : 1000 * sideFloor geo < geo + 1000 := by
  unfold sideFloor
  rw [ite_eq_left h]
  omega

/-- A side of 2 to 3 quads gets the floor 3 of a whole loop, so loops need a marker of
    their own (`lenloop`). -/
theorem sideFloor_meets_loopMin : (sideFloor 2500 : Int) = loopMin := by decide

/-- `part_keeps`: above the gate, or no lower than before. -/
def keeps (now was gate : Int) : Prop := gate < now ∨ was ≤ now

/-- A measure that passed its gate still passes it. -/
theorem keeps_gate (now was gate : Int) (h : keeps now was gate) (hw : gate < was) : gate < now := by
  unfold keeps at h
  omega

/-- A measure that failed its gate does not get worse. -/
theorem keeps_not_worse (now was gate : Int) (h : keeps now was gate) (hw : was ≤ gate) : was ≤ now := by
  unfold keeps at h
  omega

structure Quality where
  gap : Int
  cover : Int
  ratio : Int
  jac : Int
  corner : Int
  loops : Nat
  chi : Int

/-- What a retry has to gain: the first of gap, worst corner, cover and count that is
    outside its gate gets better, and a closed gap stays closed. -/
def gains (now was : Quality) : Prop :=
  (150 < was.gap ∧ now.gap < was.gap) ∨
  (was.gap ≤ 150 ∧ now.gap ≤ 150 ∧
    ((was.corner ≤ 200 ∧ was.corner < now.corner) ∨
     (200 < was.corner ∧ was.cover < 980 ∧ was.cover < now.cover) ∨
     (200 < was.corner ∧ 980 ≤ was.cover ∧ 1330 < was.ratio ∧ now.ratio < was.ratio) ∨
     (200 < was.corner ∧ 980 ≤ was.cover ∧ was.ratio < 750 ∧ was.ratio < now.ratio)))

/-- `part_closer`: when a retry replaces the result. -/
def closer (now was : Quality) : Prop :=
  gains now was ∧ now.loops = was.loops ∧ now.chi = was.chi ∧
  keeps now.jac was.jac 200 ∧ keeps now.corner was.corner 200 ∧ keeps now.cover was.cover 980 ∧
  keeps (-now.ratio) (-was.ratio) (-1330) ∧ keeps now.ratio was.ratio 750

/-- The gap gets smaller or is inside its gate. -/
theorem closer_gap (now was : Quality) (h : closer now was) :
    now.gap < was.gap ∨ now.gap ≤ 150 := by
  have := h.1
  unfold gains at this
  omega

/-- A closed gap is never given up for a better corner. -/
theorem closer_gap_gate (now was : Quality) (h : closer now was) (hg : was.gap ≤ 150) :
    now.gap ≤ 150 := by
  have := h.1
  unfold gains at this
  omega

theorem closer_topology (now was : Quality) (h : closer now was) :
    now.loops = was.loops ∧ now.chi = was.chi := ⟨h.2.1, h.2.2.1⟩

/-- A result inside every gate is only replaced by one inside every gate. -/
theorem closer_keeps_gates (now was : Quality) (h : closer now was)
    (hj : 200 < was.jac) (hk : 200 < was.corner) (hc : 980 < was.cover)
    (hr : was.ratio < 1330) (hl : 750 < was.ratio) :
    200 < now.jac ∧ 200 < now.corner ∧ 980 < now.cover ∧ now.ratio < 1330 ∧ 750 < now.ratio := by
  rcases h with ⟨_, _, _, h1, h2, h3, h4, h5⟩
  unfold keeps at h1 h2 h3 h4 h5
  omega

/-- No result is replaced by itself. -/
theorem closer_irrefl (q : Quality) : ¬ closer q q := fun h => by
  have := h.1
  unfold gains at this
  omega

/-- A result inside every gate is never replaced, so it needs no second search. -/
theorem gains_only_failing (now was : Quality) (h : gains now was) :
    150 < was.gap ∨ was.corner ≤ 200 ∨ was.cover < 980 ∨ 1330 < was.ratio ∨ was.ratio < 750 := by
  unfold gains at h
  omega

/-- Two results never replace each other. -/
theorem closer_asymm (a b : Quality) (h1 : closer a b) (h2 : closer b a) : False := by
  rcases h1 with ⟨g1, _, _, _, k1, c1, r1, l1⟩
  rcases h2 with ⟨g2, _, _, _, k2, c2, r2, l2⟩
  unfold gains at g1 g2
  unfold keeps at k1 c1 r1 l1 k2 c2 r2 l2
  omega

end GeomLibFormal.LatticeRules
