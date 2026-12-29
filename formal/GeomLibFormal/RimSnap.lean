/-!
# Boundary classification and rim snap

Models the rules of `geomlib_fq_boundary_build` (`src/geomlib_quadfield_boundary.c`)
and the snap loop of `geomlib_fq_rim_init`:

- a rim vertex is a corner when the angle defect `π - Σ incident angles` exceeds
  45° (`FQ_CORNERS_JOINT`), or 60° in the strict modes (`pi / 4.0`, `pi / 3.0`),
  and its turn is rounded to quarter turns;
- a rim vertex is a bend when it is not a corner and the turn between its two rim
  chords exceeds 20°;
- snapping visits the rim in order and moves the nearest grid vertex on the same
  loop to the rim point when its squared distance is below `0.25 * quad * quad`
  (half a quad); a grid vertex fixed to a corner, or already snapped, is never
  moved.

The torus-hole rim (`plain_torus(40, 20, 0.4)` punched at `(1.4, 0, 0)` with 0.35)
has 20 rim vertices: 14 corners with angle defect beyond 45°, 2 bends with chord
turn 26.2° and defect −23.9° (|defect| under 45°), and 4 mild turns (16.9° and
18.0°) that are neither corners nor bends, so snapping never moves them.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.RimSnap

/-- Degrees: a vertex is a corner when its angle defect exceeds 45° (loose) or 60°
    (strict). The boundary builder rounds the defect to quarter turns afterwards. -/
def isCorner (defect : Nat) (strict : Bool) : Bool :=
  (if strict then 60 else 45) < defect

/-- A rim vertex is a bend when it is not a corner and the turn between its rim
    chords exceeds 20°. -/
def isBend (chordTurn : Nat) (corner : Bool) : Bool :=
  (!corner) && 20 < chordTurn

/-- Squared distance in hundredths of a quad squared: half a quad is `0.5² = 25`. -/
def snapReach (d2 : Nat) : Bool := d2 < 25

/-- The torus-hole rim's staircase steps (defect 85°) are corners in both modes. -/
theorem staircase_is_corner : isCorner 85 true = true ∧ isCorner 85 false = true := by decide

/-- A 17° defect is not a corner in either mode. -/
theorem mild_defect_not_corner : isCorner 17 false = false ∧ isCorner 17 true = false := by decide

/-- Corner thresholds are strict: 45° is still not a corner in the loose mode, 60° not in
    the strict mode. -/
theorem corner_threshold_loose : isCorner 45 false = false ∧ isCorner 46 false = true := by decide
theorem corner_threshold_strict : isCorner 60 true = false ∧ isCorner 61 true = true := by decide

/-- The torus-hole rim's 16.9° and 18.0° turns are not bends (20° is still not), while
    a 21° turn is. -/
theorem turn_17_not_bend : isBend 17 false = false := by decide
theorem turn_18_not_bend : isBend 18 false = false := by decide
theorem turn_20_not_bend : isBend 20 false = false := by decide
theorem turn_21_is_bend : isBend 21 false = true := by decide

/-- A corner is never a bend. -/
theorem corner_not_bend (t : Nat) : isBend t true = false := by simp [isBend]

/-- A bend is never a corner. -/
theorem bend_not_corner (t : Nat) (c : Bool) (h : isBend t c = true) : c = false := by
  cases c with
  | false => rfl
  | true => simp [isBend] at h

/-- Any snapped grid vertex is within half a quad of the rim point. -/
theorem snap_reach_under_half_quad (d2 : Nat) (h : snapReach d2 = true) : 4 * d2 < 100 := by
  simp [snapReach] at h
  omega

/-- `geomlib_fq_rim_init` fixes a grid vertex that lies within `1e-4` edge lengths of
    a corner; a corner's grid vertex lies on the corner (distance 0). -/
def fixedAtCorner (dist10000 edge10000 : Nat) : Bool := dist10000 ≤ edge10000

theorem corner_grid_fixed (edge : Nat) : fixedAtCorner 0 edge = true := by simp [fixedAtCorner]

/-- The rim vertices whose chord turn is over 20° are the snap candidates. -/
def snapCandidates (turns : List Nat) : List Nat := turns.filter (fun t => 20 < t)

theorem snap_candidate_turn_gt_20 (turns : List Nat) (t : Nat) (h : t ∈ snapCandidates turns) :
    20 < t := by
  simp [snapCandidates] at h
  exact h.2

theorem mild_turn_not_candidate (turns : List Nat) (t : Nat) (h : t ≤ 20) :
    t ∉ snapCandidates turns := fun hm => by
  have := snap_candidate_turn_gt_20 turns t hm
  omega

/-- The snap loop: rim vertices are visited in order as eligible `(rim, grid)` pairs;
    a grid vertex already in `used` (a corner's grid point, or one snapped before)
    is skipped. -/
def snapWalk : List (Nat × Nat) → List Nat → List (Nat × Nat)
  | [], _ => []
  | (i, j) :: rest, used =>
    if j ∈ used then snapWalk rest used
    else (i, j) :: snapWalk rest (j :: used)

theorem snapWalk_snd_disjoint (steps : List (Nat × Nat)) :
    ∀ (used : List Nat) (x : Nat), x ∈ (snapWalk steps used).map Prod.snd → x ∉ used := by
  induction steps with
  | nil =>
    intro used x hx
    simp [snapWalk] at hx
  | cons step rest ih =>
    rcases step with ⟨i, j⟩
    intro used x hx
    simp only [snapWalk] at hx
    split at hx
    · rename_i hmem
      exact ih used x hx
    · rename_i hmem
      simp only [List.map, List.mem_cons] at hx
      rcases hx with rfl | hx
      · exact hmem
      · intro hxu
        exact ih (j :: used) x hx (by simp [hxu])

theorem snapWalk_nodup (steps : List (Nat × Nat)) :
    ∀ (used : List Nat), used.Nodup → ((snapWalk steps used).map Prod.snd).Nodup := by
  induction steps with
  | nil => intro used _; simp [snapWalk]
  | cons step rest ih =>
    rcases step with ⟨i, j⟩
    intro used hu
    simp only [snapWalk]
    split
    · rename_i hmem
      exact ih used hu
    · rename_i hmem
      rw [List.map, List.nodup_cons]
      constructor
      · intro hj
        exact snapWalk_snd_disjoint rest (j :: used) j hj (by simp)
      · exact ih (j :: used) (by simp [hu, hmem])

/-- A grid vertex fixed to a corner is never moved by snapping. -/
theorem snap_never_moves_fixed (steps : List (Nat × Nat)) (used : List Nat) (c : Nat)
    (hc : c ∈ used) : c ∉ (snapWalk steps used).map Prod.snd :=
  fun h => snapWalk_snd_disjoint steps used c h hc

/-- Snapping moves each grid vertex at most once. -/
theorem snap_moves_each_grid_once (steps : List (Nat × Nat)) (used : List Nat) (hu : used.Nodup) :
    ((snapWalk steps used).map Prod.snd).Nodup := snapWalk_nodup steps used hu

/-- The torus-hole rim's 4 mild turns (16.9° and 18.0°) are not bends, so snapping
    never moves them; its 2 bends (turn 26.2°, defect −23.9°, |defect| under 45°) are
    bends and not corners. -/
theorem torus_hole_mild_turns : isBend 17 false = false ∧ isBend 18 false = false := by decide
theorem torus_hole_bends : isBend 26 false = true ∧ isCorner 24 false = false := by decide

/-- The half-quad reach boundary: `0.5²` (25 hundredths) is already out of reach. -/
theorem half_quad_boundary : snapReach 24 = true ∧ snapReach 25 = false := by decide

/-! ### Vertices of a side given to its bends in order (`rim_shift`) -/

/-- Walk along the vertices of a side; each choice either skips a vertex or gives it to
    the next bend. The result pairs bends and vertices, both counted from the start. -/
def shiftWalk : List Bool → Nat → Nat → List (Nat × Nat)
  | [], _, _ => []
  | true :: rest, bend, v => (bend, v) :: shiftWalk rest (bend + 1) (v + 1)
  | false :: rest, bend, v => shiftWalk rest bend (v + 1)

/-- Later pairs have later bends and later vertices. -/
theorem shiftWalk_after (choices : List Bool) :
    ∀ (bend v : Nat) (p : Nat × Nat), p ∈ shiftWalk choices bend v → bend ≤ p.1 ∧ v ≤ p.2 := by
  induction choices with
  | nil => intro bend v p h; simp [shiftWalk] at h
  | cons c rest ih =>
    intro bend v p h
    cases c with
    | true =>
      simp only [shiftWalk, List.mem_cons] at h
      rcases h with rfl | h
      · exact ⟨Nat.le_refl _, Nat.le_refl _⟩
      · have := ih (bend + 1) (v + 1) p h
        omega
    | false =>
      simp only [shiftWalk] at h
      have := ih bend (v + 1) p h
      omega

/-- The order along the side is kept: no two bends share a vertex or swap theirs. -/
theorem shiftWalk_ordered (choices : List Bool) :
    ∀ (bend v : Nat), (shiftWalk choices bend v).Pairwise (fun p q => p.1 < q.1 ∧ p.2 < q.2) := by
  induction choices with
  | nil => intro bend v; simp [shiftWalk]
  | cons c rest ih =>
    intro bend v
    cases c with
    | true =>
      simp only [shiftWalk, List.pairwise_cons]
      refine ⟨fun p h => ?_, ih (bend + 1) (v + 1)⟩
      have := shiftWalk_after rest (bend + 1) (v + 1) p h
      omega
    | false =>
      simp only [shiftWalk]
      exact ih bend (v + 1)

/-! ### Sides that run past their corner (`part_straighten`)

A vertex at surface distance `a` of a side with surface length `len` and `steps` grid
steps goes to `steps * a / len`; the positions are compared after multiplying by `len`. -/

/-- Quads at a rim vertex that takes `turn` quarter turns. -/
def quadsAt (turn : Int) : Int := 2 - turn

/-- Turning back is half a circle: two quads leave the corner and join the vertex where
    the side turns, so the sum over the rim, and with it the topology, does not show it. -/
theorem reversal_keeps_sum (corner other : Int) :
    (quadsAt corner - 2) + (quadsAt other + 2) = quadsAt corner + quadsAt other := by omega

/-- The measured case: 3 and 2 quads wanted, 1 and 4 found. -/
theorem reversal_measured : quadsAt (-1) - 2 = 1 ∧ quadsAt 0 + 2 = 4 := by decide

/-- Spread vertices keep the order they have on the surface, so the side never turns. -/
theorem spread_increasing (steps a b : Nat) (hs : 0 < steps) (h : a < b) :
    steps * a < steps * b := Nat.mul_lt_mul_of_pos_left h hs

/-- Spread vertices stay strictly between the two corners. -/
theorem spread_inside (steps a len : Nat) (hs : 0 < steps) (h0 : 0 < a) (h1 : a < len) :
    0 < steps * a ∧ steps * a < steps * len :=
  ⟨Nat.mul_pos hs h0, Nat.mul_lt_mul_of_pos_left h1 hs⟩

/-! ### Accumulated bends in rim_shift

One list per side, excluding its two corners. Each sample carries its position,
chord turn in tenths of a degree, and the boundary builder's bend flag.
The flag can survive a merge even for a small turn. -/

structure Sample where
  pos : Nat
  turn : Nat
  bend : Bool

def hard (xs : List Sample) := (xs.filter Sample.bend).map Sample.pos

def soft : Nat → List Sample → List Nat
  | _, [] => []
  | a, x :: xs =>
    if x.bend || a + x.turn > 200 then x.pos :: soft 0 xs
    else soft (a + x.turn) xs

theorem soft_keeps_hard (xs : List Sample) (a : Nat) :
    (hard xs).Sublist (soft a xs) := by
  induction xs generalizing a with
  | nil => exact .slnil
  | cons x xs ih =>
    cases h : x.bend with
    | true =>
      simp [hard, soft, h]
      exact ih 0
    | false =>
      simp only [soft, h, Bool.false_or, decide_eq_true_eq]
      have eq : hard (x :: xs) = hard xs := by simp [hard, h]
      rw [eq]
      split
      · exact .cons _ (ih 0)
      · exact ih _

theorem soft_in_order (xs : List Sample) (a : Nat) :
    (soft a xs).Sublist (xs.map Sample.pos) := by
  induction xs generalizing a with
  | nil => exact .slnil
  | cons x xs ih =>
    rw [soft, List.map_cons]
    split
    · exact .cons_cons _ (ih 0)
    · exact .cons _ (ih _)

def selected (slots : Nat) (xs : List Sample) : List Nat :=
  if (soft 0 xs).length ≤ slots then soft 0 xs
  else if (hard xs).length ≤ slots then hard xs else []

theorem selected_fits (slots : Nat) (xs : List Sample) :
    (selected slots xs).length ≤ slots := by
  unfold selected
  split
  · assumption
  · split <;> simp_all

theorem selected_keeps_hard (slots : Nat) (xs : List Sample)
    (h : (hard xs).length ≤ slots) : (hard xs).Sublist (selected slots xs) := by
  unfold selected
  split
  · exact soft_keeps_hard xs 0
  · exact List.Sublist.refl _

theorem seed391 : selected 1 [⟨1,180,false⟩, ⟨2,180,false⟩, ⟨3,180,false⟩] = [2] := by decide
theorem strict_threshold : soft 0 [⟨1,100,false⟩, ⟨2,100,false⟩, ⟨3,1,false⟩] = [3] := by decide
theorem scarce_slots : selected 1 [⟨1,180,false⟩, ⟨2,180,false⟩, ⟨3,260,true⟩] = [3] := by decide

end GeomLibFormal.RimSnap
