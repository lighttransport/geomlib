/-!
# Single-coordinate lattice walk

Model the exact identities used by `lattice_walk` for both quadratic forms
and for the lengths of the sides. Fix every coordinate except the one being
tried. The diagonal entry is a, the two cross terms contribute b, and the
constant part is c. Integer coefficients allow a common fixed-point scale.
Cost comparisons below use units of 10⁻¹². They assume exact recomputation
between passes and make no claim about floating-point roundoff.
-/

namespace GeomLibFormal.LatticeWalk

def form (a b c x : Int) := a * x * x + b * x + c

theorem unit_step (a b c x d : Int) (hd : d = -1 ∨ d = 1) :
    form a b c (x + d) = form a b c x + d * (2 * a * x + b) + a := by
  unfold form
  rcases hd with rfl | rfl <;> grind

/-- Each row of the symmetrized matrix uses coefficient Mᵢⱼ + Mⱼᵢ.
    The same linear update works with a side's coefficient. -/
theorem linear_update (coef rest x d : Int) :
    coef * (x + d) + rest = (coef * x + rest) + d * coef := by grind

def accept (best trial : Int) : Int :=
  if trial < best - 1 then trial else best

theorem accept_decreases (best trial : Int) :
    accept best trial = best ∨ accept best trial < best - 1 := by
  unfold accept
  split <;> omega

/-- The two directions are tried in order, with the second evaluated at
    the updated point. If the negative step succeeds, the positive step
    would undo it and therefore cannot be accepted in exact arithmetic. -/
def coordinate (cost : Int → Int) (x : Int) : Int :=
  let y := if cost (x - 1) < cost x - 1 then x - 1 else x
  if cost (y + 1) < cost y - 1 then y + 1 else y

theorem no_immediate_reversal (cost : Int → Int) (x : Int)
    (h : cost (x - 1) < cost x - 1) : coordinate cost x = x - 1 := by
  simp [coordinate, h]
  omega

theorem coordinate_progress (cost : Int → Int) (x : Int) :
    coordinate cost x = x ∨
    ((coordinate cost x = x - 1 ∨ coordinate cost x = x + 1) ∧
      cost (coordinate cost x) < cost x - 1) := by
  by_cases h : cost (x - 1) < cost x - 1
  · rw [no_immediate_reversal cost x h]
    exact Or.inr ⟨Or.inl rfl, h⟩
  · simp only [coordinate, h, ↓reduceIte]
    split <;> simp_all

/-- Trials appear in execution order, so a later trial can depend on earlier
    accepted steps. A pass cannot increase cost. -/
theorem pass_bound (trials : List Int) (best : Int) :
    trials.foldl accept best ≤ best := by
  induction trials generalizing best with
  | nil => exact Int.le_refl _
  | cons t ts ih =>
    rw [List.foldl_cons]
    have := ih (accept best t)
    have := accept_decreases best t
    omega

def walk : Nat → (Int → List Int) → Int → Int
  | 0, _, best => best
  | fuel + 1, trials, best =>
    let after := (trials best).foldl accept best
    if after = best then best else walk fuel trials after

theorem walk_bound (fuel : Nat) (trials : Int → List Int) (best : Int) :
    walk fuel trials best ≤ best := by
  induction fuel generalizing best with
  | zero => exact Int.le_refl _
  | succ n ih =>
    simp only [walk]
    split
    · exact Int.le_refl _
    · exact Int.le_trans (ih _) (pass_bound _ _)

theorem tie_stops : walk 20 (fun b => [b - 1, b]) 10 = 10 := by decide
theorem pass_limit : walk 20 (fun b => [b - 2]) 100 = 60 := by decide

end GeomLibFormal.LatticeWalk
