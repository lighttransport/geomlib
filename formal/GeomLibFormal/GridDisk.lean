/-!
Discrete invariants of disk_paths, disk_fill and disk_trial in
geomlib_quadfield_part.c. The scanline proof takes the vertical crossings
of a simple unit polygon as input. It assumes the even/odd interior rule
and does not prove a Jordan curve theorem or floating-point accuracy.
-/
namespace GeomLibFormal.GridDisk

abbrev Point := Int × Int

def norm (p : Point) := p.1.natAbs + p.2.natAbs

/-- The path search prunes prefixes too far from the origin to close. -/
def reachable (p : Point) (remaining : Nat) := norm p ≤ remaining

theorem final_step {p : Point} (h : reachable p 0) : p = (0, 0) := by
  rcases p with ⟨x,y⟩
  simp [reachable, norm] at h
  simp [h.1,h.2]

/-- Pruning is safe for a suffix consisting of unit grid steps. -/
inductive Return : Point → Nat → Prop
  | done : Return (0,0) 0
  | step {x y a b : Int} {n : Nat}
      (unit : (x-a).natAbs + (y-b).natAbs = 1)
      (rest : Return (a,b) n) : Return (x,y) (n+1)

theorem no_false_prune {p : Point} {n} (h : Return p n) : reachable p n := by
  induction h with
  | done => simp [reachable, norm]
  | step unit _ ih =>
    simp [reachable, norm] at ih ⊢
    omega

/-- One crossing bit per column. Each output cell is immediately to
the right of the tested vertical edge. Include a final exterior column. -/
def fill (inside : Bool) : List Bool → List Bool
  | [] => []
  | c :: cs => (inside ^^ c) :: fill (inside ^^ c) cs

/-- Recover vertical boundary edges from neighboring filled cells. -/
def boundary (inside : Bool) : List Bool → List Bool
  | [] => []
  | b :: bs => (inside ^^ b) :: boundary b bs

theorem preserves_crossings (cs : List Bool) (b : Bool) :
    boundary b (fill b cs) = cs := by
  induction cs generalizing b with
  | nil => rfl
  | cons c cs ih => cases b <;> cases c <;> simp [boundary, fill, ih]

theorem unique_fill (bs : List Bool) (b : Bool) :
    fill b (boundary b bs) = bs := by
  induction bs generalizing b with
  | nil => rfl
  | cons c cs ih => cases b <;> cases c <;> simp [boundary, fill, ih]

/-- With the exterior fixed to false on the left, exactly the columns
preceded by an odd number of vertical crossings are inside. -/
theorem scan_parity (cs : List Bool) (b : Bool) :
    (fill b cs).getLast?.getD b = (b ^^ (cs.count true % 2 == 1)) := by
  induction cs generalizing b with
  | nil => cases b <;> rfl
  | cons c cs ih =>
    have last (v : Bool) (xs : List Bool) :
        (v :: xs).getLast?.getD b = xs.getLast?.getD v := by
      cases xs <;> simp [List.getLast?]
    simp only [fill, last, ih]
    have h : cs.count true % 2 = 0 ∨ cs.count true % 2 = 1 := by omega
    rcases h with h | h
    · have t : (cs.count true + 1) % 2 = 1 := by omega
      cases b <;> cases c <;> simp [h, t]
    · have t : (cs.count true + 1) % 2 = 0 := by omega
      cases b <;> cases c <;> simp [h, t]

/-- A vertical edge contributes x times its signed step to the path
area. On a counterclockwise simple boundary the first crossing enters
the row (downward edge) and the next exits (upward edge). -/
def signedArea (x : Int) (inside : Bool) : List Bool → Int
  | [] => 0
  | false :: cs => signedArea (x+1) inside cs
  | true :: cs => (if inside then x else -x) + signedArea (x+1) (!inside) cs

/-- Row version of the area check in disk_fill, generalized to a suffix
starting at column x. A row ending outside at both ends has no offset. -/
theorem scan_area (cs : List Bool) (x : Int) (b : Bool)
    (outside : (fill b cs).getLast?.getD b = false) :
    signedArea x b cs = ((fill b cs).count true : Int) + (if b then x else 0) := by
  induction cs generalizing x b with
  | nil => cases b <;> simp_all [fill, signedArea]
  | cons c cs ih =>
    have last (v : Bool) (xs : List Bool) :
        (v :: xs).getLast?.getD b = xs.getLast?.getD v := by
      cases xs <;> simp [List.getLast?]
    simp only [fill, last] at outside
    have h := ih (x+1) (b ^^ c) outside
    cases b <;> cases c <;> simp [fill, signedArea] at h ⊢ <;> omega

theorem polygon_row (cs : List Bool) (even : cs.count true % 2 = 0) :
    signedArea 0 false cs = ((fill false cs).count true : Int) := by
  have outside := scan_parity cs false
  simp [even] at outside
  simpa using scan_area cs 0 false outside

/-- The terminal count check in disk_fill combined with manifold edge
incidence gives Euler characteristic one. -/
theorem euler {v e q n : Nat} (counts : v = q + n / 2 + 1)
    (edges : 2*e = 4*q + n) : (v : Int) - e + q = 1 := by
  omega

theorem odd_split {n : Nat} (odd : n % 2 = 1) (limit : n ≤ 64) :
    (n+1) % 2 = 0 ∧ n+1 ≤ 64 := by omega

/-- Model the gate and ranking decisions after validation. The score
orders mean angle deviations. Passing includes the 22.5 degree cap for
the proposed fit. A preexisting result has no such cap. -/
structure Candidate where
  passes : Bool
  deviation : Nat

def choose (old trial : Candidate) : Candidate :=
  if trial.passes && (!old.passes || trial.deviation < old.deviation)
  then trial else old

theorem keep_pass {old : Candidate} (h : old.passes = true) (trial : Candidate) :
    (choose old trial).passes = true ∧
    (choose old trial).deviation ≤ old.deviation := by
  unfold choose
  split
  · rename_i gate
    simp [h] at gate
    exact ⟨gate.1, Nat.le_of_lt gate.2⟩
  · exact ⟨h, Nat.le_refl _⟩

theorem retry_chain (trials : List Candidate) (old : Candidate) (h : old.passes = true) :
    (trials.foldl choose old).passes = true ∧
    (trials.foldl choose old).deviation ≤ old.deviation := by
  induction trials generalizing old with
  | nil => exact ⟨h, Nat.le_refl _⟩
  | cons t ts ih =>
    have step := keep_pass h t
    have rest := ih _ step.1
    exact ⟨rest.1, Nat.le_trans rest.2 step.2⟩

end GeomLibFormal.GridDisk
