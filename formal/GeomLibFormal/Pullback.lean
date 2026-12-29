/- Discrete extraction checks from fq_pb_extract. A corner is none when
   lookup failed or the incident pieces disagreed on its root. -/
namespace GeomLibFormal.Pullback

def face : Option Nat → Option Nat → Option Nat → Option Nat → Option (List Nat)
  | some a, some b, some c, some d =>
    if a == b || a == c || a == d || b == c || b == d || c == d
    then none else some [a,b,c,d]
  | _, _, _, _ => none

theorem emitted {a b c d q} (h : face a b c d = some q) :
    q.length = 4 ∧ q.Nodup ∧ q.map some = [a,b,c,d] := by
  cases a <;> cases b <;> cases c <;> cases d <;> simp [face] at h
  rw [← h.2]
  simp
  grind

-- Each nonempty group records directions relative to its sorted endpoints.
abbrev Group := List Bool

def good : Group → Prop
  | [_] => True
  | [a,b] => a ≠ b
  | _ => False

def sign (b : Bool) : Int := if b then -1 else 1

theorem interior_cancels (a b : Bool) (h : good [a,b]) :
    sign a + sign b = 0 := by
  cases a <;> cases b <;> simp [good, sign] at *

def boundary (es : List Group) := (es.filter (fun e => e.length == 1)).length

theorem incidence (es : List Group) (h : ∀ e ∈ es, good e) :
    es.flatten.length + boundary es = 2 * es.length := by
  induction es with
  | nil => rfl
  | cons e es ih =>
    simp only [List.forall_mem_cons] at h
    have step := ih h.2
    have size : e.length = 1 ∨ e.length = 2 := by
      have ok := h.1
      unfold good at ok
      split at ok <;> simp_all
    unfold boundary at *
    simp at step
    rcases size with s|s <;> simp [s] <;> omega

theorem even_boundary (es : List Group) (q : Nat) (h : ∀ e ∈ es, good e)
    (partition : es.flatten.length = 4*q) : boundary es % 2 = 0 := by
  have := incidence es h
  omega

-- The rim count test needs a lower bound on each boundary degree.
theorem rim_cycles (ds : List Nat) (lower : ∀ d ∈ ds, 2 ≤ d)
    (count : ds.sum = 2 * ds.length) : ∀ d ∈ ds, d = 2 := by
  have bound (xs : List Nat) (hl : ∀ x ∈ xs, 2 ≤ x) : 2 * xs.length ≤ xs.sum := by
    induction xs with
    | nil => simp
    | cons x xs ih =>
      simp at hl ⊢
      specialize ih hl.2
      omega
  induction ds with
  | nil => simp
  | cons d ds ih =>
    simp at lower count ⊢
    have := bound ds lower.2
    exact ⟨by omega, ih lower.2 (by omega)⟩

-- Conditional on the connected orientable surface formula for both meshes.
def chi (g loops : Nat) : Int := 2 - 2 * (g : Int) - loops

theorem genus_preserved {v e q inputG outputG inputLoops outputLoops : Nat}
    (surface : (v : Int) - e + q = chi outputG outputLoops)
    (eulerGate : (v : Int) - e + q = chi inputG inputLoops)
    (loopGate : outputLoops = inputLoops) : outputG = inputG := by
  unfold chi at *
  omega

example : ¬ good [true,true] := by simp [good]
example : ¬ good [false,true,false] := by simp [good]
example : (606 : Int) - 1201 + 594 = chi 1 1 := by decide
end GeomLibFormal.Pullback
