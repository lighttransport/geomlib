/-!
  GeomLibFormal — triangle pairing and all-quad subdivision counts.

  Core-Lean only (no mathlib). Models the counts of `qm_remesh_internal`
  (`src/geomlib_quadremesh.c`) and `geomlib_quadmesh_linear_subdivide`
  (`src/geomlib_quadmesh.c`).

  Pairing. `qm_remesh_internal` pairs two adjacent triangles into one quad and
  emits the unpaired triangles as triangles, so with `Q` quads and `T` unpaired
  triangles from `T0` input triangles (no pre-remesh), `2Q + T = T0`. One pairing
  step removes two triangles and adds one quad, leaving `T + 2Q` unchanged
  (`pairStep_invariant`); `n` steps turn `(q, t)` into `(q + n, t - 2n)`
  (`pairSteps_counts`). When every triangle is paired (`t = 2n`), `T = 0` and the
  quad count is half the triangle count (`pairSteps_all_paired`); for the Moebius
  strip, `pairSteps 288 0 576 = (288, 0)`.

  Paired quad angles. The quad emitted for triangles `(o0, a, b)` and `(o1, b, a)`
  has corner angles `a0, p+s, a1, q+r`, where `a0, p, q` and `a1, r, s` are the two
  triangles' angles; since each triangle sums to 180 degrees, the quad sums to 360
  (`paired_quad_angle_sum`). The pairing gate asks every corner to lie in
  `[30, 150]` degrees (`min_quad_angle`, `max_quad_angle`), which keeps its
  deviation from a right angle within 60 (`quad_gate_deviation`).

  All-quad subdivision. `geomlib_quadmesh_linear_subdivide` turns each quad into 4
  quads and each triangle into 3 quads, splits every edge at its midpoint (so
  boundary edges double) and adds one vertex per edge and one per face:
  `Q_out = 4Q + 3T`, `T_out = 0`, `B_out = 2B`, `V_out = V + E + F`. For the Moebius
  strip's 288-quad pairing this gives 1152 quads, 192 boundary edges and 1248
  vertices.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.Pairing

/-! ### Pairing counts -/

/-- One pairing step on a mixed output: two triangles become one quad. -/
def pairStep (q t : Nat) : Nat × Nat := (q + 1, t - 2)

/-- A pairing step keeps `2q + t`. -/
theorem pairStep_invariant (q t : Nat) (ht : 2 ≤ t) :
    2 * (pairStep q t).1 + (pairStep q t).2 = 2 * q + t := by
  have h1 : (pairStep q t).1 = q + 1 := by simp [pairStep]
  have h2 : (pairStep q t).2 = t - 2 := by simp [pairStep]
  rw [h1, h2]
  omega

/-- `n` pairing steps. -/
def pairSteps : Nat → Nat → Nat → Nat × Nat
  | 0, q, t => (q, t)
  | n + 1, q, t => pairSteps n (pairStep q t).1 (pairStep q t).2

/-- `n` pairing steps turn `(q, t)` into `(q + n, t - 2n)`. -/
theorem pairSteps_counts (n q t : Nat) (h : 2 * n ≤ t) :
    pairSteps n q t = (q + n, t - 2 * n) := by
  induction n generalizing q t with
  | zero => simp [pairSteps]
  | succ m ih =>
    have ht : 2 ≤ t := by omega
    have h1 : (pairStep q t).1 = q + 1 := by simp [pairStep]
    have h2 : (pairStep q t).2 = t - 2 := by simp [pairStep]
    have hm : 2 * m ≤ t - 2 := by omega
    simp only [pairSteps]
    rw [h1, h2]
    rw [ih (q + 1) (t - 2) hm]
    ext <;> omega

/-- `n` pairing steps keep `2q + t`. -/
theorem pairSteps_invariant (n q t : Nat) (h : 2 * n ≤ t) :
    2 * (pairSteps n q t).1 + (pairSteps n q t).2 = 2 * q + t := by
  rw [pairSteps_counts n q t h]
  omega

/-- With every triangle paired, `T` is zero and the quads are half the triangles. -/
theorem pairSteps_all_paired (n q : Nat) :
    (pairSteps n q (2 * n)).2 = 0 ∧ 2 * (pairSteps n q (2 * n)).1 = 2 * q + 2 * n := by
  have h : 2 * n ≤ 2 * n := by omega
  have hc := pairSteps_counts n q (2 * n) h
  constructor
  · rw [hc]; omega
  · rw [hc]; omega

/-- The Moebius strip's 576 triangles pair into 288 quads with none left over. -/
theorem moebius_pairing : pairSteps 288 0 576 = (288, 0) := by
  rw [pairSteps_counts 288 0 576 (by omega)]

/-! ### Paired quad angles -/

/-- Angles in degrees of the quad emitted for two triangles across the diagonal
    `a-b`: its corners are `a0`, `p + s`, `a1`, `q + r` and sum to 360. -/
theorem paired_quad_angle_sum (a0 p q a1 r s : Int)
    (h0 : a0 + p + q = 180) (h1 : a1 + r + s = 180) :
    a0 + (p + s) + a1 + (q + r) = 360 := by
  omega

/-- The pairing gate asks every quad corner to lie in `[30, 150]` degrees
    (`min_quad_angle`, `max_quad_angle`): its deviation from a right angle is at
    most 60. -/
theorem quad_gate_deviation (a : Int) (h1 : 30 ≤ a) (h2 : a ≤ 150) :
    -60 ≤ a - 90 ∧ a - 90 ≤ 60 := by
  omega

/-! ### All-quad subdivision counts -/

/-- `geomlib_quadmesh_linear_subdivide`: 4 quads per input quad, 3 per triangle. -/
def subdivideQuads (Q T : Nat) : Nat := 4 * Q + 3 * T

/-- Each edge is split at its midpoint, so the boundary doubles. -/
def subdivideBoundary (B : Nat) : Nat := 2 * B

/-- New vertices: one per edge and one per face, added to the old vertices. -/
def subdivideVertices (V E F : Nat) : Nat := V + E + F

theorem subdivide_quads_example : subdivideQuads 66 52 = 420 := by decide

theorem moebius_all_quad_quads (Q T : Nat) (hQ : Q = 288) (hT : T = 0) :
    subdivideQuads Q T = 1152 := by
  rw [hQ, hT]
  decide

theorem moebius_all_quad_boundary (B : Nat) (h : B = 96) : subdivideBoundary B = 192 := by
  rw [h]
  decide

theorem moebius_all_quad_vertices (V E F : Nat) (hV : V = 336) (hE : E = 624) (hF : F = 288) :
    subdivideVertices V E F = 1248 := by
  rw [hV, hE, hF]
  decide

/-! ### MIXED emission after matching

Group each matched pair with its partner, including when the final evaluation
rejects the pair and the later partner is emitted as a triangle. Counts refer
to the working mesh after any pre-remeshing. -/

inductive MatchGroup where
  | single | paired | rejected

def consumed : MatchGroup → Nat
  | .single => 1
  | .paired | .rejected => 2

def emitMixed : List MatchGroup → Nat × Nat
  | [] => (0, 0)
  | g :: gs =>
    let (q, t) := emitMixed gs
    match g with
    | .single => (q, t + 1)
    | .paired => (q + 1, t)
    | .rejected => (q, t + 2)

theorem mixed_conserves (gs : List MatchGroup) :
    2 * (emitMixed gs).1 + (emitMixed gs).2 = (gs.map consumed).sum := by
  induction gs with
  | nil => rfl
  | cons g gs ih =>
    cases g <;> simp [emitMixed, consumed] <;> omega

theorem split_from_mixed (gs : List MatchGroup) :
    subdivideQuads (emitMixed gs).1 (emitMixed gs).2 =
      2 * (gs.map consumed).sum + (emitMixed gs).2 := by
  have := mixed_conserves gs
  unfold subdivideQuads
  omega

theorem rejected_pair_keeps_both :
    emitMixed [.paired, .rejected, .single] = (1, 3) := by decide

end GeomLibFormal.Pairing
