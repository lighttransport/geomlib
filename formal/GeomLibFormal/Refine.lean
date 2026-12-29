/-!
  GeomLibFormal — refinement counts, the validate verdict and the pairing acceptance
  rules.

  Core-Lean only (no mathlib). The models follow:

  * `geomlib_subdivide_midpoint` (`src/geomlib_subdivision.c`) and the loop of
    `part_refine` (`src/geomlib_quadfield_part.c`, `FQ_PART_MIN_TRIANGLES = 128`):
    midpoint subdivision gives `T' = 4T`, `V' = V + E`, `E' = 2E + 3T`, `B' = 2B`,
    so `χ` is unchanged (`midpoint_counts`), and `after k T = T·4^k` grows strictly
    (`after_grows`); four steps take any non-empty mesh past 128 (`refine_reaches`,
    `refine_stops_within_four`).
  * `geomlib_quadmesh_validate` (`src/geomlib_quadmesh.c`): SUCCESS (0) iff there are
    faces, the mesh is manifold and oriented, and the smallest scaled Jacobian is
    above `1e-6` (in micro units `1`); otherwise INVALID (2) for an empty,
    non-manifold or unoriented mesh and DEGENERATE (3) for a zero Jacobian
    (`validateVerdict`, `validate_success_iff`, `validate_degenerate`,
    `validate_manifold_of_success`).
  * `part_pairing` (`src/geomlib_quadfield_part.c`):
    - `directAccepts` — the one-sided direct pairing is taken only when the output is
      all quads, its Jacobian is above `0.2` (`200000` micro units), and validation
      succeeded or failed only for orientation on a manifold mesh;
    - `allQuadAccepts` — the ALL_QUAD attempts accept validation success, or INVALID
      with a manifold mesh and Jacobian above `1e-6` when one-sided; a closed part
      must have no boundary edge, and the output no triangle;
    - `direct_requires_no_triangles`, `direct_jacobian_above_override`,
      `allquad_closed_rejects_boundary`, `allquad_requires_no_triangles`.

  Measured witnesses: the Moebius strip's output has 288 quads, is manifold but not
  oriented and has Jacobian `0.704` (micro units `704437`), so validation returns
  INVALID and the direct attempt accepts; its ALL_QUAD output (420 quads, Jacobian
  `0.0625`) passes the weak `1e-6` override but not the `0.2` direct gate. The
  octahedron output validates (6 quads, Jacobian `0.735`) and is accepted closed. A
  single square validates (Jacobian `0.828`), a seam with equal edge directions
  returns INVALID, and a collapsed quad returns DEGENERATE.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.Refine

/-! ### Midpoint subdivision and the refinement loop -/

/-- Midpoint subdivision preserves `χ = V - E + T` and doubles the boundary. -/
theorem midpoint_counts (V E T B V' E' T' B' : Int)
    (hV : V' = V + E) (hE : E' = 2 * E + 3 * T) (hT : T' = 4 * T) (hB : B' = 2 * B) :
    V' - E' + T' = V - E + T ∧ B' = 2 * B := by
  omega

/-- Triangles after `k` midpoint subdivisions of a mesh with `T` triangles. -/
def after : Nat → Nat → Nat
  | 0, T => T
  | k + 1, T => 4 * after k T

theorem after_step (k T : Nat) : after (k + 1) T = 4 * after k T := rfl

theorem after_pos (T : Nat) (hT : 1 ≤ T) (k : Nat) : 1 ≤ after k T := by
  induction k with
  | zero => exact hT
  | succ k ih =>
    show 1 ≤ 4 * after k T
    omega

/-- Every subdivision strictly increases the triangle count. -/
theorem after_grows (T : Nat) (hT : 1 ≤ T) (k : Nat) : after k T < after (k + 1) T := by
  have hpos := after_pos T hT k
  show after k T < 4 * after k T
  omega

/-- Four midpoint subdivisions take any non-empty mesh past
    `FQ_PART_MIN_TRIANGLES = 128`. -/
theorem refine_reaches (T : Nat) (hT : 1 ≤ T) : 128 ≤ after 4 T := by
  have hpos : 1 ≤ T := hT
  show 128 ≤ 4 * (4 * (4 * (4 * T)))
  omega

/-- The refinement loop stops within four steps. -/
theorem refine_stops_within_four (T : Nat) (hT : 1 ≤ T) :
    ∃ k : Nat, k ≤ 4 ∧ 128 ≤ after k T :=
  ⟨4, Nat.le_refl 4, refine_reaches T hT⟩

-- Measured: the octagon has 17 vertices, 40 edges, 24 triangles, 8 boundary edges.
theorem octagon_subdivide_level1 :
    (17 : Int) + 40 = 57 ∧ 2 * 40 + 3 * 24 = 152 ∧ 4 * 24 = 96 ∧ 2 * 8 = 16 ∧
      (57 : Int) - 152 + 96 = 17 - 40 + 24 := by
  decide

theorem octagon_subdivide_level2 :
    (57 : Int) + 152 = 209 ∧ 2 * 152 + 3 * 96 = 592 ∧ 4 * 96 = 384 ∧ 2 * 16 = 32 ∧
      (209 : Int) - 592 + 384 = 1 := by
  decide

/-- The octagon (24 triangles) needs two refinements to pass 128: 96, then 384. -/
theorem octagon_refine_steps : after 1 24 = 96 ∧ 128 ≤ after 2 24 := by
  decide

/-- A tetrahedron (4 triangles) needs three refinements: 16, 64, then 256. -/
theorem tetra_refine_steps : after 2 4 = 64 ∧ 128 ≤ after 3 4 := by
  decide

/-! ### The validate verdict -/

/-- `geomlib_quadmesh_validate` in micro units of the scaled Jacobian
    (`1e-6` = `1`): 0 SUCCESS, 2 INVALID, 3 DEGENERATE. -/
def validateVerdict (faces : Nat) (manifold oriented : Bool) (jacMicro : Int) : Int :=
  if faces = 0 then 2
  else if manifold = false then 2
  else if oriented = false then 2
  else if jacMicro ≤ 1 then 3
  else 0

theorem validate_success_iff (faces : Nat) (manifold oriented : Bool) (jacMicro : Int) :
    validateVerdict faces manifold oriented jacMicro = 0 ↔
      0 < faces ∧ manifold = true ∧ oriented = true ∧ 1 < jacMicro := by
  unfold validateVerdict
  cases manifold <;> cases oriented <;>
    by_cases h1 : faces = 0 <;> by_cases h4 : jacMicro ≤ 1 <;>
    simp [h1, h4, Nat.pos_iff_ne_zero] <;> omega

theorem validate_success (faces : Nat) (manifold oriented : Bool) (jacMicro : Int)
    (hf : 0 < faces) (hm : manifold = true) (ho : oriented = true) (hj : 1 < jacMicro) :
    validateVerdict faces manifold oriented jacMicro = 0 :=
  (validate_success_iff faces manifold oriented jacMicro).mpr ⟨hf, hm, ho, hj⟩

theorem validate_manifold_of_success (faces : Nat) (manifold oriented : Bool)
    (jacMicro : Int) (h : validateVerdict faces manifold oriented jacMicro = 0) :
    manifold = true :=
  ((validate_success_iff faces manifold oriented jacMicro).mp h).2.1

theorem validate_oriented_of_success (faces : Nat) (manifold oriented : Bool)
    (jacMicro : Int) (h : validateVerdict faces manifold oriented jacMicro = 0) :
    oriented = true :=
  ((validate_success_iff faces manifold oriented jacMicro).mp h).2.2.1

/-- A collapsed quad (Jacobian 0) gives DEGENERATE. -/
theorem validate_degenerate : validateVerdict 1 true true 0 = 3 := by decide

/-- An empty mesh gives INVALID. -/
theorem validate_empty : validateVerdict 0 true true 828427 = 2 := by decide

/-- An unoriented manifold quad seam gives INVALID. -/
theorem validate_unoriented : validateVerdict 2 true false 828427 = 2 := by decide

/-- A single square validates with Jacobian `0.828`. -/
theorem validate_square : validateVerdict 1 true true 828427 = 0 := by decide

/-- The Moebius strip's output (288 quads, manifold, unoriented, Jacobian `0.704`)
    returns INVALID. -/
theorem moebius_validate : validateVerdict 288 true false 704437 = 2 := by decide

/-- The octahedron's output (6 quads, manifold, oriented, Jacobian `0.735`)
    validates. -/
theorem octahedron_validate : validateVerdict 6 true true 735254 = 0 := by decide

/-! ### Pairing acceptance -/

/-- The one-sided direct attempt of `part_pairing`: validation SUCCESS, or INVALID on
    a manifold mesh; no triangles; Jacobian above `0.2` (micro units `200000`). -/
abbrev directAccepts (verdict : Int) (manifold : Bool) (tri : Nat) (jacMicro : Int) : Prop :=
  (verdict = 0 ∨ (verdict = 2 ∧ manifold = true)) ∧ tri = 0 ∧ 200000 < jacMicro

/-- The ALL_QUAD attempts of `part_pairing`: validation SUCCESS, or INVALID with a
    manifold mesh and Jacobian above `1e-6` when the surface is one-sided; a closed
    part must have no boundary edge; no triangles in the output. -/
abbrev allQuadAccepts (verdict : Int) (oneSided manifold closed : Bool) (bnd tri : Nat)
    (jacMicro : Int) : Prop :=
  (verdict = 0 ∨ (verdict = 2 ∧ oneSided = true ∧ manifold = true ∧ 1 < jacMicro)) ∧
    (closed = false ∨ bnd = 0) ∧ tri = 0

theorem direct_requires_no_triangles (verdict : Int) (manifold : Bool) (tri : Nat)
    (jacMicro : Int) (h : directAccepts verdict manifold tri jacMicro) : tri = 0 :=
  h.2.1

theorem direct_requires_manifold (verdict : Int) (manifold : Bool) (tri : Nat)
    (jacMicro : Int) (h : directAccepts verdict manifold tri jacMicro) :
    verdict = 0 ∨ (verdict = 2 ∧ manifold = true) :=
  h.1

/-- The direct gate is stricter than the ALL_QUAD override: `0.2` against `1e-6`. -/
theorem direct_jacobian_above_override (verdict : Int) (manifold : Bool) (tri : Nat)
    (jacMicro : Int) (h : directAccepts verdict manifold tri jacMicro) : 1 < jacMicro := by
  have := h.2.2
  omega

theorem allquad_closed_rejects_boundary (verdict : Int) (oneSided manifold : Bool)
    (bnd tri : Nat) (jacMicro : Int)
    (h : allQuadAccepts verdict oneSided manifold true bnd tri jacMicro) : bnd = 0 := by
  have hb := h.2.1
  cases bnd with
  | zero => rfl
  | succ n =>
    rcases hb with hfalse | hzero
    · cases hfalse
    · cases hzero

theorem allquad_requires_no_triangles (verdict : Int) (oneSided manifold closed : Bool)
    (bnd tri : Nat) (jacMicro : Int)
    (h : allQuadAccepts verdict oneSided manifold closed bnd tri jacMicro) : tri = 0 :=
  h.2.2

/-- A direct acceptance implies the ALL_QUAD rule would also accept the same output
    when the part is one-sided, open and the Jacobian is the only weak gate. -/
theorem direct_implies_allquad (verdict : Int) (manifold : Bool) (tri : Nat)
    (jacMicro : Int) (h : directAccepts verdict manifold tri jacMicro) :
    allQuadAccepts verdict true manifold false 0 tri jacMicro := by
  have h1 := h.1
  have h2 := h.2.1
  have h3 := direct_jacobian_above_override verdict manifold tri jacMicro h
  refine ⟨?_, Or.inl rfl, h2⟩
  rcases h1 with hv | ⟨hv, hm⟩
  · exact Or.inl hv
  · exact Or.inr ⟨hv, rfl, hm, h3⟩

/-- The Moebius strip's 288-quad output passes the direct gate (INVALID verdict on a
    manifold mesh, no triangles, Jacobian `0.704`). -/
theorem moebius_direct_accepts : directAccepts 2 true 0 704437 := by decide

/-- Its ALL_QUAD output (420 quads, Jacobian `0.0625`) is over the weak `1e-6`
    override but under the `0.2` direct gate. -/
theorem moebius_allquad_weaker :
    allQuadAccepts 2 true true false 192 0 62511 ∧ ¬ directAccepts 2 true 0 62511 := by
  decide

/-- The closed octahedron's output is accepted by the ALL_QUAD rule: validates,
    closed with no boundary edge and no triangles. -/
theorem octahedron_allquad_accepts :
    allQuadAccepts (validateVerdict 6 true true 735254) false true true 0 0 735254 := by
  decide

/-! ### Order of the pairing attempts

The direct MIXED attempt is optional. The two split attempts use twice the
requested edge length and then no pre-remeshing. An allocation failure on
the first split attempt stops the search. -/

structure Attempt where
  verdict : Int
  manifold : Bool
  bnd : Nat
  tri : Nat
  jacMicro : Int

abbrev splitOK (one closed : Bool) (a : Attempt) :=
  allQuadAccepts a.verdict one a.manifold closed a.bnd a.tri a.jacMicro

def pairing (one closed : Bool) (direct : Option Attempt)
    (first : Option Attempt) (last : Attempt) : Option Attempt := do
  if let some a := direct then
    if one = true ∧ directAccepts a.verdict a.manifold a.tri a.jacMicro then
      return a
  let b ← first
  if splitOK one closed b then return b
  if splitOK one closed last then return last
  none

theorem pairing_all_quads (one closed : Bool) (d f : Option Attempt) (l out : Attempt)
    (h : pairing one closed d f l = some out) : out.tri = 0 := by
  cases d <;> cases f <;>
    simp [pairing, splitOK, allQuadAccepts, directAccepts] at h <;> grind

theorem split_memory_stops (closed : Bool) (last : Attempt) :
    pairing false closed none none last = none := by rfl

theorem direct_wins (a : Attempt) (f : Option Attempt) (l : Attempt)
    (h : directAccepts a.verdict a.manifold a.tri a.jacMicro) :
    pairing true false (some a) f l = some a := by simp [pairing, h]

end GeomLibFormal.Refine
