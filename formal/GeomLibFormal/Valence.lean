/-!
  GeomLibFormal — valence sums, interior and boundary deficits of a quad mesh.

  Core-Lean only (no mathlib). The models follow `geomlib_quadmesh_compute_stats`
  (`src/geomlib_quadmesh.c`), whose `irregular_vertices` counts interior vertices
  whose degree (incident quads) is not 4.

  Here `deg v` is the quad degree, the number of incident quads (the edge valence is
  the same for interior vertices and one more on the boundary). A quad mesh has
  `Σ_v deg v = 4Q` and `2E = 4Q + B`, so with `B = V_b` boundary vertices,

      `4χ = Σ_v (4 - deg v) - 2 V_b = Di + Db`,

  where `Di = Σ_int (4 - deg)` is the interior deficit and `Db = Σ_b (2 - deg)` the
  boundary deficit measured against a straight boundary (`deg_b = 2`). With edge
  valence `e = deg + 1` on the boundary this is the `Σ(4 - e) - V_b = 4χ` of
  `Quads.lean`.

  * `deficit_identity` — `Di + Db = 4χ`;
  * `closed_deficit` — with no boundary, `Di = 4χ` (each boundary vertex loses two
    from its valence, not one: its count of incident quads is one less than the
    number of incident edges, and the two boundary edges count in `2E`);
  * `closed_all_deg4_is_torus` — a closed quad mesh whose interior is all degree 4
    has `χ = 0`;
  * `sphere_irregular_balance` — a closed quad mesh with degrees only 3, 4 and 5
    satisfies `t3 - t5 = 4χ`, and `sphere_at_least_eight_irregulars`: on a sphere
    `t3 + t5 ≥ 8`;
  * `disc_interior_deficit_at_least_four` and `disc_has_interior_irregular` — an
    open quad mesh (χ ≥ 1) whose boundary vertices all have degree at least 2
    needs interior irregular vertices, `Di ≥ 4`.

  Measured histograms (interior degrees, boundary degrees):

  * torus-hole: 591 × 4 interior; boundary 6 × 1, 10 × 2, 6 × 3, 2 × 4
    (`Di = 0`, `Db = -4 = 4χ`, `χ = -1`);
  * disk-coarse: 4 × 3, 5 × 4 interior; boundary 8 × 2 (`Di = 4`, `Db = 0`, `χ = 1`);
  * octahedron: 8 × 3 interior, closed (`Di = 8`, `χ = 2`);
  * moebius: 240 × 4 interior; boundary 96 × 2 (`Di = 0`, `Db = 0`, `χ = 0`).
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.Valence

/-! ### Deficit sums -/

/-- `Σ (4 - deg)` over a list of degrees. -/
def deficitSum (l : List Int) : Int := (l.map (fun d => 4 - d)).sum

/-- `Σ (2 - deg)` over a list of boundary degrees (a straight boundary vertex has
    degree 2, two incident quads). -/
def boundaryDeficitSum (l : List Int) : Int := (l.map (fun d => 2 - d)).sum

/-- Number of entries of a degree list equal to `k`. -/
def countDeg (k : Int) : List Int → Nat
  | [] => 0
  | d :: rest => if d = k then countDeg k rest + 1 else countDeg k rest

theorem deficitSum_nil : deficitSum [] = 0 := by simp [deficitSum]

theorem deficitSum_cons (d : Int) (rest : List Int) :
    deficitSum (d :: rest) = (4 - d) + deficitSum rest := by simp [deficitSum]

theorem boundaryDeficitSum_cons (d : Int) (rest : List Int) :
    boundaryDeficitSum (d :: rest) = (2 - d) + boundaryDeficitSum rest := by
  simp [boundaryDeficitSum]

/-- A list of degree-4 vertices has zero deficit. -/
theorem deficitSum_deg4 (l : List Int) (h : ∀ d ∈ l, d = 4) : deficitSum l = 0 := by
  induction l with
  | nil => simp [deficitSum]
  | cons d rest ih =>
    have hd : d = 4 := h d (List.mem_cons_self ..)
    have hr : ∀ x ∈ rest, x = 4 := fun x hx => h x (List.mem_cons_of_mem d hx)
    rw [deficitSum_cons, hd, ih hr]
    decide

/-- A non-zero deficit means at least one degree is not 4. -/
theorem deficitSum_ne_zero_has_irregular : ∀ (l : List Int), deficitSum l ≠ 0 →
    ∃ d ∈ l, d ≠ 4
  | [], h => by simp [deficitSum] at h
  | d :: rest, h => by
    by_cases hd : d = 4
    · subst hd
      rw [deficitSum_cons] at h
      have hr : deficitSum rest ≠ 0 := by omega
      obtain ⟨x, hx, hne⟩ := deficitSum_ne_zero_has_irregular rest hr
      exact ⟨x, List.mem_cons_of_mem _ hx, hne⟩
    · exact ⟨d, List.mem_cons_self .., hd⟩

/-- For degrees restricted to 3, 4 and 5 the deficit is the number of degree-3
    vertices minus the number of degree-5 vertices. -/
theorem deficitSum_of_counts (l : List Int) (h : ∀ d ∈ l, d = 3 ∨ d = 4 ∨ d = 5) :
    deficitSum l = (countDeg 3 l : Int) - (countDeg 5 l : Int) := by
  induction l with
  | nil => simp [deficitSum, countDeg]
  | cons d rest ih =>
    have hrest : ∀ x ∈ rest, x = 3 ∨ x = 4 ∨ x = 5 :=
      fun x hx => h x (List.mem_cons_of_mem d hx)
    rw [deficitSum_cons, ih hrest]
    have hd := h d (List.mem_cons_self ..)
    rcases hd with h3 | h4 | h5
    · subst h3
      simp [countDeg]
      omega
    · subst h4
      simp [countDeg]
    · subst h5
      simp [countDeg]
      omega

/-! ### The deficit identity -/

/-- Splitting `Σ_v (4 - deg v) - 2 V_b = 4χ` into interior and boundary parts gives
    `Di + Db = 4χ` with `Di = 4 Vi - Si`, `Db = 2 Vb - Sb`, `Si + Sb = 4Q`. -/
theorem deficit_identity (Vi Vb Si Sb Q B E V chi Di Db : Int)
    (hV : V = Vi + Vb) (hB : B = Vb) (h2E : 2 * E = 4 * Q + B)
    (hchi : chi = V - E + Q) (hS : Si + Sb = 4 * Q)
    (hDi : Di = 4 * Vi - Si) (hDb : Db = 2 * Vb - Sb) :
    Di + Db = 4 * chi := by
  omega

/-- With no boundary vertices the deficit is `4χ`. -/
theorem closed_deficit (Vi Si Q E V chi Di : Int)
    (hV : V = Vi) (h2E : 2 * E = 4 * Q) (hchi : chi = V - E + Q)
    (hS : Si = 4 * Q) (hDi : Di = 4 * Vi - Si) :
    Di = 4 * chi := by
  omega

/-- A closed quad mesh with no interior irregular vertices has `χ = 0`: the torus is
    the only regular closed quad mesh. -/
theorem closed_all_deg4_is_torus (l : List Int) (Di chi : Int)
    (hDiList : Di = deficitSum l) (hall : ∀ d ∈ l, d = 4) (hid : Di = 4 * chi) :
    chi = 0 := by
  have h0 : Di = 0 := by
    rw [hDiList]
    exact deficitSum_deg4 l hall
  omega

/-- On a closed quad mesh whose vertices all have degree 3, 4 or 5, the number of
    degree-3 vertices minus the number of degree-5 vertices is `4χ`. -/
theorem sphere_irregular_balance (l : List Int) (t3 t5 chi : Int)
    (hdeg : ∀ d ∈ l, d = 3 ∨ d = 4 ∨ d = 5)
    (ht3 : t3 = (countDeg 3 l : Int)) (ht5 : t5 = (countDeg 5 l : Int))
    (hid : deficitSum l = 4 * chi) :
    t3 - t5 = 4 * chi := by
  rw [deficitSum_of_counts l hdeg] at hid
  omega

/-- On a sphere (`χ = 2`) a quad mesh whose vertices all have degree 3, 4 or 5 has at
    least eight irregular vertices. -/
theorem sphere_at_least_eight_irregulars (t3 t5 : Int)
    (h5 : 0 ≤ t5) (h : t3 - t5 = 4 * 2) :
    8 ≤ t3 + t5 := by
  omega

/-! ### Open quad meshes -/

/-- If every boundary vertex has degree at least 2 the boundary deficit is not
    positive. -/
theorem disc_boundary_deficit_nonpos (Vb Sb Db : Int) (hDb : Db = 2 * Vb - Sb)
    (hSb : 2 * Vb ≤ Sb) : Db ≤ 0 := by
  omega

/-- An open quad mesh (χ ≥ 1) with no degree-1 boundary vertices has interior deficit
    at least `4χ`, so at least 4 for a disc. -/
theorem disc_interior_deficit_at_least_four (Di Db chi : Int)
    (hid : Di + Db = 4 * chi) (hDb : Db ≤ 0) (hchi : 1 ≤ chi) :
    4 ≤ Di := by
  omega

/-- Such a mesh has an interior vertex whose degree is not 4. -/
theorem disc_has_interior_irregular (l : List Int) (Di Db chi : Int)
    (hDiList : Di = deficitSum l) (hid : Di + Db = 4 * chi) (hDb : Db ≤ 0)
    (hchi : 1 ≤ chi) :
    ∃ d ∈ l, d ≠ 4 := by
  have h4 : 4 ≤ Di := disc_interior_deficit_at_least_four Di Db chi hid hDb hchi
  have hne : Di ≠ 0 := by omega
  rw [hDiList] at hne
  exact deficitSum_ne_zero_has_irregular l hne

/-! ### Measured histograms -/

-- Degree-15 tests on small lists would be slow; use closed forms of the sums.

/-- torus-hole interior: 591 vertices, all degree 4. -/
theorem torus_hole_interior_deficit : deficitSum (List.replicate 591 4) = 0 := by decide

/-- torus-hole boundary: 6 × 1, 10 × 2, 6 × 3, 2 × 4 → `Db = -4`. -/
theorem torus_hole_boundary_deficit :
    boundaryDeficitSum ([1, 1, 1, 1, 1, 1] ++ [2, 2, 2, 2, 2, 2, 2, 2, 2, 2] ++
      [3, 3, 3, 3, 3, 3] ++ [4, 4]) = -4 := by decide

/-- torus-hole: `Di + Db = 0 + (-4) = 4 · (-1)`. -/
theorem torus_hole_deficit_identity : (0 : Int) + (-4) = 4 * (-1) := by decide

/-- disk-coarse interior: 4 × 3, 5 × 4 → `Di = 4`; boundary: 8 × 2 → `Db = 0`. -/
theorem disk_coarse_deficits :
    deficitSum ([3, 3, 3, 3] ++ [4, 4, 4, 4, 4]) +
      boundaryDeficitSum (List.replicate 8 2) = 4 * 1 := by decide

/-- octahedron: 8 vertices of degree 3, closed → `Di = 8 = 4 · 2`. -/
theorem octahedron_deficit : deficitSum (List.replicate 8 3) = 4 * 2 := by decide

/-- moebius: 240 × 4 interior, 96 × 2 boundary → `Di + Db = 0 = 4 · 0`. -/
theorem moebius_deficits :
    deficitSum (List.replicate 240 4) + boundaryDeficitSum (List.replicate 96 2) = 4 * 0 := by
  decide

end GeomLibFormal.Valence
