/-!
  GeomLibFormal — closed sphere quadrangulations: the fewest quads, the two coarse
  fixtures and their size gates.

  Core-Lean only (no mathlib). The models follow the closed group of
  `tools/quad_compare/src/quad_sweep.cpp` (`tetrahedron`, `octahedron`,
  `want = area / size²`).

  A closed sphere quadrangulation has `χ = V - E + Q = 2`, `2E = 4Q`, so `V = Q + 2`.
  Every vertex of degree at least 3 gives `4Q = Σ deg ≥ 3V = 3Q + 6`, so `Q ≥ 6`:

  * `sphere_vertices` — `V = Q + 2`;
  * `closed_min_quads` — a closed quad sphere with no degree-2 vertex has at least
    six quads (the octahedral quadrangulation, the cube's dual, with `V = 8`,
    `E = 12`, all degrees 3).

  The two coarse fixtures. Their `want = area / size²` (with `size` the mean input
  edge) is `√3` for the tetrahedron and `2√3` for the octahedron, checked without
  reals through squares in hundredths:

  * `tetra_want_bounds` — `173² ≤ 3·100² ≤ 174²`, i.e. `1.73 ≤ √3 ≤ 1.74`;
  * `octa_want_bounds` — `346² ≤ 12·100² ≤ 347²`, i.e. `3.46 ≤ 2√3 ≤ 3.47`.

  Both outputs have all quad degrees at least 3 (`octahedron_counts`: `8 - 12 + 6 = 2`,
  `tetrahedron_counts`: `14 - 24 + 12 = 2`), so `Q ≥ 6` and the ratio `Q / want` is at
  least `6 / 3.47 = 1.73` (octahedron) and `6 / 1.74 = 3.45` (tetrahedron), over the
  1.33 gate:

  * `octahedron_size_gate_fails`, `tetrahedron_size_gate_fails` — `Q ≥ 6` and
    `want ≤ 3.47` (or `1.74`) give `100 Q / want > 133 / 100`.

  The tetrahedron output splits each of the four triangles into three quads at the
  centroid and edge midpoints (`tetra_split_quads`: `3 · 4 = 12` quads,
  `tetra_vertices`: `4 + 6 + 4 = 14` vertices). Each quad has angles 60°, 90°, 120°,
  90° (`tetra_quad_sum`), deviation 60° from the right angle (`tetra_quad_deviation`),
  so twelve quads (48 corners) deviate 720° in all and the mean is exactly 15°
  (`tetra_mean_deviation`: `12 · 60 = 48 · 15`). The sweep's `> 15` skew gate is not
  met by that exact geometry; the measured `15.000001` is float rounding.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.Closed

/-! ### Fewest quads of a closed sphere -/

/-- A closed sphere quadrangulation has `V - Q = χ = 2`, so `V = Q + 2`. -/
theorem sphere_vertices (V Q chi : Int) (hV : V - Q = chi) (hchi : chi = 2) :
    V = Q + 2 := by
  omega

/-- With `4Q = Σ deg` and every vertex of degree at least 3, `4Q ≥ 3V`; with
    `V = Q + 2` and `χ = 2` this gives `Q ≥ 6`. -/
theorem closed_min_quads (V Q S chi : Int) (hS : S = 4 * Q) (h3 : 3 * V ≤ S)
    (hV : V - Q = chi) (hchi : chi = 2) :
    6 ≤ Q := by
  omega

/-- The octahedral quadrangulation (`cube` graph): `V = 8`, `E = 12`, `Q = 6`,
    `χ = 2`, all degrees 3 meets the bound with equality. -/
theorem octahedron_counts : (8 : Int) - 12 + 6 = 2 := by decide

theorem octahedron_degree_sum : (3 : Int) * 8 = 4 * 6 := by decide

theorem octahedron_at_bound : 6 ≤ (6 : Int) := by decide

/-! ### The want of the two fixtures -/

/-- The tetrahedron has `want = √3`; in hundredths `173² ≤ 3·100² ≤ 174²`, so
    `1.73 ≤ √3 ≤ 1.74`. -/
theorem tetra_want_bounds :
    (173 : Int) * 173 ≤ 3 * 100 * 100 ∧ 3 * 100 * 100 ≤ 174 * 174 := by decide

/-- The octahedron has `want = 2√3`; in hundredths `346² ≤ 12·100² ≤ 347²`, so
    `3.46 ≤ 2√3 ≤ 3.47`. -/
theorem octa_want_bounds :
    (346 : Int) * 346 ≤ 4 * 3 * 100 * 100 ∧ 4 * 3 * 100 * 100 ≤ 347 * 347 := by decide

/-! ### The size gates -/

/-- `Q ≥ 6` and `want ≤ 3.47` put `100 Q / want > 133 / 100`: the octahedron's size
    gate fails for every all-quad sphere with no degree-2 vertex. -/
theorem octahedron_size_gate_fails (Q want100 : Int) (hQ : 6 ≤ Q) (hw : want100 ≤ 347) :
    10000 * Q > 133 * want100 := by
  omega

/-- `Q ≥ 6` and `want ≤ 1.74` put `100 Q / want > 133 / 100`: the tetrahedron's size
    gate fails for every such quadrangulation. -/
theorem tetrahedron_size_gate_fails (Q want100 : Int) (hQ : 6 ≤ Q) (hw : want100 ≤ 174) :
    10000 * Q > 133 * want100 := by
  omega

/-! ### The tetrahedron's split -/

/-- Splitting each of the four triangles into three quads gives 12 quads. -/
theorem tetra_split_quads : (3 : Int) * 4 = 12 := by decide

/-- Midpoint and centroid split of the tetrahedron: `4 + 6 + 4 = 14` vertices. -/
theorem tetra_vertices : (4 : Int) + 6 + 4 = 14 := by decide

/-- Closed counts of the output: `14 - 24 + 12 = 2`. -/
theorem tetrahedron_counts : (14 : Int) - 24 + 12 = 2 := by decide

/-- One quad of the face split has angles 60°, 90°, 120°, 90°: they sum to 360°. -/
theorem tetra_quad_sum : (60 : Int) + 90 + 120 + 90 = 360 := by decide

/-- Its deviation from the right angle is `30 + 0 + 30 + 0 = 60` degrees. -/
theorem tetra_quad_deviation : (30 : Int) + 0 + 30 + 0 = 60 := by decide

/-- Twelve quads (48 corners) deviate 720° in all: the mean is exactly 15°. -/
theorem tetra_mean_deviation : (12 : Int) * 60 = 48 * 15 := by decide

/-- The sweep's strict `> 15` gate on the mean is `48 * 15 < total deviation`; the
    exact total is `12 * 60 = 48 * 15`, so the gate is met only by rounding. -/
theorem tetra_gate_needs_rounding : ¬ ((12 : Int) * 60 > 48 * 15) := by decide

end GeomLibFormal.Closed
