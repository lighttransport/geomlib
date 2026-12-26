/-!
# Cone count and boundary turning

Models `geomlib_fq_open_cones` (`src/geomlib_quadfield_cones.c`): the number of
interior cone points is `|4 χ - turns|`, where `turns` is the sum of the boundary
corner values in quarter turns (`bd->turns`, from `geomlib_fq_boundary_build`),
and `χ = V - E + T` with `E = (3T + nb) / 2` (`nb` boundary edges).

- `cornerValue c`: from the rounded quarter turns `c = floor(turn / 90° + 0.5)` a
  positive turn gives 1, a turn below -1 gives -2 (a reflex corner), else -1.
- `coneCount chi turns = |4 χ - turns|`.
- Measured: torus-hole `χ = -1`, `turns = -4` → 0 cones; disk-coarse `χ = 1`,
  `turns = 0` (its 45° turns sit on the corner threshold and are not corners) →
  4 cones; a closed surface has `turns = 0` and `|4 χ|` cones (χ = 2 → 8).
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.Cones

/-- Integer absolute value. -/
def iabs (x : Int) : Int := if x < 0 then -x else x

/-- Corner value from the rounded quarter turns `c = floor(turn / 90° + 0.5)`
    (`geomlib_fq_boundary_build`: `c > 0.5 ? 1 : c < -1.5 ? -2 : -1`). -/
def cornerValue (c : Int) : Int :=
  if c > 0 then 1 else if c < -1 then -2 else -1

/-- Cone count of `geomlib_fq_open_cones`: `|4 χ - turns|`. -/
def coneCount (chi turns : Int) : Int := iabs (4 * chi - turns)

theorem iabs_nonneg (x : Int) : 0 ≤ iabs x := by
  unfold iabs
  split <;> omega

theorem iabs_mul_four (x : Int) : iabs (4 * x) = 4 * iabs x := by
  unfold iabs
  split <;> split <;> omega

/-- Positive quarter turns give +1. -/
theorem cornerValue_pos (c : Int) (h : 0 < c) : cornerValue c = 1 := by
  simp [cornerValue, h]

/-- Turns below -1 quarter turn give -2. -/
theorem cornerValue_neg (c : Int) (h : c < -1) : cornerValue c = -2 := by
  simp [cornerValue, h]
  omega

theorem cornerValue_one : cornerValue 1 = 1 := by decide
theorem cornerValue_neg_one : cornerValue (-1) = -1 := by decide
theorem cornerValue_neg_two : cornerValue (-2) = -2 := by decide
theorem cornerValue_neg_three : cornerValue (-3) = -2 := by decide

/-- The cone count is never negative. -/
theorem coneCount_nonneg (chi turns : Int) : 0 ≤ coneCount chi turns :=
  iabs_nonneg (4 * chi - turns)

/-- No cones exactly when the boundary turning is `4 χ`. -/
theorem coneCount_eq_zero_iff (chi turns : Int) : coneCount chi turns = 0 ↔ turns = 4 * chi := by
  unfold coneCount iabs
  split <;> omega

/-- A closed surface (`turns = 0`) has `|4 χ|` cones. -/
theorem coneCount_closed (chi : Int) : coneCount chi 0 = 4 * iabs chi := by
  unfold coneCount
  rw [Int.sub_zero, iabs_mul_four]

/-- An open triangle mesh with `nb` boundary edges has `2 E = 3 T + nb`, so `T + nb` is
    even: boundary edges and triangles have the same parity. -/
theorem tri_boundary_parity (T nb : Int) (h : ∃ E : Int, 2 * E = 3 * T + nb) :
    ∃ k : Int, T + nb = 2 * k := by
  rcases h with ⟨E, hE⟩
  exact ⟨E - T, by omega⟩

/-- The torus-hole cut: `V = 795`, `T = 1572`, `nb = 20`, `E = 2368`, `χ = -1`. -/
theorem torus_hole_euler : (795 : Int) - 2368 + 1572 = -1 := by decide

/-- The torus-hole rim has 6 corners of +1 quarter turn, 6 of -1 and 2 of -2:
    `turns = -4`. -/
theorem torus_hole_turns :
    6 * cornerValue 1 + 6 * cornerValue (-1) + 2 * cornerValue (-2) = -4 := by decide

/-- The torus-hole cut has no cones: `4 χ - turns = 4 * (-1) - (-4) = 0`. -/
theorem torus_hole_cones : coneCount (-1) (-4) = 0 := by decide

/-- The octagon rim's 45° turns sit on the corner threshold, so `turns = 0`; with
    `χ = 1` (`V = 17`, `E = 40`, `T = 24`) that gives 4 cones. -/
theorem disk_coarse_euler : (17 : Int) - 40 + 24 = 1 := by decide
theorem disk_coarse_cones : coneCount 1 0 = 4 := by decide

/-- A closed surface of genus 0 (`χ = 2`) has 8 cones. -/
theorem sphere_cones : coneCount 2 0 = 8 := by decide

end GeomLibFormal.Cones
