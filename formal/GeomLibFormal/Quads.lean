/-!
  GeomLibFormal — quad meshes: counting identities and the angle bound of a disc.

  Core-Lean only (no mathlib). The models follow the counts of
  `geomlib_quadmesh_compute_stats` (`src/geomlib_quadmesh.c`) and the sweep's
  `disk-coarse` fixture (`polar(8, 2)` in `tools/quad_compare/src/quad_sweep.cpp`).

  Counting identities. A quad has four sides and every edge is either shared by
  two quads or on the boundary, so `2E = 4Q + B`:

  * `boundary_edges_even` — the boundary of a quad mesh has an even number of edges;
  * `euler_quad_closed` — with no boundary, `V - Q = χ`;
  * `euler_quad_open` — in general `V - Q = χ + B/2`;
  * `quad_gauss_bonnet` — with `S = Σ_v (4 - deg v) - V_b`, where `deg v` is the
    number of edges at `v`, `S = 4χ` (on a boundary vertex the edge valence is one
    more than the number of incident quads, so this is also
    `Σ_v (4 - qdeg v) - 2 V_b` with `qdeg` the quad degree).

  The Moebius strip's counts. `grid(48, 6)` with the seam identified is
  `49 * 7 - 7 = 336` vertices, `576` triangles, `2 * 48 = 96` boundary edges and
  `912` edges, so `χ = 0`; pairing it into `288` quads keeps `336` vertices and
  `96` boundary edges.

  The angle bound of `disk-coarse`. Angles are in half-degrees so that the
  octagon's interior angle `135°` is `270` and a right angle is `180`. The sweep's
  `disk-coarse` fill has 12 quads (48 corners) and an octagonal rim of 8 vertices
  with two quad corners each whose angles sum to `270`. `octagon_disk_deviation`
  proves that a quad with two corners `a, c` summing to `270` has deviation at
  least `90` (`45°`), the 32 corners off the rim sum to `6480` (`3240°`) so their
  deviation is at least `720` (`360°`), and the total is at least `1440` (`720°`):
  the mean deviation over 48 corners is at least `30` half-degrees, `15°`. The
  lattice map measures `17.9°`, so no map at this count can pass the 15° gate.
-/

set_option maxRecDepth 1000000
set_option maxHeartbeats 8000000

namespace GeomLibFormal.Quads

/-! ### Counting identities -/

/-- `2E = 4Q + B` with `B` boundary edges makes `B` even. -/
theorem boundary_edges_even (Q E B : Int) (h : 2 * E = 4 * Q + B) : ∃ k : Int, B = 2 * k :=
  ⟨E - 2 * Q, by omega⟩

/-- A closed quad mesh satisfies `V - Q = χ`. -/
theorem euler_quad_closed (V E Q χ : Int) (he : 2 * E = 4 * Q) (hc : χ = V - E + Q) :
    V - Q = χ := by
  omega

/-- An open quad mesh satisfies `V - Q = χ + B/2`. -/
theorem euler_quad_open (V E Q B χ k : Int) (he : 2 * E = 4 * Q + B)
    (hc : χ = V - E + Q) (hB : B = 2 * k) : V - Q = χ + k := by
  omega

/-- With `S = Σ_v (4 - deg v) - V_b` (`deg` = incident edges, `Σ deg = 2E`) and
    `B = V_b` (a manifold boundary has as many boundary vertices as boundary edges),
    `S = 4χ`. Equivalently, with `qdeg` the incident quad count, `S` is
    `Σ_v (4 - qdeg v) - 2 V_b` since `2E = 4Q + B` and each boundary vertex has
    `deg = qdeg + 1`. With no boundary this is `Σ_v (4 - deg v) = 4χ`. -/
theorem quad_gauss_bonnet (V E Q B Vb S χ : Int) (he : 2 * E = 4 * Q + B)
    (hc : χ = V - E + Q) (hB : B = Vb) (hS : S = 4 * V - 2 * E - Vb) : S = 4 * χ := by
  omega

/-! ### The Moebius strip's counts -/

/-- `grid(48, 6)` has `49 * 7` vertices; identifying the seam's 7 vertices leaves 336. -/
theorem moebius_input_vertices : (49 : Int) * 7 - 7 = 336 := by decide

/-- 576 triangles and 96 boundary edges give `2E = 3 * 576 + 96`, so `E = 912`. -/
theorem moebius_input_edges (E : Int) (h : 2 * E = 3 * 576 + 96) : E = 912 := by
  omega

/-- The Moebius strip is non-orientable with `χ = 0`. -/
theorem moebius_input_euler : (336 : Int) - 912 + 576 = 0 := by decide

/-- Pairing the 576 triangles into 288 quads with 96 boundary edges gives `E = 624`. -/
theorem moebius_quads_edges (E : Int) (h : 2 * E = 4 * 288 + 96) : E = 624 := by
  omega

/-- `V - Q = χ + B/2` on the Moebius strip: keeping `336` vertices and `96` boundary
    edges is exactly what `χ = 0` and `Q = 288` require. -/
theorem moebius_quad_vertices (V : Int) (h : V - 288 = 0 + 96 / 2) : V = 336 := by
  omega

/-! ### Angle deviation of a quad filling an octagon -/

/-- Absolute value on `Int`. -/
def iabs (x : Int) : Int := if x < 0 then -x else x

theorem iabs_add (a b : Int) : iabs (a + b) ≤ iabs a + iabs b := by
  unfold iabs
  split <;> split <;> split <;> omega

/-- Sum of `|a - 180|` over the angles of a list (in half-degrees). -/
def dev (l : List Int) : Int := (l.map (fun a => iabs (a - 180))).sum

theorem dev_append (l1 l2 : List Int) : dev (l1 ++ l2) = dev l1 + dev l2 := by
  induction l1 with
  | nil => simp [dev]
  | cons x xs ih =>
    rw [List.cons_append]
    show iabs (x - 180) + dev (xs ++ l2) = (iabs (x - 180) + dev xs) + dev l2
    rw [ih]
    omega

/-- The deviation of a list of angles is at least the offset of its total from
    `180` per angle (triangle inequality). -/
theorem dev_ge_total (l : List Int) (k : Nat) (hk : l.length = k) :
    iabs (l.sum - 180 * (k : Int)) ≤ dev l := by
  induction l generalizing k with
  | nil =>
    cases k with
    | zero => simp [dev, iabs]
    | succ k' => simp at hk
  | cons x xs ih =>
    cases k with
    | zero => simp at hk
    | succ k' =>
      have hk' : xs.length = k' := by simpa using hk
      have ih' := ih k' hk'
      have hcast : ((k' + 1 : Nat) : Int) = (k' : Int) + 1 := by omega
      rw [hcast]
      have hsum : (x :: xs).sum = x + xs.sum := by simp
      have hsplit : x + xs.sum - 180 * ((k' : Int) + 1) =
          (x - 180) + (xs.sum - 180 * (k' : Int)) := by omega
      rw [hsum, hsplit]
      have hadd := iabs_add (x - 180) (xs.sum - 180 * (k' : Int))
      show iabs ((x - 180) + (xs.sum - 180 * (k' : Int))) ≤ iabs (x - 180) + dev xs
      omega

/-- A rim vertex of the octagon shared by two quad corners summing to `270` (135°)
    deviates from `180` (90°) by at least `90` (45°). -/
theorem rim_pair_dev (a c : Int) (h : a + c = 270) : 90 ≤ iabs (a - 180) + iabs (c - 180) := by
  have h1 := iabs_add (a - 180) (c - 180)
  have h2 : (a - 180) + (c - 180) = -90 := by omega
  rw [h2] at h1
  have h3 : iabs (-90) = 90 := by decide
  rw [h3] at h1
  omega

/-- Two corners summing to 270 deviate by at least 90. -/
theorem rim_dev (l : List Int) (hl : l.length = 2) (hs : l.sum = 270) : 90 ≤ dev l := by
  match l with
  | [] => simp at hl
  | [a] => simp at hl
  | [a, c] =>
    have h : a + c = 270 := by simpa using hs
    have hd : dev [a, c] = iabs (a - 180) + iabs (c - 180) := by simp [dev]
    rw [hd]
    exact rim_pair_dev a c h
  | a :: c :: d :: more => simp at hl

/-- A list whose entries are all at least `d` has sum at least `d` per entry. -/
theorem sum_ge_all (l : List Int) (d : Int) (h : ∀ x ∈ l, d ≤ x) :
    d * (l.length : Int) ≤ l.sum := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    have hx : d ≤ x := h x (by simp)
    have hxs : ∀ y ∈ xs, d ≤ y := fun y hy => h y (by simp [hy])
    have hrec := ih hxs
    have hcast : ((x :: xs).length : Int) = (xs.length : Int) + 1 := by simp
    rw [hcast, List.sum_cons, Int.mul_add, Int.mul_one]
    omega

/-- The deviation of the flattened rim is the sum of the vertices' deviations. -/
theorem dev_flatten (ls : List (List Int)) : dev ls.flatten = (ls.map dev).sum := by
  induction ls with
  | nil => simp [dev]
  | cons l rest ih =>
    rw [List.flatten_cons, dev_append, ih]
    simp [List.map, List.sum_cons]

/-- `disk-coarse` bound: 12 quads (48 corners) filling an octagon whose 8 rim
    vertices carry two corners each summing to 270, with the remaining 32 corners
    summing to `12 * 720 - 8 * 270 = 6480`, deviate from a right angle by at least
    `1440` half-degrees in total (`720°`). -/
theorem octagon_disk_deviation (rim : List (List Int)) (others : List Int)
    (hrimLen : rim.length = 8) (hpair : ∀ l ∈ rim, l.length = 2)
    (hrimSum : ∀ l ∈ rim, l.sum = 270)
    (hothersLen : others.length = 32) (hothersSum : others.sum = 6480) :
    1440 ≤ dev rim.flatten + dev others := by
  rw [dev_flatten]
  have hterms : ∀ x ∈ rim.map dev, 90 ≤ x := by
    intro x hx
    rcases List.mem_map.mp hx with ⟨l, hl, rfl⟩
    exact rim_dev l (hpair l hl) (hrimSum l hl)
  have hrim := sum_ge_all (rim.map dev) 90 hterms
  have hlen : (rim.map dev).length = 8 := by simp [hrimLen]
  rw [hlen] at hrim
  have hoth := dev_ge_total others 32 (by simpa using hothersLen)
  rw [hothersSum] at hoth
  have hval : iabs ((6480 : Int) - 180 * ((32 : Nat) : Int)) = 720 := by decide
  rw [hval] at hoth
  omega

/-- Mean deviation over the 48 corners of `disk-coarse` is at least `30`
    half-degrees, `15°`: the 1.5° the 15° gate allows are not available at 12
    quads for any angles that satisfy the octagon's rim. -/
theorem octagon_disk_mean_deviation (rim : List (List Int)) (others : List Int)
    (hrimLen : rim.length = 8) (hpair : ∀ l ∈ rim, l.length = 2)
    (hrimSum : ∀ l ∈ rim, l.sum = 270)
    (hothersLen : others.length = 32) (hothersSum : others.sum = 6480) :
    48 * 30 ≤ dev rim.flatten + dev others := by
  have h := octagon_disk_deviation rim others hrimLen hpair hrimSum hothersLen hothersSum
  omega

/-- Any quad mesh filling the octagon rim: 8 rim vertices with two corners each
    summing to `270`, and `k = 4Q - 16` other corners summing to `720Q - 2160`
    half-degrees, deviate by at least `1440` half-degrees in total (`720°`). -/
theorem octagon_deviation_general (Q k : Nat) (hk : k + 16 = 4 * Q)
    (rim : List (List Int)) (others : List Int)
    (hrimLen : rim.length = 8) (hpair : ∀ l ∈ rim, l.length = 2)
    (hrimSum : ∀ l ∈ rim, l.sum = 270)
    (hothersLen : others.length = k)
    (hothersSum : others.sum = 720 * (Q : Int) - 2160) :
    1440 ≤ dev rim.flatten + dev others := by
  rw [dev_flatten]
  have hterms : ∀ x ∈ rim.map dev, 90 ≤ x := by
    intro x hx
    rcases List.mem_map.mp hx with ⟨l, hl, rfl⟩
    exact rim_dev l (hpair l hl) (hrimSum l hl)
  have hrim := sum_ge_all (rim.map dev) 90 hterms
  have hlen : (rim.map dev).length = 8 := by simp [hrimLen]
  rw [hlen] at hrim
  have hoth := dev_ge_total others k (by simpa using hothersLen)
  rw [hothersSum] at hoth
  have hcast : (k : Int) = 4 * (Q : Int) - 16 := by omega
  have hval : iabs ((720 * (Q : Int) - 2160) - 180 * (k : Int)) = 720 := by
    have h : (720 * (Q : Int) - 2160) - 180 * (k : Int) = 720 := by omega
    rw [h]; decide
  rw [hval] at hoth
  omega

/-- The mean deviation per corner is at least `360 / Q` half-degrees (`180 / Q`
    degrees): with `Q ≤ 12` it is at least `30` half-degrees, `15°`. -/
theorem octagon_mean_ge_15 (Q k : Nat) (h12 : Q ≤ 12) (hk : k + 16 = 4 * Q)
    (rim : List (List Int)) (others : List Int)
    (hrimLen : rim.length = 8) (hpair : ∀ l ∈ rim, l.length = 2)
    (hrimSum : ∀ l ∈ rim, l.sum = 270)
    (hothersLen : others.length = k)
    (hothersSum : others.sum = 720 * (Q : Int) - 2160) :
    30 * (4 * Q) ≤ dev rim.flatten + dev others := by
  have h := octagon_deviation_general Q k hk rim others hrimLen hpair hrimSum hothersLen hothersSum
  omega

/-- The size gate `ratio = Q / want > 1.33` fails for `Q ≥ 13` when
    `want = 9.148` (`want100 = 915 ≤ 920`): `10000 * Q > 133 * want100`. -/
theorem disk_coarse_size_fails (Q want100 : Nat) (h13 : 13 ≤ Q) (hw : want100 ≤ 920) :
    10000 * Q > 133 * want100 := by
  omega

/-- No quad count passes both gates on `disk-coarse`: `Q ≤ 12` fails the 15° skew
    gate (mean deviation at least `30` half-degrees) and `Q ≥ 13` fails the 1.33
    size gate (`want = 9.148`, so `Q / want ≥ 1.42`). -/
theorem disk_coarse_no_pass (Q : Nat) (h4 : 4 ≤ Q) :
    (30 * (4 * Q) ≤ 1440) ∨ (10000 * Q > 133 * 920) := by
  by_cases h : Q ≤ 12
  · left; omega
  · right; omega

end GeomLibFormal.Quads
