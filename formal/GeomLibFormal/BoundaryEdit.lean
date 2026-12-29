/-!
A triangulated boundary loop, cut at a retained vertex. Labels stand
for exact positions. A legal collapse removes one non-corner and the
incident boundary triangle under the manifold link condition. A split
inserts a fresh point and divides that triangle in two. The type of
edits records the local incidence changes, not a proof that the C
implementation finds a legal link or an accurate midpoint.
-/
namespace GeomLibFormal.BoundaryEdit

structure Counts where
  vertices : Nat
  edges : Nat
  faces : Nat
  boundary : Nat

def chi (m : Counts) : Int := (m.vertices : Int) - m.edges + m.faces

def subdivide (m : Counts) : Counts :=
  ⟨m.vertices + 1, m.edges + 2, m.faces + 1, m.boundary + 1⟩

def incidence (m : Counts) := 3 * m.faces + m.boundary = 2 * m.edges

variable {α : Type} (sharp : α → Bool)

/-- Protect the cyclic order of all designated corners. The two sides
of an edit use the same cut in the loop. -/
inductive Edit : Counts → List α → Counts → List α → Prop
  | collapse (m : Counts) (left right : List α) (v : α)
      (smooth : sharp v = false) (room : 3 ≤ (left ++ right).length) :
      Edit (subdivide m) (left ++ v :: right) m (left ++ right)
  | split (m : Counts) (left right : List α) (v : α)
      (fresh : v ∉ left ++ right) (smooth : sharp v = false) :
      Edit m (left ++ right) (subdivide m) (left ++ v :: right)

structure Preserved (a : Counts) (x : List α) (b : Counts) (y : List α) : Prop where
  euler : chi b = chi a
  triangles : incidence a → incidence b
  length : a.boundary = x.length → b.boundary = y.length
  corners : y.filter sharp = x.filter sharp
  loop : 3 ≤ x.length → 3 ≤ y.length

theorem step {a b : Counts} {x y : List α} (h : Edit sharp a x b y) :
    Preserved sharp a x b y := by
  cases h with
  | collapse m l r v smooth room =>
    constructor <;> simp [chi, incidence, subdivide, smooth] at * <;> omega
  | split m l r v fresh smooth =>
    constructor <;> simp [chi, incidence, subdivide, smooth] at * <;> omega

inductive Chain : Counts → List α → Counts → List α → Prop
  | nil (a : Counts) (x : List α) : Chain a x a x
  | cons {a b c : Counts} {x y z : List α}
      (first : Edit sharp a x b y) (rest : Chain b y c z) : Chain a x c z

theorem sequence_preserves {a b : Counts} {x y : List α}
    (h : Chain sharp a x b y) : Preserved sharp a x b y := by
  induction h with
  | nil => exact ⟨rfl, id, id, rfl, id⟩
  | cons first _ ih =>
    have p := step sharp first
    exact ⟨ih.euler.trans p.euler, ih.triangles ∘ p.triangles,
      ih.length ∘ p.length, ih.corners.trans p.corners, ih.loop ∘ p.loop⟩

theorem retains_corner {a b : Counts} {x y : List α}
    (h : Chain sharp a x b y) {v : α} (hv : v ∈ x) (hs : sharp v = true) : v ∈ y := by
  have seen : v ∈ y.filter sharp := by
    rw [(sequence_preserves sharp h).corners]
    exact List.mem_filter.mpr ⟨hv, hs⟩
  exact (List.mem_filter.mp seen).1

/-- DISK_SPLIT and DISK_SPREAD insert exactly two new sites. -/
theorem split_pair (m : Counts) :
    chi (subdivide (subdivide m)) = chi m ∧
    (subdivide (subdivide m)).boundary % 2 = m.boundary % 2 := by
  simp [chi, subdivide] <;> omega

/-- For connected closed orientable surfaces, equal Euler
characteristics force equal handle counts. -/
theorem same_handles (a b : Counts) (g h : Nat)
    (ha : chi a = 2 - 2 * (g : Int)) (hb : chi b = 2 - 2 * (h : Int))
    (same : chi a = chi b) : g = h := by omega

end GeomLibFormal.BoundaryEdit
