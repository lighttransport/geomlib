/-!
# Lattice candidate selection

Model of the candidate bookkeeping in `src/geomlib_quadfield_lattice.c`:

* `signOf`, `shortSum` — `lattice_short`: sides that fall below their minimum,
  measured after flipping all sides so the loop total is non-negative. `short = 0`
  exactly when every side reaches its minimum.
* `dot`, `negL` — the side forms: negating the lattice point negates all side
  lengths and keeps their absolute values, so `z` and `-z` are the same grid
  (turned by half a circle).
* `keep` — `lattice_keep`: a duplicate up to sign is dropped; otherwise the
  candidate goes after the last entry of no larger cost and the list is capped at
  `cap`. The list stays sorted by cost, keeps no duplicate up to sign, is capped,
  seats a roomy new candidate, and drops one when the list is full of cheaper
  entries.
-/

/-- Absolute value as an integer. -/
def iabs (a : Int) : Int := if a < 0 then -a else a

/-- Sign chosen so the loop-length total is non-negative. -/
def signOf (all : Int) : Int := if all < 0 then -1 else 1

theorem signOf_mul_self (a : Int) : signOf a * a = iabs a := by
  unfold signOf iabs
  split <;> omega

theorem signOf_neg {a : Int} (h : a ≠ 0) : signOf (-a) = -signOf a := by
  unfold signOf
  split
  · rename_i h1
    split
    · rename_i h2; omega
    · rename_i h2; omega
  · rename_i h1
    split
    · rename_i h2; omega
    · rename_i h2; omega

/-- Every side reaches its minimum in the chosen orientation. -/
inductive ZipGe (s : Int) : List Int → List Int → Prop
  | nil : ZipGe s [] []
  | cons {x m : Int} {xs ms : List Int} (h : m ≤ s * x) (t : ZipGe s xs ms) :
      ZipGe s (x :: xs) (m :: ms)

/-- `lattice_short`: how far the sides fall below their minimum. -/
def shortSum (s : Int) : List Int → List Int → Int
  | x :: xs, m :: ms => (if s * x < m then m - s * x else 0) + shortSum s xs ms
  | _, _ => 0

theorem shortSum_nonneg (s : Int) (xs ms : List Int) : 0 ≤ shortSum s xs ms := by
  induction xs generalizing ms with
  | nil => cases ms <;> simp [shortSum]
  | cons x xs ih =>
    cases ms with
    | nil => simp [shortSum]
    | cons m ms =>
      have ih' := ih ms
      simp only [shortSum]
      split <;> omega

theorem shortSum_eq_zero_iff (s : Int) (xs ms : List Int) (hlen : xs.length = ms.length) :
    shortSum s xs ms = 0 ↔ ZipGe s xs ms := by
  induction xs generalizing ms with
  | nil =>
    cases ms with
    | nil => exact ⟨fun _ => ZipGe.nil, fun _ => rfl⟩
    | cons m ms => simp at hlen
  | cons x xs ih =>
    cases ms with
    | nil => simp at hlen
    | cons m ms =>
      have hlen' : xs.length = ms.length := by simp at hlen; exact hlen
      have ih' := ih ms hlen'
      have hn := shortSum_nonneg s xs ms
      constructor
      · intro h
        by_cases hlt : s * x < m
        · have h1 : (m - s * x) + shortSum s xs ms = 0 := by
            simpa [shortSum, hlt] using h
          omega
        · have h1 : shortSum s xs ms = 0 := by
            simpa [shortSum, hlt] using h
          exact ZipGe.cons (by omega) (ih'.mp h1)
      · intro h
        cases h with
        | cons hx t =>
          have hm : ¬ (s * x < m) := by omega
          simp [shortSum, hm, ih'.mpr t]

/-- Negate every integer of a list (`z` and `-z` are the same grid). -/
def negL : List Int → List Int
  | [] => []
  | x :: xs => (-x) :: negL xs

theorem negL_invol (l : List Int) : negL (negL l) = l := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [negL, ih]

private theorem neg_mul_neg' (a b : Int) : -a * -b = a * b := by
  rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]

theorem shortSum_neg (s : Int) (xs ms : List Int) :
    shortSum (-s) (negL xs) ms = shortSum s xs ms := by
  induction xs generalizing ms with
  | nil => cases ms <;> simp [shortSum, negL]
  | cons x xs ih =>
    cases ms with
    | nil => simp [shortSum]
    | cons m ms =>
      simp only [shortSum, negL]
      rw [neg_mul_neg', ih ms]

theorem shortSum_neg_sign {all : Int} (h : all ≠ 0) (xs ms : List Int) :
    shortSum (signOf (-all)) (negL xs) ms = shortSum (signOf all) xs ms := by
  rw [signOf_neg h, shortSum_neg]

/-- Dot product of the lattice coordinates with one side form. -/
def dot : List Int → List Int → Int
  | x :: xs, y :: ys => x * y + dot xs ys
  | _, _ => 0

theorem dot_negL_left (u v : List Int) : dot (negL u) v = -dot u v := by
  induction u generalizing v with
  | nil => rfl
  | cons x xs ih =>
    cases v with
    | nil => rfl
    | cons y ys =>
      simp only [negL, dot]
      rw [Int.neg_mul, ih, ← Int.neg_add]

theorem dot_negL_both (u v : List Int) : dot (negL u) (negL v) = dot u v := by
  rw [dot_negL_left]
  have h : dot u (negL v) = -dot u v := by
    induction u generalizing v with
    | nil => rfl
    | cons x xs ih =>
      cases v with
      | nil => rfl
      | cons y ys =>
        simp only [negL, dot]
        rw [Int.mul_neg, ih, ← Int.neg_add]
  rw [h, Int.neg_neg]

theorem iabs_neg (a : Int) : iabs (-a) = iabs a := by
  unfold iabs
  split
  · rename_i h1
    split
    · rename_i h2; omega
    · rename_i h2; omega
  · rename_i h1
    split
    · rename_i h2; omega
    · rename_i h2; omega

theorem iabs_dot_negL (u v : List Int) : iabs (dot (negL u) v) = iabs (dot u v) := by
  rw [dot_negL_left, iabs_neg]

/-- One lattice point: its ranking cost and its integer coordinates. -/
structure Cand where
  cost : Int
  z : List Int

/-- `z` and `-z` are the same grid, turned by half a circle (`lattice_keep`). -/
def sameGrid (a b : List Int) : Bool := (a == b) || (a == negL b)

theorem sameGrid_iff (a b : List Int) : sameGrid a b = true ↔ a = b ∨ a = negL b := by
  simp [sameGrid, beq_iff_eq]

theorem sameGrid_self (a : List Int) : sameGrid a a = true := by
  simp [sameGrid]

theorem sameGrid_comm (a b : List Int) : sameGrid a b = sameGrid b a := by
  cases h : sameGrid a b with
  | true =>
    have ha := (sameGrid_iff a b).mp h
    have hb : sameGrid b a = true := by
      rw [sameGrid_iff]
      rcases ha with rfl | h
      · exact Or.inl rfl
      · right; rw [h, negL_invol]
    rw [hb]
  | false =>
    cases h' : sameGrid b a with
    | false => rfl
    | true =>
      have ha := (sameGrid_iff b a).mp h'
      have h1 : sameGrid a b = true := by
        rw [sameGrid_iff]
        rcases ha with rfl | h2
        · exact Or.inl rfl
        · right; rw [h2, negL_invol]
      rw [h] at h1
      cases h1

/-- Index of the first entry with a larger cost than `c`, or the list length. -/
def insPos (c : Cand) : List Cand → Nat
  | [] => 0
  | p :: rest => if p.cost ≤ c.cost then insPos c rest + 1 else 0

theorem insPos_le_length (c : Cand) (l : List Cand) : insPos c l ≤ l.length := by
  induction l with
  | nil => simp [insPos]
  | cons p rest ih =>
    simp only [insPos, List.length_cons]
    split
    · omega
    · exact Nat.zero_le _

/-- Non-decreasing costs, best first. -/
def SortedCost (l : List Cand) : Prop := List.Pairwise (fun a b : Cand => a.cost ≤ b.cost) l

/-- No two entries are the same grid (`lattice_keep` drops `-z` and repeats). -/
def dupFree : List Cand → Prop
  | [] => True
  | x :: xs => (∀ y ∈ xs, sameGrid x.z y.z = false) ∧ dupFree xs

/-- `lattice_keep`: drop a duplicate up to sign; else insert after the last entry of
    no larger cost and cap the list. -/
def keep (cap : Nat) (pts : List Cand) (c : Cand) : List Cand :=
  match pts.any (fun p => sameGrid p.z c.z) with
  | true => pts
  | false =>
    List.take cap (pts.take (insPos c pts) ++ ([c] ++ pts.drop (insPos c pts)))

private theorem pairwise_take_cost {l : List Cand} (h : SortedCost l) (n : Nat) :
    SortedCost (l.take n) :=
  List.Pairwise.sublist (List.take_sublist n l) h

private theorem insPos_take_le (c : Cand) (l : List Cand) :
    ∀ p ∈ l.take (insPos c l), p.cost ≤ c.cost := by
  induction l with
  | nil => simp
  | cons p rest ih =>
    simp only [insPos]
    split
    · rename_i hp
      intro q hq
      rw [List.take_succ_cons] at hq
      rcases List.mem_cons.mp hq with rfl | hq'
      · exact hp
      · exact ih q hq'
    · intro q hq
      simp at hq

private theorem insPos_drop_gt (c : Cand) (l : List Cand) (h : SortedCost l) :
    ∀ q ∈ l.drop (insPos c l), c.cost < q.cost := by
  induction l with
  | nil => simp
  | cons p rest ih =>
    have hcons := List.pairwise_cons.mp h
    simp only [insPos]
    split
    · rename_i hp
      intro q hq
      rw [List.drop_succ_cons] at hq
      exact ih hcons.2 q hq
    · rename_i hp
      intro q hq
      rw [List.drop_zero] at hq
      rcases List.mem_cons.mp hq with rfl | hq'
      · omega
      · have := hcons.1 q hq'
        omega

private theorem insert_sorted (c : Cand) (pts : List Cand) (h : SortedCost pts) :
    SortedCost (pts.take (insPos c pts) ++ ([c] ++ pts.drop (insPos c pts))) := by
  have ht := insPos_take_le c pts
  have hd := insPos_drop_gt c pts h
  unfold SortedCost
  rw [List.pairwise_append]
  refine ⟨List.Pairwise.sublist (List.take_sublist _ pts) h, ?_, ?_⟩
  · rw [List.pairwise_append]
    refine ⟨List.pairwise_singleton _ c, List.Pairwise.sublist (List.drop_sublist _ pts) h, ?_⟩
    intro a ha b hb
    obtain rfl : a = c := List.mem_singleton.mp ha
    have := hd b hb
    omega
  · intro a ha b hb
    have h1 := ht a ha
    rw [List.mem_append, List.mem_singleton] at hb
    rcases hb with hb | hb
    · rw [hb]
      exact h1
    · have h2 := hd b hb
      omega

theorem keep_dup (cap : Nat) (pts : List Cand) (c : Cand)
    (h : pts.any (fun p => sameGrid p.z c.z) = true) : keep cap pts c = pts := by
  simp [keep, h]

theorem keep_length_le (cap : Nat) (pts : List Cand) (c : Cand) (h : pts.length ≤ cap) :
    (keep cap pts c).length ≤ cap := by
  unfold keep
  split
  · exact h
  · rw [List.length_take]
    exact Nat.le_trans (Nat.min_le_left _ _) (Nat.le_refl cap)

theorem keep_sorted (cap : Nat) (pts : List Cand) (c : Cand) (h : SortedCost pts) :
    SortedCost (keep cap pts c) := by
  unfold keep
  split
  · exact h
  · exact List.Pairwise.sublist (List.take_sublist cap _) (insert_sorted c pts h)

private theorem dupFree_append_left {a b : List Cand} (h : dupFree (a ++ b)) : dupFree a := by
  induction a with
  | nil => trivial
  | cons x xs ih =>
    have h1 : ∀ y ∈ xs ++ b, sameGrid x.z y.z = false := h.1
    have h2 : dupFree (xs ++ b) := h.2
    exact ⟨fun y hy => h1 y (List.mem_append_left b hy), ih h2⟩

private theorem dupFree_append_right {a b : List Cand} (h : dupFree (a ++ b)) : dupFree b := by
  induction a with
  | nil => exact h
  | cons x xs ih =>
    have h2 : dupFree (xs ++ b) := h.2
    exact ih h2

private theorem dupFree_append_boundary {a b : List Cand} (h : dupFree (a ++ b)) :
    ∀ x ∈ a, ∀ y ∈ b, sameGrid x.z y.z = false := by
  induction a with
  | nil => intro x hx; simp at hx
  | cons x0 xs ih =>
    intro x hx y hy
    have h1 : ∀ y' ∈ xs ++ b, sameGrid x0.z y'.z = false := h.1
    have h2 : dupFree (xs ++ b) := h.2
    rcases List.mem_cons.mp hx with rfl | hx'
    · exact h1 y (List.mem_append_right xs hy)
    · exact ih h2 x hx' y hy

private theorem dupFree_combine {a b : List Cand} (ha : dupFree a) (hb : dupFree b)
    (hcross : ∀ x ∈ a, ∀ y ∈ b, sameGrid x.z y.z = false) : dupFree (a ++ b) := by
  induction a with
  | nil => exact hb
  | cons x xs ih =>
    have hxs : dupFree xs := ha.2
    have hcurve : ∀ y ∈ xs, sameGrid x.z y.z = false := ha.1
    refine ⟨?_, ?_⟩
    · intro y hy
      rcases List.mem_append.mp hy with hy | hy
      · exact hcurve y hy
      · exact hcross x (List.mem_cons.mpr (Or.inl rfl)) y hy
    · exact ih hxs (fun p hp q hq => hcross p (List.mem_cons.mpr (Or.inr hp)) q hq)

private theorem dupFree_take {l : List Cand} (h : dupFree l) (n : Nat) :
    dupFree (l.take n) := by
  induction l generalizing n with
  | nil => cases n <;> exact trivial
  | cons x xs ih =>
    cases n with
    | zero => exact trivial
    | succ n =>
      rw [List.take_succ_cons]
      exact ⟨fun y hy => h.1 y (List.mem_of_mem_take hy), ih h.2 n⟩

private theorem dupFree_drop {l : List Cand} (h : dupFree l) (n : Nat) :
    dupFree (l.drop n) := by
  induction l generalizing n with
  | nil => cases n <;> exact trivial
  | cons x xs ih =>
    cases n with
    | zero => rw [List.drop_zero]; exact h
    | succ n =>
      rw [List.drop_succ_cons]
      exact ih h.2 n

private theorem insert_nodup (c : Cand) (pts : List Cand) (h : dupFree pts)
    (hfree : pts.any (fun p => sameGrid p.z c.z) = false) :
    dupFree (pts.take (insPos c pts) ++ ([c] ++ pts.drop (insPos c pts))) := by
  have hf : ∀ p, p ∈ pts → sameGrid p.z c.z = false := by
    intro p hp
    have h1 := List.any_eq_false.mp hfree p hp
    cases hg : sameGrid p.z c.z with
    | false => rfl
    | true => exact absurd hg h1
  have htake := dupFree_take h (insPos c pts)
  have hdrop := dupFree_drop h (insPos c pts)
  have hsplit : dupFree (pts.take (insPos c pts) ++ pts.drop (insPos c pts)) := by
    rw [List.take_append_drop]
    exact h
  have hcross_td := dupFree_append_boundary hsplit
  have hB : dupFree ([c] ++ pts.drop (insPos c pts)) := by
    refine dupFree_combine (a := [c]) (b := pts.drop (insPos c pts))
      ⟨fun y hy => by simp at hy, trivial⟩ hdrop ?_
    intro x hx y hy
    obtain rfl : x = c := List.mem_singleton.mp hx
    rw [sameGrid_comm]
    exact hf y (List.mem_of_mem_drop hy)
  refine dupFree_combine htake hB ?_
  intro x hx y hy
  rw [List.mem_append] at hy
  rcases hy with hy | hy
  · obtain rfl : y = c := List.mem_singleton.mp hy
    exact hf x (List.mem_of_mem_take hx)
  · exact hcross_td x hx y hy

theorem keep_nodup (cap : Nat) (pts : List Cand) (c : Cand) (h : dupFree pts) :
    dupFree (keep cap pts c) := by
  unfold keep
  split
  · exact h
  · rename_i hfree
    exact dupFree_take (insert_nodup c pts h hfree) cap

private theorem mem_take_append_cons {α : Type} {a : α} {l1 l2 : List α} {cap : Nat}
    (hcap : l1.length < cap) : a ∈ List.take cap (l1 ++ ([a] ++ l2)) := by
  rw [List.take_append]
  have hpos : 0 < cap - l1.length := by omega
  have h2 : List.take (cap - l1.length) ([a] ++ l2) =
      a :: List.take (cap - l1.length - 1) l2 := by
    have h_eq : [a] ++ l2 = a :: l2 := rfl
    rw [h_eq]
    exact List.take_cons hpos
  rw [h2]
  exact List.mem_append_right _ (List.mem_cons.mpr (Or.inl rfl))

theorem keep_keeps_new (cap : Nat) (pts : List Cand) (c : Cand)
    (hfree : pts.any (fun p => sameGrid p.z c.z) = false) (hcap : insPos c pts < cap) :
    c ∈ keep cap pts c := by
  unfold keep
  rw [hfree]
  have hn : (pts.take (insPos c pts)).length = insPos c pts := by
    rw [List.length_take]
    exact Nat.min_eq_left (insPos_le_length c pts)
  have hlen : (pts.take (insPos c pts)).length < cap := by
    rw [hn]; exact hcap
  exact mem_take_append_cons (l1 := pts.take (insPos c pts)) (l2 := pts.drop (insPos c pts)) hlen

theorem keep_grows_when_room (cap : Nat) (pts : List Cand) (c : Cand)
    (hfree : pts.any (fun p => sameGrid p.z c.z) = false) (hroom : pts.length < cap) :
    (keep cap pts c).length = pts.length + 1 := by
  unfold keep
  rw [hfree]
  have hn := insPos_le_length c pts
  have hlen : (pts.take (insPos c pts) ++ ([c] ++ pts.drop (insPos c pts))).length =
      pts.length + 1 := by
    rw [List.length_append, List.length_append, List.length_take, List.length_drop]
    rw [Nat.min_eq_left hn]
    simp only [List.length_cons, List.length_nil]
    omega
  rw [List.length_take, Nat.min_eq_right (by omega : (pts.take (insPos c pts) ++ ([c] ++ pts.drop (insPos c pts))).length ≤ cap)]
  exact hlen
