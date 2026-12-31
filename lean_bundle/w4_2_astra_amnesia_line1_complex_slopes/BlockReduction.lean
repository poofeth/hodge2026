/- Rank saturation and descent of endomorphisms through an alternating
   quotient. Predicates avoid any choice of a basis or a quotient type. -/
namespace BlockReduction

theorem cancel_r (x y z : Nat) : x + z ≤ y + z → x ≤ y := by
  induction z with
  | zero => exact fun h => h
  | succ z ih => exact fun h => ih (Nat.le_of_succ_le_succ h)

/- There are s active alternating blocks. The total rank upstairs
   is 2s + excess, and projection loses at most 2t. -/
theorem active {s t excess : Nat} (slots : 8+t ≤ s)
    (rank : 2*s + excess ≤ 16 + 2*t) :
    s = 8+t ∧ excess = 0 := by
  rw [show 16 + 2*t = 2*(8+t) from (Nat.mul_add 2 8 t).symm] at rank
  have hs := Nat.le_trans (Nat.le_add_right (2*s) excess) rank
  have he := Nat.le_antisymm (Nat.le_of_mul_le_mul_left hs (by decide)) slots
  have r := Nat.le_trans rank (Nat.mul_le_mul_left 2 slots)
  rw [Nat.add_comm] at r
  have hz : excess ≤ 0 := cancel_r excess 0 (2*s) (by rw [Nat.zero_add]; exact r)
  exact ⟨he,Nat.le_antisymm hz (Nat.zero_le _)⟩

/- The active blocks are essential. A tensor on p inactive blocks
   has rank at least 2p. The two projection losses cannot kill it. -/
theorem outside {p u v : Nat} (a : u < p) (b : v ≤ p) :
    ¬ 2*p ≤ u+v := by
  intro bad
  have t := Nat.le_trans (Nat.add_le_add a b) (Nat.le_refl (p+p))
  rw [Nat.succ_add] at t
  have h : p+p = 2*p := (Nat.two_mul p).symm
  rw [h] at t
  exact Nat.not_succ_le_self (u+v) (Nat.le_trans t bad)

variable {V : Type} {H K : V → Prop} {orth zero : V → V → Prop}

structure Reduction (H K : V → Prop) (orth : V → V → Prop) : Prop where
  first : ∀ v, K v ↔ ∀ w, H w → orth v w
  second : ∀ v, H v ↔ ∀ w, K w → orth v w

theorem carries_kernel (red : Reduction H K orth) (T : V → V)
    (rep : ∀ v w, orth (T v) w ↔ zero v w)
    (kills : ∀ v w, K v → H w → zero v w)
    {v : V} (p : K v) : K (T v) :=
  (red.first _).mpr (fun w h => (rep v w).mpr (kills v w p h))

theorem carries_space (red : Reduction H K orth) (T : V → V)
    (rep : ∀ v w, orth (T v) w ↔ zero v w)
    (kills : ∀ v w, H v → K w → zero v w)
    {v : V} (p : H v) : H (T v) :=
  (red.second _).mpr (fun w h => (rep v w).mpr (kills v w p h))

/- A filtration by the images of intersections with the first i blocks.
   For five positive generators on layers of dimension at most four,
   some nonzero linear combination sends the vector to the preceding
   layer. Its square is a nonzero scalar, so this is impossible on
   any nonzero layer. This argument uses no split invariant complement. -/
theorem collapse {C : Type} (P : Nat → V → Prop) (T : C → V → V)
    (nz : C → Prop)
    (preserves : ∀ i c v, P i v → P i (T c v))
    (square : ∀ i c v, nz c → P i (T c (T c v)) → P i v)
    (loss : ∀ i v, P (i+1) v → ∃ c, nz c ∧ P i (T c v)) :
    ∀ i v, P i v → P 0 v := by
  intro i
  induction i with
  | zero => exact fun _ h => h
  | succ i ih =>
    intro v p
    obtain ⟨c,n,k⟩ := loss i v p
    exact ih v (square i c v n (preserves i c _ k))

/- Four positive generators suffice. Split by the first involution.
   The next one exchanges the two eigenspaces, and the remaining three
   images of a positive eigenvector are independent in the other one. -/
theorem equal_eigenspaces {p m : Nat} (left : p ≤ m) (right : m ≤ p)
    (small : p+m ≤ 4) : p ≤ 2 ∧ m ≤ 2 := by
  have eq := Nat.le_antisymm left right
  have h : p ≤ 2 := by
    apply Nat.le_of_mul_le_mul_left (c := 2) _ (by decide)
    rw [Nat.two_mul]
    rw [← eq] at small
    exact small
  exact ⟨h,eq ▸ h⟩

theorem opposite {p m : Nat} (left : p ≤ m) (right : m ≤ p)
    (small : p+m ≤ 4) (images : 3 ≤ m) : False :=
  Nat.not_succ_le_self 2 (Nat.le_trans images (equal_eigenspaces left right small).2)

theorem switches (A B n : V → V)
    (anti : ∀ v, A (B v) = n (B (A v)))
    (v : V) (fixed : A v = v) : A (B v) = n (B v) := by
  rw [anti, fixed]

theorem switch_back (A B n : V → V)
    (anti : ∀ v, A (B v) = n (B (A v)))
    (linear : ∀ v, B (n v) = n (B v))
    (twice : ∀ v, n (n v) = v)
    (v : V) (minus : A v = n v) : A (B v) = B v := by
  rw [anti, minus, linear, twice]

end BlockReduction
#print axioms BlockReduction.active
#print axioms BlockReduction.outside
#print axioms BlockReduction.carries_space
#print axioms BlockReduction.collapse
#print axioms BlockReduction.equal_eigenspaces
#print axioms BlockReduction.switch_back
#print axioms BlockReduction.cancel_r
#print axioms BlockReduction.carries_kernel
#print axioms BlockReduction.opposite
#print axioms BlockReduction.switches
