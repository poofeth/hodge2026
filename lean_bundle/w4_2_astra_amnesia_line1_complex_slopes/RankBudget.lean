/- Arithmetic consequences of the deformation, support and local trace estimates. -/
namespace RankBudget

theorem cancel (a b c : Nat) : a + c ≤ b + c → a ≤ b := by
  induction c with
  | zero => exact fun t => t
  | succ c ih => exact fun t => ih (Nat.le_of_succ_le_succ t)

theorem swap (a b c : Nat) : a+b+c = a+c+b := by
  rw [Nat.add_assoc, Nat.add_comm b c, Nat.add_assoc]

theorem parameters {d l m e r j : Nat} (size : m+r = 120)
    (minimal : m+r+j ≤ d+l+e) (small : e ≤ 107) :
    13+j ≤ d+l := by
  apply cancel _ _ 107
  rw [swap 13 j 107]
  have h := Nat.le_trans minimal (Nat.add_le_add_left small (d+l))
  rw [size] at h
  exact h

theorem support {d l j b w : Nat} (span : b+w = 28)
    (fiber : l ≤ b) (size : 13+j ≤ d+l) :
    w+j ≤ d+15 := by
  have t := Nat.add_le_add_right (Nat.le_trans size (Nat.add_le_add_left fiber d)) w
  rw [Nat.add_assoc d b w, span, Nat.add_comm 13 j, swap j 13 w, Nat.add_comm j w] at t
  apply cancel _ _ 13
  exact t

theorem paired {d l j b c : Nat} (span : b+c = 16)
    (fiber : l ≤ b) (size : 13+j ≤ d+l) :
    c+j ≤ d+3 := by
  have t := Nat.add_le_add_right (Nat.le_trans size (Nat.add_le_add_left fiber d)) c
  rw [Nat.add_assoc d b c, span, Nat.add_comm 13 j, swap j 13 c, Nat.add_comm j c] at t
  apply cancel _ _ 13
  exact t

theorem local_mixed {e k m : Nat} (directions : 4 ≤ k) (per : 20 ≤ m)
    (independent : 28 + k*m ≤ e) : 108 ≤ e :=
  Nat.le_trans (Nat.add_le_add_left (Nat.mul_le_mul directions per) 28) independent

theorem local_top {e k m : Nat} (directions : 5 ≤ k) (per : 22 ≤ m)
    (independent : k*m ≤ e) : 110 ≤ e :=
  Nat.le_trans (Nat.mul_le_mul directions per) independent

theorem at_full_rank {e t : Nat} (survives : 4 ≤ t)
    (independent : 104+t ≤ e) : 108 ≤ e :=
  Nat.le_trans (Nat.add_le_add_left survives 104) independent

theorem four_factors {e t : Nat} (survives : 8 ≤ t)
    (independent : 100+t ≤ e) : 108 ≤ e :=
  Nat.le_trans (Nat.add_le_add_left survives 100) independent

/- If the cross sector is intact, the rank formula at h=3
   is r + twice the local loss = 112. -/
theorem three_shifts {r z : Nat} (rank : r + 2*z = 112)
    (deficiency : z ≤ 2) : 108 ≤ r := by
  apply cancel _ _ (2*2)
  have h := Nat.add_le_add_left (Nat.mul_le_mul_left 2 deficiency) r
  rw [rank] at h
  exact h

/- Extra images are counted only modulo the subspace of ordinary images. -/
theorem active_projection {w a b j d : Nat} (test : w+j ≤ d+15)
    (covers : a ≤ w) (projection : a ≤ j+b) :
    a+a ≤ d+15+b := by
  have t := Nat.add_le_add covers projection
  rw [← Nat.add_assoc] at t
  exact Nat.le_trans t (Nat.add_le_add_right test b)

end RankBudget
#print axioms RankBudget.cancel
#print axioms RankBudget.swap
#print axioms RankBudget.parameters
#print axioms RankBudget.support
#print axioms RankBudget.paired
#print axioms RankBudget.local_mixed
#print axioms RankBudget.local_top
#print axioms RankBudget.at_full_rank
#print axioms RankBudget.four_factors
#print axioms RankBudget.three_shifts
#print axioms RankBudget.active_projection
