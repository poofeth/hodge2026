namespace Incidence

-- I indexes the six reflection values. The two analytic inputs are the
-- local factorization and separation by evaluation at ramification.
structure Data (I K B Q : Type) where
  zero : K
  mul : K → K → K
  zeroMul : ∀ x, mul zero x = zero
  cancel : ∀ a x y, a ≠ zero → mul a x = mul a y → x = y
  left : I → K
  right : I → B → K
  pair : B → Q
  residue : I → Q → K
  localRule : ∀ i b, residue i (pair b) = mul (left i) (right i b)
  separate : ∀ x y, (∀ i, right i x = right i y) → x = y

variable {I K B Q : Type} (D : Data I K B Q)

theorem active (i : I) (h : ∃ b, D.residue i (D.pair b) ≠ D.zero) :
    D.left i ≠ D.zero := by
  intro e
  cases h with
  | intro b v =>
    apply v
    rw [D.localRule,e,D.zeroMul]

theorem injective (h : ∀ i, ∃ b, D.residue i (D.pair b) ≠ D.zero) :
    Function.Injective D.pair := by
  intro x y eq
  apply D.separate
  intro i
  apply D.cancel (D.left i) _ _ (active D i (h i))
  rw [← D.localRule, ← D.localRule, eq]

-- A product-one tuple cannot have just one nontrivial factor in a quotient.
-- Associativity and inversion are unnecessary after a cyclic reorder.
def tailProduct {G : Type} (e : G) (m : G → G → G) : List G → G
  | [] => e
  | x :: xs => m x (tailProduct e m xs)

theorem onlyOne {G : Type} (e : G) (m : G → G → G)
    (unit : ∀ x, m x e = x) (x : G) (xs : List G)
    (rest : ∀ y, y ∈ xs → y = e) (nontrivial : x ≠ e) :
    tailProduct e m (x :: xs) ≠ e := by
  have all : tailProduct e m xs = e := by
    induction xs with
    | nil => rfl
    | cons y ys ih =>
      have f := ih (fun z hz => rest z (.tail y hz))
      have a := rest y (.head ys)
      change m y (tailProduct e m ys) = e
      rw [f,unit,a]
  change m x (tailProduct e m xs) ≠ e
  rw [all,unit]
  exact nontrivial

end Incidence

#print axioms Incidence.active
#print axioms Incidence.injective
#print axioms Incidence.onlyOne
