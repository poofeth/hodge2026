namespace Bridge

-- Horner evaluation of a polynomial in an operator on a vector.
structure Action (R X : Type) where
  zero : X
  step : R → X → X → X

variable {R X Y : Type}
def value (A : Action R X) (x : X) : List R → X
  | [] => A.zero
  | a :: p => A.step a x (value A x p)

-- Use step a x z = a*x + T z, with T an adjoint action.
theorem commute (A : Action R X) (B : Action R Y) (f : X → Y)
    (h0 : f A.zero = B.zero)
    (h : ∀ a x z, f (A.step a x z) = B.step a (f x) (f z))
    (x : X) (p : List R) : f (value A x p) = value B (f x) p := by
  induction p with
  | nil => exact h0
  | cons a p ih =>
    change f (A.step a x (value A x p)) = B.step a (f x) (value B (f x) p)
    rw [h, ih]

theorem noQuotient (A : Action R X) (B : Action R Y) (f : X → Y)
    (h0 : f A.zero = B.zero)
    (h : ∀ a x z, f (A.step a x z) = B.step a (f x) (f z))
    (p : List R) (kill : ∀ x, value A x p = A.zero)
    (y : Y) (live : value B y p ≠ B.zero) : ¬ ∃ x, f x = y := by
  intro e
  cases e with
  | intro x hx =>
    apply live
    rw [← hx, ← commute A B f h0 h, kill, h0]

-- A forbidden nonzero graded vector maps to the same vector as zero.
theorem noRetraction (i : X → Y) (r : Y → X) (z v : X)
    (nonzero : v ≠ z) (killed : i v = i z) : ¬ ∀ x, r (i x) = x := by
  intro h
  exact nonzero ((h v).symm.trans ((congrArg r killed).trans (h z)))

-- A normalized semilinear involution on the image of P.  A fixed vector
-- of the involution automatically belongs to the image of P.
theorem fixedSplit (P S : X → X) (square : ∀ x, S (S x) = P x)
    (x : X) (fixed : S x = x) : P x = x := by
  rw [← square, fixed, fixed]

-- For scale x = 4*x and s the sum of the weights, equality of the
-- primitive eigenvalues is equivalent to equality of the initial weights.
theorem labelKernel {I X : Type} (sub : X → X → X) (scale : X → X)
    (inj : Function.Injective scale) (cancel : ∀ c, Function.Injective (sub c))
    (s : X) (w : I → X) :
    (∀ i j, sub s (scale (w i)) = sub s (scale (w j))) ↔ (∀ i j, w i = w j) :=
  ⟨fun h i j => inj (cancel s (h i j)), fun h i j => congrArg (fun x => sub s (scale x)) (h i j)⟩

end Bridge
#print axioms Bridge.commute
#print axioms Bridge.noQuotient
#print axioms Bridge.noRetraction
#print axioms Bridge.fixedSplit
#print axioms Bridge.labelKernel
