namespace Structural

-- Two arrows that split in opposite directions on a page of a complex.
theorem middlePage {R C P : Type}
    (incoming : R → C) (outgoing : C → P) (left : C → R) (right : P → C)
    (hl : ∀ r, left (incoming r) = r) (hr : ∀ p, outgoing (right p) = p) :
    (∀ a b, incoming a = incoming b → a = b) ∧
    (∀ p, ∃ c, outgoing c = p) :=
  ⟨fun a b h => (hl a).symm.trans ((congrArg left h).trans (hl b)),
   fun p => ⟨right p, hr p⟩⟩

-- If a composite has the full image and a lift to the middle object is
-- available, the final arrow is injective whenever the kernels agree.
theorem semiregular {H E W : Type}
    (characteristic : H → E) (traceMap : E → W)
    (lift : ∀ e, ∃ h, characteristic h = e)
    (kernel : ∀ h k, traceMap (characteristic h) = traceMap (characteristic k) →
                       characteristic h = characteristic k) :
    ∀ a b, traceMap a = traceMap b → a = b := by
  intro a b hab
  obtain ⟨h, ha⟩ := lift a
  obtain ⟨k, hb⟩ := lift b
  exact ha.symm.trans ((kernel h k
    ((congrArg traceMap ha).trans (hab.trans (congrArg traceMap hb).symm))).trans hb)

-- Factorization at one terminal cut. A triangle supplies the factor and
-- vanishing of the return follows from the stated degree restrictions.
theorem terminalCut {V X Y U : Type}
    (ambient : V → X) (piece : V → Y) (back : U → Y)
    (x0 : X) (y0 : Y)
    (factor : ∀ v, ambient v = x0 → ∃ u, piece v = back u)
    (noReturn : ∀ u, back u = y0) :
    ∀ v, ambient v = x0 → piece v = y0 := by
  intro v h
  obtain ⟨u, hu⟩ := factor v h
  exact hu.trans (noReturn u)

-- A product with a single nonzero weight at each principal part.
theorem periodDetection {I Sections Quad Coeff : Type}
    (res : I → Sections → Coeff) (read : I → Quad → Coeff)
    (weight : I → Coeff → Coeff) (period : Sections → Quad)
    (detect : ∀ x y, (∀ i, res i x = res i y) → x = y)
    (coeff : ∀ i x, read i (period x) = weight i (res i x))
    (regular : ∀ i a b, weight i a = weight i b → a = b) :
    ∀ x y, period x = period y → x = y := by
  intro x y h
  apply detect x y
  intro i
  exact regular i _ _ ((coeff i x).symm.trans
    ((congrArg (read i) h).trans (coeff i y)))

-- The additive relations on a resolved flag, stated in a cancellative
-- notation with the laws actually used supplied as arguments.
def advance {A : Type} (s : A → A) (x : A) : Nat → A
  | 0 => x
  | n+1 => s (advance s x n)

def tailSum {A : Type} (s : A → A) (plus : A → A → A)
    (initial : A) (term : Nat → A) : Nat → A
  | 0 => initial
  | n+1 => plus (s (tailSum s plus initial term n)) (term n)

theorem flagRetraction {A : Type} (s : A → A) (plus : A → A → A)
    (e d : Nat → A) (zero : A)
    (zeroPlus : ∀ a, plus zero a = a)
    (distrib : ∀ a b, s (plus a b) = plus (s a) (s b))
    (permute : ∀ a b c, plus (plus a b) c = plus (plus a c) b)
    (edge : ∀ j, plus (s (e j)) (d j) = e (j+1)) :
    ∀ j, plus (tailSum s plus zero d j) (advance s (e 0) j) = e j := by
  intro j
  induction j with
  | zero => exact zeroPlus (e 0)
  | succ j ih =>
    exact (permute (s (tailSum s plus zero d j)) (d j) (s (advance s (e 0) j))).trans
      ((congrArg (fun a => plus a (d j))
        ((distrib _ _).symm.trans (congrArg s ih))).trans (edge j))

end Structural
