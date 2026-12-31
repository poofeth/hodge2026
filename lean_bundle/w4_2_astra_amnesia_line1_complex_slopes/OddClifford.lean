/-
The predicates P and Q record a plane and its symplectic orthogonal.
For a half-dimensional isotropic plane, nondegeneracy of each of the
nine forms gives maximality. The proof below needs no scalar arithmetic.
-/
namespace OddClifford

variable {V : Type} {P Q : V → Prop} {T : V → V}

/-- A signed square preserves membership in the orthogonal space. -/
structure Generator (P Q : V → Prop) (T : V → V) : Prop where
  maximal : ∀ v, P v ↔ Q (T v)
  square : ∀ v, Q (T (T v)) ↔ Q v

theorem forward (g : Generator P Q T) {v : V} (p : P v) : Q (T v) :=
  (g.maximal v).mp p

theorem backward (g : Generator P Q T) {v : V} (q : Q v) : P (T v) :=
  (g.maximal (T v)).mpr ((g.square v).mpr q)

theorem pair {S : V → V} (g : Generator P Q T) (h : Generator P Q S)
    {v : V} (p : P v) : P (T (S v)) :=
  backward g (forward h p)

/-- Acting by each successive pair on the right preserves the plane. -/
theorem ninth {J : Nat → V → V} (g : ∀ i, i < 9 → Generator P Q (J i))
    (vol : ∀ v, J 0 (J 1 (J 2 (J 3 (J 4 (J 5 (J 6 (J 7 (J 8 v)))))))) = v)
    {v : V} (p : P v) : Q v := by
  have p7 := pair (g 7 (by decide)) (g 8 (by decide)) p
  have p5 := pair (g 5 (by decide)) (g 6 (by decide)) p7
  have p3 := pair (g 3 (by decide)) (g 4 (by decide)) p5
  have p1 := pair (g 1 (by decide)) (g 2 (by decide)) p3
  exact (vol v) ▸ forward (g 0 (by decide)) p1

/-- For the locked matrices, alternating(v,J0 J1 v) is minus a squared norm. -/
theorem no_half_plane {J : Nat → V → V} {o : V} {orth : V → V → Prop}
    (g : ∀ i, i < 9 → Generator P Q (J i))
    (vol : ∀ v, J 0 (J 1 (J 2 (J 3 (J 4 (J 5 (J 6 (J 7 (J 8 v)))))))) = v)
    (perp : ∀ v w, P v → Q w → orth v w)
    (definite : ∀ v, orth v (J 0 (J 1 v)) → v = o)
    (nonzero : ∃ v, P v ∧ v ≠ o) : False := by
  obtain ⟨v, pv, vn⟩ := nonzero
  have pp := pair (g 0 (by decide)) (g 1 (by decide)) pv
  exact vn (definite v (perp _ _ pv (ninth g vol pp)))

end OddClifford
#print axioms OddClifford.no_half_plane
#print axioms OddClifford.forward
#print axioms OddClifford.backward
#print axioms OddClifford.pair
#print axioms OddClifford.ninth
