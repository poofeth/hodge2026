/- The low-degree Koszul bound and the Lefschetz argument on the
   exterior quotient. The ambient spaces need no choice of basis. -/
namespace MiddleRestriction
variable {U V K : Type}
variable [Add K]

/- If k=l+2p ≤ 9 and p>0 then the positive term 16p is strictly
   greater than the maximal negative contribution 2lp. -/
theorem gap {l p : Nat} (positive : 0 < p) (range : l+2*p ≤ 9) :
    2*l*p < 16*p := by
  have b : l+2 ≤ 9 :=
    Nat.le_trans (Nat.add_le_add_left (Nat.mul_le_mul_left 2 positive) l) range
  have c : l ≤ 7 := Nat.le_of_succ_le_succ (Nat.le_of_succ_le_succ b)
  have d : 2*l < 16 := Nat.le_trans (Nat.succ_le_succ (Nat.mul_le_mul_left 2 c)) (by decide)
  exact Nat.mul_lt_mul_of_pos_right d positive

/- H is the joint primitive space, L the map from lower degree.
   With respect to B, the two summands are orthogonal, with the
   lower pairing pulled back unchanged. -/
theorem nondegenerate (L : U → V) (H : V → Prop) (o : V) (k : K)
    (plus : V → V → V)
    (B : V → V → K) (C : U → U → K)
    (split : ∀ x, ∃ h u, H h ∧ x = plus h (L u))
    (add : ∀ a b x, B (plus a b) x = B a x + B b x)
    (unitL : ∀ t, k+t=t) (unitR : ∀ t, t+k=t)
    (unitV : ∀ t, plus o t=t)
    (orth : ∀ u h, H h → B (L u) h=k)
    (primitive : ∀ h, H h → B h h=k → h=o)
    (zero : ∀ x, B o x=k)
    (lower : ∀ u v, B (L u) (L v) = C u v)
    (inductionStep : ∀ u, (∀ v, C u v=k) → L u=o)
    (x : V) (radical : ∀ y, B x y=k) :
    x=o := by
  obtain ⟨h,u,j,t⟩ := split x
  have p := radical h
  rw [t,add,orth u h j,unitR] at p
  have h0 := primitive h j p
  rw [t,h0,unitV]
  apply inductionStep
  intro v
  have q := radical (L v)
  rw [t,h0,add,zero,unitL,lower] at q
  exact q

theorem restriction {X Y S : Type}
    (test : X → X → S) (f : X → Y)
    (x0 : X) (y0 : Y) (s0 : S)
    (factor : ∀ x, f x = y0 → ∀ z, test x z=s0)
    (faithful : ∀ x, (∀ z, test x z=s0) → x=x0) :
    ∀ x, f x = y0 → x=x0 :=
  fun x h => faithful x (factor x h)

/- The alternating dimensions, via the first few rows of Pascal's
   triangle at 9 and 32. -/
theorem exterior_dimensions :
    496 = 487 + 9 ∧ 4960 = 4672 + 9*32 ∧
    35960 + 36 = 31532 + 9*496 ∧
    201376 + 36*32 = 157888 + 9*4960 ∧
    906192 + 36*496 = 600324 + 9*35960 + 84 ∧
    3365856 + 36*4960 = 1729344 + 9*201376 + 84*32 ∧
    10518300 + 36*35960 + 126 = 3615594 + 9*906192 + 84*496 :=
  ⟨rfl,rfl,rfl,rfl,rfl,rfl,rfl⟩

theorem middle_hodge :
    2*(4862 + 69836 + 345576 + 834071) + 1106904 = 3615594 ∧
    3015270 + 600324 = 3615594 := ⟨rfl,rfl⟩

/- The two axes in the relative Fourier test have opposite signs
   on the odd mixed part. No nonzero combination vanishes both
   there and on the pure degree. -/
theorem axes (o : K) (cancelTwo : ∀ a, a+a=o → a=o)
    (a b : K) (even : a+b=o) (odd : a=b) :
    a=o ∧ b=o := by
  rw [← odd] at even
  have q := cancelTwo a even
  exact ⟨q,odd.symm.trans q⟩

end MiddleRestriction
#print axioms MiddleRestriction.gap
#print axioms MiddleRestriction.nondegenerate
#print axioms MiddleRestriction.restriction
#print axioms MiddleRestriction.exterior_dimensions
#print axioms MiddleRestriction.middle_hodge
#print axioms MiddleRestriction.axes
