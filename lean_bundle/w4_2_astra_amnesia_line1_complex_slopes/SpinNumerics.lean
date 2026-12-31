/- Fraction-free middle contraction and Pfaffian moment equations.
   The common coefficient denominator is 2431 and the moment one is 455.
   An alternating sum is checked by adding its two negative terms on
   the opposite side. -/
namespace SpinNumerics

def step (j prev current : Nat) : Prop :=
  (2*j)*(2*j+9)*current = (10-2*j)*(9-2*j)*prev

theorem contractions :
    step 1 2431 6188 ∧ step 2 6188 3570 ∧
    step 3 3570 476 ∧ step 4 476 7 :=
  ⟨rfl,rfl,rfl,rfl⟩

def moment (k x y : Nat) : Prop :=
  (9+2*k)*x = (15-2*k)*y

theorem moments :
    moment 0 455 273 ∧ moment 1 273 231 ∧ moment 2 231 273 ∧
    moment 3 273 455 ∧ moment 4 455 1105 ∧ moment 5 1105 4199 ∧
    moment 6 4199 29393 ∧ moment 7 29393 676039 :=
  ⟨rfl,rfl,rfl,rfl,rfl,rfl,rfl,rfl⟩

def pair (a b c d e m : Nat) : Prop :=
  2431*a + 3570*c + 7*e = m + 6188*b + 476*d

theorem pairings :
    pair 455 273 231 273 455 (7*16384) ∧
    pair 273 231 273 455 1105 0 ∧
    pair 231 273 455 1105 4199 0 ∧
    pair 273 455 1105 4199 29393 0 ∧
    pair 455 1105 4199 29393 676039 0 ∧
    7*158015 = 2431*455 :=
  ⟨rfl,rfl,rfl,rfl,rfl,rfl⟩

theorem unique_step {j a b c : Nat} (p : 0 < (2*j)*(2*j+9))
    (s : step j a b) (t : step j a c) : b=c :=
  Nat.eq_of_mul_eq_mul_left p (Eq.trans s (Eq.symm t))

theorem cancel_eq (u v w : Nat) : u+w = v+w → u=v := by
  induction w with
  | zero => exact fun h => h
  | succ w h => exact fun t => h (Nat.succ.inj t)

theorem unique_pair {a b c d e m n : Nat} (p : pair a b c d e m)
    (q : pair a b c d e n) : m=n := by
  have f : m + 6188*b + 476*d = n + 6188*b + 476*d := (Eq.symm p).trans q
  exact cancel_eq _ _ (6188*b) (cancel_eq _ _ (476*d) f)

theorem lattice_values :
    4055040 * 40320 * 65 * 32256 = 20922789888000 * 16384 ∧
    12322252800 * 32256 * 32256 * 65 =
         2431 * 20922789888000 * 16384 :=
  ⟨rfl,rfl⟩

/- A short signed linear combination of evaluations yielding the
   primitive denominator. All four witnesses are also multiples of it. -/
theorem content :
    11805696 = 366 * 32256 ∧ 8709120 = 270 * 32256 ∧
    36126720 = 1120 * 32256 ∧ 483840 = 15 * 32256 ∧
    11805696 + 36126720 = 32256 + 99*483840 :=
  ⟨rfl,rfl,rfl,rfl,rfl⟩

/- In the symmetric-slot bound, the seven-slot partial trace would
   give a Hilbert-Schmidt isometry on rectangular operators of degrees
   three and four. A rank-four solution therefore cannot occur. -/
theorem binary {r : Nat} (partialTrace : 8 ≤ 2*r)
    (normalOrder : r = 4 → (3+1)*(4+1) ≤ 15+1) :
    4858 ≤ 4853 + r := by
  have h : 4 ≤ r := Nat.le_of_mul_le_mul_left (c:=2) partialTrace (by decide)
  cases Nat.eq_or_lt_of_le h with
  | inl eq =>
    have t := normalOrder eq.symm
    exact False.elim ((show ¬ 20 ≤ 16 by decide) t)
  | inr lt => exact Nat.add_le_add_left lt 4853

theorem tangent_rank :
    12870 = 8008 + 4862 ∧ 4862 = 4853 + 9 ∧ 4862 = 8 + 4854 :=
  ⟨rfl,rfl,rfl⟩
end SpinNumerics
#print axioms SpinNumerics.contractions
#print axioms SpinNumerics.moments
#print axioms SpinNumerics.pairings
#print axioms SpinNumerics.unique_step
#print axioms SpinNumerics.unique_pair
#print axioms SpinNumerics.lattice_values
#print axioms SpinNumerics.content
#print axioms SpinNumerics.binary
#print axioms SpinNumerics.tangent_rank
#print axioms SpinNumerics.cancel_eq
