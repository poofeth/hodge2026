/- F is Frobenius divided by the Tate eigenvalue. The orbit norm
   descends a base eigenvector. The dimension inequalities concern
   different numerical and homological spaces. -/
namespace TateDescent
universe u
variable {V : Type u}

def iterate (F : V → V) (x : V) (d : Nat) : V :=
  Nat.rec x (fun _ w => F w) d
def trace (add : V → V → V) (z : V) (F : V → V) (x : V) (d : Nat) : V :=
  Nat.rec z (fun i w => add w (iterate F x i)) d
def times (add : V → V → V) (z x : V) (d : Nat) : V :=
  Nat.rec z (fun _ w => add w x) d

theorem powers (F : V → V) (x : V) (h : F x = x) (d : Nat) : iterate F x d = x := by
  induction d with
  | zero => rfl
  | succ d ih => exact (congrArg F ih).trans h

theorem norm_fixed (add : V → V → V) (z : V) (F : V → V) (x : V)
    (h : F x = x) (d : Nat) : trace add z F x d = times add z x d := by
  induction d with
  | zero => rfl
  | succ d ih =>
    change add (trace add z F x d) (iterate F x d) = add (times add z x d) x
    rw [ih,powers F x h]

theorem descend (add : V → V → V) (z : V) (F : V → V) (d : Nat)
    (P G Image : V → Prop)
    (generate : ∀ x, iterate F x d = x → P x)
    (equal : ∀ x, P x ↔ G x)
    (transfer : ∀ x, G x → Image (trace add z F x d))
    (divide : ∀ x, Image (times add z x d) → Image x) :
    ∀ x, F x = x → Image x := by
  intro x h
  apply divide
  rw [← norm_fixed add z F x h]
  exact transfer x ((equal x).mp (generate x (powers F x h d)))

structure Ranks where
  numerical : Nat
  homological : Nat
  fixed : Nat
  multiplicity : Nat
  otherDenom : Nat
  numerator : Nat
  denominator : Nat
  quotient : numerical ≤ homological
  cycles : homological ≤ fixed
  upper : fixed ≤ multiplicity
  factor : denominator = multiplicity + otherDenom
  weight : otherDenom = 0
  noCancel : numerator = 0

-- The missing inequality is in the numerical realization.
theorem full (b : Ranks) (reverse : b.multiplicity ≤ b.numerical) :
    b.numerical = b.homological ∧ b.homological = b.fixed ∧
    b.fixed = b.multiplicity ∧ b.denominator = b.numerator + b.numerical := by
  have h := Nat.le_trans b.cycles b.upper
  have hn := Nat.le_antisymm (Nat.le_trans b.quotient h) reverse
  refine ⟨Nat.le_antisymm b.quotient (Nat.le_trans h reverse),
    Nat.le_antisymm b.cycles (Nat.le_trans b.upper (Nat.le_trans reverse b.quotient)),
    Nat.le_antisymm b.upper (Nat.le_trans reverse (Nat.le_trans b.quotient b.cycles)),?_⟩
  rw [b.factor,b.weight,b.noCancel,Nat.zero_add,Nat.add_zero,hn]

theorem full_of_transfer (add : V → V → V) (z : V) (F : V → V) (d : Nat)
    (P G Image : V → Prop)
    (generate : ∀ x, iterate F x d = x → P x)
    (equal : ∀ x, P x ↔ G x)
    (transfer : ∀ x, G x → Image (trace add z F x d))
    (divide : ∀ x, Image (times add z x d) → Image x)
    (b : Ranks)
    (semisimple : (∀ x, F x = x → Image x) → b.multiplicity ≤ b.numerical) :
    b.numerical = b.homological ∧ b.homological = b.fixed ∧
    b.fixed = b.multiplicity ∧ b.denominator = b.numerator + b.numerical :=
  full b (semisimple (descend add z F d P G Image generate equal transfer divide))

-- A positive trace presentation still has to be established on primitive
-- classes. Passing from numerical to homological classes uses injectivity.
theorem standard {X N : Type u} (z : X) (f : X → N)
    (faithful : ∀ x, f x = f z → x = z)
    (primitive : X → Prop) (signed : X → Nat) (size : N → Nat)
    (detect : ∀ y, size y = 0 → y = f z)
    (formula : ∀ x, primitive x → signed x = size (f x) * size (f x)) :
    ∀ x, primitive x → x ≠ z → 0 < signed x := by
  intro x h hx
  have pos := Nat.pos_of_ne_zero (fun e : size (f x) = 0 => hx (faithful x (detect _ e)))
  rw [formula x h]
  exact Nat.mul_pos pos pos

-- Concrete degree two permutation module on a positive integral cone.
-- Extension fixed vectors strictly outnumber the base fixed vectors.
abbrev Pair := Nat × Nat
def F (v : Pair) := (v.2,v.1)
def add (v w : Pair) := (v.1+w.1,v.2+w.2)
def z : Pair := (0,0)
def diag (v : Pair) := v.1 = v.2
def ext (v : Pair) := iterate F v 2 = v

theorem norm_pair (x : Pair) : diag (trace add z F x 2) := by
  change 0 + x.1 + x.2 = 0 + x.2 + x.1
  rw [Nat.zero_add,Nat.zero_add,Nat.add_comm]

theorem halve (x : Pair) (h : diag (times add z x 2)) : diag x := by
  change 0 + x.1 + x.1 = 0 + x.2 + x.2 at h
  rw [Nat.zero_add,Nat.zero_add,← Nat.two_mul,← Nat.two_mul] at h
  exact Nat.le_antisymm (Nat.le_of_mul_le_mul_left (show 2*x.1 ≤ 2*x.2 by rw [h]; exact Nat.le_refl _) (by decide))
    (Nat.le_of_mul_le_mul_left (show 2*x.2 ≤ 2*x.1 by rw [h]; exact Nat.le_refl _) (by decide))

theorem base_pair : ∀ x, F x = x → diag x :=
  descend add z F 2 ext ext diag (fun _ h => h) (fun _ => Iff.rfl)
    (fun x _ => norm_pair x) halve

theorem nonempty :
    ext (3,5) ∧ F (3,5) ≠ (3,5) ∧ trace add z F (3,5) 2 = (8,8) ∧
    diag (7,7) ∧ (7,7) ≠ z ∧ 0 < (7:Nat)*7 :=
  ⟨rfl,by decide,rfl,rfl,by decide,by decide⟩

def sample : Ranks := ⟨1,1,1,1,0,0,1,by decide,by decide,by decide,rfl,rfl,rfl⟩

theorem one_pole : sample.denominator = sample.numerator + sample.numerical :=
  (full sample (by decide)).2.2.2

theorem positive : ∀ x : Nat, x ≠ 0 → 0 < x*x :=
  fun x hx => standard 0 id (fun _ e => e) (fun n => n ≠ 0) (fun n => n*n) id
    (fun _ e => e) (fun _ _ => rfl) x hx hx
end TateDescent
