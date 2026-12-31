/- Reduction lemmas. The geometric input maps and their identities remain hypotheses.
   Nat dimensions and all sample constants here are ordinary natural numbers. -/
namespace Transfer
universe u v w
variable {E : Type u} {T : Type v} {F : Type w}

/-- The trace of all tangential obstructions vanishes. A class reached by the
trace which moves normally detects a genuine element of its kernel. -/
theorem obstruction (s : E → T) (l : T → F) (cup : E → E → F)
    (z n : E) (t : T) (o : F)
    (contraction : ∀ x, l (s x) = cup n x) (unit : ∀ x, cup z x = o)
    (horizontal : s n = s z) (hit : ∃ x, s x = t) (moves : l t ≠ o) :
    (n ≠ z ∧ s n = s z) ∧ ¬Function.Injective s := by
  obtain ⟨x,h⟩ := hit
  have neq : n ≠ z := by
    intro e
    apply moves
    rw [← h, contraction, e, unit]
  exact ⟨⟨neq,horizontal⟩, fun inj => neq (inj horizontal)⟩

/-- Contraction onto the joint kernel computes the entire image. -/
theorem fullImage (s : E → T) (param : F → E) (P : T → Prop)
    (spread : ∀ x, P (s x)) (onto : ∀ t, P t → ∃ y, s (param y) = t) (t : T) :
    (∃ x, s x = t) ↔ P t := by
  constructor
  · rintro ⟨x,h⟩
    exact h ▸ spread x
  · intro h
    obtain ⟨y,f⟩ := onto t h
    exact ⟨param y, f⟩

/-- Every second obstruction trace seen after lowering lifts along the product. -/
theorem lowerImage (s : E → T) (l : T → F) (c : E → E) (s4 : E → F)
    (rule : ∀ x, l (s x) = s4 (c x)) (f : F)
    (h : ∃ x, l (s x) = f) : ∃ y, s4 y = f := by
  obtain ⟨x,e⟩ := h
  exact ⟨c x, (rule x).symm.trans e⟩

theorem exactDifference (e m : Nat) (h : e ≤ m) : e + (m-e) = m := by
  induction e generalizing m with
  | zero => exact Nat.zero_add m
  | succ e ih =>
    cases m with
    | zero => exact False.elim (Nat.not_succ_le_zero e h)
    | succ m =>
      rw [Nat.succ_sub_succ_eq_sub, Nat.succ_add, ih m (Nat.le_of_succ_le_succ h)]

theorem packet (e m : Nat) (h : e ≤ m) :
    e + 2339*e + 2340*(m-e) = 2340*m := by
  have a : e + 2339*e = 2340*e := by
    rw [Nat.add_comm]
    exact (Nat.succ_mul 2339 e).symm
  rw [a, ← Nat.mul_add, exactDifference e m h]

def cap (h : Nat) := h * (2*h - 1)
theorem minimum (h : Nat) (enough : 15863 ≤ cap h) : 90 ≤ h := by
  cases Nat.lt_or_ge h 90 with
  | inl lo =>
    have small : h ≤ 89 := Nat.le_of_lt_succ lo
    have low : cap h ≤ cap 89 :=
      Nat.mul_le_mul small (Nat.sub_le_sub_right (Nat.mul_le_mul_left 2 small) 1)
    exact False.elim ((by decide : ¬15863 ≤ cap 89) (Nat.le_trans enough low))
  | inr hi => exact hi

theorem atNinety : 15863 ≤ cap 90 ∧ 29664 ≤ 4*90*90 ∧ 23368 ≤ 180*181 := by decide
theorem traceSlices :
    13776 + 6*23368 + 15*29664 + 10*(15863+15863) =
    (891 + 7*1728 + 21*2400 + 35*2682) + 758947 := rfl

def inactive (n a b c : Nat) := c + n*b + n*(n-1)/2*a
theorem switch :
    inactive 13 4 18 18 + inactive 10 8 108 335 + 1 =
    inactive 16 1 0 0 + inactive 12 5 40 70 + inactive 11 6 75 185 := rfl

/-- A uniform left inverse on a coefficient object splits after extension
of the endomorphism action whenever a product formula is supplied. -/
theorem split (i : E → T) (p : T → E) (left : ∀ x, p (i x) = x) :
    Function.Injective i ∧ (∀ y, i (p (i (p y))) = i (p y)) := by
  constructor
  · intro a b h
    exact ((left a).symm.trans (congrArg p h)).trans (left b)
  · intro y
    exact congrArg i (left (p y))

/-- Quotient of a pair of nonzero rank-one comparison maps. -/
theorem simpleLine (mul : E → T → T) (one : E) (z : T)
    (comp : E → E → E) (act : ∀ a b x, mul a (mul b x) = mul (comp a b) x)
    (unit : ∀ x, mul one x = x) (a b : E) (inv : comp b a = one)
    (x : T) (nz : x ≠ z) (zero : mul b z = z) : mul a x ≠ z := by
  intro h
  apply nz
  calc
    x = mul one x := (unit x).symm
    _ = mul (comp b a) x := congrArg (fun t => mul t x) inv.symm
    _ = mul b (mul a x) := (act b a x).symm
    _ = z := (congrArg (mul b) h).trans zero

/-- Algebraic projector transported from the one comparison on a simple factor. -/
theorem curve (j : E → T) (p : T → E) (left : ∀ x, p (j x) = x)
    (t : E → E) (sq : ∀ x, t (t x) = t x) (y : T) :
    j (t (p (j (t (p y))))) = j (t (p y)) := by
  rw [left, sq]

theorem ninthStep : 1*2*3*4*5*6*7*8*9 = 362880 ∧ 2*54=108 ∧ 54-3*9=27 := by decide
theorem rigidity : 36 - 4 + (36 - 28) + (36 - 4) = 2*36 := rfl
theorem dualDefect : (16+20)-1 < 15+21 ∧ 15+21 = 36 := by decide
theorem lgHalf (r : Nat) (h : r ≤ 4) : r*(9-r) + (4-r)*(5-r) = 20 := by
  match r with
  | 0 | 1 | 2 | 3 | 4 => rfl
  | k+5 => exact False.elim (Nat.not_succ_le_self 4 (Nat.le_trans (Nat.le_add_left 5 k) h))
theorem euler : 2*2*2=8 ∧ 2*2*2*2=16 ∧ 4*3*2*1*70=1680 := by decide
theorem spinSize : (1+9+36+84+126)*4 = 32*32 := rfl

end Transfer
