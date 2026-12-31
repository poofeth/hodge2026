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
namespace Transfer
universe u v w
variable {A : Type u} {B : Type v} {C : Type w}

/-- If the six-dimensional upper bound is attained, one missing lowering
condition forces the normal obstruction without any dimension hypothesis on A. -/
theorem forced (s : A → B) (d : B → C) (cup : A → A → C)
    (o : A) (t : B) (z : C) (P : B → Prop) (n : A)
    (hit : ∀ y, P y → ∃ x, s x = y)
    (gap : P t ∧ d t ≠ z) (prod : ∀ x, d (s x) = cup n x)
    (vanish : ∀ x, cup o x = z) (flat : s n = s o) :
    n ≠ o ∧ ¬Function.Injective s := by
  have f := obstruction s d cup o n t z prod vanish flat (hit t gap.1) gap.2
  exact ⟨f.1.1,f.2⟩

theorem totals :
    2*(120+1046+5336+20332+54892+111272+167972)+194264 = 916204 ∧
    2*(120+543+1641+4885+10645+18880+26488)+30853 = 157257 := by decide

theorem nonempty (m : Nat) (h : 916204 ≤ m) :
    916204 + (2340*m-916204) = 2340*m ∧ 0 < 2340*m-916204 := by
  have b := Nat.mul_le_mul_left 2340 h
  have k := Nat.lt_of_lt_of_le (by decide : 916204 < 2340*916204) b
  have q := exactDifference _ _ (Nat.le_of_lt k)
  refine ⟨q, ?_⟩
  cases h : 2340*m-916204 with
  | zero =>
    rw [h] at q
    exact False.elim ((Nat.ne_of_lt k) q)
  | succ z => exact Nat.zero_lt_succ z

/-- Kernel dimension is unchanged by a bijective change of the source
and an injective change of the target, expressed at the level of fibres. -/
theorem transport (s : A → B) (f : A → C) (t : C → B) (g : B → B)
    (sq : ∀ x, t (f x) = g (s x)) (inj : Function.Injective g) (x y : A) :
    t (f x) = t (f y) ↔ s x = s y := by
  rw [sq x, sq y]
  exact ⟨fun h => inj h, fun h => congrArg g h⟩

/-- Orbit coefficients of a rank-one update determine the update
on every finite linear combination. -/
def combine (add : B → B → B) (mul : C → B → B) (z : B)
    (f : Nat → B) : List (Nat × C) → B
  | [] => z
  | (j,a)::t => add (mul a (f j)) (combine add mul z f t)
theorem cyclic (add : B → B → B) (mul : C → B → B) (z : B)
    (f g : Nat → B) (h : ∀ j, f j = g j) (v : List (Nat × C)) :
    combine add mul z f v = combine add mul z g v := by
  induction v with
  | nil => rfl
  | cons x v ih =>
    cases x with
    | mk j a => rw [combine, combine, ih, h]

/-- Equality of the two end lifts fixes the remaining lift. -/
theorem middleUnique (m : A → A → A)
    (left : ∀ x, Function.Injective (m x)) (right : ∀ x, Function.Injective (fun y => m y x))
    (a b c y : A) (h : m (m a b) c = m (m a y) c) : b = y :=
  left a (right c h)

/-- Cancellations in the open-cell calculation. -/
theorem orbitVanish (scale : A → A) (z v : A)
    (only : ∀ x, scale x = x → x = z) (symm : scale v = v) : v = z := only v symm

/-- A clean comparison, factored through projective cohomology,
keeps a split injection split in the forward direction. -/
theorem projective (i : A → B) (p : B → A) (h : ∀ x, p (i x) = x)
    (j : B → C) (r : C → B) (k : ∀ y, r (j y) = y) :
    ∀ x, p (r (j (i x))) = x := by
  intro x
  rw [k, h]

/-- Torus ambiguity at the spin level cancels on a pair. -/
theorem centralPair (op : A → A → B) (neg : A → A) (x y : A)
    (inv : ∀ t, neg (neg t) = t) (slide : ∀ a b, op (neg a) b = op a (neg b)) :
    op (neg x) (neg y) = op x y := by
  rw [slide, inv]

/-- Check of the half-dimensional strata and the two Euler numbers in rank eight. -/
def normal (k : Nat) := (4-k)*(5-k)/2
theorem strata : normal 0 = 10 ∧ normal 1 = 6 ∧ normal 2 = 3 ∧ normal 3 = 1 ∧ normal 4 = 0 := by decide

/-- A pure sum of contributions from rank-k modification strata. -/
theorem spinSquare : 1+9+36+84+126 = 16*16 ∧ 84+126=210 := by decide

/-- Local cost after the first chart. -/
theorem gray (m d extra t : Nat) (h : m ≤ d) :
    d + t*m + (t+1)*extra ≤ (t+1)*(d+extra) := by
  rw [Nat.mul_add, Nat.succ_mul t d, Nat.add_comm (t*d) d]
  exact Nat.add_le_add_right (Nat.add_le_add_left (Nat.mul_le_mul_left t h) d) _

theorem largest :
   16777216*(300+22) = 5402263552 ∧
   300+16777215*24+16777216*22 = 771752212 := by decide

/-- A chain of inverse pair reductions, independently of the choice of order. -/
def cost : List Nat → Nat
  | [] => 0
  | x::xs => x+cost xs
theorem pairRemoval (x y d : Nat) (w : List Nat) (h : x+y=d) :
    cost (x::y::w) = d + cost w := by
  change x + (y + cost w) = d + cost w
  rw [← Nat.add_assoc,h]

theorem nineComparisons : 9*12=2*54 ∧ 9*8-2*27=18 ∧ 8+2*9=2*13 := by decide
theorem conductorCounts :
    32+16+24+12+36+48+24=192 ∧ 384+1824+384+336=2928 := by decide

end Transfer
