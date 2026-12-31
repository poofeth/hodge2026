namespace SpinBridge

-- Opposite Clifford vectors with normalized anticommutator.
-- Image = kernel for a null generator, with an explicit preimage.
theorem null_generator {A : Type} (zero : A) (plus : A → A → A)
    (right : ∀ x, plus x zero = x) (c d : A → A)
    (nil : ∀ x, c (c x) = zero) (dz : d zero = zero)
    (pair : ∀ x, plus (c (d x)) (d (c x)) = x) (x : A) :
    c x = zero ↔ ∃ y, c y = x := by
  constructor
  · intro h
    refine ⟨d x, ?_⟩
    have t := pair x
    rw [h, dz, right] at t
    exact t
  · intro h
    obtain ⟨y, e⟩ := h
    exact (congrArg c e.symm).trans (nil y)

-- At a node, (1-b) injects the space of balanced fixed vectors
-- of ab into the common moving space. The kernel condition is the
-- orthogonality of balanced flows to the simultaneous fixed space.
theorem balanced_pair {A : Type} (a b : A → A) (sub : A → A → A)
    (comm : ∀ x y, b (sub x y) = sub (b x) (b y))
    (flip : ∀ x y, sub x (b x) = sub y (b y) → sub x y = sub (b x) (b y))
    (x y : A) (fix : ∀ v, v = x ∨ v = y → a (b v) = v)
    (lin : ∀ u v, a (sub u v) = sub (a u) (a v))
    (balanced : ∀ z, z = sub x y → a z = z → b z = z → x = y)
    (eq : sub x (b x) = sub y (b y)) : x = y := by
  have f := flip x y eq
  have t : a (sub x y) = sub x y := by
    calc
      _ = a (sub (b x) (b y)) := congrArg a f
      _ = sub (a (b x)) (a (b y)) := lin _ _
      _ = sub x y := by rw [fix x (.inl rfl), fix y (.inr rfl)]
  exact balanced _ rfl t ((comm x y).trans f.symm)

-- A useful version of the spin scalar-intersection calculation.
-- For a normalized generator c, conjugation exchanges r and q.
def Exchanges {A : Type} (c r q : A → A) : Prop :=
  (∀ x, r (c x) = c (q x)) ∧ (∀ x, q (c x) = c (r x))

theorem generator_exchange {A : Type} (c r q : A → A)
    (square : ∀ x, c (c x) = x)
    (sandwich : ∀ x, c (r (c x)) = q x) : Exchanges c r q := by
  constructor
  · intro x
    exact (square (r (c x))).symm.trans (congrArg c (sandwich x))
  · intro x
    exact (sandwich (c x)).symm.trans (congrArg c (congrArg r (square x)))

-- For the spin module the volume in dimension five commutes with r.
-- If q is twice the scalar part minus r, the conclusion forces r scalar.
theorem odd_volume {A : Type} (r q a b c d e : A → A)
    (ha : Exchanges a r q) (hb : Exchanges b r q)
    (hc : Exchanges c r q) (hd : Exchanges d r q) (he : Exchanges e r q)
    (volume : ∀ x, r (a (b (c (d (e x))))) = a (b (c (d (e (r x))))))
    (inj : ∀ x y, a (b (c (d (e x)))) = a (b (c (d (e y)))) → x = y)
    (x : A) : r x = q x := by
  have t := volume x
  rw [ha.1, hb.2, hc.1, hd.2, he.1] at t
  exact inj _ _ t.symm

theorem left_multiplier_scalar {A : Type} (plus : A → A → A)
    (cancel : ∀ x y, plus x x = plus y y → x = y)
    (r q scalar a b c d e : A → A)
    (anti : ∀ x, plus (r x) (q x) = plus (scalar x) (scalar x))
    (ha : Exchanges a r q) (hb : Exchanges b r q)
    (hc : Exchanges c r q) (hd : Exchanges d r q) (he : Exchanges e r q)
    (volume : ∀ x, r (a (b (c (d (e x))))) = a (b (c (d (e (r x))))))
    (inj : ∀ x y, a (b (c (d (e x)))) = a (b (c (d (e y)))) → x = y)
    (x : A) : r x = scalar x := by
  have h := odd_volume r q a b c d e ha hb hc hd he volume inj x
  exact cancel _ _ ((congrArg (plus (r x)) h).trans (anti x))

-- Upper block of an action after a change of section.
theorem lift_independence {A B C : Type} (add : B → B → B)
    (sum : C → C → C) (cancel : ∀ u v w, sum u w = sum v w → u = v)
    (proj : B → C) (linear : ∀ u v, proj (add u v) = sum (proj u) (proj v))
    (g : B → B) (trivial : ∀ v, proj (g v) = proj v)
    (L T T' : A → B) (transition : ∀ a, add (T' a) (L a) = add (T a) (g (L a)))
    (a : A) : proj (T' a) = proj (T a) := by
  have t := congrArg proj (transition a)
  rw [linear, linear, trivial] at t
  exact cancel _ _ _ t

-- The two restrictions from the signed configuration are injective.
theorem swap_nonzero {Z A B : Type} (za : A) (zb : B) (z : Z)
    (l : Z → A) (r : Z → B)
    (el : ∀ x, l x = za ↔ x = z) (er : ∀ x, r x = zb ↔ x = z)
    (x : Z) : l x ≠ za ↔ r x ≠ zb :=
  ⟨fun h t => h ((el x).mpr ((er x).mp t)), fun h t => h ((er x).mpr ((el x).mp t))⟩

-- The genus terms cancel in the parity estimate after adding eight.
theorem inverse_hodge_floor (d g r : Nat) (odd : d * 5 + 4 ≤ g * 4 + r) :
    d * 11 + 8 ≤ g * 8 + r * 2 + d := by
  have two := Nat.add_le_add odd odd
  have h := Nat.add_le_add_right two d
  rw [Nat.add_add_add_comm (d * 5) 4, Nat.add_add_add_comm (g * 4) r] at h
  have lift : ∀ x : Nat, x * 5 + x * 5 = x * 10 := fun x => (Nat.mul_add x 5 5).symm
  have dup : ∀ x : Nat, x * 4 + x * 4 = x * 8 := fun x => (Nat.mul_add x 4 4).symm
  have rr : r + r = r * 2 := by rw [Nat.mul_succ, Nat.mul_one]
  rw [lift, dup, rr, Nat.add_assoc (d * 10), Nat.add_comm (4 + 4) d,
      ← Nat.add_assoc (d * 10)] at h
  exact h

theorem inverse_pair_dimension (N m d : Nat) (left : 8 ≤ m)
    (right : 5 ≤ d) (inside : m * d ≤ N) : 40 ≤ N :=
  Nat.le_trans (Nat.mul_le_mul left right) inside

theorem impossible_saturated_cherry (N m d : Nat) (budget : N ≤ 24)
    (left : 8 ≤ m) (right : 5 ≤ d) (inside : m * d ≤ N) : False :=
  Nat.not_succ_le_self 24 (Nat.le_trans (show 25 ≤ 40 by decide)
    (Nat.le_trans (inverse_pair_dimension N m d left right inside) budget))


-- The rank-distance count on a wall. Symmetry is absorbed in the triangle bound.
theorem disjoint_shells {A : Type} (d : A → A → Nat)
    (triangle : ∀ a b z, d a b ≤ d a z + d b z) (a b z : A)
    (sep : 8 ≤ d a b) (near : d a z ≤ 3) (middle : d b z ≤ 4) : False :=
  Nat.not_succ_le_self 7
    (Nat.le_trans (Nat.le_trans sep (triangle a b z)) (Nat.add_le_add near middle))

theorem stable_rank_floor (r facets ball mid : Nat)
    (f : 5 ≤ facets) (b : 1 + 8 + 28 + 56 ≤ ball) (m : 70 ≤ mid)
    (cover : r < 257 + 257 → facets * ball + mid ≤ r) : 514 ≤ r := by
  apply Nat.le_of_not_gt
  intro h
  have u := Nat.le_trans (Nat.add_le_add (Nat.mul_le_mul f b) m) (cover h)
  exact Nat.not_succ_le_self 513 (Nat.le_trans (show 514 ≤ 535 by decide)
    (Nat.le_trans u (Nat.le_of_lt_succ h)))

-- The conormal-plane test uses the two coordinate evaluations and their sum.
theorem conormal_test {K V : Type} (mul : K → V → V) (add : V → V → V)
    (lin : ∀ k x y, mul k (add x y) = add (mul k x) (mul k y))
    (x y z t : V) (a b c : K)
    (indep : ∀ i j k, add (mul i x) (mul j y) = add (mul k x) (mul k y) →
      i = k ∧ j = k)
    (left : z = mul a x) (right : t = mul b y)
    (both : add z t = mul c (add x y)) :
    z = mul c x ∧ t = mul c y := by
  rw [left, right, lin] at both
  have p := indep a b c both
  exact ⟨left.trans (congrArg (fun u => mul u x) p.1),
         right.trans (congrArg (fun u => mul u y) p.2)⟩

-- Every larger tangent containing a coisotropic tangent is coisotropic.
def Coisotropic {V : Type} (orth : V → V → Prop) (T : V → Prop) : Prop :=
  ∀ v, (∀ u, T u → orth v u) → T v

theorem coisotropic_extension {V : Type} (orth : V → V → Prop) (S T : V → Prop)
    (inc : ∀ u, S u → T u) (cs : Coisotropic orth S) : Coisotropic orth T :=
  fun v h => inc _ (cs v (fun u e => h u (inc _ e)))

theorem degree_eight_floor (a : Nat) (rank : 16 ≤ a * 2) :
    8 ≤ a := Nat.le_of_mul_le_mul_right rank (show 0 < 2 by decide)

theorem hilbert_degree_floor (m : Nat) (positive : 2 ≤ m) :
    2642411520 ≤ 40320 * m^16 :=
  Nat.mul_le_mul_left 40320 (Nat.pow_le_pow_left positive 16)

-- Integral test for the characteristic polynomial on the finite projective line.
-- Both arguments are homogeneous coordinates before reduction. The two
-- arguments here range over canonical residues.
def septic (a b : Nat) : Nat :=
  637*a^7 + 24952200*a^5*b^2 + 53073609600*a^3*b^4 + 6798907207680*a*b^6

def septicOther (a b : Nat) : Nat :=
  199822*a^6*b + 1577810080*a^4*b^3 + 909094394880*a^2*b^5 + 14531337175040*b^7

def below (f : Nat → Bool) : Nat → Bool
  | 0 => true
  | n+1 => if f n then below f n else false

theorem below_correct (f : Nat → Bool) (n : Nat) (h : below f n = true)
    (x : Nat) (lt : x < n) : f x = true := by
  induction n with
  | zero => exact False.elim (Nat.not_lt_zero x lt)
  | succ n ih =>
    have q : f n = true := by
      cases e : f n with
      | true => rfl
      | false =>
        rw [below, e] at h
        exact False.elim (Bool.false_ne_true h)
    rw [below, q] at h
    cases Nat.lt_or_ge x n with
    | inl s => exact ih h s
    | inr s => exact (congrArg f (Nat.le_antisymm (Nat.le_of_lt_succ lt) s)).trans q

def allowed (a b : Nat) : Bool :=
  if septic a b % 17 = septicOther a b % 17 then
    if a = 0 then if b = 0 then true else false else false
  else true

set_option maxRecDepth 5000 in
set_option maxHeartbeats 5000000 in
theorem all_residues : below (fun a => below (allowed a) 17) 17 = true := by
  decide

theorem no_projective_root (a b : Nat) (ha : a < 17) (hb : b < 17)
    (e : septic a b % 17 = septicOther a b % 17) : a = 0 ∧ b = 0 := by
  have q := below_correct (allowed a) 17
    (below_correct (fun u => below (allowed u) 17) 17 all_residues a ha) b hb
  rw [allowed, ite_eq_left e] at q
  cases Nat.eq_zero_or_pos a with
  | inl xa =>
    rw [ite_eq_left xa] at q
    cases Nat.eq_zero_or_pos b with
    | inl xb => exact ⟨xa, xb⟩
    | inr xb =>
      rw [ite_eq_right (Nat.ne_of_gt xb)] at q
      exact False.elim (Bool.false_ne_true q)
  | inr xa =>
    rw [ite_eq_right (Nat.ne_of_gt xa)] at q
    exact False.elim (Bool.false_ne_true q)

end SpinBridge
