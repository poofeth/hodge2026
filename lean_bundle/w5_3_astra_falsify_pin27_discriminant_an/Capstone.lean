/- Algebraic steps used in the two certificates. The geometric input to each
   statement is separate. No comparison of wall times enters these lemmas. -/
namespace Capstone

-- False for the deck sign means the word returns to its original sheet.
def lifted (first second : Bool) : Prop := first = second

theorem cusp_node_lifts : lifted true true := rfl

-- On a cusp the representation is trivial. On a nodal meridian the line
-- carries the sign character. Only invariance under their product is assumed.
theorem no_section {V : Type} (z x : V) (cusp node neg : V → V)
    (torsion : ∀ a, neg a = a → a = z)
    (c : cusp x = x) (n : node x = neg x) (flat : lifted true true → node (cusp x) = x) : x = z :=
  torsion x (n.symm.trans ((congrArg node c.symm).trans (flat cusp_node_lifts)))

theorem determinant_cover_excludes_word : ¬ lifted false true := fun h => Bool.noConfusion h

-- A reflection fixing a tuple kills the value of a determinant covariant.
theorem reflection_zero {P V : Type} (f : P → V) (r : P → P) (neg : V → V)
    (z : V) (torsion : ∀ a, neg a = a → a = z)
    (cov : ∀ u, f (r u) = neg (f u)) (u : P) (hu : r u = u) : f u = z :=
  torsion _ ((cov u).symm.trans (congrArg f hu))

def cost (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => cost f n + f n

theorem mode_bound (f : Nat → Nat) (start : 1 ≤ f 0) (step : ∀ n, f n < f (n+1)) (n : Nat) : n+1 ≤ f n := by
  induction n with
  | zero => exact start
  | succ n ih => exact Nat.le_trans (Nat.succ_le_succ ih) (step n)

theorem cost_mono (f g : Nat → Nat) (h : ∀ i, f i ≤ g i) (n : Nat) :
    cost f n ≤ cost g n := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ n ih => exact Nat.add_le_add ih (h n)

theorem eight_distinct (f : Nat → Nat) (start : 1 ≤ f 0) (step : ∀ n, f n < f (n+1)) : 36 ≤ cost f 8 :=
  cost_mono Nat.succ f (mode_bound f start step) 8

theorem eight_attained : cost Nat.succ 8 = 36 := rfl

-- The regular representation sends a matrix product to a block product.
-- Coefficients act on vectors, so no equality of functions is required.
structure Action (R M : Type) where
  zero : R
  add : R → R → R
  mul : R → R → R
  nil : M
  plus : M → M → M
  act : R → M → M
  zeroAct : ∀ x, act zero x = nil
  sumAct : ∀ a b x, act (add a b) x = plus (act a x) (act b x)
  mulAct : ∀ a b x, act (mul a b) x = act a (act b x)

def sum {T : Type} (z : T) (add : T → T → T) (f : Nat → T) : Nat → T
  | 0 => z
  | n+1 => add (sum z add f n) (f n)

def Mat (R : Type) := Nat → Nat → R

def entry {R M : Type} (s : Action R M) (A B : Mat R) (i j n : Nat) : R :=
  sum s.zero s.add (fun k => s.mul (A i k) (B k j)) n

def block {R M : Type} (s : Action R M) (A B : Mat R) (i j n : Nat) (x : M) : M :=
  sum s.nil s.plus (fun k => s.act (A i k) (s.act (B k j) x)) n

theorem block_product {R M : Type} (s : Action R M) (A B : Mat R)
    (i j n : Nat) (x : M) : s.act (entry s A B i j n) x = block s A B i j n x := by
  induction n with
  | zero => exact s.zeroAct x
  | succ n ih =>
    change s.act (s.add (entry s A B i j n) (s.mul (A i n) (B n j))) x = _
    rw [s.sumAct, ih, s.mulAct]
    rfl

def factor {R M : Type} (s : Action R M) (A B : Mat R) (F : R) (n : Nat) :=
  ∀ i j, i < n → j < n → entry s A B i j n = if i = j then F else s.zero

theorem restrict_one {R M : Type} (s : Action R M) (A B : Mat R) (F : R) (n : Nat)
    (h : factor s A B F n) (i j : Nat) (hi : i < n) (hj : j < n) (x : M) :
    block s A B i j n x = if i = j then s.act F x else s.nil := by
  have a := (block_product s A B i j n x).symm.trans
    (congrArg (fun v => s.act v x) (h i j hi hj))
  by_cases e : i = j
  · exact a.trans ((congrArg (fun v => s.act v x) (ite_eq_left e)).trans (ite_eq_left e).symm)
  · exact a.trans ((congrArg (fun v => s.act v x) (ite_eq_right e)).trans
      ((s.zeroAct x).trans (ite_eq_right e).symm))

theorem both_orders {R M : Type} (s : Action R M) (A B : Mat R) (F : R) (n : Nat)
    (ab : factor s A B F n) (ba : factor s B A F n)
    (i j : Nat) (hi : i < n) (hj : j < n) (x : M) :
    block s A B i j n x = (if i = j then s.act F x else s.nil) ∧
    block s B A i j n x = (if i = j then s.act F x else s.nil) :=
  ⟨restrict_one s A B F n ab i j hi hj x, restrict_one s B A F n ba i j hi hj x⟩

-- A stabilizer fixing a flex fixes the ordered cycle of residual points.
-- After diagonal normalization its entries u,v satisfy u^4 v = u v^2 = 1.
structure Product (T : Type) where
  op : T → T → T
  one : T
  assoc : ∀ x y z, op (op x y) z = op x (op y z)
  comm : ∀ x y, op x y = op y x
  unit : ∀ x, op x one = x

namespace Product
variable {T : Type} (g : Product T)

def pow (x : T) : Nat → T
  | 0 => g.one
  | n+1 => g.op (pow x n) x

theorem pow_add (x : T) (m n : Nat) : g.pow x (m+n) = g.op (g.pow x m) (g.pow x n) := by
  induction n with
  | zero => exact (g.unit _).symm
  | succ n ih => exact (congrArg (fun z => g.op z x) ih).trans (g.assoc _ _ _)

theorem pair_square (x y : T) : g.op (g.op x y) (g.op x y) = g.op (g.op x x) (g.op y y) := by
  rw [g.assoc, ← g.assoc y, g.comm y x, g.assoc x y y, ← g.assoc]

theorem seventh_root (u v : T) (eq1 : g.op (g.pow u 4) v = g.one)
    (eq2 : g.op u (g.op v v) = g.one) : g.pow u 7 = g.one := by
  have sq := g.pair_square (g.pow u 4) v
  rw [eq1, g.unit, ← g.pow_add] at sq
  have e : g.pow u (4+4) = g.op (g.pow u 7) u := rfl
  rw [e, g.assoc, eq2, g.unit] at sq
  exact sq.symm

end Product

-- A line sits in every tangent hyperplane along it. If their common kernel
-- is exactly this line, any strictly larger candidate has a failing tangent.
theorem no_plane_extension {V : Type} (line plane common : V → Prop)
    (bound : ∀ x, common x → line x)
    (extra : ∃ x, plane x ∧ ¬line x) : ¬ (∀ x, plane x → common x) := by
  intro tangent
  obtain ⟨x,h,out⟩ := extra
  exact out (bound x (tangent x h))

-- A linear separator in the socle pairing rejects every possible choice
-- of base-field weights, even allowing a nonzero rescaling of the target.
structure Test (K V : Type) where
  zero : K
  origin : V
  add : V → V → V
  mul : K → K → K
  scale : K → V → V
  detect : V → K
  zero_detect : detect origin = zero
  kills_sum : ∀ v w, detect v = zero → detect w = zero → detect (add v w) = zero
  pairing : ∀ a v, detect (scale a v) = mul a (detect v)
  absorbs : ∀ a, mul a zero = zero
  regular : ∀ a b, a ≠ zero → b ≠ zero → mul a b ≠ zero

namespace Test
variable {K V : Type} (t : Test K V)

def packet (traces : Nat → V) (weights : Nat → K) (n : Nat) : V :=
  sum t.origin t.add (fun i => t.scale (weights i) (traces i)) n

theorem packet_vanishes (traces : Nat → V) (w : Nat → K) (n : Nat) (h : ∀ i, i < n → t.detect (traces i) = t.zero) :
    t.detect (t.packet traces w n) = t.zero := by
  induction n with
  | zero => exact t.zero_detect
  | succ n ih =>
    apply t.kills_sum
    · exact ih (fun i lt => h i (Nat.lt_succ_of_lt lt))
    · rw [t.pairing, h n (Nat.lt_succ_self n), t.absorbs]

theorem trace_obstruction (traces : Nat → V) (w : Nat → K) (n : Nat)
    (h : ∀ i, i < n → t.detect (traces i) = t.zero)
    (P : V) (c : K) (hc : c ≠ t.zero) (hp : t.detect P ≠ t.zero) :
    t.packet traces w n ≠ t.scale c P := by
  intro eq
  apply t.regular c (t.detect P) hc hp
  exact (t.pairing c P).symm.trans
    ((congrArg t.detect eq.symm).trans (t.packet_vanishes traces w n h))

end Test

-- Pulling back a nilpotent divisor class. Neither the existence of the
-- isotropic class nor the positivity of its image is assumed to be formal.
def cupPower {V : Type} (one : V) (cup : V → V → V) (v : V) : Nat → V
  | 0 => one
  | n+1 => cup (cupPower one cup v n) v

theorem pull_power {V W : Type} (f : V → W) (a : V) (b : W) (cup : V → V → V) (prod : W → W → W)
    (h : f a = b) (map : ∀ x y, f (cup x y) = prod (f x) (f y)) (x : V)
    (d : Nat) : f (cupPower a cup x d) = cupPower b prod (f x) d := by
  induction d with
  | zero => exact h
  | succ d ih =>
    exact (map (cupPower a cup x d) x).trans (congrArg (fun u => prod u (f x)) ih)

theorem moduli_bound {V W : Type} (f : V → W) (a z : V) (b o : W) (cup : V → V → V) (prod : W → W → W)
    (h : f a = b) (hz : f z = o) (map : ∀ x y, f (cup x y) = prod (f x) (f y))
    (x : V) (m : Nat) (iso : cupPower a cup x (m+1) = z)
    (ample : ∀ i, i ≤ 16 → cupPower b prod (f x) i ≠ o) : 16 ≤ m := by
  apply Nat.le_of_not_lt
  intro lt
  apply ample (m+1) lt
  exact (pull_power f a b cup prod h map x (m+1)).symm.trans ((congrArg f iso).trans hz)

-- Both local winds are odd for the fiber discriminant. Subtracting the
-- triple resultant valuation separates them on the determinant cover.
def parity : Nat → Bool
  | 0 => false
  | n+1 => !(parity n)

theorem parity_pair (n : Nat) : parity (n+2) = parity n := by
  change (!(!(parity n))) = parity n
  cases parity n <;> rfl

theorem cusp_node_orders : lifted (parity 3) (parity 1) := rfl

theorem corrected_orders : ¬ lifted (parity (3-3*1)) (parity (1-3*0)) := determinant_cover_excludes_word

-- A weight vector is specified on its first N entries. The support list
-- may repeat labels. Every label used by the vector occurs in the list.
def short {K : Type} (z : K) (N k : Nat) (w : Nat → K) : Prop := ∃ a : Nat → Nat, ∀ i, i < N → w i ≠ z → ∃ j, j < k ∧ a j = i

def inside {K : Type} (z : K) (N : Nat) (color : Nat → Nat) (U : Nat → Prop) (w : Nat → K) : Prop :=
  ∀ i, i < N → w i ≠ z → U (color i)

-- Enumeration need only cover lists of colors, independent of the field.
theorem covered {K : Type} (z : K) (N k : Nat) (w : Nat → K)
    (color : Nat → Nat) (family : (Nat → Prop) → Prop)
    (complete : ∀ c : Nat → Nat, ∃ U, family U ∧ ∀ j, j < k → U (c j))
    (small : short z N k w) : ∃ U, family U ∧ inside z N color U w := by
  obtain ⟨a,ha⟩ := small
  obtain ⟨U,hU,h⟩ := complete (fun j => color (a j))
  refine ⟨U,hU,?_⟩
  intro i hi nz
  obtain ⟨j,hj,eq⟩ := ha i hi nz
  exact eq ▸ h j hj

theorem no_short_solution {K V : Type} (z : K) (N k : Nat)
    (color : Nat → Nat) (family : (Nat → Prop) → Prop)
    (complete : ∀ c : Nat → Nat, ∃ U, family U ∧ ∀ j, j < k → U (c j))
    (eval : (Nat → K) → V) (x : V)
    (miss : ∀ U, family U → ∀ a, inside z N color U a → eval a ≠ x)
    (a : Nat → K) (small : short z N k a) : eval a ≠ x := by
  obtain ⟨U,f,h⟩ := covered z N k a color family complete small
  exact miss U f a h

theorem unique_short_solution {K V : Type} (z : K) (N k : Nat)
    (color : Nat → Nat) (family : (Nat → Prop) → Prop)
    (complete : ∀ c : Nat → Nat, ∃ U, family U ∧ ∀ j, j < k → U (c j))
    (eval : (Nat → K) → V) (x : V) (b : Nat → K)
    (tested : ∀ U, family U →
      (∀ a, inside z N color U a → eval a ≠ x) ∨
      (inside z N color U b ∧ ∀ a c, inside z N color U a → inside z N color U c →
        eval a = eval c → ∀ i, i < N → a i = c i))
    (hb : eval b = x) (a : Nat → K) (small : short z N k a) (ha : eval a = x) :
    ∀ i, i < N → a i = b i := by
  obtain ⟨U,f,h⟩ := covered z N k a color family complete small
  cases tested U f with
  | inl bad => exact False.elim (bad a h ha)
  | inr yes => exact yes.2 a b h yes.1 (ha.trans hb.symm)

-- Exact deficit in the degree-eight coordinate ring. The matrix coefficient
-- lemma in the text justifies the five multiplicative factors.
theorem grassmann_deficit : 4598 + 3 * 12823 + 3 * 12771 + 4 * 17265 + 5 * 21815 + 30 = 259545 := rfl

-- On the open set of a nonzero interpolation quadratic, vanishing of
-- the cubic products cuts out the corresponding projective point.
theorem interpolation_chart {X I K L : Type} (z : K) (times : K → K → K)
    (left : ∀ a, times z a = z) (right : ∀ a, times a z = z)
    (cancel : ∀ a b, a ≠ z → times a b = z → b = z)
    (pts : I → X) (eval : L → X → K) (delta : I → X → K)
    (away : ∀ i j, i ≠ j → delta i (pts j) = z)
    (dist : ∀ x y, (∀ l, eval l y = z → eval l x = z) → x = y)
    (x : X) (i : I) (nz : delta i x ≠ z)
    (vanish : ∀ l, (∀ j, times (delta i (pts j)) (eval l (pts j)) = z) →
      times (delta i x) (eval l x) = z)
    (dec : ∀ i j : I, Decidable (i = j)) : x = pts i := by
  apply dist
  intro l h
  apply cancel (delta i x) _ nz
  apply vanish
  intro j
  cases dec i j with
  | isTrue yes =>
    exact (congrArg (times (delta i (pts j))) ((congrArg (fun k => eval l (pts k)) yes.symm).trans h)).trans (right _)
  | isFalse no =>
    exact (congrArg (fun a => times a (eval l (pts j))) (away i j no)).trans (left _)

-- Products of commuting lifts force opposite Clifford commutators
-- in the multiplicity factor. The variables p and q are the spin lifts.
theorem compensate {V : Type} (m : V → V → V) (neg : V → V)
    (assoc : ∀ a b c, m (m a b) c = m a (m b c))
    (slide : ∀ a b, m (neg a) b = m a (neg b))
    (cancel : ∀ a b c, m a b = m a c → b = c)
    (p q x y : V) (anti : m q p = neg (m p q))
    (a : m x q = m q x) (b : m y p = m p y)
    (lift : m (m p x) (m q y) = m (m q y) (m p x)) : m x y = neg (m y x) := by
  rw [assoc, ← assoc x, a, assoc q x, ← assoc p q,
      assoc q y, ← assoc y, b, assoc p y, ← assoc q p, anti, slide] at lift
  exact cancel _ _ _ lift

-- The 64 distinct simultaneous characters require four quaternionic copies.
theorem spin_copies (n : Nat) (room : 64 ≤ (2*n)*(2*n)) : 4 ≤ n := by
  cases Nat.lt_or_ge n 4 with
  | inl h =>
    have d : 2*n ≤ 6 := Nat.mul_le_mul_left 2 (Nat.le_of_lt_succ h)
    exact False.elim (Nat.not_le_of_gt (show 36 < 64 from by decide) (Nat.le_trans room (Nat.mul_le_mul d d)))
  | inr h => exact h

-- In degree two, the traceless rank-two identity is 2 AB = tr(AB) I.
-- Multiply it on the left by A and on the right by B. Nilpotence of A
-- kills the left product. The remaining scalar trace is the cup square.
theorem trace_square {M R : Type} (m : M → M → M) (cup : R → R → R)
    (tr : M → R) (scale : R → M → M) (twice : M → M) (z a b : M)
    (assoc : ∀ x y w, m (m x y) w = m x (m y w))
    (nil : m a a = z) (zero : ∀ x, m z x = z) (dz : twice z = z)
    (lin : ∀ x y, m x (twice y) = twice (m x y))
    (slide : ∀ x y t, m x (scale t y) = scale t (m x y))
    (scalar : ∀ t x, tr (scale t x) = cup t (tr x))
    (two : ∀ x, twice (m (m a b) x) = scale (tr (m a b)) x) :
    cup (tr (m a b)) (tr (m a b)) = tr z := by
  have h := congrArg (m a) (two b)
  rw [lin, ← assoc a, ← assoc a, nil, zero, zero, dz, slide] at h
  exact (scalar _ _).symm.trans (congrArg tr h.symm)

theorem family_rank (q : Nat → Prop) (r : Nat)
    (vanish : ¬ q r) (forms : ∀ i, i ≤ 8 → q i) : 9 ≤ r :=
  Nat.le_of_not_lt (fun h => vanish (forms r (Nat.le_of_lt_succ h)))

end Capstone
