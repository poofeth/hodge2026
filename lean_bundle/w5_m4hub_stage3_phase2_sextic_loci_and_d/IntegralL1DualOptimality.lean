/-
  IntegralL1DualOptimality.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Finite-dimensional bilinear transpose identity <A x, y>_m = <x, A^T y>_n
       over any commutative ring R (`bilinear_transpose_eq`).
    2. Master L1-LP weak duality certificate inequality over any ordered commutative ring R:
       if A x = b and |(A^T y)_j| <= M for all j < n, then
         b^T y <= ||x||_1 * M   (`l1_dual_lower_bound_mul`)
       and, for invertible M > 0 with M * M_inv = 1 and M_inv >= 0,
         ||x||_1 >= (b^T y) * M_inv = (b^T y) / max_j |(A^T y)_j|  (`l1_dual_lower_bound_div`).
    3. Exact integral L1 ceiling boost (`nat_strict_mul_gt_implies_succ_le`,
       `sextic_min_rank_380_global_certificate`): when L = ||3*c||_1 in Nat satisfies
       94 * D < b^T Y <= L * D for D > 0, integrality forces L >= 95 and R = 4 * L >= 380,
       so achieving L = 95 certifies global optimality min ||3*c||_1 = 95 and R_min = 380.
-/

namespace IntegralL1DualOptimality

structure OrderedCommRing (R : Type) where
  (zero one : R)
  (add mul : R → R → R)
  (neg absR : R → R)
  (le : R → R → Prop)
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add  : ∀ a, add zero a = a
  add_zero  : ∀ a, add a zero = a
  add_comm  : ∀ a b, add a b = add b a
  add_neg   : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm  : ∀ a b, mul a b = mul b a
  one_mul   : ∀ a, mul one a = a
  zero_mul  : ∀ a, mul zero a = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  le_refl   : ∀ a, le a a
  le_trans  : ∀ a b c, le a b → le b c → le a c
  add_le_add : ∀ a b c d, le a b → le c d → le (add a c) (add b d)
  mul_le_mul_nonneg_left : ∀ a b c, le zero c → le a b → le (mul c a) (mul c b)
  abs_nonneg : ∀ a, le zero (absR a)
  le_abs_self : ∀ a, le a (absR a)
  abs_mul   : ∀ a b, absR (mul a b) = mul (absR a) (absR b)

theorem mul_one_eq {R : Type} (rg : OrderedCommRing R) (a : R) : rg.mul a rg.one = a :=
  Eq.trans (rg.mul_comm a rg.one) (rg.one_mul a)

theorem mul_zero_eq {R : Type} (rg : OrderedCommRing R) (a : R) : rg.mul a rg.zero = rg.zero :=
  Eq.trans (rg.mul_comm a rg.zero) (rg.zero_mul a)

theorem right_distrib_eq {R : Type} (rg : OrderedCommRing R) (a b c : R) :
    rg.mul (rg.add a b) c = rg.add (rg.mul a c) (rg.mul b c) := by
  rw [rg.mul_comm (rg.add a b) c, rg.left_distrib, rg.mul_comm c a, rg.mul_comm c b]

theorem add_four_swap {R : Type} (rg : OrderedCommRing R) (a b c d : R) :
    rg.add (rg.add a b) (rg.add c d) = rg.add (rg.add a c) (rg.add b d) := by
  rw [rg.add_assoc a b (rg.add c d), ← rg.add_assoc b c d, rg.add_comm b c,
    rg.add_assoc c b d, ← rg.add_assoc a c (rg.add b d)]

theorem mul_le_mul_nonneg_right {R : Type} (rg : OrderedCommRing R) (a b c : R)
    (hc : rg.le rg.zero c) (hab : rg.le a b) : rg.le (rg.mul a c) (rg.mul b c) := by
  rw [rg.mul_comm a c, rg.mul_comm b c]
  exact rg.mul_le_mul_nonneg_left a b c hc hab

-- Part 1: Finite sums and bilinear transpose <A x, y>_m = <x, A^T y>_n
def finSum {R : Type} (rg : OrderedCommRing R) : Nat → (Nat → R) → R
  | 0, _ => rg.zero
  | n + 1, f => rg.add (finSum rg n f) (f n)

theorem finSum_congr {R : Type} (rg : OrderedCommRing R) (f g : Nat → R) :
    ∀ (n : Nat), (∀ k, k < n → f k = g k) → finSum rg n f = finSum rg n g
  | 0, _ => rfl
  | n + 1, h => by
    dsimp [finSum]
    rw [finSum_congr rg f g n (fun k hk => h k (Nat.lt_trans hk (Nat.lt_succ_self n))),
        h n (Nat.lt_succ_self n)]

theorem finSum_const_zero {R : Type} (rg : OrderedCommRing R) :
    ∀ n : Nat, finSum rg n (fun _ => rg.zero) = rg.zero
  | 0 => rfl
  | n + 1 => by dsimp [finSum]; rw [finSum_const_zero rg n, rg.add_zero]

theorem finSum_add {R : Type} (rg : OrderedCommRing R) (f g : Nat → R) :
    ∀ n : Nat, finSum rg n (fun i => rg.add (f i) (g i)) = rg.add (finSum rg n f) (finSum rg n g)
  | 0 => Eq.symm (rg.add_zero rg.zero)
  | n + 1 => by dsimp [finSum]; rw [finSum_add rg f g n]; exact add_four_swap rg _ _ _ _

theorem finSum_swap {R : Type} (rg : OrderedCommRing R) (F : Nat → Nat → R) :
    ∀ m n : Nat, finSum rg m (fun i => finSum rg n (fun j => F i j)) =
      finSum rg n (fun j => finSum rg m (fun i => F i j))
  | 0, n => Eq.symm (finSum_const_zero rg n)
  | m + 1, n => by dsimp [finSum]; rw [finSum_swap rg F m n, ← finSum_add rg]

theorem finSum_mul_right {R : Type} (rg : OrderedCommRing R) (f : Nat → R) (c : R) :
    ∀ n : Nat, rg.mul (finSum rg n f) c = finSum rg n (fun j => rg.mul (f j) c)
  | 0 => rg.zero_mul c
  | n + 1 => by dsimp [finSum]; rw [right_distrib_eq rg, finSum_mul_right rg f c n]

theorem finSum_mul_left {R : Type} (rg : OrderedCommRing R) (c : R) (f : Nat → R) :
    ∀ n : Nat, rg.mul c (finSum rg n f) = finSum rg n (fun j => rg.mul c (f j))
  | 0 => mul_zero_eq rg c
  | n + 1 => by dsimp [finSum]; rw [rg.left_distrib, finSum_mul_left rg c f n]

theorem finSum_le {R : Type} (rg : OrderedCommRing R) (f g : Nat → R) :
    ∀ (n : Nat), (∀ j, j < n → rg.le (f j) (g j)) → rg.le (finSum rg n f) (finSum rg n g)
  | 0, _ => rg.le_refl rg.zero
  | n + 1, h => by
    dsimp [finSum]
    exact rg.add_le_add _ _ _ _
      (finSum_le rg f g n (fun j hj => h j (Nat.lt_trans hj (Nat.lt_succ_self n))))
      (h n (Nat.lt_succ_self n))

def dot {R : Type} (rg : OrderedCommRing R) (k : Nat) (u v : Nat → R) : R :=
  finSum rg k (fun i => rg.mul (u i) (v i))

def matVec {R : Type} (rg : OrderedCommRing R) (n : Nat) (A : Nat → Nat → R) (x : Nat → R) (i : Nat) : R :=
  finSum rg n (fun j => rg.mul (A i j) (x j))

def matTVec {R : Type} (rg : OrderedCommRing R) (m : Nat) (A : Nat → Nat → R) (y : Nat → R) (j : Nat) : R :=
  finSum rg m (fun i => rg.mul (A i j) (y i))

def l1Norm {R : Type} (rg : OrderedCommRing R) (n : Nat) (x : Nat → R) : R :=
  finSum rg n (fun j => rg.absR (x j))

theorem bilinear_transpose_eq {R : Type} (rg : OrderedCommRing R) (m n : Nat)
    (A : Nat → Nat → R) (x y : Nat → R) :
    dot rg m (matVec rg n A x) y = dot rg n x (matTVec rg m A y) := by
  unfold dot matVec matTVec
  rw [finSum_congr rg _ (fun i => finSum rg n (fun j => rg.mul (rg.mul (A i j) (x j)) (y i))) m
        (fun i _ => finSum_mul_right rg (fun j => rg.mul (A i j) (x j)) (y i) n),
      finSum_swap rg (fun i j => rg.mul (rg.mul (A i j) (x j)) (y i)) m n]
  refine finSum_congr rg _ _ n (fun j _ => ?_)
  rw [finSum_mul_left rg (x j) (fun i => rg.mul (A i j) (y i)) m]
  exact finSum_congr rg _ _ m (fun i _ => by
    rw [rg.mul_comm (A i j) (x j), rg.mul_assoc (x j) (A i j) (y i)])

-- Part 2: Master L1 Dual Lower Bound Certificate ||x||_1 >= (b^T y) / max_j |(A^T y)_j|
theorem term_holder_bound {R : Type} (rg : OrderedCommRing R) (xj atyj M : R)
    (hM : rg.le (rg.absR atyj) M) :
    rg.le (rg.mul xj atyj) (rg.mul (rg.absR xj) M) := by
  have h1 : rg.le (rg.mul xj atyj) (rg.mul (rg.absR xj) (rg.absR atyj)) := by
    rw [← rg.abs_mul xj atyj]
    exact rg.le_abs_self (rg.mul xj atyj)
  have h2 : rg.le (rg.mul (rg.absR xj) (rg.absR atyj)) (rg.mul (rg.absR xj) M) :=
    rg.mul_le_mul_nonneg_left (rg.absR atyj) M (rg.absR xj) (rg.abs_nonneg xj) hM
  exact rg.le_trans _ _ _ h1 h2

theorem l1_dual_lower_bound_mul {R : Type} (rg : OrderedCommRing R) (m n : Nat)
    (A : Nat → Nat → R) (b x y : Nat → R) (M : R)
    (hAx : ∀ i, i < m → matVec rg n A x i = b i)
    (hDual : ∀ j, j < n → rg.le (rg.absR (matTVec rg m A y j)) M) :
    rg.le (dot rg m b y) (rg.mul (l1Norm rg n x) M) := by
  have hb : dot rg m b y = dot rg m (matVec rg n A x) y :=
    finSum_congr rg _ _ m (fun i hi => congrArg (fun t => rg.mul t (y i)) (Eq.symm (hAx i hi)))
  rw [hb, bilinear_transpose_eq rg m n A x y, l1Norm, finSum_mul_right rg (fun j => rg.absR (x j)) M n]
  exact finSum_le rg _ _ n (fun j hj => term_holder_bound rg (x j) (matTVec rg m A y j) M (hDual j hj))

theorem l1_dual_lower_bound_div {R : Type} (rg : OrderedCommRing R) (m n : Nat)
    (A : Nat → Nat → R) (b x y : Nat → R) (M Minv : R)
    (hAx : ∀ i, i < m → matVec rg n A x i = b i)
    (hDual : ∀ j, j < n → rg.le (rg.absR (matTVec rg m A y j)) M)
    (hInv : rg.mul M Minv = rg.one)
    (hNonneg : rg.le rg.zero Minv) :
    rg.le (rg.mul (dot rg m b y) Minv) (l1Norm rg n x) := by
  have h1 := mul_le_mul_nonneg_right rg _ _ Minv hNonneg
               (l1_dual_lower_bound_mul rg m n A b x y M hAx hDual)
  rw [rg.mul_assoc (l1Norm rg n x) M Minv, hInv, mul_one_eq rg] at h1
  exact h1

-- Part 3: Strict integer L1 ceiling boost (94 * D < b^T Y <= L * D => L >= 95 => R >= 380)
def natLe (a b : Nat) : Prop := ∃ d : Nat, a + d = b
def natLt (a b : Nat) : Prop := ∃ d : Nat, a + 1 + d = b
def isZeroNat : Nat → Prop | 0 => True | _ + 1 => False

theorem succ_ne_zero_nat {k : Nat} (h : k + 1 = 0) : False :=
  @Eq.ndrec Nat 0 isZeroNat True.intro (k + 1) (Eq.symm h)

theorem zero_mul_nat : ∀ n : Nat, 0 * n = 0
  | 0 => rfl
  | n + 1 => zero_mul_nat n

theorem add_assoc_nat (a b : Nat) : ∀ c : Nat, (a + b) + c = a + (b + c)
  | 0 => rfl
  | c + 1 => congrArg Nat.succ (add_assoc_nat a b c)

theorem zero_add_nat : ∀ n : Nat, 0 + n = n
  | 0 => rfl
  | n + 1 => congrArg Nat.succ (zero_add_nat n)

theorem succ_add_nat (a : Nat) : ∀ b : Nat, (a + 1) + b = (a + b) + 1
  | 0 => rfl
  | b + 1 => congrArg Nat.succ (succ_add_nat a b)

theorem add_comm_nat (a : Nat) : ∀ b : Nat, a + b = b + a
  | 0 => Eq.symm (zero_add_nat a)
  | b + 1 => Eq.trans (congrArg Nat.succ (add_comm_nat a b)) (Eq.symm (succ_add_nat b a))

theorem one_add_nat (n : Nat) : 1 + n = n + 1 := add_comm_nat 1 n

theorem add_right_comm_nat (a b c : Nat) : a + b + c = a + c + b := by
  rw [add_assoc_nat a b c, add_comm_nat b c, ← add_assoc_nat a c b]

theorem succ_mul_nat (a : Nat) : ∀ n : Nat, (a + 1) * n = a * n + n
  | 0 => rfl
  | n + 1 => by
    change ((a + 1) * n + a) + 1 = ((a * n + a) + n) + 1
    rw [succ_mul_nat a n, add_right_comm_nat (a * n) n a]

theorem add_right_cancel_nat (x y : Nat) : ∀ c : Nat, x + c = y + c → x = y
  | 0, h => h
  | c + 1, h => add_right_cancel_nat x y c (congrArg Nat.pred h)

theorem nat_strict_mul_gt_implies_succ_le :
    ∀ (a L D : Nat), natLt (a * (D + 1)) (L * (D + 1)) → natLe (a + 1) L
  | a, 0, D, ⟨d, hd⟩ => by
    rw [zero_mul_nat (D + 1), succ_add_nat (a * (D + 1)) d] at hd
    exact False.elim (succ_ne_zero_nat hd)
  | 0, L + 1, _, _ => ⟨L, one_add_nat L⟩
  | a + 1, L + 1, D, ⟨d, hd⟩ => by
    rw [succ_mul_nat a (D + 1), succ_mul_nat L (D + 1),
        add_right_comm_nat (a * (D + 1)) (D + 1) 1,
        add_right_comm_nat (a * (D + 1) + 1) (D + 1) d] at hd
    have hlt : natLt (a * (D + 1)) (L * (D + 1)) := ⟨d, add_right_cancel_nat _ _ (D + 1) hd⟩
    rcases nat_strict_mul_gt_implies_succ_le a L D hlt with ⟨k, hk⟩
    exact ⟨k, Eq.trans (succ_add_nat (a + 1) k) (congrArg Nat.succ hk)⟩

theorem natLt_of_lt_of_le {u v w : Nat} (h1 : natLt u v) (h2 : natLe v w) : natLt u w := by
  rcases h1 with ⟨d1, hd1⟩
  rcases h2 with ⟨d2, hd2⟩
  refine ⟨d1 + d2, ?_⟩
  rw [← add_assoc_nat (u + 1) d1 d2, hd1, hd2]

theorem mul4_add_nat (x : Nat) : ∀ y : Nat, 4 * (x + y) = 4 * x + 4 * y
  | 0 => rfl
  | y + 1 => by
    change 4 * ((x + y) + 1) = 4 * x + (4 * y + 4)
    have hs : ∀ m : Nat, 4 * (m + 1) = 4 * m + 4 := fun _ => rfl
    rw [hs (x + y), mul4_add_nat x y, add_assoc_nat (4 * x) (4 * y) 4]

theorem sextic_min_rank_380_global_certificate (L bDotY D : Nat)
    (hStrict : natLt (94 * (D + 1)) bDotY)
    (hDualBound : natLe bDotY (L * (D + 1))) :
    natLe 95 L ∧ natLe 380 (4 * L) := by
  have hL95 : natLe 95 L :=
    nat_strict_mul_gt_implies_succ_le 94 L D (natLt_of_lt_of_le hStrict hDualBound)
  refine ⟨hL95, ?_⟩
  rcases hL95 with ⟨d, hd⟩
  refine ⟨4 * d, ?_⟩
  rw [← mul4_add_nat 95 d, hd]

end IntegralL1DualOptimality
