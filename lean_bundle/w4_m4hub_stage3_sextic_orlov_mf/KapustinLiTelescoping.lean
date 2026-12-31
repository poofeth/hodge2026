/-
  KapustinLiTelescoping.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Graded matrix-factorization trace-cycle degree telescoping (`path_degree_telescope`,
       `closed_cycle_degree_telescope`, `sextic_fourfold_kl_degree_twelve`).
    2. Z/2-graded 2r x 2r block supermatrix supertrace identities (`supertrace_odd_zero`,
       `matTr_mul_comm`, `supertrace_odd_anticomm`) without funext or Quot.sound.
    3. Noncommutative differential-form power telescoping (`mf_dQ_power_telescope`) for all k >= 1
       and the 6-fold bulk-boundary Jacobian annihilator (`bulk_boundary_sixfold_annihilator`).
-/

namespace KapustinLiTelescoping

structure RingOps (R : Type) where
  (zero one : R)
  (add mul : R → R → R)
  (neg : R → R)
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add  : ∀ a, add zero a = a
  add_zero  : ∀ a, add a zero = a
  add_comm  : ∀ a b, add a b = add b a
  add_neg   : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  (one_mul : ∀ a, mul one a = a) (mul_one : ∀ a, mul a one = a)
  (zero_mul : ∀ a, mul zero a = zero) (mul_zero : ∀ a, mul a zero = zero)
  (left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c))
  (right_distrib : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c))
  (mul_neg : ∀ a b, mul a (neg b) = neg (mul a b)) (neg_mul : ∀ a b, mul (neg a) b = neg (mul a b))

def subR {R : Type} (rg : RingOps R) (a b : R) : R := rg.add a (rg.neg b)
def natMul {R : Type} (rg : RingOps R) : Nat → R → R | 0, _ => rg.zero | k + 1, x => rg.add (natMul rg k x) x

theorem neg_neg_eq {R : Type} (rg : RingOps R) (a : R) : rg.neg (rg.neg a) = a := by
  have h1 : rg.add (rg.add (rg.neg (rg.neg a)) (rg.neg a)) a = rg.add rg.zero a :=
    congrArg (fun t => rg.add t a) (Eq.trans (rg.add_comm _ _) (rg.add_neg (rg.neg a)))
  rw [rg.add_assoc, rg.add_comm (rg.neg a) a, rg.add_neg, rg.add_zero, rg.zero_add] at h1
  exact h1

theorem add_four_swap {R : Type} (rg : RingOps R) (a b c d : R) :
    rg.add (rg.add a b) (rg.add c d) = rg.add (rg.add a c) (rg.add b d) := by
  rw [rg.add_assoc a b (rg.add c d), ← rg.add_assoc b c d, rg.add_comm b c,
    rg.add_assoc c b d, ← rg.add_assoc a c (rg.add b d)]

theorem neg_add_eq {R : Type} (rg : RingOps R) (x y : R) :
    rg.neg (rg.add x y) = rg.add (rg.neg x) (rg.neg y) := by
  have hsum : rg.add (rg.add x y) (rg.add (rg.neg x) (rg.neg y)) = rg.zero := by
    rw [add_four_swap rg x y (rg.neg x) (rg.neg y), rg.add_neg, rg.add_neg, rg.zero_add]
  have hu := congrArg (rg.add (rg.neg (rg.add x y))) hsum
  rw [← rg.add_assoc, rg.add_comm (rg.neg (rg.add x y)) (rg.add x y), rg.add_neg,
    rg.zero_add, rg.add_zero] at hu
  exact Eq.symm hu

theorem sub_telescope {R : Type} (rg : RingOps R) (a b c : R) :
    rg.add (subR rg a b) (subR rg b c) = subR rg a c := by
  unfold subR
  rw [rg.add_assoc a (rg.neg b) (rg.add b (rg.neg c)),
    ← rg.add_assoc (rg.neg b) b (rg.neg c), rg.add_comm (rg.neg b) b,
    rg.add_neg b, rg.zero_add]

-- Part 1: Grading shift telescoping around closed trace cycles of dQ
def pathDegSum {R : Type} (rg : RingOps R) (h : R) (w : Nat → R) (idx : Nat → Nat) : Nat → R
  | 0 => rg.zero
  | k + 1 => rg.add (pathDegSum rg h w idx k)
               (rg.add (subR rg h rg.one) (subR rg (w (idx k)) (w (idx (k + 1)))))

theorem path_degree_telescope {R : Type} (rg : RingOps R) (h : R) (w : Nat → R) (idx : Nat → Nat) :
    ∀ k : Nat, pathDegSum rg h w idx k =
      rg.add (natMul rg k (subR rg h rg.one)) (subR rg (w (idx 0)) (w (idx k)))
  | 0 => by
    dsimp [pathDegSum, natMul, subR]
    rw [rg.add_neg, rg.zero_add]
  | k + 1 => by
    dsimp [pathDegSum, natMul]
    rw [path_degree_telescope rg h w idx k, add_four_swap rg, sub_telescope rg]

theorem closed_cycle_degree_telescope {R : Type} (rg : RingOps R) (h : R) (w : Nat → R)
    (idx : Nat → Nat) (k : Nat) (hclosed : idx k = idx 0) :
    pathDegSum rg h w idx k = natMul rg k (subR rg h rg.one) := by
  rw [path_degree_telescope rg h w idx k, hclosed]
  unfold subR
  rw [rg.add_neg (w (idx 0)), rg.add_zero]

theorem sextic_fourfold_kl_degree_twelve {R : Type} (rg : RingOps R) (w : Nat → R)
    (idx : Nat → Nat) (hclosed : idx 6 = idx 0) :
    pathDegSum rg (natMul rg 3 rg.one) w idx 6 = natMul rg 12 rg.one := by
  rw [closed_cycle_degree_telescope rg (natMul rg 3 rg.one) w idx 6 hclosed]
  have h31 : subR rg (natMul rg 3 rg.one) rg.one = rg.add rg.one rg.one := by
    dsimp [natMul, subR]
    rw [rg.zero_add, rg.add_assoc (rg.add rg.one rg.one) rg.one (rg.neg rg.one),
      rg.add_neg, rg.add_zero]
  rw [h31]
  dsimp [natMul]
  rw [rg.zero_add, rg.zero_add]
  repeat rw [← rg.add_assoc]

-- Part 2: Z/2-graded block supermatrices and supertrace symmetry (zero funext)
def finSum {R : Type} (rg : RingOps R) : Nat → (Nat → R) → R | 0, _ => rg.zero | n + 1, f => rg.add (finSum rg n f) (f n)

theorem finSum_congr {R : Type} (rg : RingOps R) (f g : Nat → R) :
    ∀ (n : Nat), (∀ k, k < n → f k = g k) → finSum rg n f = finSum rg n g
  | 0, _ => rfl
  | n + 1, h => by
    dsimp [finSum]
    rw [finSum_congr rg f g n (fun k hk => h k (Nat.lt_trans hk (Nat.lt_succ_self n))), h n (Nat.lt_succ_self n)]

theorem finSum_const_zero {R : Type} (rg : RingOps R) : ∀ n : Nat, finSum rg n (fun _ => rg.zero) = rg.zero
  | 0 => rfl | n + 1 => by dsimp [finSum]; rw [finSum_const_zero rg n, rg.add_zero]

theorem finSum_add {R : Type} (rg : RingOps R) (f g : Nat → R) :
    ∀ n : Nat, finSum rg n (fun i => rg.add (f i) (g i)) = rg.add (finSum rg n f) (finSum rg n g)
  | 0 => Eq.symm (rg.add_zero rg.zero)
  | n + 1 => by dsimp [finSum]; rw [finSum_add rg f g n]; exact add_four_swap rg _ _ _ _

theorem finSum_swap {R : Type} (rg : RingOps R) (F : Nat → Nat → R) :
    ∀ m n : Nat, finSum rg m (fun i => finSum rg n (fun j => F i j)) =
      finSum rg n (fun j => finSum rg m (fun i => F i j))
  | 0, n => Eq.symm (finSum_const_zero rg n)
  | m + 1, n => by
    dsimp [finSum]
    rw [finSum_swap rg F m n, ← finSum_add rg]

abbrev Mat (R : Type) := Nat → Nat → R

def matMul {R : Type} (rg : RingOps R) (r : Nat) (A B : Mat R) : Mat R :=
  fun i j => finSum rg r (fun k => rg.mul (A i k) (B k j))

def matAdd {R : Type} (rg : RingOps R) (A B : Mat R) : Mat R :=
  fun i j => rg.add (A i j) (B i j)

def matTr {R : Type} (rg : RingOps R) (r : Nat) (A : Mat R) : R :=
  finSum rg r (fun i => A i i)

theorem matTr_mul_comm {R : Type} (rg : RingOps R)
    (hmul_comm : ∀ a b : R, rg.mul a b = rg.mul b a) (r : Nat) (A B : Mat R) :
    matTr rg r (matMul rg r A B) = matTr rg r (matMul rg r B A) := by
  unfold matTr matMul
  rw [finSum_swap rg (fun i k => rg.mul (A i k) (B k i)) r r]
  exact finSum_congr rg _ _ r (fun j _ =>
    finSum_congr rg _ _ r (fun i _ => hmul_comm (A i j) (B j i)))

structure SuperMat (R : Type) where
  (m00 m01 m10 m11 : Mat R)

def sMul {R : Type} (rg : RingOps R) (r : Nat) (X Y : SuperMat R) : SuperMat R :=
  ⟨matAdd rg (matMul rg r X.m00 Y.m00) (matMul rg r X.m01 Y.m10),
   matAdd rg (matMul rg r X.m00 Y.m01) (matMul rg r X.m01 Y.m11),
   matAdd rg (matMul rg r X.m10 Y.m00) (matMul rg r X.m11 Y.m10),
   matAdd rg (matMul rg r X.m10 Y.m01) (matMul rg r X.m11 Y.m11)⟩

def sTr {R : Type} (rg : RingOps R) (r : Nat) (X : SuperMat R) : R :=
  subR rg (matTr rg r X.m00) (matTr rg r X.m11)

def mkOdd {R : Type} (rg : RingOps R) (A B : Mat R) : SuperMat R :=
  ⟨fun _ _ => rg.zero, A, B, fun _ _ => rg.zero⟩

theorem supertrace_odd_zero {R : Type} (rg : RingOps R) (r : Nat) (A B : Mat R) :
    sTr rg r (mkOdd rg A B) = rg.zero := by
  dsimp [sTr, mkOdd, subR]
  exact rg.add_neg (matTr rg r (fun _ _ => rg.zero))

theorem supertrace_odd_anticomm {R : Type} (rg : RingOps R)
    (hmul_comm : ∀ a b : R, rg.mul a b = rg.mul b a) (r : Nat) (A1 B1 A2 B2 : Mat R) :
    rg.add (sTr rg r (sMul rg r (mkOdd rg A1 B1) (mkOdd rg A2 B2)))
           (sTr rg r (sMul rg r (mkOdd rg A2 B2) (mkOdd rg A1 B1))) = rg.zero := by
  have htrL : ∀ M : Mat R, matTr rg r (matAdd rg (matMul rg r (fun _ _ => rg.zero) (fun _ _ => rg.zero)) M) = matTr rg r M := by
    intro M; unfold matTr matAdd matMul
    refine finSum_congr rg _ _ r (fun i _ => ?_)
    have hz : finSum rg r (fun _ => rg.mul rg.zero rg.zero) = rg.zero := by
      rw [finSum_congr rg (fun _ => rg.mul rg.zero rg.zero) (fun _ => rg.zero) r (fun _ _ => rg.zero_mul rg.zero)]
      exact finSum_const_zero rg r
    rw [hz, rg.zero_add]
  have htrR : ∀ M : Mat R, matTr rg r (matAdd rg M (matMul rg r (fun _ _ => rg.zero) (fun _ _ => rg.zero))) = matTr rg r M := by
    intro M; unfold matTr matAdd matMul
    refine finSum_congr rg _ _ r (fun i _ => ?_)
    have hz : finSum rg r (fun _ => rg.mul rg.zero rg.zero) = rg.zero := by
      rw [finSum_congr rg (fun _ => rg.mul rg.zero rg.zero) (fun _ => rg.zero) r (fun _ _ => rg.zero_mul rg.zero)]
      exact finSum_const_zero rg r
    rw [hz, rg.add_zero]
  dsimp [sTr, sMul, mkOdd, subR]
  rw [htrL (matMul rg r A1 B2), htrR (matMul rg r B1 A2),
      htrL (matMul rg r A2 B1), htrR (matMul rg r B2 A1),
      matTr_mul_comm rg hmul_comm r A2 B1, matTr_mul_comm rg hmul_comm r B2 A1,
      add_four_swap rg (matTr rg r (matMul rg r A1 B2)) (rg.neg (matTr rg r (matMul rg r B1 A2)))
        (matTr rg r (matMul rg r B1 A2)) (rg.neg (matTr rg r (matMul rg r A1 B2))),
      rg.add_comm (rg.neg (matTr rg r (matMul rg r B1 A2))) _, ← neg_add_eq rg, rg.add_neg]

-- Part 3: Noncommutative differential-form power telescoping and 6-fold bulk-boundary annihilator
def powA {A : Type} (alg : RingOps A) (x : A) : Nat → A | 0 => alg.one | k + 1 => alg.mul (powA alg x k) x
def signPow {A : Type} (alg : RingOps A) : Nat → A → A | 0, x => x | k + 1, x => alg.neg (signPow alg k x)

theorem signPow_neg {A : Type} (alg : RingOps A) : ∀ (m : Nat) (y : A), signPow alg m (alg.neg y) = alg.neg (signPow alg m y)
  | 0, _ => rfl | m + 1, y => by dsimp [signPow]; rw [signPow_neg alg m y]

theorem signPow_add {A : Type} (alg : RingOps A) : ∀ (m : Nat) (x y : A), signPow alg m (alg.add x y) = alg.add (signPow alg m x) (signPow alg m y)
  | 0, _, _ => rfl | m + 1, x, y => by dsimp [signPow]; rw [signPow_add alg m x y, neg_add_eq alg]

theorem signPow_invol {A : Type} (alg : RingOps A) : ∀ (k : Nat) (x : A), signPow alg k (signPow alg k x) = x
  | 0, _ => rfl | k + 1, x => by dsimp [signPow]; rw [signPow_neg alg k (signPow alg k x), neg_neg_eq alg, signPow_invol alg k x]

theorem signPow_mul_left {A : Type} (alg : RingOps A) : ∀ (k : Nat) (x y : A), alg.mul (signPow alg k x) y = signPow alg k (alg.mul x y)
  | 0, _, _ => rfl | k + 1, x, y => by dsimp [signPow]; rw [alg.neg_mul, signPow_mul_left alg k x y]

theorem dF_anticomm_pow {A : Type} (alg : RingOps A) (dF dQ : A)
    (hanti : alg.mul dQ dF = alg.neg (alg.mul dF dQ)) :
    ∀ k : Nat, alg.mul (powA alg dQ k) dF = signPow alg k (alg.mul dF (powA alg dQ k))
  | 0 => by dsimp [powA, signPow]; rw [alg.one_mul, alg.mul_one]
  | k + 1 => by
    dsimp [powA, signPow]
    rw [alg.mul_assoc (powA alg dQ k) dQ dF, hanti, alg.mul_neg,
      ← alg.mul_assoc (powA alg dQ k) dF dQ, dF_anticomm_pow alg dF dQ hanti k,
      signPow_mul_left alg k _ dQ, alg.mul_assoc dF (powA alg dQ k) dQ]

theorem natMul_mul_right {A : Type} (alg : RingOps A) (x y : A) :
    ∀ m : Nat, alg.mul (natMul alg m x) y = natMul alg m (alg.mul x y)
  | 0 => alg.zero_mul y
  | m + 1 => by dsimp [natMul]; rw [alg.right_distrib, natMul_mul_right alg x y m]

theorem natMul_mul_left {A : Type} (alg : RingOps A) (x y : A) :
    ∀ m : Nat, alg.mul x (natMul alg m y) = natMul alg m (alg.mul x y)
  | 0 => alg.mul_zero x
  | m + 1 => by dsimp [natMul]; rw [alg.left_distrib, natMul_mul_left alg x y m]

theorem mf_dQ_power_telescope {A : Type} (alg : RingOps A) (Q dQ dF : A)
    (hQdQ : alg.add (alg.mul Q dQ) (alg.mul dQ Q) = dF)
    (hanti : alg.mul dQ dF = alg.neg (alg.mul dF dQ)) :
    ∀ k : Nat,
      subR alg (alg.mul Q (powA alg dQ (k + 1)))
               (signPow alg (k + 1) (alg.mul (powA alg dQ (k + 1)) Q)) =
      natMul alg (k + 1) (alg.mul dF (powA alg dQ k))
  | 0 => by
    dsimp [powA, signPow, natMul, subR]
    rw [alg.one_mul, alg.zero_add, neg_neg_eq alg, alg.mul_one]
    exact hQdQ
  | k + 1 => by
    have ih := mf_dQ_power_telescope alg Q dQ dF hQdQ hanti k
    have hexp : alg.mul Q (powA alg dQ (k + 1)) =
        alg.add (natMul alg (k + 1) (alg.mul dF (powA alg dQ k)))
                (signPow alg (k + 1) (alg.mul (powA alg dQ (k + 1)) Q)) := by
      have h2 := congrArg (fun t => alg.add t (signPow alg (k + 1) (alg.mul (powA alg dQ (k + 1)) Q))) ih
      unfold subR at h2
      rw [alg.add_assoc, alg.add_comm (alg.neg _) _, alg.add_neg, alg.add_zero] at h2
      exact h2
    have hQdQ2 : alg.mul Q dQ = subR alg dF (alg.mul dQ Q) := by
      have h1 := congrArg (fun t => alg.add t (alg.neg (alg.mul dQ Q))) hQdQ
      rw [alg.add_assoc, alg.add_neg, alg.add_zero] at h1
      exact h1
    have hpl1 : powA alg dQ (k + 1 + 1) = alg.mul (powA alg dQ (k + 1)) dQ := rfl
    have hsp1 : ∀ z : A, signPow alg (k + 1 + 1) z = alg.neg (signPow alg (k + 1) z) := fun _ => rfl
    have hnm1 : ∀ z : A, natMul alg (k + 1 + 1) z = alg.add (natMul alg (k + 1) z) z := fun _ => rfl
    rw [hpl1, hsp1, hnm1, ← alg.mul_assoc Q (powA alg dQ (k + 1)) dQ, hexp,
      alg.right_distrib, natMul_mul_right alg _ dQ (k + 1),
      alg.mul_assoc dF (powA alg dQ k) dQ, signPow_mul_left alg (k + 1),
      alg.mul_assoc (powA alg dQ (k + 1)) Q dQ, hQdQ2]
    unfold subR
    rw [alg.left_distrib (powA alg dQ (k + 1)) dF (alg.neg (alg.mul dQ Q)),
      alg.mul_neg, ← alg.mul_assoc (powA alg dQ (k + 1)) dQ Q,
      dF_anticomm_pow alg dF dQ hanti (k + 1),
      signPow_add alg (k + 1), signPow_invol alg (k + 1), signPow_neg alg (k + 1),
      neg_neg_eq alg, alg.add_assoc, alg.add_assoc (alg.mul dF _) (alg.neg _) _,
      alg.add_comm (alg.neg _) _, alg.add_neg, alg.add_zero]
    rfl

theorem bulk_boundary_sixfold_annihilator {A : Type} (alg : RingOps A) (Q dQ dF U : A)
    (hQdQ : alg.add (alg.mul Q dQ) (alg.mul dQ Q) = dF)
    (hanti : alg.mul dQ dF = alg.neg (alg.mul dF dQ))
    (hUdF : alg.mul U dF = alg.mul dF U) :
    alg.mul (alg.add (alg.mul Q U) (alg.mul U Q)) (powA alg dQ 6) =
      alg.add (alg.add (alg.mul Q (alg.mul U (powA alg dQ 6)))
                       (alg.mul (alg.mul U (powA alg dQ 6)) Q))
              (natMul alg 6 (alg.mul dF (alg.mul U (powA alg dQ 5)))) := by
  have h6 := mf_dQ_power_telescope alg Q dQ dF hQdQ hanti 5
  have hsp6 : signPow alg 6 (alg.mul (powA alg dQ 6) Q) = alg.mul (powA alg dQ 6) Q := by
    dsimp [signPow]; rw [neg_neg_eq alg, neg_neg_eq alg, neg_neg_eq alg]
  rw [hsp6] at h6
  have hQ6 : alg.mul Q (powA alg dQ 6) =
      alg.add (alg.mul (powA alg dQ 6) Q) (natMul alg 6 (alg.mul dF (powA alg dQ 5))) := by
    have h1 := congrArg (fun t => alg.add t (alg.mul (powA alg dQ 6) Q)) h6
    unfold subR at h1
    rw [alg.add_assoc, alg.add_comm (alg.neg _) _, alg.add_neg, alg.add_zero, alg.add_comm] at h1
    exact h1
  rw [alg.right_distrib, alg.mul_assoc Q U (powA alg dQ 6), alg.mul_assoc U Q (powA alg dQ 6),
    hQ6, alg.left_distrib U _ _, ← alg.mul_assoc U (powA alg dQ 6) Q, natMul_mul_left alg U _ 6,
    ← alg.mul_assoc U dF (powA alg dQ 5), hUdF, alg.mul_assoc dF U (powA alg dQ 5), ← alg.add_assoc]

end KapustinLiTelescoping
