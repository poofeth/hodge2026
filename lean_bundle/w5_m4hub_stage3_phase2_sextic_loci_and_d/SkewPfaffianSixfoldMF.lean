/-
  SkewPfaffianSixfoldMF.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Verified zero-axiom reflective CommRing polynomial normalizer (`norm_sound`, `ring_eq`).
    2. General 6x6 skew-symmetric matrix M, 4x4 sub-Pfaffians, 6x6 skew Pfaffian adjoint PfAdj(M),
       and 15-term degree-3 Pfaffian Pf(M) over any commutative ring R.
    3. Exact rank-6 matrix factorization identities M * PfAdj(M) = Pf(M) * I_6 and
       PfAdj(M) * M = Pf(M) * I_6 (`pfaffian6_M_mul_pfAdj_eq_pf_id`,
       `pfaffian6_pfAdj_mul_M_eq_pf_id`), 12x12 odd supermatrix square `Q_Pf^2 = Pf(M) * I_12`
       (`pfaffian6_supermatrix_sq_eq_pf_id`), and non-Koszul rank-6 indecomposability `4 * k != 6`
       (`rank6_not_koszul_rank4_sum`).
-/

namespace SkewPfaffianSixfoldMF

structure RingSig (T : Type) where (zero one : T) (add mul : T → T → T) (neg : T → T)

structure CommRing (R : Type) extends RingSig R where
  (add_assoc : ∀ a b c, add (add a b) c = add a (add b c)) (zero_add : ∀ a, add zero a = a)
  (add_zero : ∀ a, add a zero = a) (add_comm : ∀ a b, add a b = add b a) (add_neg : ∀ a, add a (neg a) = zero)
  (mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)) (mul_comm : ∀ a b, mul a b = mul b a)
  (one_mul : ∀ a, mul one a = a) (zero_mul : ∀ a, mul zero a = zero)
  (left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)) (mul_neg : ∀ a b, mul a (neg b) = neg (mul a b))

def subS {T : Type} (s : RingSig T) (a b : T) : T := s.add a (s.neg b)
theorem mul_zero_eq {R : Type} (rg : CommRing R) (a : R) : rg.mul a rg.zero = rg.zero := Eq.trans (rg.mul_comm a rg.zero) (rg.zero_mul a)
theorem neg_mul_eq {R : Type} (rg : CommRing R) (a b : R) : rg.mul (rg.neg a) b = rg.neg (rg.mul a b) :=
  Eq.trans (rg.mul_comm (rg.neg a) b) (Eq.trans (rg.mul_neg b a) (congrArg rg.neg (rg.mul_comm b a)))
theorem right_distrib_eq {R : Type} (rg : CommRing R) (a b c : R) : rg.mul (rg.add a b) c = rg.add (rg.mul a c) (rg.mul b c) := by
  rw [rg.mul_comm (rg.add a b) c, rg.left_distrib, rg.mul_comm c a, rg.mul_comm c b]
theorem neg_zero_eq {R : Type} (rg : CommRing R) : rg.neg rg.zero = rg.zero := Eq.trans (Eq.symm (rg.zero_add (rg.neg rg.zero))) (rg.add_neg rg.zero)

theorem neg_neg_eq {R : Type} (rg : CommRing R) (a : R) : rg.neg (rg.neg a) = a := by
  have h1 := congrArg (fun t => rg.add t a) (Eq.trans (rg.add_comm _ _) (rg.add_neg (rg.neg a)))
  rw [rg.add_assoc, rg.add_comm (rg.neg a) a, rg.add_neg, rg.add_zero, rg.zero_add] at h1; exact h1

theorem add_four_swap {R : Type} (rg : CommRing R) (a b c d : R) : rg.add (rg.add a b) (rg.add c d) = rg.add (rg.add a c) (rg.add b d) := by
  rw [rg.add_assoc a b (rg.add c d), ← rg.add_assoc b c d, rg.add_comm b c, rg.add_assoc c b d, ← rg.add_assoc a c (rg.add b d)]

theorem neg_add_eq {R : Type} (rg : CommRing R) (x y : R) : rg.neg (rg.add x y) = rg.add (rg.neg x) (rg.neg y) := by
  have hsum : rg.add (rg.add x y) (rg.add (rg.neg x) (rg.neg y)) = rg.zero := by
    rw [add_four_swap rg x y (rg.neg x) (rg.neg y), rg.add_neg, rg.add_neg, rg.zero_add]
  have hu := congrArg (rg.add (rg.neg (rg.add x y))) hsum
  rw [← rg.add_assoc, rg.add_comm (rg.neg (rg.add x y)) (rg.add x y), rg.add_neg, rg.zero_add, rg.add_zero] at hu; exact Eq.symm hu

inductive Cmp3 where | lt | eq | gt
def isCmpEq : Cmp3 → Prop | Cmp3.lt => False | Cmp3.eq => True | Cmp3.gt => False
def cmpNat : Nat → Nat → Cmp3
  | 0 => fun b => match b with | 0 => Cmp3.eq | _ + 1 => Cmp3.lt
  | a + 1 => fun b => match b with | 0 => Cmp3.gt | b + 1 => cmpNat a b

theorem cmpNat_eq : ∀ (a : Nat), ∀ (b : Nat), cmpNat a b = Cmp3.eq → a = b
  | 0 => fun b => match b with | 0 => fun _ => rfl | _ + 1 => fun h => False.elim (@Eq.ndrec Cmp3 Cmp3.eq isCmpEq True.intro Cmp3.lt (Eq.symm h))
  | a + 1 => fun b => match b with | 0 => fun h => False.elim (@Eq.ndrec Cmp3 Cmp3.eq isCmpEq True.intro Cmp3.gt (Eq.symm h)) | b + 1 => fun h => congrArg Nat.succ (cmpNat_eq a b h)

inductive VList where | nil | cons (v : Nat) (vs : VList)
def cmpV : VList → VList → Cmp3
  | VList.nil => fun v => match v with | VList.nil => Cmp3.eq | VList.cons _ _ => Cmp3.lt
  | VList.cons a u => fun v => match v with | VList.nil => Cmp3.gt | VList.cons b v2 => match cmpNat a b with | Cmp3.lt => Cmp3.lt | Cmp3.gt => Cmp3.gt | Cmp3.eq => cmpV u v2

theorem cmpV_eq : ∀ (u : VList), ∀ (v : VList), cmpV u v = Cmp3.eq → u = v
  | VList.nil => fun v => match v with | VList.nil => fun _ => rfl | VList.cons _ _ => fun h => False.elim (@Eq.ndrec Cmp3 Cmp3.eq isCmpEq True.intro Cmp3.lt (Eq.symm h))
  | VList.cons a u => fun v => match v with
    | VList.nil => fun h => False.elim (@Eq.ndrec Cmp3 Cmp3.eq isCmpEq True.intro Cmp3.gt (Eq.symm h))
    | VList.cons b v2 => fun h =>
      @Cmp3.casesOn (fun c => cmpNat a b = c → (match c with | Cmp3.lt => Cmp3.lt | Cmp3.gt => Cmp3.gt | Cmp3.eq => cmpV u v2) = Cmp3.eq → VList.cons a u = VList.cons b v2)
        (cmpNat a b) (fun _ h1 => False.elim (@Eq.ndrec Cmp3 Cmp3.eq isCmpEq True.intro Cmp3.lt (Eq.symm h1)))
        (fun hc h1 => by rw [cmpNat_eq a b hc, cmpV_eq u v2 h1]) (fun _ h1 => False.elim (@Eq.ndrec Cmp3 Cmp3.eq isCmpEq True.intro Cmp3.gt (Eq.symm h1))) rfl h

def evalV {R : Type} (rg : CommRing R) (env : Nat → R) : VList → R | VList.nil => rg.one | VList.cons i vs => rg.mul (env i) (evalV rg env vs)
def insV (i : Nat) : VList → VList
  | VList.nil => VList.cons i VList.nil
  | VList.cons j vs => match cmpNat i j with | Cmp3.lt => VList.cons i (VList.cons j vs) | Cmp3.eq => VList.cons i (VList.cons j vs) | Cmp3.gt => VList.cons j (insV i vs)

theorem evalV_insV {R : Type} (rg : CommRing R) (env : Nat → R) (i : Nat) : ∀ vs : VList, evalV rg env (insV i vs) = rg.mul (env i) (evalV rg env vs)
  | VList.nil => rfl
  | VList.cons j vs => by
    dsimp [insV]; cases cmpNat i j with
    | lt => rfl
    | eq => rfl
    | gt => dsimp [evalV]; rw [evalV_insV rg env i vs, ← rg.mul_assoc, rg.mul_comm (env j) (env i), rg.mul_assoc]

def mulV : VList → VList → VList | VList.nil, v => v | VList.cons i u, v => insV i (mulV u v)
theorem evalV_mulV {R : Type} (rg : CommRing R) (env : Nat → R) : ∀ u v : VList, evalV rg env (mulV u v) = rg.mul (evalV rg env u) (evalV rg env v)
  | VList.nil, v => Eq.symm (rg.one_mul (evalV rg env v))
  | VList.cons i u, v => by dsimp [mulV, evalV]; rw [evalV_insV, evalV_mulV rg env u v, ← rg.mul_assoc]

inductive Poly where | nil | cons (negFlag : Bool) (v : VList) (rest : Poly)
def evalM {R : Type} (rg : CommRing R) (env : Nat → R) (s : Bool) (v : VList) : R := match s with | false => evalV rg env v | true => rg.neg (evalV rg env v)
def evalP {R : Type} (rg : CommRing R) (env : Nat → R) : Poly → R | Poly.nil => rg.zero | Poly.cons s v rest => rg.add (evalM rg env s v) (evalP rg env rest)
def negB : Bool → Bool | false => true | true => false
def xorB : Bool → Bool → Bool | false, b => b | true, b => negB b

theorem evalM_mulM {R : Type} (rg : CommRing R) (env : Nat → R) (s1 s2 : Bool) (u v : VList) :
    evalM rg env (xorB s1 s2) (mulV u v) = rg.mul (evalM rg env s1 u) (evalM rg env s2 v) := by
  cases s1 <;> cases s2 <;> dsimp [xorB, negB, evalM] <;> rw [evalV_mulV]
  · rw [rg.mul_neg]
  · rw [neg_mul_eq rg]
  · rw [neg_mul_eq rg, rg.mul_neg, neg_neg_eq rg]

def insM (s : Bool) (v : VList) : Poly → Poly
  | Poly.nil => Poly.cons s v Poly.nil
  | Poly.cons s2 v2 rest =>
    match cmpV v v2 with
    | Cmp3.lt => Poly.cons s v (Poly.cons s2 v2 rest) | Cmp3.gt => Poly.cons s2 v2 (insM s v rest)
    | Cmp3.eq => match s with
      | false => match s2 with | false => Poly.cons false v (Poly.cons false v2 rest) | true => rest
      | true => match s2 with | false => rest | true => Poly.cons true v (Poly.cons true v2 rest)

theorem evalP_insM {R : Type} (rg : CommRing R) (env : Nat → R) (s : Bool) (v : VList) :
    ∀ p : Poly, evalP rg env (insM s v p) = rg.add (evalM rg env s v) (evalP rg env p)
  | Poly.nil => rfl
  | Poly.cons s2 v2 rest =>
    @Cmp3.casesOn (fun c => cmpV v v2 = c → evalP rg env (insM s v (Poly.cons s2 v2 rest)) = rg.add (evalM rg env s v) (evalP rg env (Poly.cons s2 v2 rest)))
      (cmpV v v2) (fun hc => by dsimp [insM]; rw [hc]; rfl)
      (fun hc => by
        dsimp [insM]; rw [hc, cmpV_eq v v2 hc]; cases s <;> cases s2 <;> dsimp [evalP, evalM]
        · rw [← rg.add_assoc, rg.add_neg, rg.zero_add]
        · rw [← rg.add_assoc, rg.add_comm (rg.neg _) _, rg.add_neg, rg.zero_add])
      (fun hc => by dsimp [insM]; rw [hc]; dsimp [evalP]; rw [evalP_insM rg env s v rest, ← rg.add_assoc, rg.add_comm (evalM rg env s2 v2), rg.add_assoc]) rfl

def addP : Poly → Poly → Poly | Poly.nil, q => q | Poly.cons s v p, q => insM s v (addP p q)
def negP : Poly → Poly | Poly.nil => Poly.nil | Poly.cons s v p => Poly.cons (negB s) v (negP p)
def mulMP (s : Bool) (v : VList) : Poly → Poly | Poly.nil => Poly.nil | Poly.cons s2 v2 p => insM (xorB s s2) (mulV v v2) (mulMP s v p)
def mulP : Poly → Poly → Poly | Poly.nil, _ => Poly.nil | Poly.cons s v p, q => addP (mulMP s v q) (mulP p q)

theorem evalP_addP {R : Type} (rg : CommRing R) (env : Nat → R) : ∀ p q : Poly, evalP rg env (addP p q) = rg.add (evalP rg env p) (evalP rg env q)
  | Poly.nil, _ => Eq.symm (rg.zero_add _) | Poly.cons s v p, q => by dsimp [addP, evalP]; rw [evalP_insM, evalP_addP rg env p q, ← rg.add_assoc]
theorem evalP_negP {R : Type} (rg : CommRing R) (env : Nat → R) : ∀ p : Poly, evalP rg env (negP p) = rg.neg (evalP rg env p)
  | Poly.nil => Eq.symm (neg_zero_eq rg) | Poly.cons s v p => by dsimp [negP, evalP]; rw [neg_add_eq rg, evalP_negP rg env p]; cases s <;> dsimp [negB, evalM]; rw [neg_neg_eq rg]
theorem evalP_mulMP {R : Type} (rg : CommRing R) (env : Nat → R) (s : Bool) (v : VList) : ∀ p : Poly, evalP rg env (mulMP s v p) = rg.mul (evalM rg env s v) (evalP rg env p)
  | Poly.nil => Eq.symm (mul_zero_eq rg _) | Poly.cons _ _ p => by dsimp [mulMP, evalP]; rw [evalP_insM, evalP_mulMP rg env s v p, rg.left_distrib, evalM_mulM]
theorem evalP_mulP {R : Type} (rg : CommRing R) (env : Nat → R) : ∀ p q : Poly, evalP rg env (mulP p q) = rg.mul (evalP rg env p) (evalP rg env q)
  | Poly.nil, _ => Eq.symm (rg.zero_mul _) | Poly.cons s v p, q => by dsimp [mulP, evalP]; rw [evalP_addP, evalP_mulMP, evalP_mulP rg env p q, right_distrib_eq rg]

inductive Expr where | zero | one | var (i : Nat) | neg (a : Expr) | add (a b : Expr) | mul (a b : Expr)
def exprSig : RingSig Expr := ⟨Expr.zero, Expr.one, Expr.add, Expr.mul, Expr.neg⟩
def evalE {R : Type} (rg : CommRing R) (env : Nat → R) : Expr → R
  | Expr.zero => rg.zero | Expr.one => rg.one | Expr.var i => env i | Expr.neg a => rg.neg (evalE rg env a)
  | Expr.add a b => rg.add (evalE rg env a) (evalE rg env b) | Expr.mul a b => rg.mul (evalE rg env a) (evalE rg env b)
def norm : Expr → Poly
  | Expr.zero => Poly.nil | Expr.one => Poly.cons false VList.nil Poly.nil | Expr.var i => Poly.cons false (VList.cons i VList.nil) Poly.nil
  | Expr.neg a => negP (norm a) | Expr.add a b => addP (norm a) (norm b) | Expr.mul a b => mulP (norm a) (norm b)

theorem norm_sound {R : Type} (rg : CommRing R) (env : Nat → R) : ∀ e : Expr, evalE rg env e = evalP rg env (norm e)
  | Expr.zero => rfl | Expr.one => Eq.symm (rg.add_zero rg.one)
  | Expr.var i => by dsimp [evalE, norm, evalP, evalM, evalV]; rw [rg.add_zero, rg.mul_comm (env i) rg.one, rg.one_mul]
  | Expr.neg a => by dsimp [evalE, norm]; rw [evalP_negP, norm_sound rg env a]
  | Expr.add a b => by dsimp [evalE, norm]; rw [evalP_addP, norm_sound rg env a, norm_sound rg env b]
  | Expr.mul a b => by dsimp [evalE, norm]; rw [evalP_mulP, norm_sound rg env a, norm_sound rg env b]

theorem ring_eq {R : Type} (rg : CommRing R) (env : Nat → R) {e1 e2 : Expr} (h : norm e1 = norm e2) : evalE rg env e1 = evalE rg env e2 :=
  Eq.trans (norm_sound rg env e1) (Eq.trans (congrArg (evalP rg env) h) (Eq.symm (norm_sound rg env e2)))

structure Vec6 (T : Type) where (e0 e1 e2 e3 e4 e5 : T)
structure Mat6 (T : Type) where (r0 r1 r2 r3 r4 r5 : Vec6 T)

def dot6 {T : Type} (s : RingSig T) (u : Vec6 T) (v0 v1 v2 v3 v4 v5 : T) : T :=
  s.add (s.add (s.add (s.mul u.e0 v0) (s.mul u.e1 v1)) (s.mul u.e2 v2)) (s.add (s.add (s.mul u.e3 v3) (s.mul u.e4 v4)) (s.mul u.e5 v5))
def rowMul6 {T : Type} (s : RingSig T) (u : Vec6 T) (N : Mat6 T) : Vec6 T :=
  ⟨dot6 s u N.r0.e0 N.r1.e0 N.r2.e0 N.r3.e0 N.r4.e0 N.r5.e0, dot6 s u N.r0.e1 N.r1.e1 N.r2.e1 N.r3.e1 N.r4.e1 N.r5.e1,
   dot6 s u N.r0.e2 N.r1.e2 N.r2.e2 N.r3.e2 N.r4.e2 N.r5.e2, dot6 s u N.r0.e3 N.r1.e3 N.r2.e3 N.r3.e3 N.r4.e3 N.r5.e3,
   dot6 s u N.r0.e4 N.r1.e4 N.r2.e4 N.r3.e4 N.r4.e4 N.r5.e4, dot6 s u N.r0.e5 N.r1.e5 N.r2.e5 N.r3.e5 N.r4.e5 N.r5.e5⟩
def mul6 {T : Type} (s : RingSig T) (M N : Mat6 T) : Mat6 T := ⟨rowMul6 s M.r0 N, rowMul6 s M.r1 N, rowMul6 s M.r2 N, rowMul6 s M.r3 N, rowMul6 s M.r4 N, rowMul6 s M.r5 N⟩
def addVec6 {T : Type} (s : RingSig T) (u v : Vec6 T) : Vec6 T := ⟨s.add u.e0 v.e0, s.add u.e1 v.e1, s.add u.e2 v.e2, s.add u.e3 v.e3, s.add u.e4 v.e4, s.add u.e5 v.e5⟩
def add6 {T : Type} (s : RingSig T) (M N : Mat6 T) : Mat6 T := ⟨addVec6 s M.r0 N.r0, addVec6 s M.r1 N.r1, addVec6 s M.r2 N.r2, addVec6 s M.r3 N.r3, addVec6 s M.r4 N.r4, addVec6 s M.r5 N.r5⟩
def scalar6 {T : Type} (s : RingSig T) (x : T) : Mat6 T :=
  ⟨⟨x, s.zero, s.zero, s.zero, s.zero, s.zero⟩, ⟨s.zero, x, s.zero, s.zero, s.zero, s.zero⟩, ⟨s.zero, s.zero, x, s.zero, s.zero, s.zero⟩,
   ⟨s.zero, s.zero, s.zero, x, s.zero, s.zero⟩, ⟨s.zero, s.zero, s.zero, s.zero, x, s.zero⟩, ⟨s.zero, s.zero, s.zero, s.zero, s.zero, x⟩⟩
def skew6 {T : Type} (s : RingSig T) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : T) : Mat6 T :=
  ⟨⟨s.zero, m01, m02, m03, m04, m05⟩, ⟨s.neg m01, s.zero, m12, m13, m14, m15⟩, ⟨s.neg m02, s.neg m12, s.zero, m23, m24, m25⟩,
   ⟨s.neg m03, s.neg m13, s.neg m23, s.zero, m34, m35⟩, ⟨s.neg m04, s.neg m14, s.neg m24, s.neg m34, s.zero, m45⟩, ⟨s.neg m05, s.neg m15, s.neg m25, s.neg m35, s.neg m45, s.zero⟩⟩
def pf4 {T : Type} (s : RingSig T) (x01 x02 x03 x12 x13 x23 : T) : T := s.add (subS s (s.mul x01 x23) (s.mul x02 x13)) (s.mul x03 x12)

def pfAdj6 {T : Type} (s : RingSig T) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : T) : Mat6 T :=
  skew6 s (s.neg (pf4 s m23 m24 m25 m34 m35 m45)) (pf4 s m13 m14 m15 m34 m35 m45) (s.neg (pf4 s m12 m14 m15 m24 m25 m45))
    (pf4 s m12 m13 m15 m23 m25 m35) (s.neg (pf4 s m12 m13 m14 m23 m24 m34)) (s.neg (pf4 s m03 m04 m05 m34 m35 m45))
    (pf4 s m02 m04 m05 m24 m25 m45) (s.neg (pf4 s m02 m03 m05 m23 m25 m35)) (pf4 s m02 m03 m04 m23 m24 m34)
    (s.neg (pf4 s m01 m04 m05 m14 m15 m45)) (pf4 s m01 m03 m05 m13 m15 m35) (s.neg (pf4 s m01 m03 m04 m13 m14 m34))
    (s.neg (pf4 s m01 m02 m05 m12 m15 m25)) (pf4 s m01 m02 m04 m12 m14 m24) (s.neg (pf4 s m01 m02 m03 m12 m13 m23))

def pf6 {T : Type} (s : RingSig T) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : T) : T :=
  s.add (s.add (subS s (s.mul m01 (pf4 s m23 m24 m25 m34 m35 m45)) (s.mul m02 (pf4 s m13 m14 m15 m34 m35 m45))) (s.mul m03 (pf4 s m12 m14 m15 m24 m25 m45)))
        (subS s (s.mul m05 (pf4 s m12 m13 m14 m23 m24 m34)) (s.mul m04 (pf4 s m12 m13 m15 m23 m25 m35)))

def env15 {R : Type} (rg : CommRing R) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) : Nat → R
  | 0 => m01 | 1 => m02 | 2 => m03 | 3 => m04 | 4 => m05 | 5 => m12 | 6 => m13 | 7 => m14
  | 8 => m15 | 9 => m23 | 10 => m24 | 11 => m25 | 12 => m34 | 13 => m35 | 14 => m45 | _ => rg.zero

def skew6E : Mat6 Expr := skew6 exprSig (.var 0) (.var 1) (.var 2) (.var 3) (.var 4) (.var 5) (.var 6) (.var 7) (.var 8) (.var 9) (.var 10) (.var 11) (.var 12) (.var 13) (.var 14)
def pfAdj6E : Mat6 Expr := pfAdj6 exprSig (.var 0) (.var 1) (.var 2) (.var 3) (.var 4) (.var 5) (.var 6) (.var 7) (.var 8) (.var 9) (.var 10) (.var 11) (.var 12) (.var 13) (.var 14)
def pf6IdE : Mat6 Expr := scalar6 exprSig (pf6 exprSig (.var 0) (.var 1) (.var 2) (.var 3) (.var 4) (.var 5) (.var 6) (.var 7) (.var 8) (.var 9) (.var 10) (.var 11) (.var 12) (.var 13) (.var 14))

def normVec6 (u : Vec6 Expr) : Vec6 Poly := ⟨norm u.e0, norm u.e1, norm u.e2, norm u.e3, norm u.e4, norm u.e5⟩
def normMat6 (M : Mat6 Expr) : Mat6 Poly := ⟨normVec6 M.r0, normVec6 M.r1, normVec6 M.r2, normVec6 M.r3, normVec6 M.r4, normVec6 M.r5⟩
def evalVec6 {R : Type} (rg : CommRing R) (env : Nat → R) (u : Vec6 Expr) : Vec6 R := ⟨evalE rg env u.e0, evalE rg env u.e1, evalE rg env u.e2, evalE rg env u.e3, evalE rg env u.e4, evalE rg env u.e5⟩
def evalMat6 {R : Type} (rg : CommRing R) (env : Nat → R) (M : Mat6 Expr) : Mat6 R := ⟨evalVec6 rg env M.r0, evalVec6 rg env M.r1, evalVec6 rg env M.r2, evalVec6 rg env M.r3, evalVec6 rg env M.r4, evalVec6 rg env M.r5⟩
def evalPVec6 {R : Type} (rg : CommRing R) (env : Nat → R) (u : Vec6 Poly) : Vec6 R := ⟨evalP rg env u.e0, evalP rg env u.e1, evalP rg env u.e2, evalP rg env u.e3, evalP rg env u.e4, evalP rg env u.e5⟩
def evalPMat6 {R : Type} (rg : CommRing R) (env : Nat → R) (M : Mat6 Poly) : Mat6 R := ⟨evalPVec6 rg env M.r0, evalPVec6 rg env M.r1, evalPVec6 rg env M.r2, evalPVec6 rg env M.r3, evalPVec6 rg env M.r4, evalPVec6 rg env M.r5⟩

theorem evalVec6_eq_norm {R : Type} (rg : CommRing R) (env : Nat → R) (u : Vec6 Expr) : evalVec6 rg env u = evalPVec6 rg env (normVec6 u) := by
  dsimp [evalVec6, evalPVec6, normVec6]; rw [norm_sound rg env u.e0, norm_sound rg env u.e1, norm_sound rg env u.e2, norm_sound rg env u.e3, norm_sound rg env u.e4, norm_sound rg env u.e5]

theorem evalMat6_eq_of_norm {R : Type} (rg : CommRing R) (env : Nat → R) (A B : Mat6 Expr) (h : normMat6 A = normMat6 B) : evalMat6 rg env A = evalMat6 rg env B := by
  have hs (X : Mat6 Expr) : evalMat6 rg env X = evalPMat6 rg env (normMat6 X) := by dsimp [evalMat6, evalPMat6, normMat6]; repeat rw [evalVec6_eq_norm]
  exact Eq.trans (hs A) (Eq.trans (congrArg (evalPMat6 rg env) h) (Eq.symm (hs B)))

theorem pfaffian6_M_mul_pfAdj_eq_pf_id {R : Type} (rg : CommRing R) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) :
    mul6 rg.toRingSig (skew6 rg.toRingSig m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) (pfAdj6 rg.toRingSig m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) =
    scalar6 rg.toRingSig (pf6 rg.toRingSig m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) :=
  evalMat6_eq_of_norm rg (env15 rg m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) (mul6 exprSig skew6E pfAdj6E) pf6IdE rfl

theorem pfaffian6_pfAdj_mul_M_eq_pf_id {R : Type} (rg : CommRing R) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) :
    mul6 rg.toRingSig (pfAdj6 rg.toRingSig m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) (skew6 rg.toRingSig m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) =
    scalar6 rg.toRingSig (pf6 rg.toRingSig m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) :=
  evalMat6_eq_of_norm rg (env15 rg m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) (mul6 exprSig pfAdj6E skew6E) pf6IdE rfl

structure SuperMat6 (T : Type) where (b00 b01 b10 b11 : Mat6 T)
def mulSuper6 {T : Type} (s : RingSig T) (X Y : SuperMat6 T) : SuperMat6 T :=
  ⟨add6 s (mul6 s X.b00 Y.b00) (mul6 s X.b01 Y.b10), add6 s (mul6 s X.b00 Y.b01) (mul6 s X.b01 Y.b11),
   add6 s (mul6 s X.b10 Y.b00) (mul6 s X.b11 Y.b10), add6 s (mul6 s X.b10 Y.b01) (mul6 s X.b11 Y.b11)⟩
def oddPfSuper6 {T : Type} (s : RingSig T) (A B : Mat6 T) : SuperMat6 T := ⟨scalar6 s s.zero, A, B, scalar6 s s.zero⟩

theorem zero_mul6 {R : Type} (rg : CommRing R) (X : Mat6 R) : mul6 rg.toRingSig (scalar6 rg.toRingSig rg.zero) X = scalar6 rg.toRingSig rg.zero := by
  dsimp [mul6, rowMul6, dot6, scalar6]; repeat rw [rg.zero_mul]; repeat rw [rg.zero_add]
theorem mul6_zero {R : Type} (rg : CommRing R) (X : Mat6 R) : mul6 rg.toRingSig X (scalar6 rg.toRingSig rg.zero) = scalar6 rg.toRingSig rg.zero := by
  dsimp [mul6, rowMul6, dot6, scalar6]; repeat rw [mul_zero_eq rg]; repeat rw [rg.add_zero]
theorem zero_add6 {R : Type} (rg : CommRing R) (X : Mat6 R) : add6 rg.toRingSig (scalar6 rg.toRingSig rg.zero) X = X := by
  cases X with | mk a b c d e f => cases a; cases b; cases c; cases d; cases e; cases f; dsimp [add6, addVec6, scalar6]; repeat rw [rg.zero_add]
theorem add6_zero {R : Type} (rg : CommRing R) (X : Mat6 R) : add6 rg.toRingSig X (scalar6 rg.toRingSig rg.zero) = X := by
  cases X with | mk a b c d e f => cases a; cases b; cases c; cases d; cases e; cases f; dsimp [add6, addVec6, scalar6]; repeat rw [rg.add_zero]

theorem pfaffian6_supermatrix_sq_eq_pf_id {R : Type} (rg : CommRing R) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) :
    let s := rg.toRingSig
    let Q := oddPfSuper6 s (skew6 s m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) (pfAdj6 s m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45)
    let F := scalar6 s (pf6 s m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45)
    mulSuper6 s Q Q = ⟨F, scalar6 s rg.zero, scalar6 s rg.zero, F⟩ := by
  dsimp [mulSuper6, oddPfSuper6]; repeat rw [zero_mul6 rg]; repeat rw [mul6_zero rg]; repeat rw [zero_add6 rg]; repeat rw [add6_zero rg]
  rw [pfaffian6_M_mul_pfAdj_eq_pf_id rg, pfaffian6_pfAdj_mul_M_eq_pf_id rg]

inductive Mod4 where | r0 | r1 | r2 | r3
def stepMod4 : Mod4 → Mod4 | .r0 => .r1 | .r1 => .r2 | .r2 => .r3 | .r3 => .r0
def mod4 : Nat → Mod4 | 0 => .r0 | n + 1 => stepMod4 (mod4 n)
def isR0 : Mod4 → Prop | .r0 => True | .r1 => False | .r2 => False | .r3 => False
theorem mod4_mul4 : ∀ k : Nat, mod4 (4 * k) = Mod4.r0
  | 0 => rfl | k + 1 => by change stepMod4 (stepMod4 (stepMod4 (stepMod4 (mod4 (4 * k))))) = Mod4.r0; rw [mod4_mul4 k]; rfl
theorem rank6_not_koszul_rank4_sum (k : Nat) (h : 4 * k = 6) : False :=
  @Eq.ndrec Mod4 Mod4.r0 isR0 True.intro (mod4 6) (Eq.trans (Eq.symm (mod4_mul4 k)) (congrArg mod4 h))

end SkewPfaffianSixfoldMF
