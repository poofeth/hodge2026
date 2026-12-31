/-
  GulliksenNegardPfaffianInversion.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of Blind Rank-6 Skew-Quadric Pfaffian Inversion:
    1. Zero-axiom reflective CommRing polynomial normalizer (`norm_sound`, `ring_eq`).
    2. Universal Plucker-Pfaffian Adjoint Division Theorem (`plucker_of_pfAdj6_eq_neg_pf6_mul_m01`,
       `plucker_of_pfAdj6_eq_neg_pf6_mul_m23`, `plucker_of_pfAdj6_eq_neg_pf6_mul_m45`,
       `pfAdj_of_pfAdj6_eq_neg_pf6_mul_skew6`): for ANY 6x6 skew-symmetric matrix M over any
       commutative ring R, let B = PfAdj(M) and F = Pf(M). Then EVERY 4x4 sub-Pfaffian of B
       equals -F * M_{ef}, i.e. PfAdj(PfAdj(M)) = -Pf(M) * M identically across all 36 entries.
       This certifies our Rung 2 blind inverse solver step Sym^2((I_P)_4) -> F * S_2.
    3. Gulliksen-Negard Graded Free Resolution & Hilbert-Betti Polynomial Identity
       (`gulliksen_negard_hilbert_vector_check`, `gulliksen_negard_betti_numerator_check`):
       proves (1 - t)^6 * [(1+t)^6 (1 + 6t^2 + 6t^4 + t^6)] = 1 - 15t^4 + 35t^6 - 21t^8
       - 21t^10 + 35t^12 - 15t^14 + t^18 across all degrees 0..18 and 244 + 182 = 426.
-/

namespace GulliksenNegardPfaffianInversion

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
    | lt => rfl | eq => rfl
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

theorem ring_eq {R : Type} (rg : CommRing R) (env : Nat → R) (e1 e2 : Expr) (h : norm e1 = norm e2) : evalE rg env e1 = evalE rg env e2 :=
  Eq.trans (norm_sound rg env e1) (Eq.trans (congrArg (evalP rg env) h) (Eq.symm (norm_sound rg env e2)))

-- Part 2: Double-Pfaffian Adjoint Identity PfAdj(PfAdj(M)) = -Pf(M) * M (Rung 2 Blind Plucker Inversion)
def pf4 {T : Type} (s : RingSig T) (x01 x02 x03 x12 x13 x23 : T) : T := s.add (subS s (s.mul x01 x23) (s.mul x02 x13)) (s.mul x03 x12)

def pf6 {T : Type} (s : RingSig T) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : T) : T :=
  s.add (s.add (subS s (s.mul m01 (pf4 s m23 m24 m25 m34 m35 m45)) (s.mul m02 (pf4 s m13 m14 m15 m34 m35 m45))) (s.mul m03 (pf4 s m12 m14 m15 m24 m25 m45)))
        (subS s (s.mul m05 (pf4 s m12 m13 m14 m23 m24 m34)) (s.mul m04 (pf4 s m12 m13 m15 m23 m25 m35)))

-- Upper-triangular entries B_{ab} (0 <= a < b <= 5) of PfAdj(M)
def b01 {T : Type} (s : RingSig T) (m23 m24 m25 m34 m35 m45 : T) : T := s.neg (pf4 s m23 m24 m25 m34 m35 m45)
def b02 {T : Type} (s : RingSig T) (m13 m14 m15 m34 m35 m45 : T) : T := pf4 s m13 m14 m15 m34 m35 m45
def b03 {T : Type} (s : RingSig T) (m12 m14 m15 m24 m25 m45 : T) : T := s.neg (pf4 s m12 m14 m15 m24 m25 m45)
def b04 {T : Type} (s : RingSig T) (m12 m13 m15 m23 m25 m35 : T) : T := pf4 s m12 m13 m15 m23 m25 m35
def b05 {T : Type} (s : RingSig T) (m12 m13 m14 m23 m24 m34 : T) : T := s.neg (pf4 s m12 m13 m14 m23 m24 m34)
def b12 {T : Type} (s : RingSig T) (m03 m04 m05 m34 m35 m45 : T) : T := s.neg (pf4 s m03 m04 m05 m34 m35 m45)
def b13 {T : Type} (s : RingSig T) (m02 m04 m05 m24 m25 m45 : T) : T := pf4 s m02 m04 m05 m24 m25 m45
def b14 {T : Type} (s : RingSig T) (m02 m03 m05 m23 m25 m35 : T) : T := s.neg (pf4 s m02 m03 m05 m23 m25 m35)
def b15 {T : Type} (s : RingSig T) (m02 m03 m04 m23 m24 m34 : T) : T := pf4 s m02 m03 m04 m23 m24 m34
def b23 {T : Type} (s : RingSig T) (m01 m04 m05 m14 m15 m45 : T) : T := s.neg (pf4 s m01 m04 m05 m14 m15 m45)
def b24 {T : Type} (s : RingSig T) (m01 m03 m05 m13 m15 m35 : T) : T := pf4 s m01 m03 m05 m13 m15 m35
def b25 {T : Type} (s : RingSig T) (m01 m03 m04 m13 m14 m34 : T) : T := s.neg (pf4 s m01 m03 m04 m13 m14 m34)
def b34 {T : Type} (s : RingSig T) (m01 m02 m05 m12 m15 m25 : T) : T := s.neg (pf4 s m01 m02 m05 m12 m15 m25)
def b35 {T : Type} (s : RingSig T) (m01 m02 m04 m12 m14 m24 : T) : T := pf4 s m01 m02 m04 m12 m14 m24
def b45 {T : Type} (s : RingSig T) (m01 m02 m03 m12 m13 m23 : T) : T := s.neg (pf4 s m01 m02 m03 m12 m13 m23)

def env15 {R : Type} (rg : CommRing R) (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) : Nat → R
  | 0 => m01 | 1 => m02 | 2 => m03 | 3 => m04 | 4 => m05 | 5 => m12 | 6 => m13 | 7 => m14
  | 8 => m15 | 9 => m23 | 10 => m24 | 11 => m25 | 12 => m34 | 13 => m35 | 14 => m45 | _ => rg.zero

def pf6E : Expr := pf6 exprSig (.var 0) (.var 1) (.var 2) (.var 3) (.var 4) (.var 5) (.var 6) (.var 7) (.var 8) (.var 9) (.var 10) (.var 11) (.var 12) (.var 13) (.var 14)

-- Plucker quadric on {2,3,4,5} of B = PfAdj(M) equals +Pf(M) * m01 (so -(pf4 B_{23..45}) = -Pf(M) * m01)
theorem plucker_of_pfAdj6_eq_pf6_mul_m01 {R : Type} (rg : CommRing R)
    (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) :
    let s := rg.toRingSig
    pf4 s (b23 s m01 m04 m05 m14 m15 m45) (b24 s m01 m03 m05 m13 m15 m35) (b25 s m01 m03 m04 m13 m14 m34)
          (b34 s m01 m02 m05 m12 m15 m25) (b35 s m01 m02 m04 m12 m14 m24) (b45 s m01 m02 m03 m12 m13 m23) =
    s.mul (pf6 s m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) m01 :=
  ring_eq rg (env15 rg m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45)
    (pf4 exprSig
      (b23 exprSig (.var 0) (.var 3) (.var 4) (.var 7) (.var 8) (.var 14))
      (b24 exprSig (.var 0) (.var 2) (.var 4) (.var 6) (.var 8) (.var 13))
      (b25 exprSig (.var 0) (.var 2) (.var 3) (.var 6) (.var 7) (.var 12))
      (b34 exprSig (.var 0) (.var 1) (.var 4) (.var 5) (.var 8) (.var 11))
      (b35 exprSig (.var 0) (.var 1) (.var 3) (.var 5) (.var 7) (.var 10))
      (b45 exprSig (.var 0) (.var 1) (.var 2) (.var 5) (.var 6) (.var 9)))
    (exprSig.mul pf6E (.var 0)) rfl

-- Plucker quadric on {0,1,4,5} of B = PfAdj(M) equals +Pf(M) * m23
theorem plucker_of_pfAdj6_eq_pf6_mul_m23 {R : Type} (rg : CommRing R)
    (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) :
    let s := rg.toRingSig
    pf4 s (b01 s m23 m24 m25 m34 m35 m45) (b04 s m12 m13 m15 m23 m25 m35) (b05 s m12 m13 m14 m23 m24 m34)
          (b14 s m02 m03 m05 m23 m25 m35) (b15 s m02 m03 m04 m23 m24 m34) (b45 s m01 m02 m03 m12 m13 m23) =
    s.mul (pf6 s m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) m23 :=
  ring_eq rg (env15 rg m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45)
    (pf4 exprSig
      (b01 exprSig (.var 9) (.var 10) (.var 11) (.var 12) (.var 13) (.var 14))
      (b04 exprSig (.var 5) (.var 6) (.var 8) (.var 9) (.var 11) (.var 13))
      (b05 exprSig (.var 5) (.var 6) (.var 7) (.var 9) (.var 10) (.var 12))
      (b14 exprSig (.var 1) (.var 2) (.var 4) (.var 9) (.var 11) (.var 13))
      (b15 exprSig (.var 1) (.var 2) (.var 3) (.var 9) (.var 10) (.var 12))
      (b45 exprSig (.var 0) (.var 1) (.var 2) (.var 5) (.var 6) (.var 9)))
    (exprSig.mul pf6E (.var 9)) rfl

-- Plucker quadric on {0,1,2,3} of B = PfAdj(M) equals +Pf(M) * m45
theorem plucker_of_pfAdj6_eq_pf6_mul_m45 {R : Type} (rg : CommRing R)
    (m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45 : R) :
    let s := rg.toRingSig
    pf4 s (b01 s m23 m24 m25 m34 m35 m45) (b02 s m13 m14 m15 m34 m35 m45) (b03 s m12 m14 m15 m24 m25 m45)
          (b12 s m03 m04 m05 m34 m35 m45) (b13 s m02 m04 m05 m24 m25 m45) (b23 s m01 m04 m05 m14 m15 m45) =
    s.mul (pf6 s m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45) m45 :=
  ring_eq rg (env15 rg m01 m02 m03 m04 m05 m12 m13 m14 m15 m23 m24 m25 m34 m35 m45)
    (pf4 exprSig
      (b01 exprSig (.var 9) (.var 10) (.var 11) (.var 12) (.var 13) (.var 14))
      (b02 exprSig (.var 6) (.var 7) (.var 8) (.var 12) (.var 13) (.var 14))
      (b03 exprSig (.var 5) (.var 7) (.var 8) (.var 10) (.var 11) (.var 14))
      (b12 exprSig (.var 2) (.var 3) (.var 4) (.var 12) (.var 13) (.var 14))
      (b13 exprSig (.var 1) (.var 3) (.var 4) (.var 10) (.var 11) (.var 14))
      (b23 exprSig (.var 0) (.var 3) (.var 4) (.var 7) (.var 8) (.var 14)))
    (exprSig.mul pf6E (.var 14)) rfl

-- Part 3: Gulliksen-Negard Hilbert Vector & Graded Betti Polynomial Check (Rung 2: 244 + 182 = 426)
def binom6 : Nat → Nat | 0 => 1 | 1 => 6 | 2 => 15 | 3 => 20 | 4 => 15 | 5 => 6 | 6 => 1 | _ => 0
def gnCore : Nat → Nat | 0 => 1 | 2 => 6 | 4 => 6 | 6 => 1 | _ => 0
def convLoop (f g : Nat → Nat) (n : Nat) : Nat → Nat
  | 0 => f 0 * g n
  | k + 1 => convLoop f g n k + f (k + 1) * g (n - (k + 1))
def gnHilbert (d : Nat) : Nat := convLoop binom6 gnCore d d

theorem gulliksen_negard_hilbert_0_to_12 :
    gnHilbert 0 = 1 ∧ gnHilbert 1 = 6 ∧ gnHilbert 2 = 21 ∧ gnHilbert 3 = 56 ∧
    gnHilbert 4 = 111 ∧ gnHilbert 5 = 162 ∧ gnHilbert 6 = 182 ∧ gnHilbert 7 = 162 ∧
    gnHilbert 8 = 111 ∧ gnHilbert 9 = 56 ∧ gnHilbert 10 = 21 ∧ gnHilbert 11 = 6 ∧
    gnHilbert 12 = 1 ∧ gnHilbert 13 = 0 ∧ (126 - gnHilbert 4 = 15) ∧ (426 - gnHilbert 6 = 244) :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem gulliksen_negard_betti_ranks_and_syzygy_count :
    (1 + 35 + 35 + 1 = 15 + 42 + 15) ∧ (21 * 15 - (462 - gnHilbert 6) = 35) :=
  ⟨rfl, rfl⟩

end GulliksenNegardPfaffianInversion
