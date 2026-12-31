/-
  KoszulJacobianSupertrace.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Explicit 8x8 rank-4 Koszul matrix factorization Q = [[0, A], [B, 0]] of
       F = f1*g1 + f2*g2 + f3*g3 over any commutative ring R (`koszul4_AB_eq_F_id`,
       `koszul4_BA_eq_F_id`), plus parity shift Q[1] (`parity_shift_flips_supertrace`).
    2. Clifford-Koszul 6-operator exterior supertrace on R^4 (+) R^4
       (`koszul_sixfold_ordered_supertrace_neg_one`): STr(psi1 bar1 psi2 bar2 psi3 bar3) = -1.
    3. Exact algebraic factorization along Long's sextic Hodge curve
       a(s) = (1 - s^2)/2, b(s) = -i*(1 - s^2)/(2*s) (`long_hodge_curve_plane_factorization`).
-/

namespace KoszulJacobianSupertrace

structure CommRing (R : Type) where
  (zero one : R)
  (add mul : R → R → R)
  (neg : R → R)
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
  mul_neg   : ∀ a b, mul a (neg b) = neg (mul a b)

def subR {R : Type} (rg : CommRing R) (a b : R) : R := rg.add a (rg.neg b)

theorem mul_one_eq {R : Type} (rg : CommRing R) (a : R) : rg.mul a rg.one = a :=
  Eq.trans (rg.mul_comm a rg.one) (rg.one_mul a)

theorem mul_zero_eq {R : Type} (rg : CommRing R) (a : R) : rg.mul a rg.zero = rg.zero :=
  Eq.trans (rg.mul_comm a rg.zero) (rg.zero_mul a)

theorem neg_mul_eq {R : Type} (rg : CommRing R) (a b : R) : rg.mul (rg.neg a) b = rg.neg (rg.mul a b) :=
  Eq.trans (rg.mul_comm (rg.neg a) b) (Eq.trans (rg.mul_neg b a) (congrArg rg.neg (rg.mul_comm b a)))

theorem right_distrib_eq {R : Type} (rg : CommRing R) (a b c : R) :
    rg.mul (rg.add a b) c = rg.add (rg.mul a c) (rg.mul b c) := by
  rw [rg.mul_comm (rg.add a b) c, rg.left_distrib, rg.mul_comm c a, rg.mul_comm c b]

theorem neg_zero_eq {R : Type} (rg : CommRing R) : rg.neg rg.zero = rg.zero :=
  Eq.trans (Eq.symm (rg.zero_add (rg.neg rg.zero))) (rg.add_neg rg.zero)

theorem neg_neg_eq {R : Type} (rg : CommRing R) (a : R) : rg.neg (rg.neg a) = a := by
  have h1 : rg.add (rg.add (rg.neg (rg.neg a)) (rg.neg a)) a = rg.add rg.zero a :=
    congrArg (fun t => rg.add t a) (Eq.trans (rg.add_comm _ _) (rg.add_neg (rg.neg a)))
  rw [rg.add_assoc, rg.add_comm (rg.neg a) a, rg.add_neg, rg.add_zero, rg.zero_add] at h1
  exact h1

theorem add_four_swap {R : Type} (rg : CommRing R) (a b c d : R) :
    rg.add (rg.add a b) (rg.add c d) = rg.add (rg.add a c) (rg.add b d) := by
  rw [rg.add_assoc a b (rg.add c d), ← rg.add_assoc b c d, rg.add_comm b c,
    rg.add_assoc c b d, ← rg.add_assoc a c (rg.add b d)]

theorem neg_add_eq {R : Type} (rg : CommRing R) (x y : R) :
    rg.neg (rg.add x y) = rg.add (rg.neg x) (rg.neg y) := by
  have hsum : rg.add (rg.add x y) (rg.add (rg.neg x) (rg.neg y)) = rg.zero := by
    rw [add_four_swap rg x y (rg.neg x) (rg.neg y), rg.add_neg, rg.add_neg, rg.zero_add]
  have hu := congrArg (rg.add (rg.neg (rg.add x y))) hsum
  rw [← rg.add_assoc, rg.add_comm (rg.neg (rg.add x y)) (rg.add x y), rg.add_neg,
    rg.zero_add, rg.add_zero] at hu
  exact Eq.symm hu

-- Part 1: Explicit 4x4 Koszul Matrices A(f,g), B(f,g) via pure single-constructor structures
structure Vec4 (R : Type) where
  (e0 e1 e2 e3 : R)

structure Mat4 (R : Type) where
  (r0 r1 r2 r3 : Vec4 R)

theorem vec4_eq {R : Type} {a0 a1 a2 a3 b0 b1 b2 b3 : R}
    (h0 : a0 = b0) (h1 : a1 = b1) (h2 : a2 = b2) (h3 : a3 = b3) :
    Vec4.mk a0 a1 a2 a3 = Vec4.mk b0 b1 b2 b3 := by
  rw [h0, h1, h2, h3]

theorem mat4_eq {R : Type} {u0 u1 u2 u3 v0 v1 v2 v3 : Vec4 R}
    (h0 : u0 = v0) (h1 : u1 = v1) (h2 : u2 = v2) (h3 : u3 = v3) :
    Mat4.mk u0 u1 u2 u3 = Mat4.mk v0 v1 v2 v3 := by
  rw [h0, h1, h2, h3]

def dot4 {R : Type} (rg : CommRing R) (u : Vec4 R) (v0 v1 v2 v3 : R) : R :=
  rg.add (rg.add (rg.mul u.e0 v0) (rg.mul u.e1 v1)) (rg.add (rg.mul u.e2 v2) (rg.mul u.e3 v3))

def rowMul4 {R : Type} (rg : CommRing R) (u : Vec4 R) (N : Mat4 R) : Vec4 R :=
  ⟨dot4 rg u N.r0.e0 N.r1.e0 N.r2.e0 N.r3.e0,
   dot4 rg u N.r0.e1 N.r1.e1 N.r2.e1 N.r3.e1,
   dot4 rg u N.r0.e2 N.r1.e2 N.r2.e2 N.r3.e2,
   dot4 rg u N.r0.e3 N.r1.e3 N.r2.e3 N.r3.e3⟩

def mul4 {R : Type} (rg : CommRing R) (M N : Mat4 R) : Mat4 R :=
  ⟨rowMul4 rg M.r0 N, rowMul4 rg M.r1 N, rowMul4 rg M.r2 N, rowMul4 rg M.r3 N⟩

def tr4 {R : Type} (rg : CommRing R) (M : Mat4 R) : R :=
  rg.add (rg.add M.r0.e0 M.r1.e1) (rg.add M.r2.e2 M.r3.e3)

def scalar4 {R : Type} (rg : CommRing R) (s : R) : Mat4 R :=
  ⟨⟨s, rg.zero, rg.zero, rg.zero⟩,
   ⟨rg.zero, s, rg.zero, rg.zero⟩,
   ⟨rg.zero, rg.zero, s, rg.zero⟩,
   ⟨rg.zero, rg.zero, rg.zero, s⟩⟩

def koszulA {R : Type} (rg : CommRing R) (f1 f2 f3 g1 g2 g3 : R) : Mat4 R :=
  ⟨⟨rg.zero, g1, g2, g3⟩,
   ⟨g1, rg.zero, rg.neg f3, f2⟩,
   ⟨g2, f3, rg.zero, rg.neg f1⟩,
   ⟨g3, rg.neg f2, f1, rg.zero⟩⟩

def koszulB {R : Type} (rg : CommRing R) (f1 f2 f3 g1 g2 g3 : R) : Mat4 R :=
  ⟨⟨rg.zero, f1, f2, f3⟩,
   ⟨f1, rg.zero, g3, rg.neg g2⟩,
   ⟨f2, rg.neg g3, rg.zero, g1⟩,
   ⟨f3, g2, rg.neg g1, rg.zero⟩⟩

def sumFG {R : Type} (rg : CommRing R) (f1 f2 f3 g1 g2 g3 : R) : R :=
  rg.add (rg.add (rg.mul f1 g1) (rg.mul f2 g2)) (rg.mul f3 g3)

theorem cancel_pos_neg {R : Type} (rg : CommRing R) (x y : R) :
    rg.add (rg.mul x y) (rg.neg (rg.mul y x)) = rg.zero := by
  rw [rg.mul_comm y x, rg.add_neg]

theorem cancel_neg_pos {R : Type} (rg : CommRing R) (x y : R) :
    rg.add (rg.neg (rg.mul x y)) (rg.mul y x) = rg.zero := by
  rw [rg.mul_comm y x, rg.add_comm, rg.add_neg]

theorem rot_312 {R : Type} (rg : CommRing R) (a b c : R) :
    rg.add (rg.add b c) a = rg.add (rg.add a b) c := by
  rw [rg.add_comm (rg.add b c) a, ← rg.add_assoc]

theorem koszul4_AB_eq_F_id {R : Type} (rg : CommRing R) (f1 f2 f3 g1 g2 g3 : R) :
    mul4 rg (koszulA rg f1 f2 f3 g1 g2 g3) (koszulB rg f1 f2 f3 g1 g2 g3) =
      scalar4 rg (sumFG rg f1 f2 f3 g1 g2 g3) := by
  dsimp [mul4, rowMul4, dot4, koszulA, koszulB, scalar4, sumFG]
  refine (mat4_eq (vec4_eq ?_ ?_ ?_ ?_) (vec4_eq ?_ ?_ ?_ ?_)
                  (vec4_eq ?_ ?_ ?_ ?_) (vec4_eq ?_ ?_ ?_ ?_)) <;>
    (repeat first
      | rw [rg.zero_mul] | rw [mul_zero_eq rg] | rw [rg.zero_add] | rw [rg.add_zero]
      | rw [rg.mul_neg] | rw [neg_mul_eq rg] | rw [neg_neg_eq rg] | rw [neg_zero_eq rg]) <;>
    (try first | exact cancel_pos_neg rg _ _ | exact cancel_neg_pos rg _ _)
  · rw [rg.mul_comm g1 f1, rg.mul_comm g2 f2, rg.mul_comm g3 f3, ← rg.add_assoc]
  · rw [rg.mul_comm g1 f1, rg.add_comm (rg.mul f3 g3) (rg.mul f2 g2), ← rg.add_assoc]
  · rw [rg.mul_comm g2 f2]; exact rot_312 rg (rg.mul f1 g1) (rg.mul f2 g2) (rg.mul f3 g3)
  · rw [rg.mul_comm g3 f3, rg.add_comm (rg.mul f3 g3) (rg.mul f2 g2)]
    exact rot_312 rg (rg.mul f1 g1) (rg.mul f2 g2) (rg.mul f3 g3)

theorem koszul4_BA_eq_F_id {R : Type} (rg : CommRing R) (f1 f2 f3 g1 g2 g3 : R) :
    mul4 rg (koszulB rg f1 f2 f3 g1 g2 g3) (koszulA rg f1 f2 f3 g1 g2 g3) =
      scalar4 rg (sumFG rg f1 f2 f3 g1 g2 g3) := by
  dsimp [mul4, rowMul4, dot4, koszulA, koszulB, scalar4, sumFG]
  refine (mat4_eq (vec4_eq ?_ ?_ ?_ ?_) (vec4_eq ?_ ?_ ?_ ?_)
                  (vec4_eq ?_ ?_ ?_ ?_) (vec4_eq ?_ ?_ ?_ ?_)) <;>
    (repeat first
      | rw [rg.zero_mul] | rw [mul_zero_eq rg] | rw [rg.zero_add] | rw [rg.add_zero]
      | rw [rg.mul_neg] | rw [neg_mul_eq rg] | rw [neg_neg_eq rg] | rw [neg_zero_eq rg]) <;>
    (try first | exact cancel_pos_neg rg _ _ | exact cancel_neg_pos rg _ _)
  · rw [← rg.add_assoc]
  · rw [rg.mul_comm g3 f3, rg.mul_comm g2 f2, rg.add_comm (rg.mul f3 g3) (rg.mul f2 g2), ← rg.add_assoc]
  · rw [rg.mul_comm g3 f3, rg.mul_comm g1 f1]; exact rot_312 rg (rg.mul f1 g1) (rg.mul f2 g2) (rg.mul f3 g3)
  · rw [rg.mul_comm g2 f2, rg.mul_comm g1 f1, rg.add_comm (rg.mul f3 g3) (rg.mul f2 g2)]
    exact rot_312 rg (rg.mul f1 g1) (rg.mul f2 g2) (rg.mul f3 g3)

theorem parity_shift_flips_supertrace {R : Type} (rg : CommRing R) (E0 E1 : Mat4 R) :
    subR rg (tr4 rg E1) (tr4 rg E0) = rg.neg (subR rg (tr4 rg E0) (tr4 rg E1)) := by
  unfold subR
  rw [neg_add_eq rg, neg_neg_eq rg, rg.add_comm]

-- Part 2: 6-fold Clifford-Koszul supertrace STr(psi1 bar1 psi2 bar2 psi3 bar3) = -1
def psiA1 {R : Type} (rg : CommRing R) : Mat4 R := koszulA rg rg.one rg.zero rg.zero rg.zero rg.zero rg.zero
def psiB1 {R : Type} (rg : CommRing R) : Mat4 R := koszulB rg rg.one rg.zero rg.zero rg.zero rg.zero rg.zero
def barA1 {R : Type} (rg : CommRing R) : Mat4 R := koszulA rg rg.zero rg.zero rg.zero rg.one rg.zero rg.zero
def barB1 {R : Type} (rg : CommRing R) : Mat4 R := koszulB rg rg.zero rg.zero rg.zero rg.one rg.zero rg.zero
def psiA2 {R : Type} (rg : CommRing R) : Mat4 R := koszulA rg rg.zero rg.one rg.zero rg.zero rg.zero rg.zero
def psiB2 {R : Type} (rg : CommRing R) : Mat4 R := koszulB rg rg.zero rg.one rg.zero rg.zero rg.zero rg.zero
def barA2 {R : Type} (rg : CommRing R) : Mat4 R := koszulA rg rg.zero rg.zero rg.zero rg.zero rg.one rg.zero
def barB2 {R : Type} (rg : CommRing R) : Mat4 R := koszulB rg rg.zero rg.zero rg.zero rg.zero rg.one rg.zero
def psiA3 {R : Type} (rg : CommRing R) : Mat4 R := koszulA rg rg.zero rg.zero rg.one rg.zero rg.zero rg.zero
def psiB3 {R : Type} (rg : CommRing R) : Mat4 R := koszulB rg rg.zero rg.zero rg.one rg.zero rg.zero rg.zero
def barA3 {R : Type} (rg : CommRing R) : Mat4 R := koszulA rg rg.zero rg.zero rg.zero rg.zero rg.zero rg.one
def barB3 {R : Type} (rg : CommRing R) : Mat4 R := koszulB rg rg.zero rg.zero rg.zero rg.zero rg.zero rg.one

theorem koszul_sixfold_ordered_supertrace_neg_one {R : Type} (rg : CommRing R) :
    subR rg
      (tr4 rg (mul4 rg (mul4 rg (mul4 rg (psiA1 rg) (barB1 rg)) (mul4 rg (psiA2 rg) (barB2 rg)))
                       (mul4 rg (psiA3 rg) (barB3 rg))))
      (tr4 rg (mul4 rg (mul4 rg (mul4 rg (psiB1 rg) (barA1 rg)) (mul4 rg (psiB2 rg) (barA2 rg)))
                       (mul4 rg (psiB3 rg) (barA3 rg)))) = rg.neg rg.one := by
  dsimp [subR, tr4, mul4, rowMul4, dot4, psiA1, psiB1, barA1, barB1, psiA2, psiB2, barA2, barB2,
    psiA3, psiB3, barA3, barB3, koszulA, koszulB]
  repeat rw [neg_zero_eq rg]
  repeat first
    | rw [rg.zero_mul] | rw [mul_zero_eq rg] | rw [rg.one_mul]
    | rw [mul_one_eq rg] | rw [rg.zero_add] | rw [rg.add_zero]

-- Part 3: Exact Hodge-curve polynomial factorization enabling Family I deformed 2-planes
theorem long_hodge_curve_plane_factorization {R : Type} (rg : CommRing R) (i_u : R)
    (hi : rg.mul i_u i_u = rg.neg rg.one) (s X Y Z : R) :
    rg.mul (rg.add (rg.mul s Z) (rg.mul i_u (rg.mul (rg.mul s s) X)))
           (subR rg (subR rg (rg.mul s Z) (rg.mul i_u X))
                    (rg.mul i_u (rg.mul (subR rg rg.one (rg.mul s s)) Y))) =
    subR rg
      (rg.mul (rg.mul s s)
              (rg.add (rg.add (rg.mul X X) (rg.mul Z Z))
                      (rg.mul (subR rg rg.one (rg.mul s s)) (rg.mul X Y))))
      (rg.mul i_u (rg.mul s (rg.mul (subR rg rg.one (rg.mul s s))
                                    (rg.mul (rg.add X Y) Z)))) := by
  have hL1 : rg.mul (rg.mul i_u (rg.mul (rg.mul s s) X)) (rg.neg (rg.mul i_u X)) =
      rg.mul (rg.mul s s) (rg.mul X X) := by
    rw [rg.mul_neg, ← rg.mul_assoc, rg.mul_assoc i_u (rg.mul (rg.mul s s) X) i_u,
      rg.mul_comm (rg.mul (rg.mul s s) X) i_u, ← rg.mul_assoc i_u i_u, hi,
      neg_mul_eq rg, neg_mul_eq rg, neg_neg_eq rg, rg.one_mul, rg.mul_assoc (rg.mul s s) X X]
  have hL2 : ∀ D : R, rg.mul (rg.mul i_u (rg.mul (rg.mul s s) X)) (rg.neg (rg.mul i_u (rg.mul D Y))) =
      rg.mul (rg.mul s s) (rg.mul D (rg.mul X Y)) := by
    intro D
    rw [rg.mul_neg, ← rg.mul_assoc, rg.mul_assoc i_u (rg.mul (rg.mul s s) X) i_u,
      rg.mul_comm (rg.mul (rg.mul s s) X) i_u, ← rg.mul_assoc i_u i_u, hi,
      neg_mul_eq rg, neg_mul_eq rg, neg_neg_eq rg, rg.one_mul, rg.mul_assoc (rg.mul s s) X _,
      rg.mul_comm X (rg.mul D Y), rg.mul_assoc D Y X, rg.mul_comm Y X]
  have hZZ : rg.mul (rg.mul s Z) (rg.mul s Z) = rg.mul (rg.mul s s) (rg.mul Z Z) := by
    rw [rg.mul_assoc s Z (rg.mul s Z), ← rg.mul_assoc Z s Z, rg.mul_comm Z s,
      rg.mul_assoc s Z Z, ← rg.mul_assoc s s (rg.mul Z Z)]
  have hXZ1 : rg.mul (rg.mul s Z) (rg.neg (rg.mul i_u X)) =
      rg.neg (rg.mul i_u (rg.mul s (rg.mul X Z))) := by
    rw [rg.mul_neg, rg.mul_comm (rg.mul s Z) (rg.mul i_u X), rg.mul_assoc i_u X (rg.mul s Z),
      ← rg.mul_assoc X s Z, rg.mul_comm X s, rg.mul_assoc s X Z]
  have hXZ2 : rg.mul (rg.mul i_u (rg.mul (rg.mul s s) X)) (rg.mul s Z) =
      rg.mul i_u (rg.mul s (rg.mul (rg.mul s s) (rg.mul X Z))) := by
    rw [rg.mul_assoc i_u _ (rg.mul s Z), rg.mul_assoc (rg.mul s s) X (rg.mul s Z),
      ← rg.mul_assoc X s Z, rg.mul_comm X s, rg.mul_assoc s X Z,
      ← rg.mul_assoc (rg.mul s s) s (rg.mul X Z), rg.mul_comm (rg.mul s s) s, rg.mul_assoc s (rg.mul s s)]
  have hYZ : ∀ D : R, rg.mul (rg.mul s Z) (rg.neg (rg.mul i_u (rg.mul D Y))) =
      rg.neg (rg.mul i_u (rg.mul s (rg.mul D (rg.mul Y Z)))) := by
    intro D
    rw [rg.mul_neg, rg.mul_comm (rg.mul s Z), rg.mul_assoc i_u _ (rg.mul s Z),
      rg.mul_assoc D Y (rg.mul s Z), ← rg.mul_assoc Y s Z, rg.mul_comm Y s,
      rg.mul_assoc s Y Z, ← rg.mul_assoc D s (rg.mul Y Z), rg.mul_comm D s, rg.mul_assoc s D (rg.mul Y Z)]
  rw [show subR rg (subR rg (rg.mul s Z) (rg.mul i_u X))
        (rg.mul i_u (rg.mul (subR rg rg.one (rg.mul s s)) Y)) =
        rg.add (rg.add (rg.mul s Z) (rg.neg (rg.mul i_u X)))
               (rg.neg (rg.mul i_u (rg.mul (subR rg rg.one (rg.mul s s)) Y))) from rfl]
  rw [rg.left_distrib _ (rg.add (rg.mul s Z) (rg.neg (rg.mul i_u X))) _,
      right_distrib_eq rg (rg.mul s Z) (rg.mul i_u (rg.mul (rg.mul s s) X))
        (rg.add (rg.mul s Z) (rg.neg (rg.mul i_u X))),
      rg.left_distrib (rg.mul s Z) (rg.mul s Z) (rg.neg (rg.mul i_u X)),
      rg.left_distrib (rg.mul i_u (rg.mul (rg.mul s s) X)) (rg.mul s Z) (rg.neg (rg.mul i_u X)),
      right_distrib_eq rg (rg.mul s Z) (rg.mul i_u (rg.mul (rg.mul s s) X))
        (rg.neg (rg.mul i_u (rg.mul (subR rg rg.one (rg.mul s s)) Y))),
      hZZ, hXZ1, hXZ2, hL1, hYZ (subR rg rg.one (rg.mul s s)), hL2 (subR rg rg.one (rg.mul s s))]
  unfold subR
  rw [rg.left_distrib (rg.mul s s), rg.left_distrib (rg.mul s s),
    right_distrib_eq rg X Y Z, rg.left_distrib _ (rg.mul X Z) (rg.mul Y Z),
    rg.left_distrib s, rg.left_distrib i_u, neg_add_eq rg,
    right_distrib_eq rg rg.one (rg.neg (rg.mul s s)) (rg.mul X Z), rg.one_mul,
    neg_mul_eq rg (rg.mul s s) (rg.mul X Z), rg.left_distrib s, rg.left_distrib i_u,
    neg_add_eq rg, rg.mul_neg, rg.mul_neg, neg_neg_eq rg]
  have hreord : ∀ (p2 m1 m2 x2 m3 xy : R),
      rg.add (rg.add (rg.add p2 m1) (rg.add m2 x2)) (rg.add m3 xy) =
      rg.add (rg.add (rg.add x2 p2) xy) (rg.add (rg.add m1 m2) m3) := by
    intro p2 m1 m2 x2 m3 xy
    rw [rg.add_comm m2 x2, add_four_swap rg p2 m1 x2 m2, rg.add_comm p2 x2,
      rg.add_comm m3 xy, add_four_swap rg (rg.add x2 p2) (rg.add m1 m2) xy m3]
  exact hreord _ _ _ _ _ _

end KoszulJacobianSupertrace
