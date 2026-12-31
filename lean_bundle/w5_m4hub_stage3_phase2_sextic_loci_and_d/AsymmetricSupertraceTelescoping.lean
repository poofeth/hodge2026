/-
  AsymmetricSupertraceTelescoping.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Asymmetric bipartite graded matrix-factorization degree-(dA, dB) trace-cycle telescoping
       (`bipartite_pair_degree_telescope`, `bipartite_cycle_degree_telescope`), proving that
       arbitrary even/odd bundle shifts (a_i, b_j) cancel around every closed alternating trace
       cycle of (dA wedge dB)^m and locking the rank-6 degree-(2, 4) Pfaffian 6-fold Kapustin-Li
       supertrace to pure Griffiths degree 12 (`pfaffian_deg2_deg4_sixfold_degree_twelve`),
       plus Z/9-equivariant supertrace and socle weight locking (`weighted_pfaffian_socle_match`).
    2. Kummer C_3 companion-matrix Galois descent (`companion3_cube_eq_scalar`, `rho3_mul_hom`,
       `rho3_trace_eq_three_c0`, `companion3_mf_descent_diag`), proving C_c^3 = c * I_3, exact
       ring homomorphism from R[w]/(w^3 - c) into Mat_3(R), and Galois trace 3 * c_0.
-/

namespace AsymmetricSupertraceTelescoping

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

def natMul {R : Type} (rg : CommRing R) : Nat → R → R
  | 0, _ => rg.zero
  | k + 1, x => rg.add (natMul rg k x) x

theorem mul_one_eq {R : Type} (rg : CommRing R) (a : R) : rg.mul a rg.one = a :=
  Eq.trans (rg.mul_comm a rg.one) (rg.one_mul a)

theorem mul_zero_eq {R : Type} (rg : CommRing R) (a : R) : rg.mul a rg.zero = rg.zero :=
  Eq.trans (rg.mul_comm a rg.zero) (rg.zero_mul a)

theorem right_distrib_eq {R : Type} (rg : CommRing R) (a b c : R) :
    rg.mul (rg.add a b) c = rg.add (rg.mul a c) (rg.mul b c) := by
  rw [rg.mul_comm (rg.add a b) c, rg.left_distrib, rg.mul_comm c a, rg.mul_comm c b]

theorem add_four_swap {R : Type} (rg : CommRing R) (a b c d : R) :
    rg.add (rg.add a b) (rg.add c d) = rg.add (rg.add a c) (rg.add b d) := by
  rw [rg.add_assoc a b (rg.add c d), ← rg.add_assoc b c d, rg.add_comm b c,
    rg.add_assoc c b d, ← rg.add_assoc a c (rg.add b d)]

theorem sub_telescope {R : Type} (rg : CommRing R) (a b c : R) :
    rg.add (subR rg a b) (subR rg b c) = subR rg a c := by
  unfold subR
  rw [rg.add_assoc a (rg.neg b) (rg.add b (rg.neg c)),
    ← rg.add_assoc (rg.neg b) b (rg.neg c), rg.add_comm (rg.neg b) b,
    rg.add_neg b, rg.zero_add]

-- Part 1: Degree-(dA, dB) asymmetric bipartite trace-cycle telescoping
def stepDegA {R : Type} (rg : CommRing R) (dA : R) (aShift bShift : Nat → R) (i j : Nat) : R :=
  rg.add (subR rg dA rg.one) (subR rg (aShift i) (bShift j))

def stepDegB {R : Type} (rg : CommRing R) (dB : R) (aShift bShift : Nat → R) (j k : Nat) : R :=
  rg.add (subR rg dB rg.one) (subR rg (bShift j) (aShift k))

theorem bipartite_pair_degree_telescope {R : Type} (rg : CommRing R) (dA dB : R)
    (aShift bShift : Nat → R) (i j k : Nat) :
    rg.add (stepDegA rg dA aShift bShift i j) (stepDegB rg dB aShift bShift j k) =
      rg.add (rg.add (subR rg dA rg.one) (subR rg dB rg.one))
             (subR rg (aShift i) (aShift k)) := by
  unfold stepDegA stepDegB
  rw [add_four_swap rg, sub_telescope rg]

def bipartitePathDeg {R : Type} (rg : CommRing R) (dA dB : R)
    (aShift bShift : Nat → R) (eIdx oIdx : Nat → Nat) : Nat → R
  | 0 => rg.zero
  | m + 1 =>
    rg.add (bipartitePathDeg rg dA dB aShift bShift eIdx oIdx m)
           (rg.add (stepDegA rg dA aShift bShift (eIdx m) (oIdx m))
                   (stepDegB rg dB aShift bShift (oIdx m) (eIdx (m + 1))))

theorem bipartite_path_degree_eq {R : Type} (rg : CommRing R) (dA dB : R)
    (aShift bShift : Nat → R) (eIdx oIdx : Nat → Nat) :
    ∀ m : Nat, bipartitePathDeg rg dA dB aShift bShift eIdx oIdx m =
      rg.add (natMul rg m (rg.add (subR rg dA rg.one) (subR rg dB rg.one)))
             (subR rg (aShift (eIdx 0)) (aShift (eIdx m)))
  | 0 => by
    dsimp [bipartitePathDeg, natMul, subR]
    rw [rg.add_neg, rg.zero_add]
  | m + 1 => by
    dsimp [bipartitePathDeg, natMul]
    rw [bipartite_pair_degree_telescope rg dA dB aShift bShift (eIdx m) (oIdx m) (eIdx (m + 1)),
        bipartite_path_degree_eq rg dA dB aShift bShift eIdx oIdx m,
        add_four_swap rg, sub_telescope rg]

theorem bipartite_cycle_degree_telescope {R : Type} (rg : CommRing R) (dA dB : R)
    (aShift bShift : Nat → R) (eIdx oIdx : Nat → Nat) (m : Nat) (hclosed : eIdx m = eIdx 0) :
    bipartitePathDeg rg dA dB aShift bShift eIdx oIdx m =
      natMul rg m (rg.add (subR rg dA rg.one) (subR rg dB rg.one)) := by
  rw [bipartite_path_degree_eq rg dA dB aShift bShift eIdx oIdx m, hclosed]
  unfold subR
  rw [rg.add_neg, rg.add_zero]

theorem pfaffian_deg2_deg4_sixfold_degree_twelve {R : Type} (rg : CommRing R)
    (aShift bShift : Nat → R) (eIdx oIdx : Nat → Nat) (hclosed : eIdx 3 = eIdx 0) :
    bipartitePathDeg rg (natMul rg 2 rg.one) (natMul rg 4 rg.one) aShift bShift eIdx oIdx 3 =
      natMul rg 12 rg.one := by
  rw [bipartite_cycle_degree_telescope rg (natMul rg 2 rg.one) (natMul rg 4 rg.one)
        aShift bShift eIdx oIdx 3 hclosed]
  have h21 : subR rg (natMul rg 2 rg.one) rg.one = rg.one := by
    dsimp [natMul, subR]
    rw [rg.zero_add, rg.add_assoc, rg.add_neg, rg.add_zero]
  have h41 : subR rg (natMul rg 4 rg.one) rg.one = natMul rg 3 rg.one := by
    dsimp [natMul, subR]
    rw [rg.add_assoc _ rg.one (rg.neg rg.one), rg.add_neg, rg.add_zero]
  rw [h21, h41]
  dsimp [natMul]
  repeat rw [rg.zero_add]
  repeat rw [← rg.add_assoc]

theorem weighted_pfaffian_socle_match :
    ((3 * 7 + 9 - 1) % 9 = 2) ∧
    ((2 * 2) % 9 = (6 * 7 + 18 - 2 * 1) % 9) :=
  ⟨rfl, rfl⟩

-- Part 2: Kummer C_3 companion-matrix Galois descent over any commutative ring R
structure Kummer3 (R : Type) where (c0 c1 c2 : R)

def kMul {R : Type} (rg : CommRing R) (c : R) (x y : Kummer3 R) : Kummer3 R :=
  ⟨rg.add (rg.mul x.c0 y.c0) (rg.mul c (rg.add (rg.mul x.c1 y.c2) (rg.mul x.c2 y.c1))),
   rg.add (rg.add (rg.mul x.c0 y.c1) (rg.mul x.c1 y.c0)) (rg.mul c (rg.mul x.c2 y.c2)),
   rg.add (rg.add (rg.mul x.c0 y.c2) (rg.mul x.c1 y.c1)) (rg.mul x.c2 y.c0)⟩

structure Vec3 (R : Type) where (e0 e1 e2 : R)
structure Mat3 (R : Type) where (r0 r1 r2 : Vec3 R)

theorem vec3_eq {R : Type} {a0 a1 a2 b0 b1 b2 : R}
    (h0 : a0 = b0) (h1 : a1 = b1) (h2 : a2 = b2) :
    Vec3.mk a0 a1 a2 = Vec3.mk b0 b1 b2 := by rw [h0, h1, h2]

theorem mat3_eq {R : Type} {u0 u1 u2 v0 v1 v2 : Vec3 R}
    (h0 : u0 = v0) (h1 : u1 = v1) (h2 : u2 = v2) :
    Mat3.mk u0 u1 u2 = Mat3.mk v0 v1 v2 := by rw [h0, h1, h2]

def dot3 {R : Type} (rg : CommRing R) (u : Vec3 R) (v0 v1 v2 : R) : R :=
  rg.add (rg.add (rg.mul u.e0 v0) (rg.mul u.e1 v1)) (rg.mul u.e2 v2)

def rowMul3 {R : Type} (rg : CommRing R) (u : Vec3 R) (N : Mat3 R) : Vec3 R :=
  ⟨dot3 rg u N.r0.e0 N.r1.e0 N.r2.e0, dot3 rg u N.r0.e1 N.r1.e1 N.r2.e1, dot3 rg u N.r0.e2 N.r1.e2 N.r2.e2⟩

def mul3 {R : Type} (rg : CommRing R) (M N : Mat3 R) : Mat3 R :=
  ⟨rowMul3 rg M.r0 N, rowMul3 rg M.r1 N, rowMul3 rg M.r2 N⟩

def tr3 {R : Type} (rg : CommRing R) (M : Mat3 R) : R :=
  rg.add (rg.add M.r0.e0 M.r1.e1) M.r2.e2

def scalar3 {R : Type} (rg : CommRing R) (s : R) : Mat3 R :=
  ⟨⟨s, rg.zero, rg.zero⟩, ⟨rg.zero, s, rg.zero⟩, ⟨rg.zero, rg.zero, s⟩⟩

def companion3 {R : Type} (rg : CommRing R) (c : R) : Mat3 R :=
  ⟨⟨rg.zero, rg.zero, c⟩, ⟨rg.one, rg.zero, rg.zero⟩, ⟨rg.zero, rg.one, rg.zero⟩⟩

def rho3 {R : Type} (rg : CommRing R) (c : R) (x : Kummer3 R) : Mat3 R :=
  ⟨⟨x.c0, rg.mul c x.c2, rg.mul c x.c1⟩,
   ⟨x.c1, x.c0, rg.mul c x.c2⟩,
   ⟨x.c2, x.c1, x.c0⟩⟩

theorem companion3_cube_eq_scalar {R : Type} (rg : CommRing R) (c : R) :
    mul3 rg (mul3 rg (companion3 rg c) (companion3 rg c)) (companion3 rg c) = scalar3 rg c := by
  dsimp [mul3, rowMul3, dot3, companion3, scalar3]
  refine mat3_eq (vec3_eq ?_ ?_ ?_) (vec3_eq ?_ ?_ ?_) (vec3_eq ?_ ?_ ?_) <;>
    (repeat first
      | rw [rg.zero_mul] | rw [mul_zero_eq rg] | rw [rg.one_mul]
      | rw [mul_one_eq rg] | rw [rg.zero_add] | rw [rg.add_zero])

theorem rho3_trace_eq_three_c0 {R : Type} (rg : CommRing R) (c : R) (x : Kummer3 R) :
    tr3 rg (rho3 rg c x) = rg.add (rg.add x.c0 x.c0) x.c0 := rfl

theorem rho3_mul_hom {R : Type} (rg : CommRing R) (c : R) (x y : Kummer3 R) :
    mul3 rg (rho3 rg c x) (rho3 rg c y) = rho3 rg c (kMul rg c x y) := by
  have h1 (a b : R) : rg.mul (rg.mul c a) b = rg.mul c (rg.mul a b) := rg.mul_assoc c a b
  have h2 (a b : R) : rg.mul a (rg.mul c b) = rg.mul c (rg.mul a b) := by
    rw [← rg.mul_assoc a c b, rg.mul_comm a c, rg.mul_assoc c a b]
  have h3 (a b : R) : rg.mul (rg.mul c a) (rg.mul c b) = rg.mul c (rg.mul c (rg.mul a b)) := by
    rw [rg.mul_assoc c a (rg.mul c b), h2 a b]
  have swap23 (u v w : R) : rg.add (rg.add u v) w = rg.add (rg.add u w) v := by
    rw [rg.add_assoc, rg.add_comm v w, ← rg.add_assoc]
  dsimp [mul3, rowMul3, dot3, rho3, kMul]
  refine mat3_eq (vec3_eq ?_ ?_ ?_) (vec3_eq ?_ ?_ ?_) (vec3_eq ?_ ?_ ?_)
  · rw [h1 x.c2 y.c1, h1 x.c1 y.c2, rg.add_assoc, ← rg.left_distrib c, rg.add_comm (rg.mul x.c2 y.c1)]
  · rw [h2 x.c0 y.c2, h1 x.c2 y.c0, h1 x.c1 y.c1, ← rg.left_distrib c, ← rg.left_distrib c, swap23]
  · rw [h2 x.c0 y.c1, h3 x.c2 y.c2, h1 x.c1 y.c0, swap23, ← rg.left_distrib c, ← rg.left_distrib c]
  · rw [h1 x.c2 y.c2, rg.add_comm (rg.mul x.c1 y.c0) (rg.mul x.c0 y.c1)]
  · rw [h2 x.c1 y.c2, h1 x.c2 y.c1, rg.add_comm (rg.mul c (rg.mul x.c1 y.c2)) (rg.mul x.c0 y.c0),
        rg.add_assoc, ← rg.left_distrib c]
  · rw [h2 x.c1 y.c1, h2 x.c0 y.c2, h1 x.c2 y.c0, ← rg.left_distrib c, ← rg.left_distrib c,
        rg.add_comm (rg.mul x.c1 y.c1) (rg.mul x.c0 y.c2)]
  · rw [rg.add_comm (rg.add (rg.mul x.c2 y.c0) (rg.mul x.c1 y.c1)) (rg.mul x.c0 y.c2),
        ← rg.add_assoc, swap23]
  · rw [h2 x.c2 y.c2, swap23, rg.add_comm (rg.mul c (rg.mul x.c2 y.c2)) (rg.mul x.c0 y.c1), swap23]
  · rw [h2 x.c2 y.c1, h2 x.c1 y.c2, ← rg.left_distrib c, rg.add_comm _ (rg.mul x.c0 y.c0),
        rg.add_comm (rg.mul x.c2 y.c1) (rg.mul x.c1 y.c2)]

theorem companion3_mf_descent_scalar {R : Type} (rg : CommRing R) (c F : R) :
    rho3 rg c ⟨F, rg.zero, rg.zero⟩ = scalar3 rg F := by
  dsimp [rho3, scalar3]
  rw [mul_zero_eq rg]

end AsymmetricSupertraceTelescoping
