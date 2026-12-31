/-
  SylvesterWeinsteinHessianPencil.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Sylvester-Weinstein Hessian-Pencil Kernel Bijection
       (`sylvester_weinstein_forward_ker`, `sylvester_weinstein_backward_ker`,
        `sylvester_weinstein_roundtrip_W`, `sylvester_weinstein_roundtrip_X`,
        `sylvester_weinstein_nonzero_lift`).
    2. Quadratic-Extension 2x2 Companion-Matrix Galois Descent Homomorphism
       (`rho2_scalar_diag`, `rho2_galois_trace`, `rho2_add_hom`, `rho2_mul_hom`).
    3. Fano-Plane-Free Higher-Degree & Companion Rigid Thresholds
       (`quadric_112_hilbert_0_to_12`, `quadric_112_rigid_threshold_14`,
        `octic_222_hilbert_0_to_12`, `octic_222_rigid_threshold_5`,
        `companion_pair_rigid_threshold_12`).
-/

namespace SylvesterWeinsteinHessianPencil

theorem sylvester_weinstein_forward_ker {X Y W : Type}
    (H0 : X → Y) (H0_inv : Y → X) (U : W → Y) (V : X → W) (tScale : W → W)
    (hLeftInv : ∀ x : X, H0_inv (H0 x) = x)
    (x : X) (hKerX : H0 x = U (tScale (V x))) :
    V x = V (H0_inv (U (tScale (V x)))) := by
  have h1 : H0_inv (H0 x) = H0_inv (U (tScale (V x))) := congrArg H0_inv hKerX
  rw [hLeftInv x] at h1
  exact congrArg V h1

theorem sylvester_weinstein_backward_ker {X Y W : Type}
    (H0 : X → Y) (H0_inv : Y → X) (U : W → Y) (V : X → W) (tScale : W → W)
    (hRightInv : ∀ y : Y, H0 (H0_inv y) = y)
    (w : W) (hKerW : w = V (H0_inv (U (tScale w)))) :
    H0 (H0_inv (U (tScale w))) = U (tScale (V (H0_inv (U (tScale w))))) := by
  rw [hRightInv (U (tScale w))]
  exact congrArg (fun z => U (tScale z)) hKerW

theorem sylvester_weinstein_roundtrip_W {X Y W : Type}
    (H0_inv : Y → X) (U : W → Y) (V : X → W) (tScale : W → W)
    (w : W) (hKerW : w = V (H0_inv (U (tScale w)))) :
    V (H0_inv (U (tScale w))) = w :=
  Eq.symm hKerW

theorem sylvester_weinstein_roundtrip_X {X Y W : Type}
    (H0 : X → Y) (H0_inv : Y → X) (U : W → Y) (V : X → W) (tScale : W → W)
    (hLeftInv : ∀ x : X, H0_inv (H0 x) = x)
    (x : X) (hKerX : H0 x = U (tScale (V x))) :
    H0_inv (U (tScale (V x))) = x := by
  rw [← hKerX, hLeftInv x]

theorem sylvester_weinstein_nonzero_lift {X Y W : Type}
    (H0_inv : Y → X) (U : W → Y) (V : X → W) (tScale : W → W)
    (zeroX : X) (zeroW : W) (hV0 : V zeroX = zeroW)
    (w : W) (hKerW : w = V (H0_inv (U (tScale w))))
    (hNonzeroW : w ≠ zeroW) :
    H0_inv (U (tScale w)) ≠ zeroX := by
  intro hZero
  have h1 : V (H0_inv (U (tScale w))) = zeroW := by
    rw [hZero, hV0]
  have h2 : w = zeroW := Eq.trans hKerW h1
  exact hNonzeroW h2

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

theorem right_distrib_cr {R : Type} (rg : CommRing R) (a b c : R) :
    rg.mul (rg.add a b) c = rg.add (rg.mul a c) (rg.mul b c) := by
  rw [rg.mul_comm (rg.add a b) c, rg.left_distrib, rg.mul_comm c a, rg.mul_comm c b]

theorem neg_mul_cr {R : Type} (rg : CommRing R) (a b : R) :
    rg.mul (rg.neg a) b = rg.neg (rg.mul a b) := by
  rw [rg.mul_comm (rg.neg a) b, rg.mul_neg, rg.mul_comm b a]

theorem neg_eq_neg_one_mul {R : Type} (rg : CommRing R) (a : R) :
    rg.neg a = rg.mul (rg.neg rg.one) a := by
  rw [neg_mul_cr rg rg.one a, rg.one_mul]

structure Mat2 (R : Type) where
  (m00 m01 m10 m11 : R)

def mat2Add {R : Type} (rg : CommRing R) (A B : Mat2 R) : Mat2 R :=
  ⟨rg.add A.m00 B.m00, rg.add A.m01 B.m01, rg.add A.m10 B.m10, rg.add A.m11 B.m11⟩

def mat2Mul {R : Type} (rg : CommRing R) (A B : Mat2 R) : Mat2 R :=
  ⟨rg.add (rg.mul A.m00 B.m00) (rg.mul A.m01 B.m10),
   rg.add (rg.mul A.m00 B.m01) (rg.mul A.m01 B.m11),
   rg.add (rg.mul A.m10 B.m00) (rg.mul A.m11 B.m10),
   rg.add (rg.mul A.m10 B.m01) (rg.mul A.m11 B.m11)⟩

def mat2Trace {R : Type} (rg : CommRing R) (A : Mat2 R) : R :=
  rg.add A.m00 A.m11

def rho2 {R : Type} (rg : CommRing R) (tau nu a b : R) : Mat2 R :=
  ⟨a, rg.neg (rg.mul nu b), b, rg.add a (rg.mul tau b)⟩

theorem rho2_scalar_diag {R : Type} (rg : CommRing R) (tau nu f : R) :
    rho2 rg tau nu f rg.zero = ⟨f, rg.zero, rg.zero, f⟩ := by
  dsimp [rho2]
  have h1 : rg.neg (rg.mul nu rg.zero) = rg.zero := by
    rw [rg.mul_comm nu rg.zero, rg.zero_mul, neg_eq_neg_one_mul rg rg.zero,
        rg.mul_comm (rg.neg rg.one) rg.zero, rg.zero_mul]
  have h2 : rg.add f (rg.mul tau rg.zero) = f := by
    rw [rg.mul_comm tau rg.zero, rg.zero_mul, rg.add_zero]
  rw [h1, h2]

theorem rho2_galois_trace {R : Type} (rg : CommRing R) (tau nu a b : R) :
    mat2Trace rg (rho2 rg tau nu a b) = rg.add (rg.add a a) (rg.mul tau b) := by
  dsimp [mat2Trace, rho2]
  rw [← rg.add_assoc a a (rg.mul tau b)]

theorem rho2_add_hom {R : Type} (rg : CommRing R) (tau nu a1 b1 a2 b2 : R) :
    rho2 rg tau nu (rg.add a1 a2) (rg.add b1 b2) =
    mat2Add rg (rho2 rg tau nu a1 b1) (rho2 rg tau nu a2 b2) := by
  dsimp [rho2, mat2Add]
  have h01 : rg.neg (rg.mul nu (rg.add b1 b2)) =
      rg.add (rg.neg (rg.mul nu b1)) (rg.neg (rg.mul nu b2)) := by
    rw [rg.left_distrib, neg_eq_neg_one_mul rg (rg.add (rg.mul nu b1) (rg.mul nu b2)),
        rg.left_distrib, ← neg_eq_neg_one_mul rg (rg.mul nu b1),
        ← neg_eq_neg_one_mul rg (rg.mul nu b2)]
  have h11 : rg.add (rg.add a1 a2) (rg.mul tau (rg.add b1 b2)) =
      rg.add (rg.add a1 (rg.mul tau b1)) (rg.add a2 (rg.mul tau b2)) := by
    rw [rg.left_distrib, rg.add_assoc a1 a2 (rg.add (rg.mul tau b1) (rg.mul tau b2)),
        ← rg.add_assoc a2 (rg.mul tau b1) (rg.mul tau b2),
        rg.add_comm a2 (rg.mul tau b1),
        rg.add_assoc (rg.mul tau b1) a2 (rg.mul tau b2),
        ← rg.add_assoc a1 (rg.mul tau b1) (rg.add a2 (rg.mul tau b2))]
  rw [h01, h11]

theorem rho2_mul_hom {R : Type} (rg : CommRing R) (tau nu a1 b1 a2 b2 : R) :
    mat2Mul rg (rho2 rg tau nu a1 b1) (rho2 rg tau nu a2 b2) =
    rho2 rg tau nu
      (rg.add (rg.mul a1 a2) (rg.neg (rg.mul nu (rg.mul b1 b2))))
      (rg.add (rg.add (rg.mul a1 b2) (rg.mul b1 a2)) (rg.mul tau (rg.mul b1 b2))) := by
  dsimp [mat2Mul, rho2]
  have h00 : rg.add (rg.mul a1 a2) (rg.mul (rg.neg (rg.mul nu b1)) b2) =
      rg.add (rg.mul a1 a2) (rg.neg (rg.mul nu (rg.mul b1 b2))) := by
    rw [neg_mul_cr rg (rg.mul nu b1) b2, rg.mul_assoc nu b1 b2]
  have h10 : rg.add (rg.mul b1 a2) (rg.mul (rg.add a1 (rg.mul tau b1)) b2) =
      rg.add (rg.add (rg.mul a1 b2) (rg.mul b1 a2)) (rg.mul tau (rg.mul b1 b2)) := by
    rw [right_distrib_cr rg a1 (rg.mul tau b1) b2, rg.mul_assoc tau b1 b2,
        ← rg.add_assoc (rg.mul b1 a2) (rg.mul a1 b2) (rg.mul tau (rg.mul b1 b2)),
        rg.add_comm (rg.mul b1 a2) (rg.mul a1 b2)]
  have h01 : rg.add (rg.mul a1 (rg.neg (rg.mul nu b2)))
        (rg.mul (rg.neg (rg.mul nu b1)) (rg.add a2 (rg.mul tau b2))) =
      rg.neg (rg.mul nu (rg.add (rg.add (rg.mul a1 b2) (rg.mul b1 a2)) (rg.mul tau (rg.mul b1 b2)))) := by
    rw [rg.mul_neg a1 (rg.mul nu b2),
        rg.mul_comm a1 (rg.mul nu b2), rg.mul_assoc nu b2 a1, rg.mul_comm b2 a1,
        neg_mul_cr rg (rg.mul nu b1) (rg.add a2 (rg.mul tau b2)),
        rg.left_distrib (rg.mul nu b1) a2 (rg.mul tau b2),
        rg.mul_assoc nu b1 a2,
        rg.mul_assoc nu b1 (rg.mul tau b2),
        ← rg.mul_assoc b1 tau b2, rg.mul_comm b1 tau, rg.mul_assoc tau b1 b2,
        neg_eq_neg_one_mul rg (rg.mul nu (rg.mul a1 b2)),
        neg_eq_neg_one_mul rg (rg.add (rg.mul nu (rg.mul b1 a2)) (rg.mul nu (rg.mul tau (rg.mul b1 b2)))),
        ← rg.left_distrib (rg.neg rg.one),
        ← neg_eq_neg_one_mul rg,
        ← rg.add_assoc (rg.mul nu (rg.mul a1 b2)) (rg.mul nu (rg.mul b1 a2)),
        ← rg.left_distrib nu (rg.mul a1 b2) (rg.mul b1 a2),
        ← rg.left_distrib nu (rg.add (rg.mul a1 b2) (rg.mul b1 a2)) (rg.mul tau (rg.mul b1 b2))]
  have h11 : rg.add (rg.mul b1 (rg.neg (rg.mul nu b2)))
        (rg.mul (rg.add a1 (rg.mul tau b1)) (rg.add a2 (rg.mul tau b2))) =
      rg.add (rg.add (rg.mul a1 a2) (rg.neg (rg.mul nu (rg.mul b1 b2))))
        (rg.mul tau (rg.add (rg.add (rg.mul a1 b2) (rg.mul b1 a2)) (rg.mul tau (rg.mul b1 b2)))) := by
    rw [rg.mul_neg b1 (rg.mul nu b2),
        ← rg.mul_assoc b1 nu b2, rg.mul_comm b1 nu, rg.mul_assoc nu b1 b2,
        right_distrib_cr rg a1 (rg.mul tau b1) (rg.add a2 (rg.mul tau b2)),
        rg.left_distrib a1 a2 (rg.mul tau b2),
        rg.left_distrib (rg.mul tau b1) a2 (rg.mul tau b2),
        ← rg.mul_assoc a1 tau b2, rg.mul_comm a1 tau, rg.mul_assoc tau a1 b2,
        rg.mul_assoc tau b1 a2,
        rg.mul_assoc tau b1 (rg.mul tau b2),
        ← rg.mul_assoc b1 tau b2, rg.mul_comm b1 tau, rg.mul_assoc tau b1 b2,
        rg.left_distrib tau (rg.add (rg.mul a1 b2) (rg.mul b1 a2)) (rg.mul tau (rg.mul b1 b2)),
        rg.left_distrib tau (rg.mul a1 b2) (rg.mul b1 a2),
        rg.add_assoc (rg.mul a1 a2) (rg.mul tau (rg.mul a1 b2)),
        ← rg.add_assoc (rg.mul tau (rg.mul a1 b2)) (rg.mul tau (rg.mul b1 a2)),
        ← rg.add_assoc (rg.neg (rg.mul nu (rg.mul b1 b2))) (rg.mul a1 a2),
        rg.add_comm (rg.neg (rg.mul nu (rg.mul b1 b2))) (rg.mul a1 a2),
        rg.add_assoc (rg.mul a1 a2) (rg.neg (rg.mul nu (rg.mul b1 b2)))]
  rw [h00, h01, h10, h11]

def p4 : Nat → Nat | 0 => 1 | 1 => 1 | 2 => 1 | 3 => 1 | 4 => 1 | _ => 0
def p3 : Nat → Nat | 0 => 1 | 1 => 2 | 2 => 2 | 3 => 2 | 4 => 1 | _ => 0

def convLoop (f g : Nat → Nat) (n : Nat) : Nat → Nat
  | 0 => f 0 * g n
  | k + 1 => convLoop f g n k + f (k + 1) * g (n - (k + 1))

def conv (f g : Nat → Nat) (n : Nat) : Nat := convLoop f g n n
def quadric112Hilb (d : Nat) : Nat := conv (conv p4 p4) p3 d
def octic222Hilb (d : Nat) : Nat := conv (conv p3 p3) p3 d

def natLe (a b : Nat) : Prop := ∃ d : Nat, a + d = b
def natLt (a b : Nat) : Prop := ∃ d : Nat, a + 1 + d = b

theorem quadric_112_hilbert_0_to_12 :
    quadric112Hilb 0 = 1 ∧ quadric112Hilb 1 = 4 ∧ quadric112Hilb 2 = 9 ∧
    quadric112Hilb 3 = 16 ∧ quadric112Hilb 4 = 24 ∧ quadric112Hilb 5 = 30 ∧
    quadric112Hilb 6 = 32 ∧ quadric112Hilb 7 = 30 ∧ quadric112Hilb 8 = 24 ∧
    quadric112Hilb 9 = 16 ∧ quadric112Hilb 10 = 9 ∧ quadric112Hilb 11 = 4 ∧
    quadric112Hilb 12 = 1 ∧ quadric112Hilb 13 = 0 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem quadric_112_rigid_threshold_14 :
    (13 * quadric112Hilb 6 = 416) ∧ (14 * quadric112Hilb 6 = 448) ∧
    natLt (13 * quadric112Hilb 6) 426 ∧ natLe 426 (14 * quadric112Hilb 6) ∧
    (426 - 13 * quadric112Hilb 6 = 10) :=
  ⟨rfl, rfl, ⟨9, rfl⟩, ⟨22, rfl⟩, rfl⟩

theorem octic_222_hilbert_0_to_12 :
    octic222Hilb 0 = 1 ∧ octic222Hilb 1 = 6 ∧ octic222Hilb 2 = 18 ∧
    octic222Hilb 3 = 38 ∧ octic222Hilb 4 = 63 ∧ octic222Hilb 5 = 84 ∧
    octic222Hilb 6 = 92 ∧ octic222Hilb 7 = 84 ∧ octic222Hilb 8 = 63 ∧
    octic222Hilb 9 = 38 ∧ octic222Hilb 10 = 18 ∧ octic222Hilb 11 = 6 ∧
    octic222Hilb 12 = 1 ∧ octic222Hilb 13 = 0 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem octic_222_rigid_threshold_5 :
    (4 * octic222Hilb 6 = 368) ∧ (5 * octic222Hilb 6 = 460) ∧
    natLt (4 * octic222Hilb 6) 426 ∧ natLe 426 (5 * octic222Hilb 6) ∧
    (426 - 4 * octic222Hilb 6 = 58) :=
  ⟨rfl, rfl, ⟨57, rfl⟩, ⟨34, rfl⟩, rfl⟩

theorem companion_pair_rigid_threshold_12 :
    (11 * 38 = 418) ∧ (12 * 38 = 456) ∧
    natLt (11 * 38) 426 ∧ natLe 426 (12 * 38) ∧ (426 - 11 * 38 = 8) :=
  ⟨rfl, rfl, ⟨7, rfl⟩, ⟨30, rfl⟩, rfl⟩

end SylvesterWeinsteinHessianPencil
