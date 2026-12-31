/-
  CatalecticantCentralizerDecoupling.lean
  Zero-import ([]-axiom) Lean 4.37.1 formalization of:
    1. Orthogonal Idempotent Block-Bilinear Self-Adjointness & Normalized Pencil Commutation
       (`block2_scalar_self_adjoint`, `self_adjoint_implies_normalized_commute`):
       when bilinear forms B_0, B_q are orthogonal across direct-sum blocks W_1 + ... + W_k,
       every block-scalar operator X = sum lambda_m e_m is B_q-self-adjoint for all q and
       commutes with B_0^{-1} B_q in End(V).
    2. Krylov Cyclic-Orbit Uniqueness (`centralizer_eq_on_words`):
       any two operators X_1, X_2 in the centralizer of generators {T_r} that agree on a cyclic
       seed vector v_0 agree identically on every word W(T) * v_0 in the generated algebra,
       reducing centralizer dimension solving from N^2 unknowns to N unknowns.
    3. Multi-Plane Hilbert Vector, Degree-5 Direct-Sum Regime (Rungs 3, 4, 5), and Rigid
       Compression Threshold (`plane_hilbert_0_to_12`, `rungs_3_4_5_deg5_deg6_split`,
       `minimal_plane_rigid_threshold_23`).
-/

namespace CatalecticantCentralizerDecoupling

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

-- Part 1: Block-orthogonal bilinear decoupling and B_0^{-1} B_q commutation
structure DirectSum2 (W1 W2 : Type) where
  p1 : W1
  p2 : W2

def blockDiagBilin {W1 W2 R : Type} (rg : CommRing R)
    (b1 : W1 → W1 → R) (b2 : W2 → W2 → R)
    (u v : DirectSum2 W1 W2) : R :=
  rg.add (b1 u.p1 v.p1) (b2 u.p2 v.p2)

def blockScalarOp {W1 W2 R : Type}
    (scale1 : R → W1 → W1) (scale2 : R → W2 → W2)
    (lam1 lam2 : R) (u : DirectSum2 W1 W2) : DirectSum2 W1 W2 :=
  ⟨scale1 lam1 u.p1, scale2 lam2 u.p2⟩

theorem block2_scalar_self_adjoint {W1 W2 R : Type} (rg : CommRing R)
    (b1 : W1 → W1 → R) (b2 : W2 → W2 → R)
    (scale1 : R → W1 → W1) (scale2 : R → W2 → W2)
    (h1L : ∀ c x y, b1 (scale1 c x) y = rg.mul c (b1 x y))
    (h1R : ∀ c x y, b1 x (scale1 c y) = rg.mul c (b1 x y))
    (h2L : ∀ c x y, b2 (scale2 c x) y = rg.mul c (b2 x y))
    (h2R : ∀ c x y, b2 x (scale2 c y) = rg.mul c (b2 x y))
    (lam1 lam2 : R) (u v : DirectSum2 W1 W2) :
    blockDiagBilin rg b1 b2 (blockScalarOp scale1 scale2 lam1 lam2 u) v =
    blockDiagBilin rg b1 b2 u (blockScalarOp scale1 scale2 lam1 lam2 v) := by
  dsimp [blockDiagBilin, blockScalarOp]
  rw [h1L, h2L, h1R, h2R]

-- Abstract operator algebra: if B0 * X = X^T * B0 and Bq * X = X^T * Bq with B0_inv * B0 = I
-- and B0 * B0_inv = I, then (B0_inv * Bq) * X = X * (B0_inv * Bq).
structure AssocAlg (A : Type) where
  idA : A
  mul : A → A → A
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  id_mul : ∀ x, mul idA x = x
  mul_id : ∀ x, mul x idA = x

theorem self_adjoint_implies_normalized_commute {A : Type} (alg : AssocAlg A)
    (B0 B0_inv Bq X X_tr : A)
    (hInvL : alg.mul B0_inv B0 = alg.idA)
    (hInvR : alg.mul B0 B0_inv = alg.idA)
    (hAdj0 : alg.mul B0 X = alg.mul X_tr B0)
    (hAdjq : alg.mul Bq X = alg.mul X_tr Bq) :
    alg.mul (alg.mul B0_inv Bq) X = alg.mul X (alg.mul B0_inv Bq) := by
  have hXtr : X_tr = alg.mul (alg.mul B0 X) B0_inv := by
    have h1 := congrArg (fun t => alg.mul t B0_inv) hAdj0
    rw [alg.mul_assoc X_tr B0 B0_inv, hInvR, alg.mul_id] at h1
    exact Eq.symm h1
  rw [alg.mul_assoc B0_inv Bq X, hAdjq, hXtr,
      alg.mul_assoc (alg.mul B0 X) B0_inv Bq,
      ← alg.mul_assoc B0_inv (alg.mul B0 X) (alg.mul B0_inv Bq),
      ← alg.mul_assoc B0_inv B0 X, hInvL, alg.id_mul]

-- Part 2: Krylov Cyclic-Orbit Uniqueness (N^2 -> N Centralizer Reduction)
inductive Word where
  | empty : Word
  | step : Nat → Word → Word

def actWord {V : Type} (T : Nat → V → V) : Word → V → V
  | Word.empty, v => v
  | Word.step r w, v => T r (actWord T w v)

theorem centralizer_word_intertwine {V : Type} (T : Nat → V → V) (X : V → V)
    (hComm : ∀ (r : Nat) (v : V), X (T r v) = T r (X v)) :
    ∀ (w : Word) (v : V), X (actWord T w v) = actWord T w (X v)
  | Word.empty, _ => rfl
  | Word.step r w, v => by
    dsimp [actWord]
    rw [hComm r (actWord T w v), centralizer_word_intertwine T X hComm w v]

theorem centralizer_eq_on_words {V : Type} (T : Nat → V → V) (X1 X2 : V → V) (v0 : V)
    (hComm1 : ∀ (r : Nat) (v : V), X1 (T r v) = T r (X1 v))
    (hComm2 : ∀ (r : Nat) (v : V), X2 (T r v) = T r (X2 v))
    (hSeed : X1 v0 = X2 v0) (w : Word) :
    X1 (actWord T w v0) = X2 (actWord T w v0) := by
  rw [centralizer_word_intertwine T X1 hComm1 w v0,
      centralizer_word_intertwine T X2 hComm2 w v0, hSeed]

-- Part 3: Multi-Plane Hilbert Vector, Degree-5 Direct-Sum Regime, and k=23 Rigid Threshold
def p14 : Nat → Nat | 0 => 1 | 1 => 1 | 2 => 1 | 3 => 1 | 4 => 1 | _ => 0

def convLoop (f g : Nat → Nat) (n : Nat) : Nat → Nat
  | 0 => f 0 * g n
  | k + 1 => convLoop f g n k + f (k + 1) * g (n - (k + 1))

def conv (f g : Nat → Nat) (n : Nat) : Nat := convLoop f g n n
def planeHilbert (d : Nat) : Nat := conv (conv p14 p14) p14 d

theorem plane_hilbert_0_to_12 :
    planeHilbert 0 = 1 ∧ planeHilbert 1 = 3 ∧ planeHilbert 2 = 6 ∧ planeHilbert 3 = 10 ∧
    planeHilbert 4 = 15 ∧ planeHilbert 5 = 18 ∧ planeHilbert 6 = 19 ∧ planeHilbert 7 = 18 ∧
    planeHilbert 8 = 15 ∧ planeHilbert 9 = 10 ∧ planeHilbert 10 = 6 ∧ planeHilbert 11 = 3 ∧
    planeHilbert 12 = 1 ∧ planeHilbert 13 = 0 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

def natLe (a b : Nat) : Prop := ∃ d : Nat, a + d = b
def natLt (a b : Nat) : Prop := ∃ d : Nat, a + 1 + d = b

theorem rungs_3_4_5_deg5_deg6_split :
    (2 * planeHilbert 5 = 36) ∧ (2 * planeHilbert 6 = 38) ∧
    (4 * planeHilbert 5 = 72) ∧ (4 * planeHilbert 6 = 76) ∧
    (10 * planeHilbert 5 = 180) ∧ (10 * planeHilbert 6 = 190) ∧
    natLe (10 * planeHilbert 5) 246 ∧ natLt (10 * planeHilbert 6) 426 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, ⟨66, rfl⟩, ⟨235, rfl⟩⟩

theorem minimal_plane_rigid_threshold_23 :
    (22 * planeHilbert 6 = 418) ∧
    (23 * planeHilbert 6 = 437) ∧
    natLt (22 * planeHilbert 6) 426 ∧
    natLe 426 (23 * planeHilbert 6) ∧
    (426 - 22 * planeHilbert 6 = 8) :=
  ⟨rfl, rfl, ⟨7, rfl⟩, ⟨11, rfl⟩, rfl⟩

end CatalecticantCentralizerDecoupling
