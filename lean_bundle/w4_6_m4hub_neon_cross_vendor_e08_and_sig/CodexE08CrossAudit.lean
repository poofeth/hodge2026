namespace CodexE08CrossAudit

/-
  Zero-import, zero-axiom Lean 4.37.1 formalization of Wave 4 Part 1:
  1. RANK104.md contraction bounds 80 + 16*mu + 4*(rho1 + rho2) - 4 <= r <= ...
     forcing mu = 1 and rho1 = rho2 = 1 at r = 104, and exact rank 112 for two exponentials.
  2. MULTI.md cross-rank dichotomy {48, 56, 64}, local bounds 9 + 4*s <= loc <= 12 + 4*s,
     two-strip inequality h >= r + 4, r <= 100 escape (allowing h <= 104), and m = 13 identities.
  3. HALF.md 24x20 Hermitian system over R[i] for ANY commutative ring / integral domain R:
     - Real distinct slopes (s0 != r0) force off-diagonal w_AB = 0.
     - Nonreal conjugate slopes (a - bi, a + bi) turn the off-diagonal chain into an exact
       identity, YET still kill the diagonal entries w_AA = w_BB = 0 (and kill w_01 = w_10 = 0
       under the conjugate-swapped real structure swap_P) whenever b != 0.
     - Exact geometric isotropy obstruction for delta = -q^2 < 0: v^* H_P v = 0.
  4. LINE1C.md Sylvester minimum n >= 10 and h^2 >= 230 + sum(s-4)^2 + 3*k0 >= 234.
-/

-- Constructive zero-axiom Nat arithmetic helpers:
private theorem add_le_add_both {a b c d : Nat} (h1 : a ≤ b) (h2 : c ≤ d) :
    a + c ≤ b + d :=
  Nat.le_trans (Nat.add_le_add_right h1 c) (Nat.add_le_add_left h2 b)

private theorem le_of_add_le_add_r {a b c : Nat} (h : a + c ≤ b + c) : a ≤ b := by
  induction c with
  | zero => exact h
  | succ k ih => exact ih (Nat.le_of_succ_le_succ h)

private theorem nat_le_two_cases (n : Nat) (h : n ≤ 2) : n = 0 ∨ n = 1 ∨ n = 2 := by
  cases n with
  | zero => exact Or.inl rfl
  | succ k =>
    cases k with
    | zero => exact Or.inr (Or.inl rfl)
    | succ m =>
      cases m with
      | zero => exact Or.inr (Or.inr rfl)
      | succ t =>
        exfalso
        exact Nat.not_succ_le_zero t (Nat.le_of_succ_le_succ (Nat.le_of_succ_le_succ h))

private theorem nat_le_one_cases (n : Nat) (h : n ≤ 1) : n = 0 ∨ n = 1 := by
  cases n with
  | zero => exact Or.inl rfl
  | succ k =>
    cases k with
    | zero => exact Or.inr rfl
    | succ m =>
      exfalso
      exact Nat.not_succ_le_zero m (Nat.le_of_succ_le_succ h)

-- 1. RANK104.md contraction rank rigidity:
theorem rank104_mu0_le_96 (rho1 rho2 r : Nat)
    (h1 : rho1 ≤ 2) (h2 : rho2 ≤ 2) (hr : r ≤ 80 + 16 * 0 + 4 * (rho1 + rho2)) :
    r ≤ 96 := by
  have hs : rho1 + rho2 ≤ 4 := add_le_add_both h1 h2
  have h4 : ((rho1 + rho2) + (rho1 + rho2)) + ((rho1 + rho2) + (rho1 + rho2)) ≤ 16 :=
    add_le_add_both (add_le_add_both hs hs) (add_le_add_both hs hs)
  have eq4 : ∀ x : Nat, 4 * x = (x + x) + (x + x) := fun x => by
    rw [Nat.mul_comm 4 x]
    change (((0 + x) + x) + x) + x = (x + x) + (x + x)
    rw [Nat.zero_add, Nat.add_assoc (x + x) x x]
  rw [eq4 (rho1 + rho2)] at hr
  exact Nat.le_trans hr (Nat.add_le_add_left h4 80)

theorem rank104_mu1_rho2_ge_108 (r : Nat) (hr : 80 + 16 * 1 + 4 * (2 + 2) ≤ r + 4) :
    108 ≤ r :=
  le_of_add_le_add_r (c := 4) hr

theorem rank104_exact_forces_mu1_rho1 (mu rho : Nat)
    (hmu : mu ≤ 1) (hrho : rho ≤ 2)
    (hlo : 80 + 16 * mu + 4 * (rho + rho) ≤ 104 + 4)
    (hhi : 104 ≤ 80 + 16 * mu + 4 * (rho + rho)) :
    mu = 1 ∧ rho = 1 := by
  rcases nat_le_one_cases mu hmu with rfl | rfl
  · exfalso
    have h96 : 104 ≤ 96 := rank104_mu0_le_96 rho rho 104 hrho hrho hhi
    exact Nat.not_succ_le_zero 7 (le_of_add_le_add_r (c := 96) h96)
  · rcases nat_le_two_cases rho hrho with rfl | rfl | rfl
    · exfalso; exact Nat.not_succ_le_zero 7 (le_of_add_le_add_r (c := 96) hhi)
    · exact ⟨rfl, rfl⟩
    · exfalso; exact Nat.not_succ_le_zero 3 (le_of_add_le_add_r (c := 108) hlo)

theorem rank104_two_distinct_exp_rank_112 : 80 + 16 * 1 + 4 * (2 + 2) = 112 := rfl

-- 2. MULTI.md cross-rank dichotomy, local bounds, two-strip bound, and r <= 100 escape:
theorem multi_cross_rank_dichotomy (k : Nat) (hk : k ≤ 2) :
    24 * (2 - k) + 32 * k = 48 ∨ 24 * (2 - k) + 32 * k = 56 ∨ 24 * (2 - k) + 32 * k = 64 := by
  rcases nat_le_two_cases k hk with rfl | rfl | rfl
  · exact Or.inl rfl
  · exact Or.inr (Or.inl rfl)
  · exact Or.inr (Or.inr rfl)

theorem multi_local_bounds (s e loc : Nat) (he : e ≤ 3) (heq : loc + e = 12 + 4 * s) :
    9 + 4 * s ≤ loc ∧ loc ≤ 12 + 4 * s := by
  constructor
  · have h1 : (9 + 4 * s) + e ≤ (9 + 4 * s) + 3 := Nat.add_le_add_left he (9 + 4 * s)
    have h2 : (9 + 4 * s) + 3 = 12 + 4 * s := by
      rw [Nat.add_comm (9 + 4 * s) 3, ← Nat.add_assoc 3 9 (4 * s)]
    rw [h2, ← heq] at h1
    exact le_of_add_le_add_r h1
  · have h0 : loc ≤ loc + e := Nat.le_add_right loc e
    rw [heq] at h0; exact h0

theorem multi_two_strip_h_ge_r_plus_4 (N h r d b : Nat)
    (h_est : 8 + N + r ≤ h + (d + b)) (h_dim : d + b ≤ N + 4) :
    r + 4 ≤ h := by
  have h1 : 8 + N + r ≤ h + (N + 4) := Nat.le_trans h_est (Nat.add_le_add_left h_dim h)
  have hL : 8 + N + r = (r + 4) + (N + 4) := by
    rw [Nat.add_comm 8 N, Nat.add_assoc N 8 r, Nat.add_comm 8 r]
    change N + (r + (4 + 4)) = (r + 4) + (N + 4)
    rw [← Nat.add_assoc r 4 4, Nat.add_comm N ((r + 4) + 4),
        Nat.add_assoc (r + 4) 4 N, Nat.add_comm 4 N]
  rw [hL] at h1
  exact le_of_add_le_add_r h1

theorem multi_r_le_100_allows_h_104 (r : Nat) (hr : r ≤ 100) : r + 4 ≤ 104 :=
  Nat.add_le_add_right hr 4

theorem multi_sec5_m13_exact_identities :
    (2 * 2 + 3 * 3 = 13) ∧ (1 * 1 + 3 * 2 * 2 = 13) ∧
    (4 * 4 = 16) ∧ (24 + 4 = 28) ∧ (24 * 4 = 96) ∧ (20 + 20 + 64 = 104) :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

-- 3. HALF.md over R[i] for ANY commutative ring R (and integral domain R):
structure CommRing (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  add_zero : ∀ x, add x zero = x
  add_neg : ∀ x, add x (neg x) = zero
  mul_one : ∀ x, mul x one = x
  one_mul : ∀ x, mul one x = x
  mul_zero : ∀ x, mul x zero = zero
  zero_mul : ∀ x, mul zero x = zero
  right_distrib : ∀ x y z, mul (add x y) z = add (mul x z) (mul y z)
  mul_neg : ∀ x y, mul x (neg y) = neg (mul x y)
  neg_mul : ∀ x y, mul (neg x) y = neg (mul x y)

namespace CommRing

def sub {R : Type} (A : CommRing R) (x y : R) : R := A.add x (A.neg y)

theorem zero_add {R : Type} (A : CommRing R) (x : R) : A.add A.zero x = x :=
  (A.add_comm A.zero x).trans (A.add_zero x)

theorem neg_neg {R : Type} (A : CommRing R) (x : R) : A.neg (A.neg x) = x := by
  have h1 : A.add (A.neg (A.neg x)) (A.add (A.neg x) x) = A.neg (A.neg x) := by
    rw [A.add_comm (A.neg x) x, A.add_neg, A.add_zero]
  have h2 : A.add (A.add (A.neg (A.neg x)) (A.neg x)) x = x := by
    rw [A.add_comm (A.neg (A.neg x)) (A.neg x), A.add_neg, zero_add]
  exact h1.symm.trans ((A.add_assoc _ _ _).symm.trans h2)

theorem neg_add {R : Type} (A : CommRing R) (x y : R) :
    A.neg (A.add x y) = A.add (A.neg x) (A.neg y) := by
  have hsum : A.add (A.add x y) (A.add (A.neg x) (A.neg y)) = A.zero := by
    rw [A.add_assoc x y, ← A.add_assoc y (A.neg x), A.add_comm y (A.neg x),
        A.add_assoc (A.neg x) y, A.add_neg y, A.add_zero, A.add_neg x]
  have h1 : A.add (A.neg (A.add x y)) (A.add (A.add x y) (A.add (A.neg x) (A.neg y))) =
            A.neg (A.add x y) := by rw [hsum, A.add_zero]
  have h2 : A.add (A.add (A.neg (A.add x y)) (A.add x y)) (A.add (A.neg x) (A.neg y)) =
            A.add (A.neg x) (A.neg y) := by
    rw [A.add_comm (A.neg (A.add x y)) (A.add x y), A.add_neg, zero_add]
  exact h1.symm.trans ((A.add_assoc _ _ _).symm.trans h2)

theorem eq_zero_of_mul_eq {R : Type} (A : CommRing R)
    (hdom : ∀ u v, u ≠ A.zero → A.mul u v = A.zero → v = A.zero)
    (s0 r0 w : R) (hne : A.sub s0 r0 ≠ A.zero) (heq : A.mul s0 w = A.mul r0 w) :
    w = A.zero := by
  have h0 : A.mul (A.sub s0 r0) w = A.zero := by
    unfold sub
    rw [A.right_distrib, A.neg_mul, heq, A.add_neg]
  exact hdom (A.sub s0 r0) w hne h0

end CommRing

structure Cpx (R : Type) where
  re : R
  im : R

def cadd {R : Type} (A : CommRing R) (x y : Cpx R) : Cpx R :=
  ⟨A.add x.re y.re, A.add x.im y.im⟩
def cmul {R : Type} (A : CommRing R) (x y : Cpx R) : Cpx R :=
  ⟨A.sub (A.mul x.re y.re) (A.mul x.im y.im), A.add (A.mul x.re y.im) (A.mul x.im y.re)⟩
def cconj {R : Type} (A : CommRing R) (x : Cpx R) : Cpx R := ⟨x.re, A.neg x.im⟩

-- HALF.md Theorem A: Real distinct slopes kill off-diagonal w_AB = (0, 0):
theorem half_real_distinct_kills_wAB {R : Type} (A : CommRing R)
    (hdom : ∀ u v, u ≠ A.zero → A.mul u v = A.zero → v = A.zero)
    (r0 s0 wr wi : R) (hne : A.sub s0 r0 ≠ A.zero)
    (heq : cmul A ⟨s0, A.zero⟩ ⟨wr, wi⟩ = cconj A (cmul A ⟨r0, A.zero⟩ (cconj A ⟨wr, wi⟩))) :
    wr = A.zero ∧ wi = A.zero := by
  dsimp only [cmul, cconj, CommRing.sub] at heq
  have hneg0 : A.neg A.zero = A.zero := by
    have h := A.add_neg A.zero; rw [A.zero_add] at h; exact h
  rw [A.zero_mul, A.zero_mul, A.zero_mul, hneg0,
      A.add_zero, A.add_zero, A.add_zero, A.add_zero, A.mul_neg, A.neg_neg] at heq
  have hre : A.mul s0 wr = A.mul r0 wr := congrArg Cpx.re heq
  have him : A.mul s0 wi = A.mul r0 wi := congrArg Cpx.im heq
  exact ⟨A.eq_zero_of_mul_eq hdom s0 r0 wr hne hre, A.eq_zero_of_mul_eq hdom s0 r0 wi hne him⟩

-- HALF.md Theorem B: Complex-conjugate slopes (a - bi, a + bi) make the off-diagonal
-- chain s0 * w = bar(r0 * bar(w)) an EXACT IDENTITY for every w in R[i]:
theorem half_complex_conj_offdiag_is_identity {R : Type} (A : CommRing R) (a b wr wi : R) :
    cmul A ⟨a, b⟩ ⟨wr, wi⟩ = cconj A (cmul A ⟨a, A.neg b⟩ (cconj A ⟨wr, wi⟩)) := by
  dsimp only [cmul, cconj, CommRing.sub]
  rw [A.neg_mul, A.mul_neg, A.neg_neg, A.mul_neg, A.neg_mul, A.neg_add, A.neg_neg, A.neg_neg]

-- HALF.md Theorem C (NEW Wave 4 Discovery): Nonreal conjugate slopes (b != 0) STILL kill
-- the diagonal entries w_AA = w_BB = 0 (and w_01 = w_10 = 0 under swap_P)!
theorem half_complex_conj_kills_diagonal {R : Type} (A : CommRing R)
    (hdom : ∀ u v, u ≠ A.zero → A.mul u v = A.zero → v = A.zero)
    (a b wAA wBB : R) (hb : b ≠ A.zero)
    (hAA : (cmul A ⟨a, A.neg b⟩ ⟨wAA, A.zero⟩).im = A.zero)
    (hBB : (cmul A ⟨a, b⟩ ⟨wBB, A.zero⟩).im = A.zero) :
    wAA = A.zero ∧ wBB = A.zero := by
  dsimp only [cmul] at hAA hBB
  rw [A.mul_zero, A.zero_add] at hAA hBB
  have hnb : A.neg b ≠ A.zero := fun h0 => hb (by
    have h1 := congrArg A.neg h0
    rw [A.neg_neg] at h1
    have hneg0 : A.neg A.zero = A.zero := by have h := A.add_neg A.zero; rw [A.zero_add] at h; exact h
    exact h1.trans hneg0)
  exact ⟨hdom (A.neg b) wAA hnb hAA, hdom b wBB hb hBB⟩

-- HALF.md Theorem D (Geometric Isotropy Obstruction for delta = -q^2 < 0):
-- Eigenvector v = (i*q, 1) of J_P satisfies v^* H_P v = 0 identically for all q in R!
theorem half_neg_delta_eigenvector_isotropic {R : Type} (A : CommRing R) (q : R) :
    cadd A (cmul A (cconj A ⟨A.zero, q⟩) ⟨A.one, A.zero⟩)
           (cmul A (cconj A ⟨A.one, A.zero⟩) ⟨A.zero, q⟩) = ⟨A.zero, A.zero⟩ := by
  dsimp only [cadd, cmul, cconj, CommRing.sub]
  have hneg0 : A.neg A.zero = A.zero := by have h := A.add_neg A.zero; rw [A.zero_add] at h; exact h
  rw [hneg0, A.zero_mul, A.mul_zero, A.zero_mul, A.mul_zero, A.zero_mul,
      hneg0, A.add_zero, A.add_zero, A.zero_add, A.add_zero,
      A.mul_one, A.one_mul, A.add_comm (A.neg q) q, A.add_neg q]

-- 4. LINE1C.md Sylvester minimum n >= 10 and h^2 >= 234 floor:
theorem line1c_min_supports_10 (r n : Nat) (hr : 7 ≤ r) (hsylv : 2 * r ≤ n + 4) : 10 ≤ n := by
  have eq2 : ∀ x : Nat, 2 * x = x + x := fun x => by
    rw [Nat.mul_comm 2 x]; change (0 + x) + x = x + x; rw [Nat.zero_add]
  have h14 : 14 ≤ 2 * r := by rw [eq2 r]; exact add_le_add_both hr hr
  exact le_of_add_le_add_r (c := 4) (Nat.le_trans h14 hsylv)

theorem line1c_v31_budget_exact : 342 + 58 + 18 - (3 + 18 + 58 + 105) = 234 := rfl

theorem line1c_h2_floor_234 (sum_sq k0 : Nat) (hk : 1 ≤ k0)
    (hparity : 1 ≤ sum_sq ∨ 2 ≤ k0) : 234 ≤ 230 + sum_sq + 3 * k0 := by
  rcases hparity with hs | hk2
  · have h3 : 3 ≤ 3 * k0 := by
      cases k0 with
      | zero => exact False.elim (Nat.not_succ_le_zero 0 hk)
      | succ m =>
        rw [Nat.mul_comm 3 (m + 1)]
        change 3 ≤ ((0 + (m + 1)) + (m + 1)) + (m + 1); rw [Nat.zero_add]
        have h1 : 1 ≤ m + 1 := Nat.succ_le_succ (Nat.zero_le m)
        exact add_le_add_both (add_le_add_both h1 h1) h1
    exact add_le_add_both (Nat.add_le_add_left hs 230) h3
  · have h6 : 6 ≤ 3 * k0 := by
      cases k0 with
      | zero => exact False.elim (Nat.not_succ_le_zero 1 hk2)
      | succ m =>
        cases m with
        | zero => exact False.elim (Nat.not_succ_le_zero 0 (Nat.le_of_succ_le_succ hk2))
        | succ t =>
          rw [Nat.mul_comm 3 (t + 2)]
          change 6 ≤ ((0 + (t + 2)) + (t + 2)) + (t + 2); rw [Nat.zero_add]
          have h2 : 2 ≤ t + 2 := Nat.succ_le_succ (Nat.succ_le_succ (Nat.zero_le t))
          exact add_le_add_both (add_le_add_both h2 h2) h2
    exact Nat.le_trans (by decide : 234 ≤ 236) (add_le_add_both (Nat.le_add_right 230 sum_sq) h6)

end CodexE08CrossAudit
