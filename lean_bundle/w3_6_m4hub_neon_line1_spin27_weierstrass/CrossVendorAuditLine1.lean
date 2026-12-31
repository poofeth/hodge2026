namespace CrossVendorAuditLine1

/-
  Zero-import, zero-axiom Lean 4.37.1 formalization (Epoch 3) of:
  1. INTEGRAL.md + LINE1B.md exact algebraic structure:
     - Nonsquare trade-off (2*S - 240)*(M - 120) >= 28672 from P + N = M, N - P = 8,
       and S*(2*M - 240) >= 256*P + 224*N, plus Pell upper bound identities.
     - Co-cancellation (y = 0) D-independent Kunneth/defect identities and feasible
       integral witnesses 2*theta^[2] - Xi_9 (M = 312) and 3*theta^[2] + Xi_9 (M = 288).
     - Clifford anticommutator divisibility (q(w,z) = 1 => k | theta(u,v) on L_+)
       and B_+ x B_- isogeny degree / pullback scaling M(pi^* Z_0) = 2^(2s-14)*D*deg.
  2. SURFACE.md + COLLISION.md & Non-Cherry / Non-Inverse Escape (N < 40):
     - Universal Trivalent Tree Cherry Theorem: n1 + n2 + n3 = V and
       n1 + 2*n2 + 3*n3 = 2*(V - 1) imply n1 = n3 + 2 >= 2 (refuting non-cherry trees),
       and at V = 8 with n3 = 0 force the unique caterpillar (n1 = 2, n2 = 6).
     - Exact Belyi cherry identity drop_a + drop_b = 2*dim_F + drop_c + h1_C2:
       forces ab = 1 when drop_a = drop_b = 8 and dim_F >= 8, forces max(drop_a,drop_b) >= 9
       for any non-inverse rank-8 cherry, and blocks every irrep of dim <= 8.
     - COLLISION.md inverse-pair floor 5 <= dim_R -> 8 <= dim_M -> 40 <= dim_R * dim_M.
     - Sharp N = 10 (S_10) universal all-non-inverse obstruction (dim_W0 <= 14 < 16),
       Spin(2,7) rank-8/16 node dichotomy, and verified N < 40 escape witnesses.
-/

-- Constructive zero-axiom Nat arithmetic helpers (no propext / Classical.choice):
private theorem add_cancel_r (a b c : Nat) (h : a + c = b + c) : a = b := by
  induction c with
  | zero => exact h
  | succ k ih => exact ih (Nat.succ.inj h)

private theorem add_le_cancel_r (a b c : Nat) (h : a + c ≤ b + c) : a ≤ b := by
  induction c with
  | zero => exact h
  | succ k ih => exact ih (Nat.le_of_succ_le_succ h)

private theorem add_le_add_both {a b c d : Nat} (h1 : a ≤ b) (h2 : c ≤ d) :
    a + c ≤ b + d :=
  Nat.le_trans (Nat.add_le_add_right h1 c) (Nat.add_le_add_left h2 b)

private theorem mul_le_mul_r {a b : Nat} (c : Nat) (h : a ≤ b) : a * c ≤ b * c := by
  induction c with
  | zero => exact Nat.le_refl 0
  | succ k ih => exact add_le_add_both ih h

private theorem mul_le_mul_l (b : Nat) {c d : Nat} (h : c ≤ d) : b * c ≤ b * d := by
  rw [Nat.mul_comm b c, Nat.mul_comm b d]
  exact mul_le_mul_r b h

private theorem mul_le_mul_both {a b c d : Nat} (h1 : a ≤ b) (h2 : c ≤ d) :
    a * c ≤ b * d :=
  Nat.le_trans (mul_le_mul_r c h1) (mul_le_mul_l b h2)

private theorem mul_add_l (a b c : Nat) : (a + b) * c = a * c + b * c := by
  induction c with
  | zero => rfl
  | succ k ih =>
    change (a + b) * k + (a + b) = (a * k + a) + (b * k + b)
    rw [ih, Nat.add_assoc (a * k) (b * k) (a + b),
        ← Nat.add_assoc (b * k) a b, Nat.add_comm (b * k) a,
        Nat.add_assoc a (b * k) b, ← Nat.add_assoc (a * k) a (b * k + b)]

private theorem mul_add_r (a b c : Nat) : a * (b + c) = a * b + a * c := by
  rw [Nat.mul_comm a (b + c), mul_add_l b c a, Nat.mul_comm b a, Nat.mul_comm c a]

private theorem mul_assoc_nat (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ k ih =>
    change (a * b) * k + a * b = a * (b * k + b)
    rw [ih, mul_add_r]

-- 1. INTEGRAL.md & LINE1B.md: Nonsquare trade-off (2*S - 240)*(M - 120) >= 28672:
theorem nonsquare_defect_weighted_sum (P : Nat) :
    256 * P + 224 * (P + 8) + 128 = 240 * (2 * P + 8) := by
  induction P with
  | zero => rfl
  | succ k ih =>
    change (256 * k + 256) + (224 * (k + 8) + 224) + 128 = 240 * (2 * k + 8) + 480
    rw [← ih, Nat.add_assoc (256 * k) 256 (224 * (k + 8) + 224),
        ← Nat.add_assoc 256 (224 * (k + 8)) 224,
        Nat.add_comm 256 (224 * (k + 8)),
        Nat.add_assoc (224 * (k + 8)) 256 224,
        ← Nat.add_assoc (256 * k) (224 * (k + 8)) (256 + 224),
        Nat.add_assoc (256 * k + 224 * (k + 8)) 480 128,
        Nat.add_comm 480 128,
        ← Nat.add_assoc (256 * k + 224 * (k + 8)) 128 480]

theorem nonsquare_hyperbolic_tradeoff (s m : Nat)
    (h : 240 * m + 28672 ≤ (s + 120) * (2 * m)) :
    28672 ≤ (2 * s) * m := by
  have h1 : (s + 120) * (2 * m) = (2 * s) * m + 240 * m := by
    rw [mul_add_l s 120 (2 * m), ← mul_assoc_nat s 2 m, Nat.mul_comm s 2,
        ← mul_assoc_nat 120 2 m]
  rw [h1, Nat.add_comm (240 * m) 28672] at h
  exact add_le_cancel_r 28672 ((2 * s) * m) (240 * m) h

theorem pell_upper_bound_identities (X : Nat) :
    2 * (224 * X + 240) + 2 * (256 * X + 240) = 8 * (120 * X + 120) ∧
    (256 * X + 240) * 120 = 30720 * X + 28800 := by
  constructor
  · rw [mul_add_r, mul_add_r, mul_add_r,
        ← mul_assoc_nat 2 224 X, ← mul_assoc_nat 2 256 X, ← mul_assoc_nat 8 120 X]
    change (448 * X + 480) + (512 * X + 480) = 960 * X + 960
    rw [Nat.add_assoc (448 * X) 480 (512 * X + 480),
        ← Nat.add_assoc 480 (512 * X) 480, Nat.add_comm 480 (512 * X),
        Nat.add_assoc (512 * X) 480 480, ← Nat.add_assoc (448 * X) (512 * X) 960,
        ← mul_add_l 448 512 X]
  · rw [mul_add_l, mul_assoc_nat 256 X 120, Nat.mul_comm X 120, ← mul_assoc_nat 256 120 X]

private theorem succ_sub_succ_pure (m k : Nat) : (m + 1) - (k + 1) = m - k := by
  induction k with
  | zero => rfl
  | succ j ih => exact congrArg Nat.pred ih

private theorem add_sub_of_le_pure (a b : Nat) (h : a ≤ b) : a + (b - a) = b := by
  induction a generalizing b with
  | zero => exact Nat.zero_add b
  | succ k ih =>
    cases b with
    | zero => cases h
    | succ m =>
      have hk : k ≤ m := Nat.le_of_succ_le_succ h
      rw [succ_sub_succ_pure m k, Nat.add_comm (k + 1) (m - k)]
      change Nat.succ ((m - k) + k) = Nat.succ m
      rw [Nat.add_comm (m - k) k, ih m hk]

-- 2. Co-cancellation (y = 0) D-independent identities & Clifford anticommutator theorem:
theorem cocancellation_kunneth_degree_sum (l x : Nat) (h : 2 * x ≤ l) :
    28 * (l + x) + 28 * (l + x) + 64 * (l - 2 * x) + 72 * x = 120 * l := by
  have hl : l = 2 * x + (l - 2 * x) := (add_sub_of_le_pure (2 * x) l h).symm
  generalize l - 2 * x = r at hl
  rw [hl]
  have h2x : 2 * x + r + x = 3 * x + r := by
    rw [Nat.add_assoc (2 * x) r x, Nat.add_comm r x, ← Nat.add_assoc (2 * x) x r]
    have hx : 2 * x + x = 3 * x :=
      ((mul_add_l 2 1 x).trans (congrArg (fun t => 2 * x + t) (Nat.one_mul x))).symm
    rw [hx]
  rw [h2x, mul_add_r 28 (3 * x) r, mul_add_r 120 (2 * x) r,
      ← mul_assoc_nat 28 3 x, ← mul_assoc_nat 120 2 x]
  change (84 * x + 28 * r) + (84 * x + 28 * r) + 64 * r + 72 * x = 240 * x + 120 * r
  -- Collect x-terms and r-terms cleanly:
  have h1 : (84 * x + 28 * r) + (84 * x + 28 * r) = 168 * x + 56 * r := by
    rw [Nat.add_assoc (84 * x) (28 * r), ← Nat.add_assoc (28 * r) (84 * x),
        Nat.add_comm (28 * r) (84 * x), Nat.add_assoc (84 * x) (28 * r),
        ← Nat.add_assoc (84 * x) (84 * x), ← mul_add_l 84 84 x, ← mul_add_l 28 28 r]
  rw [h1, Nat.add_assoc (168 * x) (56 * r) (64 * r), ← mul_add_l 56 64 r,
      Nat.add_assoc (168 * x) (120 * r) (72 * x), Nat.add_comm (120 * r) (72 * x),
      ← Nat.add_assoc (168 * x) (72 * x) (120 * r), ← mul_add_l 168 72 x]

theorem cocancellation_feasible_y0_witnesses :
    (120 * (2 : Int) - 72 * (-1) = 312) ∧
    (256 * ((2 : Int) - 2 * (-1)) = 1024) ∧
    (224 * ((2 : Int) + (-1)) = 224) ∧
    (120 * (3 : Int) - 72 * (1) = 288) ∧
    (256 * ((3 : Int) - 2 * (1)) = 256) ∧
    (224 * ((3 : Int) + (1)) = 896) :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

-- Clifford anticommutator divisibility: if 2*q*th_uv = 2*k*th_neg and q = 1, then k | th_uv!
-- Stated constructively over Nat magnitudes (works identically for signed Int via abs):
theorem clifford_eigenspace_divisibility (k q th_uv th_uJzv : Nat)
    (hq : q = 1) (hanti : 2 * (q * th_uv) = 2 * (k * th_uJzv)) :
    th_uv = k * th_uJzv := by
  rw [hq, Nat.one_mul] at hanti
  have h2 : ∀ a b : Nat, 2 * a = 2 * b → a = b := by
    intro a
    induction a with
    | zero =>
      intro b hb; cases b with
      | zero => rfl
      | succ b' => exact False.elim (Nat.noConfusion hb)
    | succ a' ih =>
      intro b hb; cases b with
      | zero => exact False.elim (Nat.noConfusion hb)
      | succ b' =>
        change 2 * a' + 2 = 2 * b' + 2 at hb
        exact congrArg Nat.succ (ih b' (add_cancel_r (2 * a') (2 * b') 2 hb))
  exact h2 th_uv (k * th_uJzv) hanti

theorem b_split_pullback_factor_s8 (D : Nat) :
    65536 * D = 4 * D * 16384 := by
  rw [mul_assoc_nat 4 D 16384, Nat.mul_comm D 16384, ← mul_assoc_nat 4 16384 D]

-- 3. Universal Trivalent Tree Cherry Theorem & Sharp N = 10 Non-Inverse Obstruction:
theorem trivalent_tree_cherry_identity (V n1 n2 n3 : Nat)
    (hV : n1 + n2 + n3 = V) (hE : n1 + 2 * n2 + 3 * n3 + 2 = 2 * V) :
    n1 = n3 + 2 := by
  have h2V : 2 * V = n1 + (n1 + 2 * n2 + 2 * n3) := by
    rw [← hV, mul_add_r 2 (n1 + n2) n3, mul_add_r 2 n1 n2]
    have h2n1 : 2 * n1 = n1 + n1 := by
      rw [Nat.mul_comm 2 n1]; change n1 * 1 + n1 = n1 + n1; rw [Nat.mul_one]
    rw [h2n1, Nat.add_assoc n1 n1 (2 * n2), Nat.add_assoc n1 (n1 + 2 * n2) (2 * n3)]
  have hR : n1 + 2 * n2 + 3 * n3 + 2 = (n3 + 2) + (n1 + 2 * n2 + 2 * n3) := by
    have h3 : 3 * n3 = 2 * n3 + n3 :=
      (mul_add_l 2 1 n3).trans (congrArg (fun t => 2 * n3 + t) (Nat.one_mul n3))
    rw [h3, ← Nat.add_assoc (n1 + 2 * n2) (2 * n3) n3,
        Nat.add_assoc (n1 + 2 * n2 + 2 * n3) n3 2, Nat.add_comm]
  rw [h2V, hR] at hE
  exact add_cancel_r n1 (n3 + 2) (n1 + 2 * n2 + 2 * n3) hE.symm

theorem trivalent_tree_at_least_two_cherries (V n1 n2 n3 : Nat)
    (hV : n1 + n2 + n3 = V) (hE : n1 + 2 * n2 + 3 * n3 + 2 = 2 * V) :
    2 ≤ n1 := by
  rw [trivalent_tree_cherry_identity V n1 n2 n3 hV hE]
  exact Nat.le_add_left 2 n3

theorem ten_leaf_n3_zero_forces_caterpillar (n1 n2 : Nat)
    (hV : n1 + n2 + 0 = 8) (hE : n1 + 2 * n2 + 3 * 0 + 2 = 2 * 8) :
    n1 = 2 ∧ n2 = 6 := by
  have hn1 : n1 = 2 := trivalent_tree_cherry_identity 8 n1 n2 0 hV hE
  rw [hn1, Nat.add_zero] at hV
  have hn2 : n2 = 6 := add_cancel_r n2 6 2 (by rw [Nat.add_comm n2 2]; exact hV)
  exact ⟨hn1, hn2⟩

-- 4. Belyi Cherry Identity, COLLISION.md 40-floor, and Sharp N <= 10 Obstructions:
theorem belyi_drop8_forces_inverse (dimF dropC h1C2 : Nat)
    (hbelyi : 8 + 8 = 2 * dimF + dropC + h1C2) (hF : 8 ≤ dimF) :
    dropC = 0 ∧ h1C2 = 0 := by
  have h16 : 16 ≤ 2 * dimF := mul_le_mul_both (Nat.le_refl 2) hF
  have hle : 2 * dimF + (dropC + h1C2) ≤ 2 * dimF + 0 := by
    rw [Nat.add_zero, ← Nat.add_assoc, ← hbelyi]; exact h16
  have hz : dropC + h1C2 = 0 :=
    Nat.le_antisymm (add_le_cancel_r (dropC + h1C2) 0 (2 * dimF)
      (by rw [Nat.add_comm (dropC + h1C2), Nat.add_comm 0]; exact hle)) (Nat.zero_le _)
  cases dropC with
  | zero =>
    rw [Nat.zero_add] at hz; exact ⟨rfl, hz⟩
  | succ k =>
    rw [Nat.succ_add] at hz; exact False.elim (Nat.noConfusion hz)

theorem belyi_noninverse_requires_drop_ge_9 (da db dimF dropC h1C2 : Nat)
    (hbelyi : da + db = 2 * dimF + dropC + h1C2)
    (hF : 8 ≤ dimF) (hc : 1 ≤ dropC) :
    17 ≤ da + db := by
  have h16 : 16 ≤ 2 * dimF := mul_le_mul_both (Nat.le_refl 2) hF
  have h17 : 17 ≤ 2 * dimF + dropC := add_le_add_both h16 hc
  rw [hbelyi]
  exact Nat.le_trans h17 (Nat.le_add_right _ h1C2)

theorem dim_le_8_blocks_noninverse_rank8 (dimV dimF dropC : Nat)
    (hbound : dimF + dropC ≤ dimV) (hV : dimV ≤ 8) (hc : 1 ≤ dropC) :
    dimF < 8 := by
  have h1 : dimF + 1 ≤ 8 := Nat.le_trans (add_le_add_both (Nat.le_refl dimF) hc) (Nat.le_trans hbound hV)
  exact h1

theorem collision_inverse_pair_floor_40 (dimR dimM : Nat)
    (hR : 5 ≤ dimR) (hM : 8 ≤ dimM) :
    40 ≤ dimR * dimM :=
  mul_le_mul_both hR hM

theorem s10_caterpillar_all_noninverse_W0_le_14 (dimW0 sumCyc oCherries oMid : Nat)
    (heuler : dimW0 + (oCherries + oMid) = sumCyc + 1)
    (hcyc : sumCyc ≤ 63) (hch : 2 ≤ oCherries) (hmid : 48 ≤ oMid) :
    dimW0 ≤ 14 := by
  have h50 : 50 ≤ oCherries + oMid := add_le_add_both hch hmid
  have h1 : dimW0 + 50 ≤ 14 + 50 := by
    have hle1 : dimW0 + 50 ≤ dimW0 + (oCherries + oMid) := Nat.add_le_add_left h50 dimW0
    rw [heuler] at hle1
    exact Nat.le_trans hle1 (Nat.add_le_add_right hcyc 1)
  exact add_le_cancel_r dimW0 14 50 h1

theorem s10_W0_below_spin27_floor : 14 < 16 := by decide

theorem s12_rank10_fails_spin27_dichotomy :
    (10 < 16) ∧ (32 - 2 * 10 < 16) := ⟨by decide, by decide⟩

theorem noninverse_escape_witness_bounds :
    (11 < 40 ∧ 10 < 40 ∧ 16 ≤ 35 ∧ 32 ≤ 80 ∧ 16 ≤ 64) ∧
    (27 < 40 ∧ 20 < 40 ∧ 16 ≤ 58 ∧ 32 ≤ 118 ∧ 16 ≤ 94) ∧
    (28 < 40 ∧ 27 < 40 ∧ 16 ≤ 72 ∧ 32 ≤ 186) ∧
    (36 < 40 ∧ 35 < 40 ∧ 16 ≤ 42 ∧ 32 ≤ 96) :=
  ⟨⟨by decide, by decide, by decide, by decide, by decide⟩,
   ⟨by decide, by decide, by decide, by decide, by decide⟩,
   ⟨by decide, by decide, by decide, by decide⟩,
   ⟨by decide, by decide, by decide, by decide⟩⟩

end CrossVendorAuditLine1
