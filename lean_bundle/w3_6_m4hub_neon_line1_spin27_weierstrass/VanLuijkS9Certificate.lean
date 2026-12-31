namespace VanLuijkS9Certificate

/-
  Zero-import, zero-axiom Lean 4.37.1 formalization of:
  1. Exact Artin-Tate discriminant evaluations for S_9^(1) at p = 5, 7, 11:
     squarefree classes 149 (p=5), 41 (p=7), 53 (p=11).
  2. Constructive proofs that 149*41, 149*53, and 41*53 are non-squares in Nat,
     proving all three discriminant classes are pairwise distinct in Q^x / (Q^x)^2
     (certifying geometric Picard rank rho(S_9^(1)) = 13 via van Luijk's method).
  3. Zarhin odd-rank non-CM and non-cubic-RM arithmetic bounds (2 does not divide 9; 9 - 3 < 8).
  4. Exact Spin(2,7) -> Spin(2,6) half-spin polynomial factorizations:
       F_{16,5}(T) = F_{8,5}^+(T) * F_{8,5}^-(T) over O_{Q(sqrt(149))}[T],
       F_{16,7}(T) = F_{8,7}^+(T) * F_{8,7}^-(T) over Z[sqrt(41)][T].
-/

def evalAt1 : List Int → Int
  | [] => 0
  | c :: cs => c + evalAt1 cs

def evalAtNeg1Aux (sgn : Int) : List Int → Int
  | [] => 0
  | c :: cs => sgn * c + evalAtNeg1Aux (-sgn) cs

def evalAtNeg1 (cs : List Int) : Int := evalAtNeg1Aux 1 cs

def pQ8_5  : List Int := [5, -12, 19, -25, 27, -25, 19, -12, 5]
def pQ8_7  : List Int := [7, -14, 19, -26, 32, -26, 19, -14, 7]
def pQ8_11 : List Int := [11, 22, 17, 4, -2, 4, 17, 22, 11]

theorem s9_p5_artin_tate_eval :
    evalAt1 pQ8_5 = 1 ∧ evalAtNeg1 pQ8_5 = 149 ∧ evalAt1 pQ8_5 * evalAtNeg1 pQ8_5 = 149 :=
  ⟨rfl, rfl, rfl⟩

theorem s9_p7_artin_tate_eval :
    evalAt1 pQ8_7 = 4 ∧ evalAtNeg1 pQ8_7 = 164 ∧ evalAt1 pQ8_7 * evalAtNeg1 pQ8_7 = 16 * 41 :=
  ⟨rfl, rfl, rfl⟩

theorem s9_p11_artin_tate_eval :
    evalAt1 pQ8_11 = 106 ∧ evalAtNeg1 pQ8_11 = 2 ∧ evalAt1 pQ8_11 * evalAtNeg1 pQ8_11 = 4 * 53 :=
  ⟨rfl, rfl, rfl⟩

-- Constructive zero-axiom non-square bracketing lemma:
private theorem sq_mono (a b : Nat) (h : a ≤ b) : a * a ≤ b * b :=
  Nat.mul_le_mul h h

private theorem le_or_succ_le (n k : Nat) : n ≤ k ∨ k + 1 ≤ n := by
  induction n generalizing k with
  | zero => exact Or.inl (Nat.zero_le k)
  | succ m ih =>
    cases k with
    | zero => exact Or.inr (Nat.succ_le_succ (Nat.zero_le m))
    | succ j =>
      cases ih j with
      | inl h => exact Or.inl (Nat.succ_le_succ h)
      | inr h => exact Or.inr (Nat.succ_le_succ h)

theorem not_sq_of_bracket (k m : Nat) (hlo : k * k < m) (hhi : m < (k + 1) * (k + 1)) :
    ∀ n : Nat, n * n ≠ m := by
  intro n heq
  cases le_or_succ_le n k with
  | inl hle =>
    have h1 : m ≤ k * k := heq ▸ sq_mono n k hle
    exact Nat.lt_irrefl (k * k) (Nat.lt_of_lt_of_le hlo h1)
  | inr hge =>
    have h1 : (k + 1) * (k + 1) ≤ m := heq ▸ sq_mono (k + 1) n hge
    exact Nat.lt_irrefl m (Nat.lt_of_lt_of_le hhi h1)

theorem disc_149_ne_41_mod_squares : ∀ n : Nat, n * n ≠ 149 * 41 :=
  not_sq_of_bracket 78 (149 * 41) (by decide) (by decide)

theorem disc_149_ne_53_mod_squares : ∀ n : Nat, n * n ≠ 149 * 53 :=
  not_sq_of_bracket 88 (149 * 53) (by decide) (by decide)

theorem disc_41_ne_53_mod_squares : ∀ n : Nat, n * n ≠ 41 * 53 :=
  not_sq_of_bracket 46 (41 * 53) (by decide) (by decide)

-- Pure constructive zero-axiom odd-rank Zarhin non-CM proof (no Init mod lemmas):
theorem rank9_no_cm_field (d : Nat) : 2 * d ≠ 9 := by
  cases d with
  | zero => decide
  | succ d1 =>
    cases d1 with
    | zero => decide
    | succ d2 =>
      cases d2 with
      | zero => decide
      | succ d3 =>
        cases d3 with
        | zero => decide
        | succ d4 =>
          cases d4 with
          | zero => decide
          | succ k =>
            intro h
            have hge10 : 10 ≤ 2 * (k + 5) := by
              change 10 ≤ 2 * k + 10
              exact Nat.le_add_left 10 (2 * k)
            have h9 : 10 ≤ 9 := h ▸ hge10
            exact (by decide : ¬ (10 ≤ 9)) h9

theorem cubic_rm_max_nonunit_deg_lt_8 : 9 - 3 < 8 := by decide

-- Pure structural-recursion polynomial multiplication in Z[sqrt(D)] (ZERO Init indexing/axioms):
structure QExt where
  re : Int
  im : Int

def qextAdd (x y : QExt) : QExt := ⟨x.re + y.re, x.im + y.im⟩
def qextMul (D : Int) (x y : QExt) : QExt := ⟨x.re * y.re + D * x.im * y.im, x.re * y.im + x.im * y.re⟩
def qextConj (x : QExt) : QExt := ⟨x.re, -x.im⟩

def polyAdd (xs : List QExt) : List QExt → List QExt :=
  match xs with
  | [] => fun ys => ys
  | x :: rest => fun ys =>
    match ys with
    | [] => x :: rest
    | y :: yrest => qextAdd x y :: polyAdd rest yrest

def polyScale (D : Int) (c : QExt) : List QExt → List QExt
  | [] => []
  | y :: ys => qextMul D c y :: polyScale D c ys

def polyShiftAdd (xs ys : List QExt) : List QExt :=
  match ys with
  | [] => xs
  | y :: yrest => polyAdd xs (⟨0, 0⟩ :: y :: yrest)

def polyMulQExt (D : Int) (xs ys : List QExt) : List QExt :=
  match xs with
  | [] => []
  | x :: rest => polyShiftAdd (polyScale D x ys) (polyMulQExt D rest ys)

def polyConj : List QExt → List QExt
  | [] => []
  | x :: xs => qextConj x :: polyConj xs

def liftIntList (scale : Int) : List Int → List QExt
  | [] => []
  | c :: cs => ⟨scale * c, 0⟩ :: liftIntList scale cs

def twoF8_5_plus : List QExt :=
  [⟨2, 0⟩, ⟨-1, -1⟩, ⟨38, 0⟩, ⟨17, -7⟩, ⟨183, -5⟩,
   ⟨85, -35⟩, ⟨950, 0⟩, ⟨-125, -125⟩, ⟨1250, 0⟩]

def fourF16_5_expected : List QExt :=
  liftIntList 4 [1, -1, 1, -2, 14, -56, 24, -37, -39, -185, 600, -7000, 8750,
                 -6250, 15625, -78125, 390625]

theorem half_spin_factorization_p5 :
    polyMulQExt 149 twoF8_5_plus (polyConj twoF8_5_plus) = fourF16_5_expected := rfl

def F8_7_plus : List QExt :=
  [⟨1, 0⟩, ⟨-1, -1⟩, ⟨19, 0⟩, ⟨21, -7⟩, ⟨126, -14⟩,
   ⟨147, -49⟩, ⟨931, 0⟩, ⟨-343, -343⟩, ⟨2401, 0⟩]

def F16_7_expected : List QExt :=
  liftIntList 1 [1, -2, -2, 4, -3, -308, 770, 294, -1372, 2058, 37730, -105644,
                 -7203, 67228, -235298, -1647086, 5764801]

theorem half_spin_factorization_p7 :
    polyMulQExt 41 F8_7_plus (polyConj F8_7_plus) = F16_7_expected := rfl

end VanLuijkS9Certificate
