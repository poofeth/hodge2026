/-
  SqrtMonodromyColonPrelude.lean  (w3_2, Fable; Lean 4.37.1, `prelude`: imports nothing, not even Init)

  Import-free algebra behind the w3_2 report.  Own equality type `Eqv`, own unary naturals `N` with
  recursor-defined arithmetic (marked noncomputable only because no code is generated; the kernel still
  reduces them, so the numerical theorems are closed by `Eqv.refl`), term-mode proofs, zero axioms.

  Part A: the Koszul colon theorem core: replacing one row of an alternating bilinear form by the Euler
          combination g * row_f + f * row_g scales the form by g (so f, g annihilate det J mod Jac(F)).
  Part B: the Hilbert-function fingerprints of complete-intersection colon ideals used in Target 2B:
          h(6) = 19 for type (1,1,1), 37 for (1,1,3), 141 for (3,3,3), 182 for the rank-6 Pfaffian ideal,
          and the additive fingerprints 38, 76, 190 of rungs 3, 4, 5 (sums of disjoint planes).
  Part C: the Brieskorn-Pham exponent law 6 (S/6 - (e+1)/3) = S - 2 (e+1) and the parity consequence
          that the local monodromy at s = sqrt(3) has even order exactly when S is odd (own parity on N).
  Part D: Fermat-point splitting of the new (1,1,3) families: X^2 + Y^2 = (X + iY)(X - iY) when i^2 = -1,
          and the Family IV degeneracy K^2 + 1 = 0 removing the T^2 coefficient.
-/
prelude
universe u

namespace SqrtMonodromyColon
set_option maxRecDepth 200000

inductive Eqv {α : Sort u} (a : α) : α → Prop where
  | refl : Eqv a a

theorem Eqv.subst {α : Sort u} {motive : α → Prop} {a b : α} (h : Eqv a b) (m : motive a) : motive b :=
  Eqv.rec (motive := fun x _ => motive x) m h

theorem Eqv.symm {α : Sort u} {a b : α} (h : Eqv a b) : Eqv b a :=
  Eqv.subst (motive := fun x => Eqv x a) h Eqv.refl

theorem Eqv.trans {α : Sort u} {a b c : α} (h1 : Eqv a b) (h2 : Eqv b c) : Eqv a c :=
  Eqv.subst (motive := fun x => Eqv a x) h2 h1

theorem congrArg1 {α β : Sort u} (f : α → β) {a b : α} (h : Eqv a b) : Eqv (f a) (f b) :=
  Eqv.subst (motive := fun x => Eqv (f a) (f x)) h Eqv.refl

theorem congrArg2 {α : Sort u} (f : α → α → α) {a a' b b' : α} (h1 : Eqv a a') (h2 : Eqv b b') :
    Eqv (f a b) (f a' b') :=
  Eqv.trans (congrArg1 (fun t => f t b) h1) (congrArg1 (fun t => f a' t) h2)

/-! ## Part A: row replacement for an alternating bilinear form (two rows) -/
section RowReplacement
variable {R V : Sort u} (zero : R) (add mul : R → R → R) (vadd : V → V → V) (smul : R → V → V)
  (D : V → V → R)

theorem row_replacement
    (D_add : ∀ u v w, Eqv (D (vadd u v) w) (add (D u w) (D v w)))
    (D_smul : ∀ c u w, Eqv (D (smul c u) w) (mul c (D u w)))
    (D_alt : ∀ w, Eqv (D w w) zero)
    (mul_zero : ∀ c, Eqv (mul c zero) zero) (add_zero : ∀ a, Eqv (add a zero) a)
    (f g : R) (rf rg : V) :
    Eqv (D (vadd (smul g rf) (smul f rg)) rg) (mul g (D rf rg)) :=
  Eqv.trans (D_add (smul g rf) (smul f rg) rg)
    (Eqv.trans
      (congrArg2 add (D_smul g rf rg)
        (Eqv.trans (D_smul f rg rg) (Eqv.trans (congrArg1 (fun t => mul f t) (D_alt rg)) (mul_zero f))))
      (add_zero (mul g (D rf rg))))
end RowReplacement

section RingIdentities
variable {R : Sort u} (zero : R) (add mul : R → R → R) (neg : R → R)

-- (P + Q) + (-Q + T) = P + T
theorem cancel_mid (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a) (P Q T : R) :
    Eqv (add (add P Q) (add (neg Q) T)) (add P T) :=
  Eqv.trans (add_assoc P Q (add (neg Q) T))
    (congrArg1 (fun t => add P t)
      (Eqv.trans (Eqv.symm (add_assoc Q (neg Q) T))
        (Eqv.trans (congrArg1 (fun t => add t T) (add_neg Q)) (zero_add T))))

-- -(a + b) = -b + -a from the additive axioms alone.
theorem neg_add_rev (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a) (a b : R) :
    Eqv (neg (add a b)) (add (neg b) (neg a)) :=
  Eqv.trans (Eqv.symm (Eqv.trans (add_comm (neg (add a b)) zero) (zero_add (neg (add a b)))))
    (Eqv.trans
      (congrArg1 (fun t => add (neg (add a b)) t)
        (Eqv.symm
          (Eqv.trans (Eqv.symm (add_assoc (add a b) (neg b) (neg a)))
            (Eqv.trans
              (congrArg1 (fun t => add t (neg a))
                (Eqv.trans (add_assoc a b (neg b))
                  (Eqv.trans (congrArg1 (fun t => add a t) (add_neg b))
                    (Eqv.trans (add_comm a zero) (zero_add a)))))
              (add_neg a)))))
      (Eqv.trans (Eqv.symm (add_assoc (neg (add a b)) (add a b) (add (neg b) (neg a))))
        (Eqv.trans
          (congrArg1 (fun t => add t (add (neg b) (neg a)))
            (Eqv.trans (add_comm (neg (add a b)) (add a b)) (add_neg (add a b))))
          (zero_add (add (neg b) (neg a))))))

-- Explicit 2 x 2 instance of Part A: (g f0 + f g0) g1 - (g f1 + f g1) g0 = g (f0 g1 - f1 g0).
theorem euler_row_two_by_two (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a)
    (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a))
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b)))
    (f g f0 f1 g0 g1 : R) :
    Eqv (add (mul (add (mul g f0) (mul f g0)) g1) (neg (mul (add (mul g f1) (mul f g1)) g0)))
        (mul g (add (mul f0 g1) (neg (mul f1 g0)))) :=
  Eqv.trans
    (congrArg2 add
      (Eqv.trans (right_distrib (mul g f0) (mul f g0) g1)
        (congrArg2 add (mul_assoc g f0 g1) (mul_assoc f g0 g1)))
      (Eqv.trans (congrArg1 neg (right_distrib (mul g f1) (mul f g1) g0))
        (Eqv.trans
          (congrArg1 neg (congrArg2 add (mul_assoc g f1 g0)
            (Eqv.trans (mul_assoc f g1 g0) (congrArg1 (fun t => mul f t) (mul_comm g1 g0)))))
          (neg_add_rev zero add neg add_assoc add_comm add_neg zero_add (mul g (mul f1 g0)) (mul f (mul g0 g1))))))
    (Eqv.trans
      (cancel_mid zero add neg add_assoc add_neg zero_add (mul g (mul f0 g1)) (mul f (mul g0 g1)) (neg (mul g (mul f1 g0))))
      (Eqv.symm (Eqv.trans (left_distrib g (mul f0 g1) (neg (mul f1 g0)))
        (congrArg1 (fun t => add (mul g (mul f0 g1)) t) (mul_neg g (mul f1 g0))))))

-- Part D (i): (X + iY)(X - iY) = X^2 + Y^2 when i^2 = -1 (Fermat-point member of Families III, IV, V).
theorem fermat_cubic_splits (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a)
    (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a))
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (neg_mul : ∀ a b, Eqv (mul (neg a) b) (neg (mul a b)))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b)))
    (neg_neg : ∀ a, Eqv (neg (neg a)) a)
    (one : R) (one_mul : ∀ a, Eqv (mul one a) a)
    (X Y i : R) (hii : Eqv (mul i i) (neg one)) :
    Eqv (mul (add X (mul i Y)) (add X (neg (mul i Y)))) (add (mul X X) (mul Y Y)) :=
  Eqv.trans (right_distrib X (mul i Y) (add X (neg (mul i Y))))
    (Eqv.trans
      (congrArg2 add (left_distrib X X (neg (mul i Y)))
        (Eqv.trans (left_distrib (mul i Y) X (neg (mul i Y)))
          (congrArg2 add
            (Eqv.trans (mul_comm (mul i Y) X)
              (Eqv.symm (Eqv.trans (congrArg1 neg (mul_neg X (mul i Y))) (neg_neg (mul X (mul i Y))))))
            (Eqv.trans (mul_neg (mul i Y) (mul i Y))
              (congrArg1 neg
                (Eqv.trans (mul_assoc i Y (mul i Y))
                  (Eqv.trans (congrArg1 (fun t => mul i t) (Eqv.symm (mul_assoc Y i Y)))
                    (Eqv.trans (congrArg1 (fun t => mul i (mul t Y)) (mul_comm Y i))
                      (Eqv.trans (congrArg1 (fun t => mul i t) (mul_assoc i Y Y))
                        (Eqv.trans (Eqv.symm (mul_assoc i i (mul Y Y)))
                          (Eqv.trans (congrArg1 (fun t => mul t (mul Y Y)) hii)
                            (Eqv.trans (neg_mul one (mul Y Y)) (congrArg1 neg (one_mul (mul Y Y)))))))))))))))
      (Eqv.trans
        (cancel_mid zero add neg add_assoc add_neg zero_add (mul X X) (mul X (neg (mul i Y))) (neg (neg (mul Y Y))))
        (congrArg1 (fun t => add (mul X X) t) (neg_neg (mul Y Y)))))

-- Part D (ii): Family IV degeneracy K^2 = -1 kills the T^2 coefficient K^2 + 1.
theorem family_IV_coefficient_vanishes (add_comm : ∀ a b, Eqv (add a b) (add b a))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (K2 one : R) (h : Eqv K2 (neg one)) :
    Eqv (add K2 one) zero :=
  Eqv.trans (congrArg1 (fun t => add t one) h) (Eqv.trans (add_comm (neg one) one) (add_neg one))

-- Part C (i): if 6 u = S and 3 v = e + 1 then 6 (u - v) = S - 2 (e + 1).
theorem exponent_law (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b)))
    (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (six two three S e1 u v : R) (h6 : Eqv (mul six u) S) (h3 : Eqv (mul three v) e1)
    (h63 : Eqv six (mul two three)) :
    Eqv (mul six (add u (neg v))) (add S (neg (mul two e1))) :=
  Eqv.trans (left_distrib six u (neg v))
    (congrArg2 add h6
      (Eqv.trans (mul_neg six v)
        (congrArg1 neg (Eqv.trans (congrArg1 (fun t => mul t v) h63)
          (Eqv.trans (mul_assoc two three v) (congrArg1 (fun t => mul two t) h3))))))
end RingIdentities

/-! ## Part B: unary naturals and the Hilbert-function fingerprints -/
inductive N where
  | z : N
  | s : N → N

noncomputable def add (a b : N) : N := N.rec (motive := fun _ => N) a (fun _ r => N.s r) b
noncomputable def mul (a b : N) : N := N.rec (motive := fun _ => N) N.z (fun _ r => add r a) b
noncomputable def pred (a : N) : N := N.rec (motive := fun _ => N) N.z (fun k _ => k) a
noncomputable def sub (a b : N) : N := N.rec (motive := fun _ => N) a (fun _ r => pred r) b

def one : N := N.s N.z
def two : N := N.s one
def three : N := N.s two
def four : N := N.s three
def five : N := N.s four
def six : N := N.s five
def seven : N := N.s six
def eight : N := N.s seven
def nine : N := N.s eight
def ten : N := N.s nine
noncomputable def n15 : N := add ten five
noncomputable def n19 : N := add ten nine
noncomputable def n21 : N := add (mul two ten) one
noncomputable def n28 : N := mul four seven
noncomputable def n35 : N := mul five seven
noncomputable def n37 : N := add (mul six six) one
noncomputable def n40 : N := mul four ten
noncomputable def n84 : N := mul seven (mul three four)
noncomputable def n141 : N := add (mul ten (add ten four)) one
noncomputable def n182 : N := add (mul ten (add ten eight)) two
noncomputable def n315 : N := mul n15 n21
noncomputable def n336 : N := mul six (mul seven eight)
noncomputable def n462 : N := mul (mul two three) (mul seven (add ten one))

-- Type (1,1,1): coefficient of t^6 in (1 - t^5)^3 / (1 - t)^3 is C(8,2) - 3 C(3,2) = 28 - 9 = 19.
theorem hilbert_111_at_six : Eqv (sub n28 (mul three three)) n19 := Eqv.refl
-- Type (1,1,3): C(9,3) - 2 C(6,3) - 2 C(4,3) + C(3,3) = 84 - 40 - 8 + 1 = 37.
theorem hilbert_113_at_six : Eqv (add (sub (sub n84 n40) eight) one) n37 := Eqv.refl
-- Type (3,3,3): C(11,5) - 6 C(8,5) + 15 C(5,5) = 462 - 336 + 15 = 141 (the Koszul Hessian ceiling).
theorem hilbert_333_at_six : Eqv (add (sub n462 n336) n15) n141 := Eqv.refl
-- Rank-6 Pfaffian ideal of 4 x 4 sub-Pfaffians (Jozefiak-Pragacz shape 1, 15 t^4, 35 t^6, ...):
-- C(11,5) - 15 C(7,5) + 35 = 462 - 315 + 35 = 182, the Hessian rank of the Pfaffian bundle class.
theorem hilbert_pfaffian_at_six : Eqv (add (sub n462 n315) n35) n182 := Eqv.refl
-- Additive fingerprints of rungs 3, 4, 5 (k pairwise disjoint planes): 19 + 19 = 38, 4 * 19 = 76, 10 * 19 = 190.
theorem two_planes : Eqv (add n19 n19) (add (mul three ten) eight) := Eqv.refl
theorem four_planes : Eqv (mul four n19) (add (mul seven ten) six) := Eqv.refl
theorem ten_planes : Eqv (mul ten n19) (add (mul ten (add ten eight)) ten) := Eqv.refl
-- The Pfaffian value exceeds the Koszul ceiling: 182 = 141 + 41, so the rank-6 class is non-Koszul.
theorem pfaffian_exceeds_koszul : Eqv n182 (add n141 (add n40 one)) := Eqv.refl

/-! ## Part E (Epoch 3): bookkeeping of the secant-type Koszul families VI, VII, VIII -/
noncomputable def n36 : N := mul six six
noncomputable def n72 : N := mul two n36
noncomputable def n100 : N := mul ten ten
noncomputable def n108 : N := mul three n36
noncomputable def n144 : N := mul four n36
noncomputable def n216 : N := mul six n36
noncomputable def n252 : N := mul seven n36
noncomputable def n405 : N := mul five (add (mul eight ten) one)
noncomputable def n432 : N := mul two n216
noncomputable def n648 : N := mul three n216
noncomputable def n757 : N := add (mul seven n100) (add (mul five ten) seven)
noncomputable def n983 : N := add (mul nine n100) (add (mul eight ten) three)

-- Family VI: 3 Fermat tangents x 6 roots alpha x 3 g-pairs x 4 point choices x 3 cube roots = 648 blocks of type (1,2,3).
theorem family_VI_block_count : Eqv (mul (mul three six) (mul (mul three four) three)) n648 := Eqv.refl
-- Families VII and VIII: 12 Fermat secants x (12 g-secants or 6 g-tangents) x 3 cube roots = 432 and 216 blocks of type (2,3,3).
theorem family_VII_block_count : Eqv (mul (mul (add ten two) (add ten two)) three) n432 := Eqv.refl
theorem family_VIII_block_count : Eqv (mul (mul (add ten two) six) three) n216 := Eqv.refl
-- Residue ranks 144 + 72 + 36 = 252, all independent of the earlier pools: 405 + 100 + 252 = 757 of 983 (226 remain).
theorem secant_rank_split : Eqv (add (add n144 n72) n36) n252 := Eqv.refl
theorem union_rank_after_secant : Eqv (add (add n405 n100) n252) n757 := Eqv.refl
theorem remaining_hodge_sections : Eqv (sub n983 n757) (add (mul two n100) (add (mul two ten) six)) := Eqv.refl
-- Even-order sections: 72 of exponent 1/2 plus 36 of exponent +-1/6, all 108 covered.
theorem even_order_sections : Eqv (add n72 n36) n108 := Eqv.refl
-- Epoch 2 split curves: 2 B^2 + 36 = 2 B_1.B_2 with B^2 = 12, B_1.B_2 = 30 (so (B_1 - B_2)^2 = -36); the residual conic
-- components are (2,3) complete intersections with 2 g - 2 = 6 (genus 4).
-- Family IX: 12 Fermat secants x 2 curve-limit vertex-tangents x 3 x 3 cube roots = 216 blocks; 48 new classes: 757 + 48 = 805,
-- and 983 - 805 = 178 sections remain.
theorem family_IX_block_count : Eqv (mul (mul (add ten two) two) (mul three three)) n216 := Eqv.refl
theorem union_rank_after_family_IX : Eqv (add n757 (mul six eight)) (add (mul eight n100) five) := Eqv.refl
theorem remaining_after_family_IX : Eqv (sub n983 (add (mul eight n100) five)) (add n100 (add (mul seven ten) eight)) := Eqv.refl
-- Epoch 4: slice-cone families X, XI, XII: 864 + 216 + 216 = 1296 blocks, 114 new classes: 805 + 114 = 919;
-- sextactic families XIII, XIV: 108 + 108 = 216 blocks, 38 new classes: 919 + 38 = 957; 983 - 957 = 26 remain (20 + 6).
theorem slice_block_count : Eqv (add (add (mul four n216) n216) n216) (mul n36 n36) := Eqv.refl
theorem sextactic_block_count : Eqv (add n108 n108) n216 := Eqv.refl
theorem union_rank_after_slices : Eqv (add (add (mul eight n100) five) (add n100 (add ten four))) (add (mul nine n100) (add ten nine)) := Eqv.refl
theorem union_rank_after_sextactic : Eqv (add (add (mul nine n100) (add ten nine)) (add (mul three ten) eight)) (add (mul nine n100) (add (mul five ten) seven)) := Eqv.refl
theorem remaining_after_epoch_four : Eqv (sub n983 (add (mul nine n100) (add (mul five ten) seven))) (add (mul two ten) six) := Eqv.refl
theorem split_curve_difference : Eqv (add (mul two (add ten two)) n36) (mul two (mul three ten)) := Eqv.refl
theorem residual_ci_curve_genus : Eqv (sub (mul two four) two) six := Eqv.refl
-- Epoch 5: tangent-cubic Family XV (6 tangents, 108 blocks each) and correspondence Families XVI, XVII, XVIII.
theorem tangent_cubic_block_count : Eqv (mul six n108) n648 := Eqv.refl
theorem correspondence_block_count : Eqv (add (add n216 n216) (mul six nine)) (add (mul four n100) (add (mul eight ten) six)) := Eqv.refl
theorem correspondence_rank_split : Eqv (add (add (mul four (add ten two)) (mul four (add ten two))) (add ten four)) (add n100 ten) := Eqv.refl
theorem union_rank_after_tangent_cubic : Eqv (add (add (mul nine n100) (add (mul five ten) seven)) six) (add (mul nine n100) (add (mul six ten) three)) := Eqv.refl
theorem curve_part_split : Eqv (add (add six (add ten two)) two) (mul two ten) := Eqv.refl
theorem union_rank_full : Eqv (add (add (mul nine n100) (add (mul six ten) three)) (mul two ten)) n983 := Eqv.refl
theorem remaining_after_epoch_five : Eqv (sub n983 (add (add (mul nine n100) (add (mul six ten) three)) (mul two ten))) N.z := Eqv.refl
theorem plane_pullback_block_count : Eqv (mul n15 eight) (add n100 (mul two ten)) := Eqv.refl
theorem total_block_count : Eqv (add (add (add (add (add (add (add (mul four n216) (mul four n216)) (mul n36 n36)) n216) (mul n36 n36)) n216) n648) (add (add n216 n216) (mul six nine))) (add (mul (add (mul five ten) eight) n100) (add (mul eight ten) six)) := Eqv.refl

/-! ## Part C (ii): parity of S - 2 (e + 1) decides even-order monodromy at s = sqrt(3) -/
inductive Par where
  | ev : Par
  | od : Par
noncomputable def flip (q : Par) : Par := Par.rec (motive := fun _ => Par) Par.od Par.ev q
noncomputable def parity (a : N) : Par := N.rec (motive := fun _ => Par) Par.ev (fun _ r => flip r) a

theorem parity_five_odd : Eqv (parity five) Par.od := Eqv.refl
theorem parity_seven_odd : Eqv (parity seven) Par.od := Eqv.refl
theorem parity_four_even : Eqv (parity four) Par.ev := Eqv.refl
theorem parity_eight_even : Eqv (parity eight) Par.ev := Eqv.refl
-- S = 5, e_4 = 0: numerator 5 - 2 = 3 -> exponent 1/2 (eigenspaces (5,(1,1,0)), (5,(0,2,0)), (5,(2,0,0))).
theorem five_minus_two_odd : Eqv (parity (sub five two)) Par.od := Eqv.refl
-- S = 5, e_4 = 1: numerator 5 - 4 = 1 -> exponent 1/6 (eigenspaces (5,(0,1,1)), (5,(1,0,1)), (5,(2,2,1))).
theorem five_minus_four_odd : Eqv (parity (sub five four)) Par.od := Eqv.refl
-- S = 4, e_4 = 0: numerator 2 -> exponent 1/3; S = 4, e_4 = 1: numerator 0 -> trivial local monodromy.
theorem four_minus_two_even : Eqv (parity (sub four two)) Par.ev := Eqv.refl
theorem four_minus_four_zero : Eqv (sub four four) N.z := Eqv.refl
-- Parity is additive-invariant under adding two: parity (a + 2) = parity a, so only S mod 2 matters.
theorem parity_add_two (a : N) : Eqv (parity (add a two)) (parity a) :=
  Eqv.subst (motive := fun q => Eqv (flip (flip q)) q) (Eqv.refl (a := parity a))
    (Par.rec (motive := fun q => Eqv (flip (flip q)) q) Eqv.refl Eqv.refl (parity a))

end SqrtMonodromyColon
