/-
  RefereeSexticPrelude.lean  (Wave 2 cold referee; Lean 4.37.1, `prelude`: imports nothing, not even Init)

  A genuinely import-free core of the referee algebra: own equality type, term-mode proofs only, zero
  axioms.  (Reason: `leanchecker --fresh` replays all of Init for any file that implicitly imports it,
  about 44 s CPU; the tactic version with 31 theorems is kept in lean_init_reference/ and was verified
  by all five kernels in Epochs 1 to 3.)  Ring operations and the laws used are explicit arguments.
-/
prelude
universe u

namespace RefereeSexticPrelude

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

variable {R : Sort u} (zero one : R) (add mul : R → R → R) (neg : R → R)

-- (P + Q) + (-Q + T) = P + T
theorem cancel_mid (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a) (P Q T : R) :
    Eqv (add (add P Q) (add (neg Q) T)) (add P T) :=
  Eqv.trans (add_assoc P Q (add (neg Q) T))
    (congrArg1 (fun t => add P t)
      (Eqv.trans (Eqv.symm (add_assoc Q (neg Q) T))
        (Eqv.trans (congrArg1 (fun t => add t T) (add_neg Q)) (zero_add T))))

-- (x - y)(x + y) = x^2 - y^2
theorem diff_of_squares (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a)
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a))
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (neg_mul : ∀ a b, Eqv (mul (neg a) b) (neg (mul a b))) (x y : R) :
    Eqv (mul (add x (neg y)) (add x y)) (add (mul x x) (neg (mul y y))) :=
  Eqv.trans (right_distrib x (neg y) (add x y))
    (Eqv.trans
      (congrArg2 add (left_distrib x x y)
        (Eqv.trans (left_distrib (neg y) x y)
          (congrArg2 add (Eqv.trans (neg_mul y x) (congrArg1 neg (mul_comm y x))) (neg_mul y y))))
      (cancel_mid zero add neg add_assoc add_neg zero_add (mul x x) (mul x y) (neg (mul y y))))

-- Principal minor {X,Y} along Long's curve: with A = 2a = 1 - s^2, m = 2 - A = 1 + s^2, n = 2 + A = 3 - s^2:
--   4 - A^2 = m n, i.e. 4(1 - a^2) = (1 + s^2)(3 - s^2); the fiber at s^2 = 3 is singular.
theorem minor_XY_curve (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (zero_add : ∀ a, Eqv (add zero a) a)
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a))
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (neg_mul : ∀ a b, Eqv (mul (neg a) b) (neg (mul a b)))
    (two A m n : R) (h1 : Eqv (add two (neg A)) m) (h2 : Eqv (add two A) n) :
    Eqv (add (mul two two) (neg (mul A A))) (mul m n) :=
  Eqv.trans
    (Eqv.symm (diff_of_squares zero add mul neg add_assoc add_neg zero_add mul_comm left_distrib right_distrib neg_mul two A))
    (congrArg2 mul h1 h2)

-- Explicit singular point of the fiber a = -1: at x = (0,0,1,zeta,0,0), zeta^3 = 1, the partials reduce to
-- 6 (1 + a zeta^3), 6 zeta^2 (zeta^3 + a) and F = 2 (1 + a zeta^3); the common scalar vanishes:
theorem singular_point_scalar (mul_one : ∀ a, Eqv (mul a one) a) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (zeta3 : R) (hz : Eqv zeta3 one) : Eqv (add one (mul (neg one) zeta3)) zero :=
  Eqv.trans (congrArg1 (fun t => add one (mul (neg one) t)) hz)
    (Eqv.trans (congrArg1 (fun t => add one t) (mul_one (neg one))) (add_neg one))

-- Family II multiplier 4 s kappa(s) = -i (3 - s^2)(1 + s^2) vanishes at the singular fiber s^2 = 3.
theorem family_II_multiplier_vanishes (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (zero_mul : ∀ a, Eqv (mul zero a) zero) (mul_zero : ∀ a, Eqv (mul a zero) zero)
    (s2 three i : R) (h3 : Eqv s2 three) :
    Eqv (mul (neg i) (mul (add three (neg s2)) (add one s2))) zero :=
  Eqv.trans
    (congrArg1 (fun t => mul (neg i) t)
      (Eqv.trans
        (congrArg1 (fun t => mul t (add one s2))
          (Eqv.trans (congrArg1 (fun t => add three (neg t)) h3) (add_neg three)))
        (zero_mul (add one s2))))
    (mul_zero (neg i))

-- The three Family II branches eta, w eta, w^2 eta (w a primitive cube root of unity) sum to zero.
theorem three_branches_sum_zero (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (one_mul : ∀ a, Eqv (mul one a) a) (zero_mul : ∀ a, Eqv (mul zero a) zero)
    (w eta : R) (hw : Eqv (add (add one w) (mul w w)) zero) :
    Eqv (add (add eta (mul w eta)) (mul (mul w w) eta)) zero :=
  Eqv.trans
    (Eqv.symm
      (Eqv.trans (right_distrib (add one w) (mul w w) eta)
        (congrArg1 (fun t => add t (mul (mul w w) eta))
          (Eqv.trans (right_distrib one w eta) (congrArg1 (fun t => add t (mul w eta)) (one_mul eta))))))
    (Eqv.trans (congrArg1 (fun t => mul t eta) hw) (zero_mul eta))

-- Diagonal Galois twist: zeta^3 = 1 acts trivially (the sigma and w characters cancel, m + j = 0 mod 3).
theorem diagonal_twist_character (one_mul : ∀ a, Eqv (mul one a) a) (z x : R)
    (hz : Eqv (mul z (mul z z)) one) : Eqv (mul (mul z (mul z z)) x) x :=
  Eqv.trans (congrArg1 (fun t => mul t x) hz) (one_mul x)

-- Kummer wall (Epoch 2): if D_00 = Rg + Kw and D_01 = Rg + zj Kw then D_00 + (zj - 1) Kw = D_01.
theorem kummer_wall_is_twist_difference (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (zero_add : ∀ a, Eqv (add zero a) a)
    (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (neg_mul : ∀ a b, Eqv (mul (neg a) b) (neg (mul a b))) (one_mul : ∀ a, Eqv (mul one a) a)
    (Rg Kw zj : R) :
    Eqv (add (add Rg Kw) (mul (add zj (neg one)) Kw)) (add Rg (mul zj Kw)) :=
  Eqv.trans
    (congrArg1 (fun t => add (add Rg Kw) t)
      (Eqv.trans (right_distrib zj (neg one) Kw)
        (Eqv.trans (congrArg1 (fun t => add (mul zj Kw) t) (Eqv.trans (neg_mul one Kw) (congrArg1 neg (one_mul Kw))))
          (add_comm (mul zj Kw) (neg Kw)))))
    (cancel_mid zero add neg add_assoc add_neg zero_add Rg Kw (mul zj Kw))

-- Obstruction principle (Epoch 3): if H is self-adjoint for a pairing, H lam = 0 and the next-order equation
-- H y = w is solvable, then w pairs to zero with lam: obstructions live in the dual of the Hessian kernel.
theorem obstruction_pairs_trivially_with_kernel {V : Sort u} (dot : V → V → R) (H : V → V) (zeroV : V)
    (hsym : ∀ x y, Eqv (dot (H x) y) (dot x (H y))) (hdot0 : ∀ y, Eqv (dot zeroV y) zero)
    (lam y w : V) (hker : Eqv (H lam) zeroV) (heq : Eqv (H y) w) : Eqv (dot lam w) zero :=
  Eqv.trans (congrArg1 (fun t => dot lam t) (Eqv.symm heq))
    (Eqv.trans (Eqv.symm (hsym lam y)) (Eqv.trans (congrArg1 (fun t => dot t y) hker) (hdot0 y)))

-- Pencil gauge (Epoch 3): mu + nu = 2 for mu = 1 + q, nu = 1 - q (q = s^2): coefficients of x_2^6, x_3^6.
theorem pencil_coefficient_sum (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (add_zero : ∀ a, Eqv (add a zero) a) (q : R) :
    Eqv (add (add one q) (add one (neg q))) (add one one) :=
  Eqv.trans (add_assoc one q (add one (neg q)))
    (congrArg1 (fun t => add one t)
      (Eqv.trans (Eqv.symm (add_assoc q one (neg q)))
        (Eqv.trans (congrArg1 (fun t => add t (neg q)) (add_comm q one))
          (Eqv.trans (add_assoc one q (neg q))
            (Eqv.trans (congrArg1 (fun t => add one t) (add_neg q)) (add_zero one))))))

-- a (b c) = b (a c)   and   (a b)(c d) = (a c)(b d)
theorem mul_left_comm (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a)) (a b c : R) : Eqv (mul a (mul b c)) (mul b (mul a c)) :=
  Eqv.trans (Eqv.symm (mul_assoc a b c))
    (Eqv.trans (congrArg1 (fun t => mul t c) (mul_comm a b)) (mul_assoc b a c))

theorem mul_four_swap (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a)) (a b c d : R) :
    Eqv (mul (mul a b) (mul c d)) (mul (mul a c) (mul b d)) :=
  Eqv.trans (mul_assoc a b (mul c d))
    (Eqv.trans (congrArg1 (fun t => mul a t) (mul_left_comm mul mul_assoc mul_comm b c d))
      (Eqv.symm (mul_assoc a c (mul b d))))

-- zeta_12 facts with q = u^2 and q^2 = q - 1 (u^4 - u^2 + 1 = 0):  q (q - 1) = -1, u^6 = -1, u^12 = 1.
theorem zeta12_q_step (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (add_zero : ∀ a, Eqv (add a zero) a)
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b))) (mul_one : ∀ a, Eqv (mul a one) a)
    (q : R) (hu : Eqv (mul q q) (add q (neg one))) : Eqv (mul q (add q (neg one))) (neg one) :=
  Eqv.trans (left_distrib q q (neg one))
    (Eqv.trans (congrArg2 add hu (Eqv.trans (mul_neg q one) (congrArg1 neg (mul_one q))))
      (Eqv.trans (congrArg1 (fun t => add t (neg q)) (add_comm q (neg one)))
        (Eqv.trans (add_assoc (neg one) q (neg q))
          (Eqv.trans (congrArg1 (fun t => add (neg one) t) (add_neg q)) (add_zero (neg one))))))

theorem u6_eq_neg_one (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (add_zero : ∀ a, Eqv (add a zero) a)
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b))) (mul_one : ∀ a, Eqv (mul a one) a)
    (q : R) (hu : Eqv (mul q q) (add q (neg one))) : Eqv (mul q (mul q q)) (neg one) :=
  Eqv.trans (congrArg1 (fun t => mul q t) hu)
    (zeta12_q_step zero one add mul neg add_assoc add_comm add_neg add_zero left_distrib mul_neg mul_one q hu)

theorem u12_eq_one (neg_mul : ∀ a b, Eqv (mul (neg a) b) (neg (mul a b))) (one_mul : ∀ a, Eqv (mul one a) a)
    (neg_neg : ∀ a, Eqv (neg (neg a)) a) (c : R) (h6 : Eqv c (neg one)) : Eqv (mul c c) one :=
  Eqv.trans (congrArg2 mul h6 h6)
    (Eqv.trans (neg_mul one (neg one)) (Eqv.trans (congrArg1 neg (one_mul (neg one))) (neg_neg one)))

-- w := u^4 = q^2 is a primitive cube root of unity:  w^2 = -q,  1 + w + w^2 = 0,  w^3 = 1.
theorem omega_sq (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (add_zero : ∀ a, Eqv (add a zero) a) (zero_add : ∀ a, Eqv (add zero a) a)
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (right_distrib : ∀ a b c, Eqv (mul (add a b) c) (add (mul a c) (mul b c)))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b))) (mul_one : ∀ a, Eqv (mul a one) a)
    (neg_mul : ∀ a b, Eqv (mul (neg a) b) (neg (mul a b))) (one_mul : ∀ a, Eqv (mul one a) a)
    (neg_neg : ∀ a, Eqv (neg (neg a)) a)
    (q : R) (hu : Eqv (mul q q) (add q (neg one))) : Eqv (mul (mul q q) (mul q q)) (neg q) :=
  Eqv.trans (congrArg2 mul hu hu)
    (Eqv.trans (right_distrib q (neg one) (add q (neg one)))
      (Eqv.trans
        (congrArg2 add
          (zeta12_q_step zero one add mul neg add_assoc add_comm add_neg add_zero left_distrib mul_neg mul_one q hu)
          (Eqv.trans (left_distrib (neg one) q (neg one))
            (congrArg2 add (Eqv.trans (neg_mul one q) (congrArg1 neg (one_mul q)))
              (Eqv.trans (neg_mul one (neg one)) (Eqv.trans (congrArg1 neg (one_mul (neg one))) (neg_neg one))))))
        (Eqv.trans (congrArg1 (fun t => add (neg one) t) (add_comm (neg q) one))
          (Eqv.trans (Eqv.symm (add_assoc (neg one) one (neg q)))
            (Eqv.trans (congrArg1 (fun t => add t (neg q)) (Eqv.trans (add_comm (neg one) one) (add_neg one)))
              (zero_add (neg q)))))))

theorem omega_primitive (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (zero_add : ∀ a, Eqv (add zero a) a)
    (q : R) (hu : Eqv (mul q q) (add q (neg one))) (hsq : Eqv (mul (mul q q) (mul q q)) (neg q)) :
    Eqv (add (add one (mul q q)) (mul (mul q q) (mul q q))) zero :=
  Eqv.trans
    (congrArg2 add
      (Eqv.trans (congrArg1 (fun t => add one t) hu)
        (Eqv.trans (congrArg1 (fun t => add one t) (add_comm q (neg one)))
          (Eqv.trans (Eqv.symm (add_assoc one (neg one) q))
            (Eqv.trans (congrArg1 (fun t => add t q) (add_neg one)) (zero_add q)))))
      hsq)
    (add_neg q)

theorem omega_cubed (mul_comm : ∀ a b, Eqv (mul a b) (mul b a))
    (mul_neg : ∀ a b, Eqv (mul a (neg b)) (neg (mul a b))) (neg_neg : ∀ a, Eqv (neg (neg a)) a)
    (q : R) (hsq : Eqv (mul (mul q q) (mul q q)) (neg q)) (h6 : Eqv (mul q (mul q q)) (neg one)) :
    Eqv (mul (mul q q) (mul (mul q q) (mul q q))) one :=
  Eqv.trans (congrArg1 (fun t => mul (mul q q) t) hsq)
    (Eqv.trans (mul_neg (mul q q) q)
      (Eqv.trans (congrArg1 neg (Eqv.trans (mul_comm (mul q q) q) h6)) (neg_neg one)))

-- Branch permutation: w^3 = 1 and eta^3 = c give (w eta)^3 = c (the three Family II branches).
theorem branch_cube_root (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a)) (one_mul : ∀ a, Eqv (mul one a) a)
    (w eta c : R) (hw : Eqv (mul w (mul w w)) one) (he : Eqv (mul eta (mul eta eta)) c) :
    Eqv (mul (mul w eta) (mul (mul w eta) (mul w eta))) c :=
  Eqv.trans (congrArg1 (fun t => mul (mul w eta) t) (mul_four_swap mul mul_assoc mul_comm w eta w eta))
    (Eqv.trans (mul_four_swap mul mul_assoc mul_comm w eta (mul w w) (mul eta eta))
      (Eqv.trans (congrArg2 mul hw he) (one_mul c)))

-- Kummer law (Epoch 2): e (zam Rg + zbj Kw) = zam (e (Rg + Kw) - e Kw) + zbj (e Kw), with e = zeta^j - 1:
-- every Galois twist is determined by D_00 = Rg + Kw and the wall vector e Kw.
theorem kummer_law_from_two_characters (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_neg : ∀ a, Eqv (add a (neg a)) zero) (add_zero : ∀ a, Eqv (add a zero) a)
    (left_distrib : ∀ a b c, Eqv (mul a (add b c)) (add (mul a b) (mul a c)))
    (mul_assoc : ∀ a b c, Eqv (mul (mul a b) c) (mul a (mul b c)))
    (mul_comm : ∀ a b, Eqv (mul a b) (mul b a)) (e zam zbj Rg Kw : R) :
    Eqv (mul e (add (mul zam Rg) (mul zbj Kw)))
        (add (mul zam (add (mul e (add Rg Kw)) (neg (mul e Kw)))) (mul zbj (mul e Kw))) :=
  Eqv.trans
    (Eqv.trans (left_distrib e (mul zam Rg) (mul zbj Kw))
      (congrArg2 add (mul_left_comm mul mul_assoc mul_comm e zam Rg) (mul_left_comm mul mul_assoc mul_comm e zbj Kw)))
    (Eqv.symm
      (congrArg1 (fun t => add (mul zam t) (mul zbj (mul e Kw)))
        (Eqv.trans (congrArg1 (fun t => add t (neg (mul e Kw))) (left_distrib e Rg Kw))
          (Eqv.trans (add_assoc (mul e Rg) (mul e Kw) (neg (mul e Kw)))
            (Eqv.trans (congrArg1 (fun t => add (mul e Rg) t) (add_neg (mul e Kw))) (add_zero (mul e Rg)))))))

-- At the singular fiber s^2 = 3: 2a = 1 - 3 gives 2a + 2 = 0 (a = -1).
theorem two_a_plus_two_at_singular_fiber (add_assoc : ∀ a b c, Eqv (add (add a b) c) (add a (add b c)))
    (add_comm : ∀ a b, Eqv (add a b) (add b a)) (add_neg : ∀ a, Eqv (add a (neg a)) zero)
    (zero_add : ∀ a, Eqv (add zero a) a) (neg_add : ∀ a b, Eqv (neg (add a b)) (add (neg a) (neg b)))
    (two twoa : R) (h : Eqv twoa (add one (neg (add two one)))) : Eqv (add twoa two) zero :=
  Eqv.trans
    (congrArg1 (fun t => add t two)
      (Eqv.trans h
        (Eqv.trans (congrArg1 (fun t => add one t) (Eqv.trans (neg_add two one) (add_comm (neg two) (neg one))))
          (Eqv.trans (Eqv.symm (add_assoc one (neg one) (neg two)))
            (Eqv.trans (congrArg1 (fun t => add t (neg two)) (add_neg one)) (zero_add (neg two)))))))
    (Eqv.trans (add_comm (neg two) two) (add_neg two))

end RefereeSexticPrelude
