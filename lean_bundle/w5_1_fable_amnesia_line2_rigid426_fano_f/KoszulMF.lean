/-
  KoszulMF.lean  (zero-import, Lean 4.37.1, permitted_axioms = [])

  Core algebra behind the Wave 5 blind inverse Orlov matrix-factorization benchmark.

  A matrix factorization of a potential F over a commutative ring R is a pair of square
  matrices (A, B) with A * B = B * A = F . I.  The locked evaluator accepts a block only
  when this identity holds entrywise (as homogeneous polynomials over F_p), and only then
  does it read off a Kapustin-Li supertrace class in the Jacobian ring.  The construction
  used to solve rung1 presents F = g1*h1 + g2*h2 (+ g3*h3) and builds Koszul matrices from
  that presentation; the whole method is sound only because those matrices multiply to F.I.

  This file proves that soundness over an arbitrary commutative ring, with no imports and
  no external axioms.  A minimal commutative-ring class is defined from scratch and every
  step is equational.  We discharge the full rank-2 (two-generator) Koszul factorization as
  A * B = F . I and B * A = F . I, after establishing the sign lemmas that make it work.
-/

namespace KoszulMF

class CRing (R : Type) where
  add : R → R → R
  mul : R → R → R
  neg : R → R
  zero : R
  one : R
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a, mul a one = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

variable {R : Type} [CRing R]

local infixl:65 " |+| " => CRing.add
local infixl:70 " |*| " => CRing.mul
local notation "𝟎" => CRing.zero

theorem zero_add (a : R) : (𝟎 |+| a) = a := by
  rw [CRing.add_comm]; exact CRing.add_zero a

theorem neg_add (a : R) : (CRing.neg a |+| a) = 𝟎 := by
  rw [CRing.add_comm]; exact CRing.add_neg a

theorem right_distrib (a b c : R) : ((a |+| b) |*| c) = (a |*| c) |+| (b |*| c) := by
  rw [CRing.mul_comm, CRing.left_distrib, CRing.mul_comm c a, CRing.mul_comm c b]

/-- Left cancellation in the additive group. -/
theorem add_left_cancel {a b c : R} (h : (a |+| b) = (a |+| c)) : b = c := by
  have h2 : (CRing.neg a |+| (a |+| b)) = (CRing.neg a |+| (a |+| c)) := by rw [h]
  rw [← CRing.add_assoc, ← CRing.add_assoc, neg_add, zero_add, zero_add] at h2
  exact h2

theorem mul_zero (a : R) : (a |*| 𝟎) = 𝟎 := by
  have key : ((a |*| 𝟎) |+| (a |*| 𝟎)) = ((a |*| 𝟎) |+| 𝟎) := by
    rw [CRing.add_zero, ← CRing.left_distrib, CRing.add_zero]
  exact add_left_cancel key

theorem zero_mul (a : R) : (𝟎 |*| a) = 𝟎 := by
  rw [CRing.mul_comm]; exact mul_zero a

/-- Pull a negation out of a product on the right. -/
theorem mul_neg (a b : R) : (a |*| CRing.neg b) = CRing.neg (a |*| b) := by
  have h2 : ((a |*| b) |+| (a |*| CRing.neg b)) = ((a |*| b) |+| CRing.neg (a |*| b)) := by
    rw [← CRing.left_distrib, CRing.add_neg, mul_zero, CRing.add_neg]
  exact add_left_cancel h2

/-- Pull a negation out of a product on the left. -/
theorem neg_mul (a b : R) : (CRing.neg a |*| b) = CRing.neg (a |*| b) := by
  rw [CRing.mul_comm, mul_neg, CRing.mul_comm]

/-- Double negation. -/
theorem neg_neg (a : R) : CRing.neg (CRing.neg a) = a := by
  have h : (CRing.neg a |+| CRing.neg (CRing.neg a)) = (CRing.neg a |+| a) := by
    rw [CRing.add_neg, neg_add]
  exact add_left_cancel h

/-- A product of two negations is the plain product. -/
theorem neg_mul_neg (a b : R) : (CRing.neg a |*| CRing.neg b) = (a |*| b) := by
  rw [neg_mul, mul_neg, neg_neg]

/- ===================== Rank-2 (two-generator) Koszul ===================== -/

structure Mat2 (R : Type) where
  a11 : R
  a12 : R
  a21 : R
  a22 : R

def Mat2.mul (M N : Mat2 R) : Mat2 R :=
  { a11 := (M.a11 |*| N.a11) |+| (M.a12 |*| N.a21)
    a12 := (M.a11 |*| N.a12) |+| (M.a12 |*| N.a22)
    a21 := (M.a21 |*| N.a11) |+| (M.a22 |*| N.a21)
    a22 := (M.a21 |*| N.a12) |+| (M.a22 |*| N.a22) }

def Mat2.scalar (f : R) : Mat2 R := { a11 := f, a12 := 𝟎, a21 := 𝟎, a22 := f }

/-- A = [[g1, -h2],[g2, h1]]. -/
def A2 (g1 g2 h1 h2 : R) : Mat2 R := { a11 := g1, a12 := CRing.neg h2, a21 := g2, a22 := h1 }

/-- B = [[h1, h2],[-g2, g1]]. -/
def B2 (g1 g2 h1 h2 : R) : Mat2 R := { a11 := h1, a12 := h2, a21 := CRing.neg g2, a22 := g1 }

/-- The potential presented by the two generators, inlined to avoid defeq friction. -/
abbrev pot2 (g1 g2 h1 h2 : R) : R := (g1 |*| h1) |+| (g2 |*| h2)

/-- A * B = F . I  for the two-generator Koszul factorization. -/
theorem koszul2_AB (g1 g2 h1 h2 : R) :
    (A2 g1 g2 h1 h2).mul (B2 g1 g2 h1 h2) = Mat2.scalar ((g1 |*| h1) |+| (g2 |*| h2)) := by
  show Mat2.mk
      ((g1 |*| h1) |+| (CRing.neg h2 |*| CRing.neg g2))
      ((g1 |*| h2) |+| (CRing.neg h2 |*| g1))
      ((g2 |*| h1) |+| (h1 |*| CRing.neg g2))
      ((g2 |*| h2) |+| (h1 |*| g1))
    = Mat2.mk ((g1 |*| h1) |+| (g2 |*| h2)) 𝟎 𝟎 ((g1 |*| h1) |+| (g2 |*| h2))
  have e11 : ((g1 |*| h1) |+| (CRing.neg h2 |*| CRing.neg g2)) = ((g1 |*| h1) |+| (g2 |*| h2)) := by
    rw [neg_mul_neg, CRing.mul_comm h2 g2]
  have e12 : ((g1 |*| h2) |+| (CRing.neg h2 |*| g1)) = 𝟎 := by
    rw [neg_mul, CRing.mul_comm h2 g1, CRing.add_neg]
  have e21 : ((g2 |*| h1) |+| (h1 |*| CRing.neg g2)) = 𝟎 := by
    rw [mul_neg, CRing.mul_comm h1 g2, CRing.add_neg]
  have e22 : ((g2 |*| h2) |+| (h1 |*| g1)) = ((g1 |*| h1) |+| (g2 |*| h2)) := by
    rw [CRing.mul_comm h1 g1, CRing.add_comm]
  rw [e11, e12, e21, e22]

/-- B * A = F . I  for the two-generator Koszul factorization. -/
theorem koszul2_BA (g1 g2 h1 h2 : R) :
    (B2 g1 g2 h1 h2).mul (A2 g1 g2 h1 h2) = Mat2.scalar ((g1 |*| h1) |+| (g2 |*| h2)) := by
  show Mat2.mk
      ((h1 |*| g1) |+| (h2 |*| g2))
      ((h1 |*| CRing.neg h2) |+| (h2 |*| h1))
      ((CRing.neg g2 |*| g1) |+| (g1 |*| g2))
      ((CRing.neg g2 |*| CRing.neg h2) |+| (g1 |*| h1))
    = Mat2.mk ((g1 |*| h1) |+| (g2 |*| h2)) 𝟎 𝟎 ((g1 |*| h1) |+| (g2 |*| h2))
  have e11 : ((h1 |*| g1) |+| (h2 |*| g2)) = ((g1 |*| h1) |+| (g2 |*| h2)) := by
    rw [CRing.mul_comm h1 g1, CRing.mul_comm h2 g2]
  have e12 : ((h1 |*| CRing.neg h2) |+| (h2 |*| h1)) = 𝟎 := by
    rw [mul_neg, CRing.mul_comm h2 h1, neg_add]
  have e21 : ((CRing.neg g2 |*| g1) |+| (g1 |*| g2)) = 𝟎 := by
    rw [neg_mul, CRing.mul_comm g2 g1, neg_add]
  have e22 : ((CRing.neg g2 |*| CRing.neg h2) |+| (g1 |*| h1)) = ((g1 |*| h1) |+| (g2 |*| h2)) := by
    rw [neg_mul_neg, CRing.mul_comm g2 h2, CRing.add_comm]
  rw [e11, e12, e21, e22]

end KoszulMF
