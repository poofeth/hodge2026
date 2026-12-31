/-
Abstract correspondence-algebra identities behind the Stage 4 reduction (zero imports, rewriting only).

`M` is any set of correspondences with an associative composition `mul` (and, where needed, a zero,
an addition, an integer scaling and a transpose).  Nothing about cohomology is assumed: each theorem
is a pure consequence of the stated hypotheses, so it applies verbatim to operators on H^*(X) and to
cycle classes modulo any adequate equivalence relation.
-/
namespace CorrAlgebra

section
variable {M : Type} (mul : M → M → M) (zero : M)

/-- Naive coupling, left side.  If the V-projector kills everything pulled back from the base
    (PV o pi^* = 0), then PV o (pi^* o D o pi_*) = 0 for every base correspondence D:
    (pi x pi)^* of a base Lefschetz inverse never acts on H^*(B, R^1). -/
theorem naive_coupling_left
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (zero_mul : ∀ x, mul zero x = zero)
    (PV piUp piLow D : M) (h : mul PV piUp = zero) :
    mul PV (mul piUp (mul D piLow)) = zero := by
  rw [← assoc, h, zero_mul]

/-- Naive coupling, right side:  (pi^* o D o pi_*) o PV = 0  when pi_* o PV = 0. -/
theorem naive_coupling_right
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (mul_zero : ∀ x, mul x zero = zero)
    (PV piUp piLow D : M) (h : mul piLow PV = zero) :
    mul (mul piUp (mul D piLow)) PV = zero := by
  rw [assoc, assoc, h, mul_zero, mul_zero]

/-- The V-block of any pulled back base correspondence vanishes. -/
theorem naive_coupling_sandwich
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (zero_mul : ∀ x, mul zero x = zero)
    (PV piUp piLow D : M) (h : mul PV piUp = zero) :
    mul (mul PV (mul piUp (mul D piLow))) PV = zero := by
  rw [naive_coupling_left mul zero assoc zero_mul PV piUp piLow D h, zero_mul]

/-- If the projector P is idempotent and commutes with R, then the P-block of R is R o P:
    the Segre class restricts to the V-part. -/
theorem block_of_commuting_projector
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (Pr R : M) (hcomm : mul Pr R = mul R Pr) (hidem : mul Pr Pr = Pr) :
    mul Pr (mul R Pr) = mul R Pr := by
  rw [← assoc, hcomm, assoc, hidem]

/-- Right inverse from a splitting.  Let L = i_* i^* (restriction to a hyperplane surface followed
    by Gysin), rho a correspondence from the surface with i^* rho = P, P rho^t = rho^t and
    i_* rho^t = e (the identity of H^4).  Then L o (rho rho^t) = e. -/
theorem lefschetz_right_inverse_from_splitting
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (L iLow iUp rho rhoT Pr e : M)
    (hL : L = mul iLow iUp) (hP : mul iUp rho = Pr) (hPr : mul Pr rhoT = rhoT)
    (he : mul iLow rhoT = e) :
    mul L (mul rho rhoT) = e := by
  rw [hL, assoc, ← assoc iUp rho rhoT, hP, hPr, he]

/-- Left inverse from a splitting:  (rho rho^t) o L = e'  when rho^t i_* = P, P i^* = i^* and
    rho i^* = e' (the identity of H^2). -/
theorem lefschetz_left_inverse_from_splitting
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (L iLow iUp rho rhoT Pr e : M)
    (hL : L = mul iLow iUp) (hT : mul rhoT iLow = Pr) (hPi : mul Pr iUp = iUp)
    (he : mul rho iUp = e) :
    mul (mul rho rhoT) L = e := by
  rw [hL, assoc, ← assoc rhoT iLow iUp, hT, hPi, he]

/-- Surface domination.  If A is any degree -2 correspondence (for instance Gamma Gamma^t for a
    correspondence Gamma from a surface) such that the degree 0 composite G = A o L has a left
    inverse Q (a polynomial in G when G is invertible on the relevant piece), then Q o A is a
    left inverse of L. -/
theorem lefschetz_inverse_from_invertible_composite
    (assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z))
    (A L G Q e : M) (hG : mul A L = G) (hQ : mul Q G = e) :
    mul (mul Q A) L = e := by
  rw [assoc, hG, hQ]

/-- Uniqueness transfer.  If two candidates R, R' are both sent to the same class by an injective
    map Phi (multiplication by H^2 on H^{2n-2}(X x X), injective by hard Lefschetz), they agree. -/
theorem segre_class_unique (Phi : M → M) (inj : ∀ x y, Phi x = Phi y → x = y)
    (R R' target : M) (h : Phi R = target) (h' : Phi R' = target) : R = R' :=
  inj R R' (h.trans h'.symm)

end

section
variable {M : Type} (mul : M → M → M) (add : M → M → M) (smul : Int → M → M) (T : M → M)

/-- Transposition swaps the weights.  If R solves
      a^2 R L^2 + 2ab L R L + b^2 L^2 R = (a+b) L
    and T is an additive, scaling-compatible anti-automorphism fixing L, then T R solves
      a^2 L^2 R' + 2ab L R' L + b^2 R' L^2 = (a+b) L,
    which is the same equation with a and b exchanged. -/
theorem transpose_swaps_weights
    (T_add : ∀ x y, T (add x y) = add (T x) (T y))
    (T_mul : ∀ x y, T (mul x y) = mul (T y) (T x))
    (T_smul : ∀ c x, T (smul c x) = smul c (T x))
    (L R : M) (hTL : T L = L) (a b : Int)
    (h : add (add (smul (a * a) (mul R (mul L L))) (smul (2 * a * b) (mul L (mul R L))))
           (smul (b * b) (mul (mul L L) R)) = smul (a + b) L) :
    add (add (smul (a * a) (mul (mul L L) (T R))) (smul (2 * a * b) (mul (mul L (T R)) L)))
      (smul (b * b) (mul (T R) (mul L L))) = smul (a + b) L := by
  have h2 := congrArg T h
  rw [T_add, T_add] at h2
  repeat rw [T_smul] at h2
  repeat rw [T_mul] at h2
  rw [hTL] at h2
  exact h2

end

/-- Dimension bookkeeping on X x X for a threefold X over a surface B (dim X x X = 6, fibers of
    X x X -> B x B are surfaces).  A codimension 2 cycle has dimension 4.  Over a base locus of
    dimension s its fibers have dimension 4 - s: whole fibers for s = 2, relative divisors for
    s = 3, relative zero-cycles for s = 4, and nothing for s < 2. -/
theorem support_dimension_table :
    (4 - 2 = 2) ∧ (4 - 3 = 1) ∧ (4 - 4 = 0) ∧ ∀ s, s < 2 → 2 < 4 - s := by
  decide

/-- Degree shift of a codimension c correspondence on a threefold: 2c - 6.
    Codimension 2 lowers degree by 2 (like R and Lambda); codimension 3 preserves degree
    (relative projectors pushed forward from X x_B X have codimension 1 + 2 = 3). -/
theorem degree_shift_table : (2 * 2 - 6 : Int) = -2 ∧ (2 * 3 - 6 : Int) = 0 ∧ (1 + 2 = 3) := by
  decide

end CorrAlgebra
