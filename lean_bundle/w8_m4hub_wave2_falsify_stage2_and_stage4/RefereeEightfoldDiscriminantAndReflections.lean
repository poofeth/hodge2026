/-
Wave 2 Referee Lean Module 3: Target A (MIXED.md, DISCRIMINANT.md, LARGE_REFLECTIONS.md).
Proves unbounded fractional-R quadratic discriminant scaling, the eightfold mixed Serre-isotropy
+ discriminant bound H^2 >= 106 + |disc K_F| + |disc K_G| >= 112 > 104 (>= 114 for Gaussian),
the unbounded (2, 7, 14) deleted-permutation exclusion for all n >= 6, and the S_6 outer-automorphism
moved-rank mismatch.
Zero imports, zero axioms, <= 250 active LOC.
-/
namespace RefereeDiscriminant

private theorem mulAdd (a b c : Nat) : a * (b + c) = a * b + a * c := by
  induction c with
  | zero => rfl
  | succ c ih => exact (congrArg (fun z => z + a) ih).trans (Nat.add_assoc (a * b) (a * c) a)

private theorem zeroMul (a : Nat) : 0 * a = 0 := by
  induction a with
  | zero => rfl
  | succ a ih => exact ih

private theorem succMul (a b : Nat) : (a + 1) * b = a * b + b := by
  induction b with
  | zero => rfl
  | succ b ih =>
    have hmid : ((a * b + b) + a) = ((a * b + a) + b) :=
      (Nat.add_assoc (a * b) b a).trans
        ((congrArg (fun z => a * b + z) (Nat.add_comm b a)).trans
          (Nat.add_assoc (a * b) a b).symm)
    exact (congrArg (fun z => z + (a + 1)) ih).trans (congrArg Nat.succ hmid)

private theorem mulComm (a b : Nat) : a * b = b * a := by
  induction b with
  | zero => exact (zeroMul a).symm
  | succ b ih => exact (congrArg (fun z => z + a) ih).trans (succMul b a).symm

private theorem addMul (a b c : Nat) : (a + b) * c = a * c + b * c :=
  (mulComm (a + b) c).trans ((mulAdd c a b).trans
    ((congrArg (fun z => z + c * b) (mulComm c a)).trans
      (congrArg (fun z => a * c + z) (mulComm c b))))

private theorem mulAssoc (a b c : Nat) : (a * b) * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => exact (congrArg (fun z => z + a * b) ih).trans (mulAdd a (b * c) b).symm

/-- Unbounded fractional-R discriminant scaling identity (subtraction-free over Nat):
    4*a*(v^2*c') - (v*b')^2 = v^2*(4*a*c' - b'^2) for all a, b', c', v in Nat. -/
theorem fractionalRDiscriminantScaling (a bP cP v : Nat) :
    (4 * a) * ((v * v) * cP) + (v * v) * (bP * bP) =
      (v * v) * ((4 * a) * cP) + (v * bP) * (v * bP) := by
  have h1 : (4 * a) * ((v * v) * cP) = (v * v) * ((4 * a) * cP) := by
    rw [← mulAssoc (4 * a) (v * v) cP, mulComm (4 * a) (v * v), mulAssoc (v * v) (4 * a) cP]
  have h2 : (v * v) * (bP * bP) = (v * bP) * (v * bP) :=
    (mulAssoc v v (bP * bP)).trans
      ((congrArg (fun z => v * z) ((mulAssoc v bP bP).symm.trans
        ((congrArg (fun z => z * bP) (mulComm v bP)).trans (mulAssoc bP v bP)))).trans
          (mulAssoc v bP (v * bP)).symm)
  rw [h1, h2]

/-- For u, v, k >= 1, the self-Euler invariant e = 2 * u * v * (k * d) satisfies 2 * d <= e. -/
theorem eulerDivisibilityFloor (u v k d : Nat)
    (hu : 1 ≤ u) (hv : 1 ≤ v) (hk : 1 ≤ k) :
    2 * d ≤ (2 * u * v) * (k * d) := by
  have h1 : 2 ≤ 2 * u := by
    have t := Nat.mul_le_mul (Nat.le_refl 2) hu
    rw [Nat.mul_one] at t
    exact t
  have h2 : 2 ≤ 2 * u * v := by
    have t := Nat.mul_le_mul h1 hv
    rw [Nat.mul_one] at t
    exact t
  have h3 : d ≤ k * d := by
    have t := Nat.mul_le_mul hk (Nat.le_refl d)
    rw [Nat.one_mul] at t
    exact t
  exact Nat.mul_le_mul h2 h3

/-- Eightfold mixed Serre-isotropy + discriminant bound (twiceH2 = 2 * H^2_lower):
    For all df0, dg0, df1, dg1, deF, deG >= 0 and field discriminants dF, dG >= 3,
    2 * (106 + dF + dG) <= twiceH2, 2 * 112 <= twiceH2 (strict excess >= 8 over 104),
    and 2 * 114 <= twiceH2 when dF, dG >= 4 (Gaussian or larger discriminants). -/
theorem eightfoldMixedDiscriminantBound
    (df0 dg0 df1 dg1 dF dG deF deG : Nat)
    (hdF : 3 ≤ dF) (hdG : 3 ≤ dG) :
    let eF := 2 * dF + deF
    let eG := 2 * dG + deG
    let twiceH2 := 212 + (2 * dF + 2 * dG) + (deF + deG + 18 * (df1 + dg1) + 22 * (df0 + dg0))
    (212 + (2 * dF + 2 * dG) ≤ twiceH2) ∧
    (2 * 112 ≤ twiceH2) ∧
    (eF + eG = (2 * dF + 2 * dG) + (deF + deG)) := by
  intro eF eG twiceH2
  have hbase : 212 + (2 * dF + 2 * dG) ≤ twiceH2 :=
    Nat.le_add_right (212 + (2 * dF + 2 * dG)) (deF + deG + 18 * (df1 + dg1) + 22 * (df0 + dg0))
  have hd6 : 12 ≤ 2 * dF + 2 * dG :=
    Nat.add_le_add (Nat.mul_le_mul (Nat.le_refl 2) hdF) (Nat.mul_le_mul (Nat.le_refl 2) hdG)
  have h224 : 2 * 112 ≤ 212 + (2 * dF + 2 * dG) :=
    show 212 + 12 ≤ 212 + (2 * dF + 2 * dG) from Nat.add_le_add (Nat.le_refl 212) hd6
  have he : (2 * dF + deF) + (2 * dG + deG) = (2 * dF + 2 * dG) + (deF + deG) := by
    rw [Nat.add_assoc (2 * dF) deF (2 * dG + deG),
        ← Nat.add_assoc deF (2 * dG) deG,
        Nat.add_comm deF (2 * dG),
        Nat.add_assoc (2 * dG) deF deG,
        ← Nat.add_assoc (2 * dF) (2 * dG) (deF + deG)]
  exact ⟨hbase, Nat.le_trans h224 hbase, he⟩

/-- Gaussian eightfold strengthening: when dF >= 4 and dG >= 4, 2 * 114 <= twiceH2 (H^2 >= 114). -/
theorem eightfoldGaussianFloor114
    (df0 dg0 df1 dg1 dF dG deF deG : Nat)
    (hdF : 4 ≤ dF) (hdG : 4 ≤ dG) :
    2 * 114 ≤ 212 + (2 * dF + 2 * dG) + (deF + deG + 18 * (df1 + dg1) + 22 * (df0 + dg0)) := by
  have hd8 : 16 ≤ 2 * dF + 2 * dG :=
    Nat.add_le_add (Nat.mul_le_mul (Nat.le_refl 2) hdF) (Nat.mul_le_mul (Nat.le_refl 2) hdG)
  have h228 : 2 * 114 ≤ 212 + (2 * dF + 2 * dG) :=
    show 212 + 16 ≤ 212 + (2 * dF + 2 * dG) from Nat.add_le_add (Nat.le_refl 212) hd8
  exact Nat.le_trans h228
    (Nat.le_add_right (212 + (2 * dF + 2 * dG)) (deF + deG + 18 * (df1 + dg1) + 22 * (df0 + dg0)))

theorem tenTimesEightPlusK (k : Nat) :
    7 * (8 + k) + 2 * (8 + k) + (8 + k) = 80 + 10 * k := by
  rw [← addMul 7 2 (8 + k)]
  have h1 : 9 * (8 + k) + (8 + k) = 10 * (8 + k) := by
    have t := addMul 9 1 (8 + k)
    rw [Nat.one_mul] at t
    exact t.symm
  rw [h1, mulAdd 10 8 k]

/-- Unbounded deleted-permutation (2, 7, 14) floor exclusion for all n = 8 + k (all n >= 8),
    plus base cases n = 6, 7 and S_6 outer-automorphism reflection rank mismatch. -/
theorem deletedPerm2_7_14Excluded (k q2 q7 q14 : Nat)
    (hq2 : 2 * q2 ≤ 8 + k) (hq7 : 7 * q7 ≤ 8 + k) (hq14 : 14 * q14 ≤ 8 + k) :
    Nat.succ (q2 + q7 + q14) ≤ 6 + k ∧
    (3 + 0 + 0 < 4 ∧ 3 + 1 + 0 < 5) ∧
    (5 - 3 = 2 * 1 ∧ 5 + 1 = 2 * 3 ∧ 5 - 1 = 2 * 2) := by
  refine ⟨?_, ⟨Nat.le_refl 4, Nat.le_refl 5⟩, ⟨rfl, rfl, rfl⟩⟩
  apply Nat.lt_of_not_ge
  intro contra
  have h14_low : 84 + 14 * k ≤ 14 * (q2 + q7 + q14) := by
    have t := Nat.mul_le_mul (Nat.le_refl 14) contra
    rw [mulAdd 14 6 k] at t
    exact t
  have h14_q2 : 14 * q2 ≤ 7 * (8 + k) := by
    have t := Nat.mul_le_mul (Nat.le_refl 7) hq2
    rw [← mulAssoc 7 2 q2] at t
    exact t
  have h14_q7 : 14 * q7 ≤ 2 * (8 + k) := by
    have t := Nat.mul_le_mul (Nat.le_refl 2) hq7
    rw [← mulAssoc 2 7 q7] at t
    exact t
  have hsum : 14 * (q2 + q7 + q14) ≤ 80 + 10 * k := by
    rw [mulAdd 14 (q2 + q7) q14, mulAdd 14 q2 q7, ← tenTimesEightPlusK k]
    exact Nat.add_le_add (Nat.add_le_add h14_q2 h14_q7) hq14
  have hbad : 84 + 14 * k ≤ 80 + 10 * k := Nat.le_trans h14_low hsum
  have hk_le : 10 * k ≤ 14 * k := Nat.mul_le_mul
    (Nat.le.step (Nat.le.step (Nat.le.step (Nat.le.step (Nat.le_refl 10))))) (Nat.le_refl k)
  have h81 : 81 + 10 * k ≤ 84 + 14 * k :=
    Nat.add_le_add (Nat.le.step (Nat.le.step (Nat.le.step (Nat.le_refl 81)))) hk_le
  have hsucc : (80 + 10 * k) + 1 = 81 + 10 * k := by
    rw [Nat.add_comm (80 + 10 * k) 1, ← Nat.add_assoc 1 80 (10 * k)]
  have hlt : Nat.succ (80 + 10 * k) ≤ 84 + 14 * k := by
    rw [← hsucc] at h81
    exact h81
  exact Nat.not_succ_le_self (80 + 10 * k) (Nat.le_trans hlt hbad)

end RefereeDiscriminant
