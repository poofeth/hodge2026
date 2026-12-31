namespace Budgets

theorem rightCancel {a b m : Nat} (h : a + m = b + m) : a = b := by
  induction m with
  | zero => exact h
  | succ m ih => exact ih (Nat.succ.inj h)

theorem leftCancel {a b m : Nat} (h : m + a = m + b) : a = b :=
  rightCancel ((Nat.add_comm a m).trans (h.trans (Nat.add_comm m b)))


-- In total degree two the incoming and outgoing dimensions are
-- identified separately, so these additions avoid truncated subtraction.
theorem sixfoldEvaluation (h : Nat)
    (page : h + (6 + 7) = 48 + 15 + 1 + 6) : h = 57 :=
  rightCancel (m := 6 + 7) (show h + (6 + 7) = 57 + (6 + 7) from page)

theorem fourfoldObstruction (a e h : Nat) (ha : 8 ≤ a) (he : 2 ≤ e)
    (page : h = 26 + a * a + (a + a) + e) : 108 ≤ h := by
  have b : 26 + 8 * 8 + (8 + 8) + 2 ≤ 26 + a * a + (a + a) + e :=
    Nat.add_le_add (Nat.add_le_add
      (Nat.add_le_add (Nat.le_refl 26) (Nat.mul_le_mul ha ha))
      (Nat.add_le_add ha ha)) he
  exact page.symm ▸ b

-- Two arrows can spend two intrinsic degrees. Three arrows with
-- the first degree at least three must spend exactly (3,0,0).
theorem noTwoStep (p q : Nat) (hp : 3 ≤ p) (h : p + q = 2) : False :=
  Nat.not_succ_le_self 2 (Nat.le_trans hp
    (h ▸ Nat.le_add_right p q : p ≤ 2))

theorem onlyThreeStep (p q r : Nat) (hp : 3 ≤ p) (h : p + q + r = 3) :
    p = 3 ∧ q = 0 ∧ r = 0 := by
  have h1 := (Nat.add_assoc p q r).symm.trans h
  have h2 : p ≤ 3 := h1 ▸ Nat.le_add_right p (q+r)
  have hp3 := Nat.le_antisymm h2 hp
  have h3 : p + (q + r) = p + 0 := h1.trans hp3.symm
  have h4 : q + r = 0 := leftCancel h3
  exact ⟨hp3,Nat.le_antisymm (h4 ▸ Nat.le_add_right q r) (Nat.zero_le q),
             Nat.le_antisymm (h4 ▸ Nat.le_add_left r q) (Nat.zero_le r)⟩

-- Count endpoints and one spare vertex at every strict interior level.
theorem longestPath (m c interior : Nat)
    (visits : interior + 2 ≤ c) (spares : c + interior ≤ m) :
    (interior + 2) + interior ≤ m :=
  Nat.le_trans (Nat.add_le_add_right visits interior) spares

-- In dimension three over the field of discriminant -7 at least four
-- asymmetric points are needed. The rest each use at least one rank.
theorem tooFewMarks (asym extra : Nat) (imbalance : 4 ≤ asym)
    (budget : 3 * asym + extra ≤ 12) : asym + extra ≤ 4 := by
  have x : 12 ≤ 3 * asym := Nat.mul_le_mul (Nat.le_refl 3) imbalance
  have y : 12 + extra ≤ 12 := Nat.le_trans (Nat.add_le_add_right x extra) budget
  have z := Nat.le_antisymm y (Nat.le_add_right 12 extra)
  have h : extra = 0 := leftCancel (show 12 + extra = 12 + 0 from z)
  have upper : asym ≤ 4 := by
    apply Nat.le_of_lt_succ
    apply Nat.lt_of_not_ge
    intro contra
    have a : 15 ≤ 3 * asym := Nat.mul_le_mul (Nat.le_refl 3) contra
    have b : 15 ≤ 12 := Nat.le_trans (Nat.le_trans a
      (Nat.le_add_right (3*asym) extra)) budget
    exact Nat.not_succ_le_self 12 (Nat.le_trans (show 13 ≤ 15 from
      Nat.le.step (Nat.le.step (Nat.le_refl 13))) b)
  exact h.symm ▸ (show asym + 0 ≤ 4 from upper)

end Budgets
