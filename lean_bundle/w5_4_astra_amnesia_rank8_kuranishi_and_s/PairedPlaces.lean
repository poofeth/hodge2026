/- The finite part of the rank obstruction. The geometric hypotheses and
   their deduction from the character are in RANK8.md. -/
namespace PairedPlaces

theorem mixedZeros (off diag defect : Nat)
    (h : off * off + diag * diag + defect = 0) :
    off = 0 ∧ diag = 0 ∧ defect = 0 := by
  have k := Nat.eq_zero_of_add_eq_zero_right h
  have a := Nat.mul_eq_zero.mp (Nat.eq_zero_of_add_eq_zero_right k)
  have b := Nat.mul_eq_zero.mp (Nat.eq_zero_of_add_eq_zero_left k)
  exact ⟨a.elim id id, b.elim id id, Nat.eq_zero_of_add_eq_zero_left h⟩

/- h is the quadratic evaluation dimension; r is the second compound rank.
   The pencil bound follows from exclusion of common two-plane support. -/
structure Profile (n : Nat) where
  s : Nat
  d : Nat
  h : Nat
  r : Nat
  slope : 3 ≤ s
  includeLinear : s ≤ d
  interpolate : 7 ≤ n → s = 3 → d = 3 → 6 ≤ h
  affineImage : s = 3 → d = 3 → h + r ≤ 10
  pencil : s = 3 → 5 ≤ r

theorem featureMinimum {n : Nat} (p : Profile n) : 3 ≤ p.d :=
  Nat.le_trans p.slope p.includeLinear

theorem noThree {n : Nat} (p : Profile n) (many : 7 ≤ n) : 4 ≤ p.d := by
  cases Nat.lt_or_eq_of_le (featureMinimum p) with
  | inl h => exact h
  | inr h =>
    have s3 : p.s = 3 := Nat.le_antisymm
      (Nat.le_trans p.includeLinear (Nat.le_of_eq h.symm)) p.slope
    have lo := Nat.add_le_add (p.interpolate many s3 h.symm) (p.pencil s3)
    exact False.elim (Nat.not_succ_le_self 10
      (Nat.le_trans lo (p.affineImage s3 h.symm)))

theorem supportLower {n : Nat} (x y : Profile n) (cap : 1 + x.d + y.d ≤ n) :
    9 ≤ n := by
  have seven : 7 ≤ n := Nat.le_trans
    (Nat.add_le_add (Nat.add_le_add_left (featureMinimum x) 1) (featureMinimum y)) cap
  exact Nat.le_trans
    (Nat.add_le_add (Nat.add_le_add_left (noThree x seven) 1) (noThree y seven)) cap

theorem excludeRankEight {n : Nat} (x y : Profile n)
    (cap : 1 + x.d + y.d ≤ n) (mass : n ≤ 8) : False :=
  Nat.not_succ_le_self 8 (Nat.le_trans (supportLower x y cap) mass)

/- The stronger argument uses only the first three Chern degrees. -/
theorem lowDegreeConflict {n h d r : Nat}
    (mixed : d + 4 ≤ n) (interpolate : n ≤ h + 1)
    (second : h + r ≤ d + 7) (pencil : 5 ≤ r) : False := by
  have hi : d + 4 ≤ h + 1 := Nat.le_trans mixed interpolate
  have lo : h + 5 ≤ d + 7 :=
    Nat.le_trans (Nat.add_le_add_left pencil h) second
  exact Nat.not_succ_le_self (d+7) (Nat.le_trans (Nat.add_le_add_right hi 4) lo)

theorem fourOnLine {n l : Nat} (mass : n ≤ 8) (two : l + 4 ≤ n) :
    l ≤ 4 := by
  exact Nat.le_of_not_lt fun h => Nat.not_le_of_lt
    (Nat.add_lt_add_right h 4) (Nat.le_trans two mass)

theorem twoPlaceCap {s n : Nat} (pencil : 3 ≤ s) (bound : s + s + 1 ≤ n)
    (mass : n ≤ 8) : s = 3 := by
  apply Nat.le_antisymm _ pencil
  apply Nat.le_of_not_lt
  intro tooBig
  have no : 9 ≤ 8 := Nat.le_trans
    (Nat.add_le_add_right (Nat.add_le_add tooBig tooBig) 1)
    (Nat.le_trans bound mass)
  exact Nat.not_succ_le_self 8 no

theorem localRankProduct :
    18 + 8 * 8 + 18 = 100 ∧ 8 + 18 * 8 + 8 * 18 + 8 = 304 ∧
    1 + 8 * 8 + 18 * 18 + 8 * 8 + 1 = 454 :=
  ⟨rfl, rfl, rfl⟩

theorem targetMoments :
    3 * 17 = 51 ∧ 3 * 4 * 136 = 1632 ∧ 204 * 3 = 9 * 68 ∧
    204 = 3 * 68 ∧ 68 = 4 * 17 :=
  ⟨rfl, rfl, rfl, rfl, rfl⟩


/- In an extension with normalized val(17)=e, the nonnegative valuation
   numerator is m. A tie requires e=4m. -/
theorem endpointValuation (e m : Nat) (noTie : e ≠ 4*m) :
    (e < e+m ∧ e < e+2*m ∧ e < 4*m) ∨
    (4*m < e ∧ 4*m < e+m ∧ 4*m < e+2*m) := by
  cases Nat.lt_or_ge e (4*m) with
  | inl small =>
    have hm : 0 < m := by
      cases m with
      | zero => exact False.elim (Nat.not_lt_zero e small)
      | succ n => exact Nat.succ_pos n
    exact Or.inl ⟨Nat.add_lt_add_left hm e,
      Nat.add_lt_add_left (Nat.mul_pos (Nat.succ_pos 1) hm) e, small⟩
  | inr h =>
    cases Nat.lt_or_eq_of_le h with
    | inr eq => exact False.elim (noTie eq.symm)
    | inl lt =>
      exact Or.inr ⟨lt, Nat.lt_of_lt_of_le lt (Nat.le_add_right e m),
        Nat.lt_of_lt_of_le lt (Nat.le_add_right e (2*m))⟩

/- Subtracting the value at exponent four for v = -m leaves
   e + (4-i)m for i below four. -/
theorem negativeValuation (e m : Nat) (he : 0 < e) :
    0 < e + 4*m ∧ 0 < e + 3*m ∧ 0 < e + 2*m :=
  ⟨Nat.lt_of_lt_of_le he (Nat.le_add_right _ _),
    Nat.lt_of_lt_of_le he (Nat.le_add_right _ _),
    Nat.lt_of_lt_of_le he (Nat.le_add_right _ _)⟩

theorem uniqueCorner {I J : Type} (p : I → Nat) (q : J → Nat)
    (a : I) (b : J)
    (pmin : ∀ i, p a ≤ p i) (qmin : ∀ j, q b ≤ q j)
    (pstrict : ∀ i, i ≠ a → p a < p i) (qstrict : ∀ j, j ≠ b → q b < q j)
    (i : I) (j : J) (other : i ≠ a ∨ j ≠ b) :
    p a + q b < p i + q j := by
  cases other with
  | inl h =>
    exact Nat.lt_of_lt_of_le (Nat.add_lt_add_right (pstrict i h) (q b))
      (Nat.add_le_add_left (qmin j) (p i))
  | inr h =>
    exact Nat.lt_of_le_of_lt (Nat.add_le_add_right (pmin i) (q b))
      (Nat.add_lt_add_left (qstrict j h) (p i))

theorem initialResidues :
    (9 * 16 + 12) % 17 = 3 ∧ (12 * 16 + 14) % 17 = 2 ∧
    (9 * 16 * 16 + 24 * 16 + 14) % 17 = 16 ∧
    (12 * 3 * 3 * 3 * 3 + 14) % 17 = 0 :=
  ⟨rfl, rfl, rfl, rfl⟩

theorem noRationalSinglePlace {V : Type} (zero : V)
    (conj : V → V) (left right : V → Prop)
    (exchange : ∀ u, left u → right (conj u))
    (independent : ∀ u, left u → right u → u = zero)
    (x : V) (pure : left x) (fixed : conj x = x) : x = zero :=
  independent x pure (fixed ▸ exchange x pure)

end PairedPlaces
