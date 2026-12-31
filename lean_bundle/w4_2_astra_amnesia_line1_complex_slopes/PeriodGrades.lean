/- The period argument uses the two outside grades of a quadratic Lie algebra.
   All spaces and scalars are arbitrary. The triple-bracket identity is used
   in the rearranged form (x,x)y = [[x,y],x] + 2(x,y)x. -/
namespace PeriodGrades
variable {V K : Type}

structure Subspace (P : V → Prop) (add : V → V → V) (scale : K → V → V)
    (zero : K) : Prop where
  plus : ∀ x y, P x → P y → P (add x y)
  multiple : ∀ k x, P x → P (scale k x)
  divide : ∀ k x, k ≠ zero → P (scale k x) → P x

theorem includes {P Q : V → Prop} {plus : V → V → V}
    {mult : K → V → V} {zero : K}
    (p : Subspace P plus mult zero) (dot : V → V → K)
    (triple : V → V → V → V)
    (formula : ∀ x y, mult (dot x x) y =
      plus (triple x y x) (plus (mult (dot x y) x) (mult (dot x y) x)))
    (closed : ∀ x y z, P x → Q y → P z → P (triple x y z))
    (nonsingular : ∃ x, P x ∧ dot x x ≠ zero) :
    ∀ y, Q y → P y := by
  obtain ⟨x,h,n⟩ := nonsingular
  intro y k
  apply p.divide (dot x x) y n
  rw [formula]
  have h' := p.multiple (dot x y) x h
  exact p.plus _ _ (closed _ _ _ h k h) (p.plus _ _ h' h')

theorem cancel (a b c : Nat) : a+c ≤ b+c → a ≤ b := by
  induction c with
  | zero => exact fun h => h
  | succ c h => exact fun t => h (Nat.le_of_succ_le_succ t)

theorem doubled {d e : Nat} (upper : e ≤ 107) (period : 120 ≤ d+e) :
    13 ≤ d := cancel 13 d 107 (Nat.le_trans period (Nat.add_le_add_left upper d))

/- Sum a dimension and its opposite. Four slots with sums at most
   six cannot cover a thirteen-dimensional grade and its conjugate. -/
theorem high_index {d a b c f : Nat} (h : 13 ≤ d)
    (budget : d+d ≤ a+b+(c+f)) :
    7 ≤ a ∨ 7 ≤ b ∨ 7 ≤ c ∨ 7 ≤ f := by
  cases Nat.le_total 7 a with
  | inl e => exact Or.inl e
  | inr e =>
    cases Nat.eq_or_lt_of_le e with
    | inl ea => exact Or.inl (Nat.le_of_eq ea.symm)
    | inr ha =>
      cases Nat.le_total 7 b with
      | inl eb => exact Or.inr (Or.inl eb)
      | inr eb =>
        cases Nat.eq_or_lt_of_le eb with
        | inl hb => exact Or.inr (Or.inl (Nat.le_of_eq hb.symm))
        | inr hb =>
          have low : 13 ≤ c+f := by
            have t := Nat.le_trans (Nat.add_le_add h h) budget
            have k := Nat.add_le_add (Nat.le_of_lt_succ ha) (Nat.le_of_lt_succ hb)
            have v := Nat.le_trans t (Nat.add_le_add_right k (c+f))
            rw [Nat.add_comm (6+6)] at v
            exact cancel 13 (c+f) 12 (Nat.le_trans (show 13+12 ≤ 13+13 by decide) v)
          cases Nat.le_total 7 c with
          | inl hc => exact Or.inr (Or.inr (Or.inl hc))
          | inr hc =>
            cases Nat.eq_or_lt_of_le hc with
            | inl ec => exact Or.inr (Or.inr (Or.inl (Nat.le_of_eq ec.symm)))
            | inr hc =>
              have k := Nat.le_trans low (Nat.add_le_add_right (Nat.le_of_lt_succ hc) f)
              rw [Nat.add_comm 6] at k
              exact Or.inr (Or.inr (Or.inr (cancel 7 f 6 k)))

theorem full_pair {a b : Nat} (lo : 7 ≤ a+b) (a4 : a ≤ 4) (b4 : b ≤ 4)
    (same : 3 ≤ a → 3 ≤ b → a = b) :
    a = 4 ∧ b = 4 := by
  have ma := cancel 3 a 4 (Nat.le_trans lo (Nat.add_le_add_left b4 a))
  have mb : 3 ≤ b := by
    rw [Nat.add_comm] at lo
    exact cancel 3 b 4 (Nat.le_trans lo (Nat.add_le_add_left a4 b))
  have ab := same ma mb
  have aeq : a = 4 := by
    cases Nat.eq_or_lt_of_le a4 with
    | inl e => exact e
    | inr lt =>
      rw [← ab] at lo
      have z := Nat.le_of_lt_succ lt
      exact False.elim (Nat.not_succ_le_self 6 (Nat.le_trans lo (Nat.add_le_add z z)))
  exact ⟨aeq,ab.symm.trans aeq⟩

theorem no_link {d e : Nat} (period : 120 ≤ d+e) (linked : d ≤ 3*4) :
    108 ≤ e := by
  apply cancel _ _ 12
  rw [Nat.add_comm d] at period
  exact Nat.le_trans period (Nat.add_le_add_left linked e)

/- A split real place with no invariant polarization has projectively
   flat factors. Their invariant characteristic class cannot have two
   distinct charges at a single summand. -/
theorem two_weights {A W : Type} (act : A → A) (ev : A → W → K)
    (weight : W → K) (mult : K → K → K) (zero : K)
    (cancelK : ∀ a b x, x ≠ zero → mult a x = mult b x → a = b)
    (v : A) (pos neg : W)
    (p : ev v pos ≠ zero) (n : ev v neg ≠ zero)
    (different : weight pos ≠ weight neg)
    (formula : ∀ w, ev (act v) w = mult (weight w) (ev v w)) :
    ¬ ∃ k, ∀ w, ev (act v) w = mult k (ev v w) := by
  intro h
  obtain ⟨k,t⟩ := h
  have eq1 := cancelK _ _ _ p ((formula pos).symm.trans (t pos))
  have eq2 := cancelK _ _ _ n ((formula neg).symm.trans (t neg))
  exact different (eq1.trans eq2.symm)
end PeriodGrades
#print axioms PeriodGrades.includes
#print axioms PeriodGrades.cancel
#print axioms PeriodGrades.doubled
#print axioms PeriodGrades.high_index
#print axioms PeriodGrades.full_pair
#print axioms PeriodGrades.no_link
#print axioms PeriodGrades.two_weights
