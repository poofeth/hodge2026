/- Arithmetic of the two constructions. All geometry enters through explicit hypotheses. -/
namespace SharpLines

private theorem cancelR {a b c : Nat} (h : a + c ≤ b + c) : a ≤ b := by
  induction c with
  | zero => exact h
  | succ _ ih => exact ih (Nat.le_of_succ_le_succ h)

private theorem cancelL {a b c : Nat} (h : c + a ≤ c + b) : a ≤ b := by
  rw [Nat.add_comm c a, Nat.add_comm c b] at h
  exact cancelR h

private theorem distrib (a b c : Nat) : (a + b) * c = a * c + b * c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem assoc (a b c : Nat) : a * b * c = a * (b * c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ b, Nat.mul_add, ih]

/- A Bézout readout split into positive and negative totals. The two
   coefficients a,b are the corresponding sums of integral matrix entries. -/
theorem projector_separation (D gap a b s : Nat) (pos : 0 < gap)
    (hp : gap * (s + 1) = D * a) (hn : gap * s = D * b) : D ≤ gap := by
  rw [Nat.mul_succ, hn] at hp
  have lt : b < a := by
    cases Nat.lt_or_ge b a with
    | inl h => exact h
    | inr h =>
      have z := Nat.mul_le_mul_left D h
      rw [← hp] at z
      exact False.elim (Nat.not_lt_of_ge z (Nat.lt_add_of_pos_right pos))
  have h := Nat.mul_le_mul_left D (Nat.succ_le_of_lt lt)
  rw [Nat.mul_succ, ← hp] at h
  exact cancelL h

theorem clearing_cases (d c m D : Nat) (hc : c = 1 ∨ c = 2)
    (hm : c * m = 2 * d) (hD : c * c * D = 4 * d) :
    (m = 2 * d ∧ D = 4 * d) ∨ (m = d ∧ D = d) := by
  cases hc with
  | inl h =>
    rw [h, Nat.one_mul] at hm
    rw [h, Nat.one_mul] at hD
    exact Or.inl ⟨hm, hD⟩
  | inr h =>
    rw [h] at hm hD
    exact Or.inr ⟨Nat.eq_of_mul_eq_mul_left (Nat.succ_pos 1) hm,
      Nat.eq_of_mul_eq_mul_left (Nat.succ_pos 3) hD⟩

/- The two inequalities are the degree and the compressed-involution
   inequalities for U squared. Clear any rational coefficient denominators first. -/
theorem quartic_mass (D P N : Nat) (degree : N = P + 16 * D)
    (bound : 10 * P + 672 * D ≤ 14 * N) : 240 * D ≤ P + N := by
  rw [degree, Nat.mul_add, ← assoc 14 16] at bound
  have h : 10 * P + (448 * D + 224 * D) ≤ (10 * P + 4 * P) + 224 * D := by
    rw [← distrib, ← distrib]
    exact bound
  rw [← Nat.add_assoc] at h
  have q : 4 * (112 * D) ≤ 4 * P := by
    rw [← assoc]
    exact cancelL (cancelR h)
  have p := Nat.le_of_mul_le_mul_left q (Nat.succ_pos 3)
  rw [degree]
  have z := Nat.add_le_add p (Nat.add_le_add_right p (16 * D))
  rw [← distrib, ← distrib] at z
  exact z

theorem quartic_attains (D : Nat) :
    112 * D + 128 * D = 240 * D ∧
    112 * D + 16 * D = 128 * D ∧
    10 * (112 * D) + 672 * D = 14 * (128 * D) := by
  rw [← distrib, ← distrib, ← assoc, ← assoc, ← distrib]
  exact ⟨rfl, rfl, rfl⟩

/- A group of evaluation arrows has one common flat line. Its defect counts
   ordered off-diagonal degree-two dimensions. At most three distinct
   projective directions survive reduction modulo the Gaussian prime 1+i. -/
structure Group where
  size : Nat
  defect : Nat
  pairs : size * size + 5 * size ≤ defect + 18

theorem group_cost (g : Group) : 13 + 7 * g.size ≤ 28 + g.defect := by
  cases Nat.lt_or_ge g.size 3 with
  | inl small =>
    have h : 7 * g.size ≤ 7 * 2 := Nat.mul_le_mul_left 7 (Nat.le_of_lt_succ small)
    exact Nat.le_trans (Nat.add_le_add_left h 13)
      (Nat.le_trans (Nat.le_succ 27) (Nat.le_add_right 28 g.defect))
  | inr large =>
    have h := Nat.add_le_add_right (Nat.mul_le_mul_right g.size large) (5 * g.size)
    rw [← distrib] at h
    have z : 7 * g.size + 3 ≤ g.defect + 18 := by
      have v : 7 * g.size + g.size ≤ 8 * g.size := by
        rw [show 8 = 7 + 1 from rfl, distrib, Nat.one_mul]
        exact Nat.le_refl _
      exact Nat.le_trans (Nat.le_trans (Nat.add_le_add_left large _) v) (Nat.le_trans h g.pairs)
    have w := Nat.add_le_add_right z 10
    rw [Nat.add_assoc, Nat.add_assoc] at w
    rw [Nat.add_comm, Nat.add_comm 28]
    exact w

def slots : List Group → Nat
  | [] => 0
  | g :: gs => g.size + slots gs

def excess : List Group → Nat
  | [] => 0
  | g :: gs => g.defect + excess gs

theorem total_cost (gs : List Group) :
    13 * gs.length + 7 * slots gs ≤ 28 * gs.length + excess gs := by
  induction gs with
  | nil => exact Nat.le_refl 0
  | cons g gs ih =>
    change 13 * (gs.length + 1) + 7 * (g.size + slots gs) ≤
      28 * (gs.length + 1) + (g.defect + excess gs)
    rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add,
      Nat.add_comm (13 * gs.length), Nat.add_comm (28 * gs.length),
      Nat.add_add_add_comm, Nat.add_add_add_comm 28]
    exact Nat.add_le_add (group_cost g) ih

/- k counts free complex parameters beyond translation on one copy.
   e is the number of active unit intersections. -/
theorem incidence_floor (gs : List Group) (e k H : Nat)
    (capacity : 2 * e + 3 * slots gs + k ≤ 44 + 4 * gs.length)
    (budget : 476 + (28 * gs.length + excess gs) ≤ H + (6 * e + 16 * slots gs)) :
    344 + gs.length + 3 * k ≤ H := by
  have c := Nat.add_le_add_right (Nat.mul_le_mul_left 3 capacity) (7 * slots gs)
  rw [Nat.mul_add, Nat.mul_add, Nat.mul_add, ← assoc 3 2, ← assoc 3 3, ← assoc 3 4,
      Nat.add_right_comm _ (3 * k), Nat.add_assoc (3 * 2 * e), ← distrib] at c
  have q := Nat.le_trans (Nat.add_le_add_left (total_cost gs) 476) budget
  have z := Nat.add_le_add_right q (3 * k)
  rw [Nat.add_assoc H] at z
  have w := Nat.le_trans z (Nat.add_le_add_left c H)
  rw [← Nat.add_assoc 476, Nat.add_right_comm _ (7 * slots gs),
      ← Nat.add_assoc H] at w
  have t := cancelR w
  have v : 476 + 13 * gs.length = (344 + gs.length) + (132 + 12 * gs.length) := by
    rw [Nat.add_add_add_comm, show 13 = 1 + 12 from rfl, distrib, Nat.one_mul]
  rw [v, Nat.add_right_comm] at t
  exact cancelR t

theorem even_floor (t : Nat) (h : 345 ≤ 2 * t) : 346 ≤ 2 * t := by
  cases Nat.lt_or_ge t 173 with
  | inl low =>
    have bound : 345 ≤ 344 := Nat.le_trans h (Nat.mul_le_mul_left 2 (Nat.le_of_lt_succ low))
    exact False.elim (Nat.not_lt_of_ge bound (Nat.lt_succ_self 344))
  | inr high => exact Nat.mul_le_mul_left 2 high

theorem mixed_floor (r n H : Nat) (span_bound : 7 ≤ r)
    (rank_bound : 2 * r ≤ n + 4) (survival : 12 * n ≤ H) : 120 ≤ H := by
  have t : 10 + 4 ≤ n + 4 := Nat.le_trans (Nat.mul_le_mul_left 2 span_bound) rank_bound
  exact Nat.le_trans (Nat.mul_le_mul_left 12 (cancelR t)) survival

theorem fourth_exterior (n : Nat) (h : 354 ≤ 70 * n) : 6 ≤ n := by
  cases Nat.lt_or_ge n 6 with
  | inl low =>
    have bound : 354 ≤ 350 := Nat.le_trans h (Nat.mul_le_mul_left 70 (Nat.le_of_lt_succ low))
    exact False.elim (Nat.not_lt_of_ge bound (Nat.lt_of_lt_of_le (Nat.lt_succ_self 350)
      (Nat.le.step (Nat.le.step (Nat.le.step (Nat.le_refl _))))))
  | inr high => exact high

theorem isolated_witness (H : Nat) (pages : H + (6 + 36 + 104 + 192) = 544 + 104 + 36) :
    H = 346 := by
  have a : H + 338 ≤ 346 + 338 := Nat.le_of_eq pages
  have b : 346 + 338 ≤ H + 338 := Nat.le_of_eq pages.symm
  exact Nat.le_antisymm (cancelR a) (cancelR b)

/- The size of a bivariate polynomial block, using the two shifted row bounds. -/
theorem rank_slice (mu rho : Nat) (binary : mu ≤ 1) (rows : rho ≤ 2)
    (mix : mu = 1 → 1 ≤ rho)
    (high : 104 ≤ 80 + 16 * mu + 8 * rho)
    (low : 80 + 16 * mu + 8 * rho ≤ 104 + 4) : mu = 1 ∧ rho = 1 := by
  have u : mu = 1 := by
    cases Nat.lt_or_ge mu 1 with
    | inl h =>
      have a := Nat.add_le_add_left (Nat.mul_le_mul_left 16 (Nat.le_of_lt_succ h)) 80
      have z : 104 ≤ 96 := Nat.le_trans high (Nat.add_le_add a (Nat.mul_le_mul_left 8 rows))
      exact False.elim (Nat.not_lt_of_ge z (by decide))
    | inr h => exact Nat.le_antisymm binary h
  rw [u] at low
  cases Nat.lt_or_ge rho 2 with
  | inl h => exact ⟨u, Nat.le_antisymm (Nat.le_of_lt_succ h) (mix u)⟩
  | inr h =>
    have z : 112 ≤ 108 := Nat.le_trans (Nat.add_le_add_left (Nat.mul_le_mul_left 8 h) 96) low
    exact False.elim (Nat.not_lt_of_ge z (by decide))

/- d is the ordinary period rank, b the scalar fiber dimension,
   and c the dimension of the span of the projected mixed tests. -/
theorem period_ceiling (d b c : Nat) (period : d ≤ 8)
    (fiber : b + c ≤ 8) (independent : 5 ≤ d → 2 ≤ c)
    (full : 7 ≤ d → 8 ≤ c) : d + b ≤ 12 := by
  cases Nat.lt_or_ge d 5 with
  | inl small =>
    have z : b ≤ 8 := Nat.le_trans (Nat.le_add_right b c) fiber
    exact Nat.add_le_add (Nat.le_of_lt_succ small) z
  | inr big =>
    cases Nat.lt_or_ge d 7 with
    | inl small =>
      have z : b + 2 ≤ 6 + 2 := Nat.le_trans (Nat.add_le_add_left (independent big) b) fiber
      exact Nat.add_le_add (Nat.le_of_lt_succ small) (cancelR z)
    | inr large =>
      have z : b + 8 ≤ 0 + 8 := Nat.le_trans (Nat.add_le_add_left (full large) b) fiber
      exact Nat.le_trans (Nat.add_le_add period (cancelR z)) (show 8 ≤ 12 by decide)

theorem four_excess (h dim eqs : Nat) (equations : eqs + 104 ≤ h)
    (dimension : 16 ≤ dim + eqs) (period : dim ≤ 12) : 108 ≤ h := by
  have z : 12 + 4 ≤ 12 + eqs := Nat.le_trans dimension (Nat.add_le_add_right period eqs)
  exact Nat.le_trans (Nat.add_le_add_right (cancelL z) 104) equations

theorem coupled_floor (h d b c eqs : Nat) (equations : eqs + 104 ≤ h)
    (dimension : 16 ≤ d + b + eqs) (period : d ≤ 8) (fiber : b + c ≤ 8)
    (independent : 5 ≤ d → 2 ≤ c) (full : 7 ≤ d → 8 ≤ c) : 108 ≤ h := by
  exact four_excess h (d+b) eqs equations dimension (period_ceiling d b c period fiber independent full)

theorem ten_witness (H : Nat) (pages : H + (3 + 18 + 54 + 99) = 342 + 54 + 18) :
    H = 240 := by
  have a : H + 174 ≤ 240 + 174 := Nat.le_of_eq pages
  have b : 240 + 174 ≤ H + 174 := Nat.le_of_eq pages.symm
  exact Nat.le_antisymm (cancelR a) (cancelR b)

/- Positive and negative weights are measured with a common denominator d.
   The excess over mass 120 is 2e/d. -/
theorem nonsquare_tradeoff (S d P N e : Nat)
    (hp : P = 56*d + e) (hn : N = 64*d + e)
    (defect : 256*P + 224*N ≤ S * (4*e)) :
    7168*d + 120*e ≤ S*e := by
  rw [hp, hn, Nat.mul_add, Nat.mul_add, ← assoc, ← assoc,
      Nat.add_add_add_comm, ← distrib, ← distrib,
      ← assoc S, Nat.mul_comm S 4, assoc] at defect
  have q : 4 * (7168*d + 120*e) ≤ 4 * (S*e) := by
    rw [Nat.mul_add, ← assoc, ← assoc]
    exact defect
  exact Nat.le_of_mul_le_mul_left q (Nat.succ_pos 3)

theorem square_support (D m k : Nat) (pos : 0 < k)
    (bound : (224*D)*k ≤ 2*m) : 112*D ≤ m := by
  have h : 2*(112*D) ≤ 2*m := by
    rw [← assoc]
    have t := Nat.mul_le_mul_left (224*D) pos
    rw [Nat.mul_one] at t
    exact Nat.le_trans t bound
  exact Nat.le_of_mul_le_mul_left h (Nat.succ_pos 1)


theorem rank_excess (r h b d e n : Nat) (obstruction : r + e ≤ h)
    (free : 8 + n ≤ d + b + e) (ceiling : d + b ≤ 4 + n) : r + 4 ≤ h := by
  have w := Nat.le_trans free (Nat.add_le_add_right ceiling e)
  rw [Nat.add_right_comm] at w
  have z : 4 + 4 ≤ 4 + e := cancelR w
  exact Nat.le_trans (Nat.add_le_add_left (cancelL z) r) obstruction

theorem extra_contact (H : Nat) (page : H + (3 + 18 + 58 + 105) = 342 + 58 + 18) :
    H = 234 := by
  have q : H + 184 = 234 + 184 := page
  exact Nat.le_antisymm (cancelR (Nat.le_of_eq q)) (cancelR (Nat.le_of_eq q.symm))

private theorem right_eq {a b c : Nat} (p : a + c = b + c) : a = b :=
  Nat.le_antisymm (cancelR (Nat.le_of_eq p)) (cancelR (Nat.le_of_eq p.symm))

theorem fixed_budget (n r t : Nat) (same : n + 20 = 72) (one : r + 4 + 68 = 204)
    (two : t + 20 = 72) : n + t = 104 ∧ n + r + t = 236 := by
  have hn : n = 52 := right_eq same
  have ht : t = 52 := right_eq two
  have hr : r = 132 := right_eq (right_eq one)
  rw [hn, ht, hr]
  exact ⟨rfl, rfl⟩

end SharpLines
#print axioms SharpLines.projector_separation
#print axioms SharpLines.clearing_cases
#print axioms SharpLines.quartic_mass
#print axioms SharpLines.quartic_attains
#print axioms SharpLines.group_cost
#print axioms SharpLines.total_cost
#print axioms SharpLines.incidence_floor
#print axioms SharpLines.even_floor
#print axioms SharpLines.mixed_floor
#print axioms SharpLines.fourth_exterior
#print axioms SharpLines.isolated_witness
#print axioms SharpLines.rank_slice
#print axioms SharpLines.period_ceiling
#print axioms SharpLines.four_excess
#print axioms SharpLines.coupled_floor
#print axioms SharpLines.ten_witness
#print axioms SharpLines.nonsquare_tradeoff
#print axioms SharpLines.square_support
#print axioms SharpLines.rank_excess
#print axioms SharpLines.extra_contact
#print axioms SharpLines.fixed_budget
