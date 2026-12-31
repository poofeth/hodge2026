/- Arithmetic for the Gram extraction, and a filtered eigenvector lemma. -/
namespace SpinContraction

theorem sixNecessary {shared a b : Nat} (total : a + b = 10)
    (cover : 16 ≤ shared + (a + b)) : 6 ≤ shared := by
  rw [total] at cover
  exact Nat.le_of_not_lt fun h =>
    Nat.not_le_of_lt (Nat.add_lt_add_right h 10) cover

theorem distinctScales {u v w : Nat} (hw : 0 < w) (e : w * u = w * v) :
    u = v := by
  apply Nat.le_antisymm
  · exact Nat.le_of_not_lt fun h =>
      Nat.not_le_of_lt (Nat.mul_lt_mul_of_pos_left h hw) (Nat.le_of_eq e)
  · exact Nat.le_of_not_lt fun h =>
      Nat.not_le_of_lt (Nat.mul_lt_mul_of_pos_left h hw) (Nat.le_of_eq e.symm)

theorem separateGram (c k : Nat)
    (onSpin : k + 5 * c = 924) (onTriple : k = 220 + 3 * c) :
    c = 88 ∧ k = 484 := by
  have eq : 220 + 8 * c = 220 + 8 * 88 := by
    change 220 + 8 * c = 924
    have t : (3 + 5) * c = 3 * c + 5 * c := by
      clear onSpin onTriple
      induction c with
      | zero => rfl
      | succ c ih =>
        rw [Nat.mul_succ, ih, Nat.mul_succ, Nat.mul_succ]
        rw [Nat.add_assoc, Nat.add_assoc]
        rw [← Nat.add_assoc (5*c), Nat.add_comm (5*c) 3, Nat.add_assoc]
    rw [show 8 * c = 3 * c + 5 * c from t, ← Nat.add_assoc, ← onTriple]
    exact onSpin
  have e : 8 * c = 8 * 88 := by
    apply Nat.le_antisymm
    · exact Nat.le_of_not_lt fun h =>
        Nat.not_le_of_lt (Nat.add_lt_add_left h 220) (Nat.le_of_eq eq)
    · exact Nat.le_of_not_lt fun h =>
        Nat.not_le_of_lt (Nat.add_lt_add_left h 220) (Nat.le_of_eq eq.symm)
  have c88 := distinctScales (Nat.succ_pos 7) e
  rw [c88] at onTriple
  exact ⟨c88, onTriple⟩

theorem pairedScalars :
    36 * 924 + 84 * 220 = 28 * 1848 ∧
    36 + 84 = 120 ∧ 84 * 1408 = 8 * 8 * 1848 ∧
    20 * 128 * 88 = 225280 ∧ 20 * 128 * 484 = 1239040 ∧
    40320 * 256 = 10321920 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem nonzeroPrimitive {c : Nat} (pos : 0 < c) :
    0 < 225280 * (c * c) :=
  Nat.mul_pos (Nat.succ_pos 225279) (Nat.mul_pos pos pos)

/- F 0 is zero. The quotient indexed by j describes F (j+1) modulo F j.
   Scalar multiplication is faithful away from the quotient origin. -/
theorem filteredEigen
    {V Q : Type} (zero : V) (origin : Q) (f : Nat → V → Prop)
    (q : Nat → V → Q) (op : V → V) (scale : Nat → Q → Q)
    (weight : Nat → Nat) (target : Nat)
    (base : ∀ v, f 0 v → v = zero)
    (drop : ∀ j v, f (j+1) v → q j v = origin → f j v)
    (acts : ∀ j v, f (j+1) v → q j (op v) = scale (weight j) (q j v))
    (different : ∀ j, weight j ≠ target)
    (faithful : ∀ a b x, a ≠ b → scale a x = scale b x → x = origin)
    (v : V) (eigen : ∀ j, q j (op v) = scale target (q j v))
    (depth : Nat) (member : f depth v) : v = zero := by
  induction depth with
  | zero => exact base v member
  | succ j ih =>
    have e := (acts j v member).symm.trans (eigen j)
    exact ih (drop j v member (faithful _ _ _ (different j) e))

theorem boxCutoff {l n : Nat} (enough : n + n ≤ l)
    (a b : Nat) (smallA : a < n) (smallB : b < n)
    (degree : a + b + 1 = l) : False := by
  have h : (a + b + 1) + 1 ≤ n + n := by
    have r := Nat.add_le_add (Nat.succ_le_of_lt smallA) (Nat.succ_le_of_lt smallB)
    rw [Nat.succ_add] at r
    exact r
  rw [degree] at h
  exact Nat.not_succ_le_self l (Nat.le_trans h enough)


/- Rational degrees after clearing denominators. With b nonnegative,
   a, b and q represent the common theta numerator, the Xi numerator
   on the positive side, and the denominator. -/
theorem regroup (x y z : Nat) : (x*y)*z = x*(y*z) := by
  induction z with
  | zero => rfl
  | succ n ih =>
    rw [Nat.mul_succ, ih, Nat.mul_succ y, Nat.mul_add]

theorem rightDistribution (x y z : Nat) : (x+y)*z = x*z + y*z := by
  rw [Nat.mul_comm (x+y) z, Nat.mul_add, Nat.mul_comm z x, Nat.mul_comm z y]

theorem degreeBound {a b q : Nat} (pos : b*23 ≤ a) (neg : q*5 ≤ a + b*5) :
    b*72 + q*480 ≤ a*120 := by
  have h := Nat.add_le_add (Nat.mul_le_mul_right 24 pos) (Nat.mul_le_mul_right 96 neg)
  rw [regroup, regroup q, rightDistribution, regroup b 5, ← Nat.add_assoc,
    ← Nat.mul_add a, Nat.add_comm (a * _)] at h
  have z : b*480 + (b*72 + q*480) ≤ b*480 + a*120 := by
    rw [← Nat.add_assoc, ← Nat.mul_add b]
    exact h
  exact Nat.le_of_not_lt fun e =>
    Nat.not_le_of_lt (Nat.add_lt_add_left e (b*480)) z

theorem negativeDegree {a n q : Nat} (neg : (q+n)*5 ≤ a) :
    q*480 ≤ a*120 + n*72 := by
  have h := Nat.mul_le_mul_right 120
    (Nat.le_trans (Nat.mul_le_mul_right 5 (Nat.le_add_right q n)) neg)
  rw [regroup] at h
  have lo : q*480 ≤ q*600 := Nat.mul_le_mul_left q (by decide)
  exact Nat.le_trans lo (Nat.le_trans h (Nat.le_add_right _ _))

theorem sharpRays :
    23 * 5 = 5 * 23 ∧ 5 + 23 = 28 ∧ 5 * 2688 = 28 * 480 ∧
    23 * 672 = 28 * 552 ∧ 480 + 72 = 552 ∧
    24 * 23 = 72 + 96 * 5 ∧ 96 * 5 = 480 :=
  ⟨rfl, rfl, rfl, rfl, rfl, rfl, rfl⟩

theorem traceIndependence :
    320 * 128 + 896 * 320 = 327680 ∧ 327680 ≠ 0 :=
  ⟨rfl, fun h => Nat.noConfusion h⟩

/- Parameter count for a general sum.  Each length-k condition
   costs (d+2)k while the moving scheme and point supply dk+16. -/
theorem fiberLengthCap {d k : Nat}
    (room : (d + 2) * k ≤ d * k + 16) : k ≤ 8 := by
  rw [rightDistribution] at room
  apply Nat.le_of_not_lt
  intro high
  have large : 18 ≤ 2*k := Nat.mul_le_mul_left 2 high
  have no := Nat.le_trans (Nat.add_le_add_left large (d*k)) room
  exact Nat.not_succ_le_self (d*k+16)
    (Nat.le_trans (Nat.le_succ (d*k+17)) no)

theorem derivativeCorank {k : Nat} (budget : k * (2+k) ≤ 14) : k ≤ 2 := by
  apply Nat.le_of_not_lt
  intro high
  have no : 15 ≤ 14 :=
    Nat.le_trans (Nat.mul_le_mul high (Nat.add_le_add_left high 2)) budget
  exact Nat.not_succ_le_self 14 no

theorem normalSign :
    25*24 < 91*18 ∧ 25*10 < 91*4 ∧
    7 % 2 ≠ 28 % 2 ∧ 3 * 5 * 7 * 11 * 2 = 2310 :=
  ⟨by decide, by decide, fun h => Nat.noConfusion h, rfl⟩

end SpinContraction
