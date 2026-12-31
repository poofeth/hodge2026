namespace Twist

-- Coordinates in the standard basis. D is the numerator of A = sqrt(-2) D/2.
structure V where
  x : Int
  y : Int
  z : Int
  w : Int

def e1 : V := ⟨1,0,0,0⟩
def e2 : V := ⟨0,1,0,0⟩
def e3 : V := ⟨0,0,1,0⟩
def e4 : V := ⟨0,0,0,1⟩
def D (v : V) : V := ⟨v.x-v.y, v.x+v.y, v.z-v.w, v.z+v.w⟩
def flip4 (v : V) : V := {v with w := -v.w}
def flip2 (v : V) : V := {v with y := -v.y}

-- Twice the reflection with normal (1,1,t,t), for t equal to 1 or -1.
def halfRoot (t : Int) (v : V) : V :=
  let a := v.x + v.y + t * (v.z + v.w)
  ⟨2*v.x-a, 2*v.y-a, 2*v.z-t*a, 2*v.w-t*a⟩

-- Clearing both half-root denominators and both factors sqrt(-2)/2
-- makes the expected matrix -8 times the identity.
def product (v : V) : V :=
  let u := flip2 (halfRoot 1 (halfRoot (-1) (D v)))
  D (flip4 (flip4 (flip4 u)))
def negEight (v : V) : V := ⟨-8*v.x, -8*v.y, -8*v.z, -8*v.w⟩

theorem productBasis :
    product e1 = negEight e1 ∧ product e2 = negEight e2 ∧
    product e3 = negEight e3 ∧ product e4 = negEight e4 :=
  ⟨rfl, rfl, rfl, rfl⟩

-- Inertia contributions in eighths of a turn are recorded here as
-- ordinary age numerators with denominator eight.
def cw (r a b : Nat) : Prop :=
  (4+a)*8 = (1+1+3+3)*2 + r*4 ∧
  (4+b)*8 = (7+7+5+5)*2 + r*4

theorem allEven (k : Nat) : cw (6 + k * 2) (1 + k) (5 + k) := by
  unfold cw
  rw [Nat.mul_comm (6 + k*2), Nat.mul_add, Nat.mul_comm k 2]
  rw [Nat.mul_comm (4 + (1+k)), Nat.mul_comm (4 + (5+k))]
  rw [← Nat.add_assoc 4 1, ← Nat.add_assoc 4 5, Nat.mul_add 8 (4+1) k, Nat.mul_add 8 (4+5) k]
  have scale : 4 * (2 * k) = 8 * k := by
    induction k with
    | zero => rfl
    | succ j ih =>
      rw [Nat.mul_succ 2, Nat.mul_add, ih, Nat.mul_succ 8]
  rw [scale, ← Nat.add_assoc, ← Nat.add_assoc]
  exact ⟨rfl,rfl⟩

theorem signature : cw 6 1 5 := allEven 0

-- A trace bound n <= m+2c at every effective puncture forces the
-- eight-puncture minimum above the moving dimension budget.
theorem impossible (n m c : Nat) (h : n ≤ m + (c+c)) (gap : m+m+3 < n) :
    n+n+6 < ((c+c)+(c+c))+((c+c)+(c+c)) := by
  have b : n+n ≤ (m+m)+((c+c)+(c+c)) := by
    have t := Nat.add_le_add h h
    rw [Nat.add_assoc m, Nat.add_left_comm (c+c) m, ← Nat.add_assoc m] at t
    exact t
  have u : n+3 < (c+c)+(c+c) := by
    apply Nat.lt_of_add_lt_add_left (n := m+m)
    rw [← Nat.add_assoc, Nat.add_right_comm (m+m) n]
    exact Nat.lt_of_lt_of_le (Nat.add_lt_add_right gap n) b
  have t := Nat.add_lt_add u u
  rw [Nat.add_assoc n 3, Nat.add_left_comm 3 n, ← Nat.add_assoc n] at t
  exact t

end Twist

#print axioms Twist.productBasis
#print axioms Twist.allEven
#print axioms Twist.signature
#print axioms Twist.impossible
