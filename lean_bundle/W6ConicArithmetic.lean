/-
  W6ConicArithmetic.lean (w2_t3): zero-import finite arithmetic skeleton for Part 1 and Part 2(a).

  * Hilbert series of the weighted Jacobian ring of W_6 in P(1^5, 2):
      (1 + t + t^2 + t^3 + t^4)^5 (1 + t^2), coefficients at t^5, t^11, t^17 = 156, 730, 156.
  * Hilbert series of the sextic fourfold Jacobian ring (1 + t + .. + t^4)^6 at t^6, t^12 = 426, 1751.
  * Three-reflection sextic family: 119 monomials, 107 moduli (119 - 12).
  * Square incidence count for e = 2 weighted conics through a point: 5 * 2 + 4 - 2 = 12 unknowns
    against 12 equations; e = 1 lines: 5 * 1 + 2 - 2 = 5 unknowns against 6 equations.
  * Quantum period of W_6: a_1 = 6! / (1!^5 2!) = 360, a_2 = 12! / (2!^5 4!) = 623700,
    conics through a general point = a_2 - a_1^2 / 2 = 558900.
  * Coupled excess law: dim (S / (I_1 + I_2))_6 for CI degree lists (2,2,3,1,2,3), (2,3,3,2,2,3),
    (2,2,2,2,2,3) equals 5, 35, 6 (the measured excess at the special coupling t = 1).
  Only definitional computation on Nat and List Nat; every theorem is closed by rfl.
-/

namespace W2T3

def addL : List Nat → List Nat → List Nat
  | [], ys => ys
  | x :: xs, ys => match ys with
    | [] => x :: xs
    | y :: ys' => (x + y) :: addL xs ys'

def scaleL (a : Nat) : List Nat → List Nat
  | [] => []
  | b :: bs => (b * a) :: scaleL a bs

def polyMul : List Nat → List Nat → List Nat
  | [], _ => []
  | a :: as, bs => addL (scaleL a bs) (0 :: polyMul as bs)

def polyPow (f : List Nat) : Nat → List Nat
  | 0 => [1]
  | n + 1 => polyMul f (polyPow f n)

def coeff : List Nat → Nat → Nat
  | [], _ => 0
  | a :: _, 0 => a
  | _ :: as, k + 1 => coeff as k

def ones : Nat → List Nat
  | 0 => []
  | d + 1 => 1 :: ones d

def jacW6 : List Nat := polyMul (polyPow (ones 5) 5) [1, 0, 1]
def jacX : List Nat := polyPow (ones 5) 6

theorem w6_h31 : coeff jacW6 5 = 156 := by rfl
theorem w6_h22prim : coeff jacW6 11 = 730 := by rfl
theorem w6_h13 : coeff jacW6 17 = 156 := by rfl
theorem w6_h40_vanishes : coeff jacW6 23 = 0 := by rfl
theorem x_h31 : coeff jacX 6 = 426 := by rfl
theorem x_h22prim : coeff jacX 12 = 1751 := by rfl

/-- number of monomials u^a (v0^2)^b0 (v1^2)^b1 (v2^2)^b2 of total degree 6 -/
def reflCount : Nat :=
  ((List.range 7).map fun a0 => (List.range 7).map fun a1 => (List.range 7).map fun a2 =>
    if a0 + a1 + a2 ≤ 6 ∧ (6 - a0 - a1 - a2) % 2 = 0 then
      let k := (6 - a0 - a1 - a2) / 2
      (k + 2) * (k + 1) / 2
    else 0).foldl (fun s l => s + (l.foldl (fun s2 l2 => s2 + l2.foldl (· + ·) 0) 0)) 0

theorem three_reflection_family : reflCount = 119 ∧ reflCount - 12 = 107 := by
  constructor <;> rfl

theorem conic_square_system : 5 * 2 + 4 - 2 = 12 ∧ 6 * 2 = 12 := by
  constructor <;> rfl

theorem line_overdetermined : 5 * 1 + 2 - 2 = 5 ∧ 6 * 1 = 6 := by
  constructor <;> rfl

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem quantum_period_a1 : fact 6 / (fact 1 ^ 5 * fact 2) = 360 := by rfl
theorem quantum_period_a2 : fact 12 / (fact 2 ^ 5 * fact 4) = 623700 := by rfl
theorem conics_through_point : 623700 - 360 * 360 / 2 = 558900 := by rfl

/-- Hilbert series of an Artinian complete intersection with the given degrees. -/
def ciHilbert : List Nat → List Nat
  | [] => [1]
  | d :: ds => polyMul (ones d) (ciHilbert ds)

theorem excess_A : coeff (ciHilbert [2, 2, 3, 1, 2, 3]) 6 = 5 := by rfl
theorem excess_A2 : coeff (ciHilbert [2, 3, 3, 2, 2, 3]) 6 = 35 := by rfl
theorem excess_A4 : coeff (ciHilbert [2, 2, 2, 2, 2, 3]) 6 = 6 := by rfl
theorem excess_T_transversal : coeff (ciHilbert [1, 2, 2, 1, 1, 3]) 6 = 0 := by rfl

end W2T3
