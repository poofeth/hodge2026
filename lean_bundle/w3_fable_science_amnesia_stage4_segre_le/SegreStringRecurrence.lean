/-
Segre-square string coefficients, cleared of denominators (zero imports, kernel `decide` only).

For H = a h_1 + b h_2 the class R = (H^2)^{-1}(H [Delta]) acts on a Lefschetz string
v_0, ..., v_{d-1} by R v_i = c_i v_{i-1}, where c_0 = c_d = 0 and
    a^2 c_{i+1} + 2 a b c_i + b^2 c_{i-1} = a + b        (0 < i < d).
With t = -b/a the closed form is  d (a+b) c_i = (d-i)(1 - t^i) + i (1 - t^(i-d)).
`num a b d i` below is  d (a+b) a^d (-b)^d c_i,  an integer.
All statements are bounded finite checks; the bounds are stated in each theorem.
-/
namespace SegreString

/-- Integer power by structural recursion (kernel friendly). -/
def ipow (x : Int) : Nat → Int
  | 0 => 1
  | k + 1 => x * ipow x k

/-- Cleared numerator  d (a+b) a^d (-b)^d c_i(d)  for weights (a, b). -/
def num (a b : Int) (d i : Nat) : Int :=
  ((d : Int) - (i : Int)) * (ipow a d * ipow (-b) d - ipow a (d - i) * ipow (-b) (d + i))
    + (i : Int) * (ipow a d * ipow (-b) d - ipow a (2 * d - i) * ipow (-b) i)

/-- Weights (1, 2):  E d i = 3 d (-2)^d c_i(d). -/
def E (d i : Nat) : Int := num 1 2 d i

/-- The second order recurrence for weights (1, 2), all string dimensions d < 33. -/
theorem recurrence_weights_1_2 :
    ∀ d, d < 33 → ∀ i, i < d → 0 < i →
      E d (i + 1) + 4 * E d i + 4 * E d (i - 1) = 9 * (d : Int) * ipow (-2) d := by
  decide

/-- Boundary values c_0 = c_d = 0 for d < 33. -/
theorem boundary_weights_1_2 : ∀ d, d < 33 → E d 0 = 0 ∧ E d d = 0 := by
  decide

/-- c_i and c_{d-i} never vanish together (needed to recover the Lefschetz inverse from
    R and its transpose), all d < 33. -/
theorem no_common_zero_weights_1_2 :
    ∀ d, d < 33 → ∀ i, i < d → 0 < i → ¬ (E d i = 0 ∧ E d (d - i) = 0) := by
  decide

/-- The threefold table: strings of dimension 2, 3, 4 give
    c = 3/4;  3/4, 0;  27/32, -3/8, 9/8  (denominators 3 d (-2)^d = 24, -72, 192). -/
theorem threefold_table :
    E 2 1 = 18 ∧ E 3 1 = -54 ∧ E 3 2 = 0 ∧ E 4 1 = 162 ∧ E 4 2 = -72 ∧ E 4 3 = 216 := by
  decide

/-- On a primitive degree 2 class of a threefold, R inverts L up to the factor 3/4. -/
theorem transcendental_factor_three_quarters : 4 * E 2 1 = 3 * (3 * 2 * ipow (-2) 2) := by
  decide

/-- R kills the top step of every length 3 string (H^5 -> H^3 of a threefold). -/
theorem top_step_of_length_three_vanishes : E 3 2 = 0 := by
  decide

/-- The recurrence at position i of a length d string for weights (a, b), cleared of denominators. -/
abbrev genRec (a b : Int) (d i : Nat) : Prop :=
  a * a * num a b d (i + 1) + 2 * a * b * num a b d i + b * b * num a b d (i - 1)
    = (d : Int) * (a + b) * (a + b) * (ipow a d * ipow (-b) d)

/-- General weights: the recurrence for all weights 1 <= a, b <= 5, all d < 10, all 0 < i < d. -/
theorem recurrence_general_weights :
    ∀ a : Nat, a < 5 → ∀ b : Nat, b < 5 → ∀ d : Nat, d < 10 → ∀ i : Nat, i < d - 1 →
      genRec ((a : Int) + 1) ((b : Int) + 1) d (i + 1) := by
  decide

/-- General weights: boundary values vanish. -/
theorem boundary_general_weights :
    ∀ a : Nat, a < 6 → ∀ b : Nat, b < 6 → ∀ d : Nat, d < 10 →
      num (a : Int) (b : Int) d 0 = 0 ∧ num (a : Int) (b : Int) d d = 0 := by
  decide

/-- Negative control: with equal weights the middle coefficient of a length 4 string vanishes,
    so R and its transpose cannot recover the Lefschetz inverse there. -/
theorem equal_weights_degenerate : num 1 1 4 2 = 0 ∧ num 1 1 6 2 = 0 ∧ num 1 1 6 4 = 0 := by
  decide

/-- Determinants of the tridiagonal string systems: D_0 = 1, D_1 = 2q, D_{m+2} = 2q D_{m+1} - q^2 D_m
    with q = a b, carried as the pair (D_m, D_{m+1}). -/
def detPair (q : Int) : Nat → Int × Int
  | 0 => (1, 2 * q)
  | m + 1 => ((detPair q m).2, 2 * q * (detPair q m).2 - q * q * (detPair q m).1)

/-- D_m = (m+1) q^m for q = 2 (weights (1,2)), q = 15 (weights (3,5)) and q = 1, all m < 40.
    In particular the string system is never singular: R is unique on every string. -/
theorem det_closed_form :
    ∀ m, m < 40 → (detPair 2 m).1 = ((m : Int) + 1) * ipow 2 m
      ∧ (detPair 15 m).1 = ((m : Int) + 1) * ipow 15 m
      ∧ (detPair 1 m).1 = (m : Int) + 1 := by
  decide

theorem det_nonzero : ∀ m, m < 40 → ¬ ((detPair 2 m).1 = 0) := by
  decide

end SegreString
