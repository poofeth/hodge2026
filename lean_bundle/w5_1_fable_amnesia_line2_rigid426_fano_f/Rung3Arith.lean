/-
  Rung3Arith.lean  (zero-import, Lean 4.37.1, permitted_axioms = [])

  Arithmetic certificates behind the rung3 solution of the Wave 5 blind benchmark (p = 109).
  Every statement is a closed natural-number fact decided by kernel evaluation.
  They certify: the cubic extension is forced (109 has order 3 modulo 7, so seventh roots of
  unity live in F_(p^3) and not in F_p), the extension F_p[t]/(t^3 - 3) is a field (3 is not a
  cube), both ternary blocks of F have the torus invariant -1/125 of Klein's sextic, the
  square root of -7 used in Klein's involution is rational, and the plane and block counts.
-/

namespace Rung3Arith

/-- 109 is congruent to 4 modulo 7, and 4 has multiplicative order exactly 3 modulo 7. -/
theorem order_of_p_mod_seven : 109 % 7 = 4 ∧ (4 * 4) % 7 = 2 ∧ (4 * 4 * 4) % 7 = 1 := by decide

/-- Seventh roots of unity are not rational: 7 does not divide p - 1. -/
theorem seven_not_dividing_p_minus_one : (109 - 1) % 7 = 3 := by decide

/-- The group of 126th roots of unity lies in the cubic extension: 126 divides p^3 - 1. -/
theorem mu126_in_cubic_extension : (109 * 109 * 109 - 1) % 126 = 0 := by decide

/-- 3 is not a cube modulo 109 (Euler criterion: 3^36 is not 1), so t^3 - 3 is irreducible. -/
theorem three_is_not_a_cube : 3 ^ 36 % 109 = 63 := by decide

/-- Torus invariant of the first block: a1*a2*a3 * 125 + a4^3 = 0 mod 109, i.e. a1 a2 a3 / a4^3 = -1/125. -/
theorem klein_invariant_block_G : (7 * 88 * 105 * 125 + 9 * 9 * 9) % 109 = 0 := by decide

/-- Torus invariant of the second block equals the same Klein value -1/125. -/
theorem klein_invariant_block_H : (49 * 8 * 52 * 125 + 12 * 12 * 12) % 109 = 0 := by decide

/-- The square root of -7 needed for Klein's involution is rational modulo 109. -/
theorem sqrt_minus_seven_rational : (50 * 50 + 7) % 109 = 0 := by decide

/-- Plane count: 6 scalars times 168 group elements, grouped into 336 Galois orbits of size 3. -/
theorem plane_and_orbit_count : 6 * 168 = 1008 ∧ 3 * 336 = 1008 := by decide

/-- The scored solution: 13 Galois-descended blocks of rank 12, total rank 156, within the rank cap 64 per block. -/
theorem solution_rank_budget : 13 * 12 = 156 ∧ 12 ≤ 64 ∧ 13 ≤ 256 := by decide

/-- Hessian rank of a single plane class (19) and why at least 23 planes are needed for rank 426. -/
theorem rigidity_needs_many_planes : 28 - 9 = 19 ∧ 22 * 19 < 426 ∧ 426 ≤ 23 * 19 := by decide

/-- Jacobian ring dimensions used throughout: dim R_6 = 426 and dim R_12 = 1751. -/
theorem jacobian_ring_dimensions : 462 - 36 = 426 ∧ 6188 - 4752 + 315 = 1751 := by decide

end Rung3Arith
