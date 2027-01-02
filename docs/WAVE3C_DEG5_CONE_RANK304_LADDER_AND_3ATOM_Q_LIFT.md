# Wave 3c: degree-5 anchor blind solvers, closed-form rank ladder past 300, ciplusres MinRank formulation, and exact Q lift of three-atom Orlov configurations

This document summarizes the verified results of Wave 3c (`Claude Opus 5.6`) in [verify_wave3c_multiatom_and_qlift.py](../challenges/track4_blind_inverse_orlov_mf/w3c_deg5_cone_304_and_3atom_qlift/verify_wave3c_multiatom_and_qlift.py), [REPORT.md](../challenges/track4_blind_inverse_orlov_mf/w3c_deg5_cone_304_and_3atom_qlift/REPORT.md), and [wave3c_multiatom_and_qlift_receipt.json](../challenges/track4_blind_inverse_orlov_mf/w3c_deg5_cone_304_and_3atom_qlift/receipts/wave3c_multiatom_and_qlift_receipt.json), advancing `Hypotheses H3.2` and `H4.2` on blind multi-atom inverse Orlov matrix-factorization recovery over `F_251` and exact characteristic-zero `Q` lifting.

## Epistemic claim grades

- `[T1]`: Deterministic finite-field and exact rational/integer polynomial certificates replayed from `(F, P_target)` alone without consulting hidden fixture sections.
- `[T2]`: Measured structural properties correcting prior degree-5 annihilator assumptions.
- `[T3]`: Exact algebraic reduction of the remaining `ciplusres` MinRank boundary.

---

## 1. Zero-search degree-5 anchor blind solvers (`5 x (1, 2, 2)` at rank 270 and `(2, 2, 2) + 3 x (1, 2, 2)` at rank 254, `[T1]`)

Neither `5 x (1, 2, 2)` (`rank(H_P) = 270`) nor `(2, 2, 2) + 3 x (1, 2, 2)` (`rank(H_P) = 254`) has any nonzero degree-4 annihilator (`dim Ann(P)_4 = 0`), so Wave 3b's degree-4 Partner Pencil cannot start. Wave 3c introduces two deterministic degree-5 mechanisms:

1. **Cone rank-1 `Sym^2` linearization for `5 x (1, 2, 2)` (`k122_k5` and `k122_k5b`, `rank(H_P) = 270`, `[T1]`):**
   `Ann(P)_5` has dimension `7 = 6 + 1`, spanned by `Jac(F)_5` plus the split quintic `Pi = l_1 l_2 l_3 l_4 l_5`, which is a cone over the point `v = V(l_1..l_5) in P^5` (`D_v Pi = 0` by Euler). The directional-derivative map `phi : F^6 (x) Ann(P)_5 -> S_4` (`42 -> 126`) has rank `26` and `dim ker(phi) = 16`. Linearizing the `2 x 2` minors of `6 x 7` matrices on `Sym^2(ker phi)` produces `15 * 21 = 315` linear equations in `16 * 17 / 2 = 136` unknowns with a **unique `1`-dimensional solution** of rank `1` in `0.1 s` (replacing `2.5 x 10^{14}` projective points; planted random `7`-D degree-5 control `N3` gives `0` solutions). Restricting `Pi` to a line through `v` recovers `l_1..l_5`, degree-6 colons `(Pi / l_j)^{-1} Ann(P)_6` extract all `5` quadric pairs, and the independent C++20 kernel certifies `PASS` (`total_rank = 20`, `r12_mismatches = 0`).
2. **Degree-5 rank-2 syzygy mechanism for `(2, 2, 2) + 3 x (1, 2, 2)` (`mix4_222_122x3`, `rank(H_P) = 254`, `[T1]`):**
   `Ann(P)_5` has dimension `21 = 6 + 15`, containing the `3`-dimensional space `Pi_3 * span(u)` (`Pi_3 = l_1 l_2 l_3`). Extracting rank-2 linear syzygies isolates `l_1, l_2, l_3` and the `(2, 2, 2)` quadric net, passing the independent C++20 kernel with `total_rank = 16` and `r12_mismatches = 0`.

---

## 2. Closed-form rank-ladder formula and reaching rank(H_P) = 304 (`[T1][T2]`)

1. **Exact closed-form rank-ladder law (`[T1]`):**
   For pairwise transverse Koszul atoms `Z_a subset X = V(F)` with residuals `Z'_a`,
   `rank(H_P) = 462 - dim( intersection_a (I_{Z_a} + I_{Z'_a} + Jac F)_6 )`,
   matching the measured C++20 Hessian rank across all `14` Wave 3b fixtures and all plane configurations, with per-atom contribution `H_Z(6) - sum_i H_Z(d_i)`. Complete intersections achieve maximum contribution-to-codimension ratio `19 / 28 = 0.679` on `2`-planes `(1, 1, 1)`.
2. **`16` disjoint planes on a smooth sextic fourfold (`planes16`, `rank(H_P) = 304`, `[T1][T2]`):**
   Constructing `16` pairwise disjoint `2`-planes on a smooth sextic fourfold achieves `rank(H_P) = 304 > 300` with all `16` classes independent (`17` planes force an empty degree-6 linear system). Measurement corrects a degree-5 assumption (`[T2]`): on `planes16`, `Ann(P)_5 == Jac(F)_5` (`6` dims, `0` informative dims), and the informative structure begins in `Ann(P)_6` (`14` structured dims inside `158`).

---

## 3. Exact characteristic-zero Q blind recovery of three-atom configurations and ciplusres MinRank (`[T1][T3]`)

1. **Three-atom blind recovery over `Q` (`q3atom_222x3` and `q3atom2_222x3`, `rank(H_P) = 273`, `[T1]`):**
   Drawing prime-independent integer pencil coefficients `fixed_pencil_coeffs` over `Z` and ordering recovered nets by canonical reduced-row-echelon pivot tuples (`[0, 1, 2], [0, 1, 4], [0, 2, 4]` and `[0, 1, 3], [0, 2, 4], [1, 2, 7]`), the blind cascade solves two smooth integer trilinear sextics at `p = 65521, 65519, 65497`, lifts all three quadric nets to `Q` via CRT + rational reconstruction, confirms reduction at an held-out fourth prime `p = 65479`, and verifies `A B = B A = F I_4` across all three rank-4 blocks and `sum_a w_a (-J_a) == P_target` as exact polynomial identities over `Q` (recovering exact rational weights `(2, -3, 5)` and `(1, 4, -2)`).
2. **`ciplusres` MinRank pencil and `(4, 4, 4, 6)` commutant wiring (`[T1][T3]`):**
   On `ciplusres_222_223`, `tau(q) = dim { s in S_2 : q s in Ann(P)_4 }` equals `0` generically, `2` on `P^2` (the `(2, 2, 2)` net), and `3` on `P^1` (the two quadrics of `(2, 2, 3)`), cutting out `P^2 union P^1 subset P^{20}` by corank `>= 1` of a `109 x 21` linear pencil. On `qquartic_222_222`, both support planes share RREF pivot tuple `[0, 1, 2]` at `p = 241, 251`, demonstrating that the prime-independent `2`-dimensional commutant algebra `span(I, e)` is mandatory for CRT lifting.

---

## 4. Open boundaries for Wave 3d (`[T4]`)

1. Blind recovery of `planes16` (`rank(H_P) = 304`) from `Ann(P)_6`, blind recovery of `mix3_222_222_122` (`rank 237`), oracle-free MinRank solution of the `109 x 21` `ciplusres` pencil, and breaking `rank(H_P) > 315` with non-CI atoms.
2. Exact characteristic-zero `Q` lift of the `5 x (1, 2, 2)` cone rank-1 solver (`rank 270`) and completion of `A B = B A = F_1 I_6` over `Q` on `qquartic_222_222`.
