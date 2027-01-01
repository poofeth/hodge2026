# Wave 2d blind non-Koszul rank-7 residual matrix-factorization solver and `W_6` effective cycle extraction

Date: 2027-01-01. Executable verification suites:
- `python3 -B challenges/track4_blind_inverse_orlov_mf/blind_nonkoszul_residual/verify_blind_nonkoszul_mf.py` (`43 / 43` checks across `4` blind instances + `5` planted-fault negative controls `N1..N5`; pass `inst1_222_223 inst3_223_123` for fast CI).
- `python3 -B challenges/track4_blind_inverse_orlov_mf/blind_nonkoszul_residual/verify_w6_incidence_cycles.py` (`19 / 19` checks `W1..W10` + `6` planted-fault negative controls `N1..N6`).

Both suites auto-compile `src/hlab.cpp` and `src/blind_mf_eval_kernel.cpp` with `c++ -std=c++20 -O3` into gitignored `.build_cache/` on Linux and macOS (zero precompiled binaries).

---

## 1. Scope, epistemic grades, and attributions

Following [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), this package solves two concrete problems on Sharp Line 2:

1. **Hypotheses `H3.2` and `H4.2` (Track 4, Blind Non-Koszul Inverse Orlov Recovery):** Reconstructing a non-complete-intersection determinantal-linkage residual surface ideal `I_R = (w_0, w_1, w_2, D)` (`Betti (1, 4, 6, 3)`) and a verified reduced rank-7 matrix factorization `A_1 B_1 = B_1 A_1 = F_1 I_7` (`Eisenbud 1980`, `Orlov 2009`, `Polishchuk-Vaintrob 2012` / `Chatzistamatiou-Rulling`) from the blind input `(F_1, P_target in R(F_1)_12)` alone on deformed smooth sextics `F_1 = u^T M u' + D b` over `F_251` where both Koszul parent surfaces `V(u)` and `V(u')` have dropped off `V(F_1)`.
2. **Hypothesis `H3.1` (Track 5g, Effective Cycle Span on `W_6 subset P(1^5, 2)`):** Testing whether non-complete-intersection determinantal residual surfaces strictly enlarge the `tau`-invariant (`x_5`-odd) primitive Hodge subspace inside `R(F)_12^{tau = +1}` (`dim 730 = h^{2,2}_prim(W_6)`, `Conte-Murre` double solid) beyond planted weighted complete intersections `V(l_1, l_2, w - q)`.

Every result carries an explicit `[T1]` or `[T2]` epistemic tag:

- **`[T1]`**: Exact modular polynomial algebra over `F_251` and independent C++20 `blind_mf_eval_kernel` supertrace verification (`r12_mismatches = 0`).
- **`[T2]`**: Constructive recovery algorithm and exact geometric gauge / degree-profile characterization with planted-fault negative controls.

---

## 2. Part 1: polynomial-time blind recovery of non-Koszul rank-7 residual matrix factorizations (`[T1]`/`[T2]`)

Given **only** `{"p": 251, "F1": ..., "P_target": ...}` on three independent random smooth deformed sextics `F_1 = u^T M u' + D b` (`deg u = (2, 2, 2), deg u' = (2, 2, 3), deg D = 5, deg b = 1`), `scripts/blind.py` executes a 7-stage algebraic cascade without ever opening the hidden section:

| Stage | Algebraic operation | Measured invariant (`3 / 3` instances) |
| :--- | :--- | :--- |
| `A1` | Graded annihilator `a_d = Ann_{R(F_1)}(P_target)_d` (`d = 1..6`) via downward Hessian recursion | `dims = (0, 0, 1, 17, 89, 276)`, `rank(H_P) = 186 / 426` |
| `A2` | Lowest nonzero annihilator degree (`deg 3`, `dim a_3 = 1`) | Recovers anchor cubic `w_2` up to nonzero scalar with zero search |
| `A3` | Relaxation ideal `b_rel = (a_3, a_4)` and tiny quotients `N_5 = a_5 / b_5` (`dim 4`), `Q_6 = a_6 / b_6` (`dim 14`) | Unique point in `P(N_5)` where `14 x 6` multiplication has `dim ker = 1` recovers `b` (`dim ker = 3` stratum separated cleanly) |
| `A4` | Colon space `U_D = {q in S_2 : q D in (b_rel)_7}` via `adj(N) w = D u` and `adj(M) v = D u'` | `dim U_D = 11 = 3 (u of Z_1) + 6 (b S_1) + 2 (deg-2 u' of Z_2)` |
| `A5` | Plane inside cubic fourfold `V(w_2)` through line cut by `L_0 + s b^T` | Recovers exact plane `V(l_0, l_1, l_2) subset V(w_2)` and `u + b S_1` (`dim 9`) |
| `A6` | `(I_R)_4 = a_4 cap (U)_4` (`dim 8`) and quintic `D` from `F_1 - D b in (w)_6` | Recovers `I_R` (`deg (4, 4, 3, 5)`, Hilbert dims `1, 8, 34, 104, 254, 529` in `d = 3..8`, `F_1 in I_R`) |
| `A7` | Length-3 free resolution of `S / I_R` (`Betti 1, 4, 6, 3`) and Eisenbud homotopies | Reduced rank-7 MF `A_1 B_1 = B_1 A_1 = F_1 I_7` (entry degrees `1..5`, `0` units), `blind_mf_eval_kernel`: `PASS`, `c_scale = 1`, `r12_mismatches = 0` |

**Exact geometric scope and degree-profile findings (`[T1]`/`[T2]`):**

1. **Intrinsic 3-parameter gauge family on `V(F_1)`:** The transformation `u -> u + b(a x l)` (`a` antisymmetric `3 x 3`) preserves `F_1`, `w_2`, the plane in `V(w_2)`, the Hilbert function, Betti numbers `(1, 4, 6, 3)`, and the Kapustin-Li class `P_target` in `R(F_1)_12`, while moving `I_R` in a genuine 3-dimensional family on `X_1` (`dim((I_rec)_6 + (I_planted)_6) = 151 > 104`, while `u_rec + b S_1 == u_planted + b S_1`). Thus `R` moves in a 3-parameter family of determinantal surfaces sharing the same Hodge class, and `blind.py` returns a certified member + rank-7 MF.
2. **Unit cancellation on `(2, 2, 3) + (1, 2, 3)` (`inst3_223_123`):** Because `max(deg u) + max(deg u') = 6`, `M` contains a degree-0 constant entry, so `minimize_mf` cancels one unit and drops the reduced MF rank from `7` to **`6`** (`rank(H_P) = 158`, annihilator `(0, 0, 4, 29, 112, 304)`). `blind.py` detects `dim a_3 = 4 != 1` and stops cleanly (`status = profile_not_supported`) rather than guessing; extending blind recovery to `dim a_3 = 4` (`rank 6`) and cubic-free `(2, 2, 2) + (2, 2, 2)` (`a_3 = 0`, `deg 4` anchor) + 2-atom sums is active in Wave 3 Thread 3.

---

## 3. Part 2: non-CI residual surface enlarging `R(F)_12^{tau = +1}` (`4 -> 5`) on `W_6` (`[T1]`/`[T2]`)

- On an explicit smooth non-Fermat, non-Dwork 3-reflection sextic `X = V(F)` over `F_251` (`119`-monomial family even in `x_3, x_4, x_5`, full Macaulay tower `1..1751..1, 0`, `W_6 = X / tau` with `h^{3,1} = 156, h^{2,2}_prim = 730`), planting an orbit of `4` reflection-invariant weighted complete intersections `S = V(l_1, l_2, x_5^2 - q)` spans dimension **`4`** inside `R(F)_12^{tau = +1}` (`dim 730`, zero `x_5`-even support).
- Adding the non-complete-intersection determinantal residual surface `R = V(w_0, w_1, w_2, D)` (`Betti 1, 4, 6, 3`, reduced rank-7 MF accepted by `blind_mf_eval_kernel` with `r12_mismatches = 0`) strictly enlarges the `tau`-invariant algebraic span from **`4` to `5`** (`W7`).
- **Exact negative findings recorded (`W8, W9`):** (a) The mirror residual `R_2 = V(M g, D)` satisfies `[R_2] = [R]` (`joint rank 1`); (b) the explicit `e = 2` conic pencil inside `S` is non-free (`through-point Jacobian rank 8 < 12`) and sweeps `S` itself; and (c) 25 independent weighted-CI incidence conditions at `deg(D) = 5` force `h = 0` across `40 / 40` random draws (resolved at `deg(D) = 3` with `x_5`-evenness over `Z` in Wave 3 Thread 2!).
