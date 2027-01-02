# Wave 3b: coupled syzygy squares on X_0, Core A dual Farkas certificates on Spin(2, 7), and X_4 integer 3-scale MILP closure through rank 25

This document summarizes the verified results of Wave 3b (`Gemini 4 Neon (XHigh)`) in [verify_wave3b_t4_neon.py](../challenges/track2_nonsplit_eightfold_complex/verify_wave3b_t4_neon.py) and [wave3b_t4_neon_receipt.json](../challenges/track2_nonsplit_eightfold_complex/receipts/wave3b_t4_neon_receipt.json), advancing `Hypothesis H4.2` on the compact non-split quartic-CM eightfold `X_0 = A_a x E_omega^4` and `Hypothesis H1` on `Spin(2, 7)` `L_{576}` quiver flows and `X_4 subset B` three-scale slope bounds.

## Epistemic claim grades

- `[T1]`: Exact integer, rational, modular, or certified dual linear-programming arithmetic replayed deterministically by `verify_wave3b_t4_neon.py`.
- `[T2]`: Mathematical theorems and live multi-point Riemann theta / Dolbeault checks with positive and planted-fault negative controls.
- `[T4]`: Exact open structural boundaries isolated for Wave 3c.

---

## 1. Coupled A_a x A_b syzygy squares and O(t^2) commutator split on X_0 (`[T1][T2]`)

1. **Ample polarization shift `Theta_a = (1/2) I_4` on `A_a` (`[T1][T2]`):**
   Raw `(2, 2, 0)` syzygy complexes `M_{m_A}(A_u) = [O_{A_a}^{m_A} -> A_u]` carry zero reverse `(0, 1)`-channels because `d_1 : E_1^{0, 1} -> E_1^{1, 1}` is injective on independent sections (`ker(d_1) = 0` across 24 live evaluation points, versus `ker = 1` on a planted redundant `m_A = 5` control). Shifting `A_u -> A_u' = A_u + Theta_a` (`chi(Theta_a) = 4`, integral to `4.44e-16`) preserves the `iso32` Adams two-scale Weil `ch_2` sum to `0.00e+00`, turns all `12 / 12` `A_u'` and all `96 / 96` Type III `sameB` edges strictly ample `(4, 0, 0)` (`chi in {100, 196, 1156, 2308}`), and yields strictly positive unconditional reverse `Ext^1` lower bounds `+90,384` to `+12,505,616` on all `20 / 20` Type I edges at `k_A = 1`. On a same-NS `A_a` ample syzygy, `M_A = I_4` solves the pointwise Dolbeault reverse cocycle on 25 held-out points to `2.75e-15` (planted sign-flip residual `2.00`).
2. **Holomorphic `2 x 2` ample-square Kunneth rigidity (`[T1][T2]`):**
   Linear independence of theta sections `s_{A_0}` forces every holomorphic edge map on an ample `2 x 2` `sameA + sameB` square to factor as `1_{A_0} (x) J_B` (`1`-dimensional kernel on 25 points, `1.56e-15`), while `H^0(L_{A_0}^{-1} (x) B_P^{-1}) = 0` kills corner arrows `F_{00} -> F_{11}`, making every holomorphic ample `2 x 2` square gauge-equivalent to an exterior product `E_A (x) E_B`. Turning on the cross-diagonal `(0, 1)` corner arrow `H_{01, 10} = eta_A^{rev} (x) (-F_B^{(c)})` cancels Wave 3a's sheared `m = 16` forward obstruction on `O_{A_0}^{m_A}` to `0.00e+00`, while `H^{0, 1}(A_a, L_{A_0}^{-1}) = 0` protects `1_{L_{A_0}} (x) (xi_A F_B^{(c)})` (`residual = 1.8337`). A same-NS Weil-balanced (`c_A + c_B = 0`) Pauli-tensor `2 x 2` square cancels all four corners pointwise to `2.90e-15` (unbalanced planted fault `1.00`).
3. **Order-`O(t^2)` intra-factor commutator split (`[T1][T2]`):**
   On sheared `m = 16` cones (`||[D_0, D_1]|| = 52.63` on Factor 1, `||[D_2, D_3]|| = 199.06` on Factor 2), the midpoint gauge with `gamma_B = -(1/4) [D_0, D_1] M_B` cancels both diagonal blocks (`O_P, O_Q`) to `<= 8.71e-14` (planted sign-flip faults `26.31` and `99.53`), whereas simultaneous cancellation across all four `q_B = 0` blocks reduces to `[M, Z] = D_1 [M, D_1]`, a `32 x 32` linear system of exact rank `28 / 32` (`4` diagonal spectral obstructions) with live sheared inconsistency `2.2872` and `7.4594` (versus `<= 4.92e-16` across all 4 blocks on the same-NS non-commuting `sl_4(C)` positive control).

---

## 2. Spin(2, 7) Core A constructive curved pencil and dual Farkas certificates (`[T1][T2]`)

On Wave 3a's inclusion-minimal `G_orth`-self-dual `Core A` (`186` pole orbits, `124` regular orbits in `67` `G_orth` orbits, `249,888` regular vertices, `1` connected component, handshake `2,926,848 == 2,926,848`):

- **Constructive local curved pencil and `Spin(2, 7)` covariance (`[T1][T2]`):** `FLAGS.md` Eq. (1) holds on `124 / 124` regular orbits (`1.10e-15`); the `ARROWS.md` Eq. (3) curved pencil `b(c)` satisfies `(b(c)^2 + o_c)_{RR} = 0` to `5.55e-16` and `{b(c), b(c)^nat}_{RR} = 0` (planted sign fault `0.2823`); the `496`-orbit quiver has `dim End_{F_{1000003}} = 1` (isolated-node fault `2`); `3 : 1`-weighted covariance matches `INCIDENCE.md` Eq. (4) with exact `h = 78,780` (`2.11e-13`); and the centered `3 : 1` trace ray `2 V_R - P` achieves exact rational `Z` squared cosine `49 / 52 = 0.94230769` (`0.945170` on `3 : 1` `S_R`).
- **Three exact-scope obstructions to global off-diagonal `D^2 = 0` on `Core A` (`[T1][T2]`):**
  1. Explicit dual Farkas multipliers `y` with `||A_0^T y - e_{M_R}||_inf <= 7.96e-14` (`8,590` eqs, `5,394` vars) on `Core A` and `7.27e-08` (`24,144` eqs, `17,815` vars) on the `Subpole-deg >= 21` `(486, 379)` `k`-core prove `sum M_R = 0` on `A_0 x = 0`, ruling out positive-mass `INCIDENCE.md` Eq. (1) flows at any finite rank (equivariant or not, by `G_+`-averaging), whereas `(1a)`-alone (`3.38e-15`), `(1b)+(1c)`-alone (`9.10e-16`), and synthetic controls (`1.59e-15`) solve cleanly.
  2. Unique-path `B A = 0` pole conflict graphs (`139 / 186` poles, `2,072` pairs) have exact Bron-Kerbosch clique number `6`, requiring `dim V_{S_3} >= 6` whenever edge returns are nonzero.
  3. Non-orthogonal `(S_3, S_5)` intervals (`3,132 / 4,508 = 69.5%`) lock all `1,291` edge orbits into `1` color component at rank `1`, forcing `o_c = 0` (versus an explicit rank-2 matrix control achieving `||o_c|| = sqrt(2)` at `3.14e-16`).

---

## 3. X_4 exact integer-bundle 3-scale MILP closure for ranks s <= 25 and witness at s = 35 (`[T1][T2]`)

Across all `30` primitive 3-scale triples `(a_1, a_2 vs b)` in `1..5` (`gcd(a_1, a_2, b) = 1`):

- **Complete `s <= 25` closure in `0.40 s` (`[T1][T2]`):** Combining the exact single-threshold analytic ceiling `t^* = V + 2 a_2` with an 8-thread zero-trust dual-certified 2D quadtree (`1,184` LP calls, `0` timeouts, checking `y^T A <= c` directly against the exact integer hinge matrix) eliminates `28 / 30` triples continuously above `25`, leaving only `(1, 3 vs 2)` at `(U = 13, V = 6)` (`s^* = 239,678 / 9,619 = 24.917143`) and `(2, 5 vs 3)` at `(U = 24, V = 13)` (`s^* = 99,240,588,989 / 4,064,080,180 = 24.418954`). Zero-trust dual-certified branch-and-bound prunes both leaves (`3` nodes, `min_pruned_cert_lb = 25.162848 > 25`; and `7` nodes, `min_pruned_cert_lb = 25.095137 > 25`), proving every primitive triple in `1..5` integer-bundle infeasible for all `s <= 25`.
- **Constructive all-integer witness at `s = 35` (`[T1]`):** On `(1, 3 vs 2)`, `u = {0: 27, 14: 1, 15: 1}` (`s_1 = 29`), `v = {0: 1, 1: 2, 4: 1, 5: 1, 7: 1}` (`s_2 = 6`), and `x = {0: 18, 2: 9, 4: 2, 5: 1, 7: 3, 9: 2}` (`s = 35`) satisfy exact mean balance and nonnegative hinge tail `min_{t >= 3} tail(t) = 0`, compressing `1,608` by `45.94x` (planted shift fault `min_tail = -5`).

---

## 4. Open boundaries for Wave 3c (`[T4]`)

1. Non-factorized `r >= 3`-summand interwoven `(1, 0) + (0, 1)` complexes `oplus_i (E_{A, i} (x) E_{B, i})` and pure same-NS (`g_Q = I_4`) multi-cone / semi-homogeneous global cycles on `X_0 = A_a x E_omega^4`.
2. `INCIDENCE.md` Eq. (1) primal/dual feasibility on `Core B` (`359 P, 273 R`) and the full `L_{576}` strict fixed point (`3,155 P, 3,057 R`).
3. Exact minimum integer rank `s_min in {26, ..., 35}` across all `30` primitive 3-scale triples and rational Harder-Narasimhan slopes `k / r`.
