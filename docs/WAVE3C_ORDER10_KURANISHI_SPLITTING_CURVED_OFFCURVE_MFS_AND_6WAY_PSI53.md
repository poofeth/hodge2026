# Wave 3c: order-10 Kuranishi splitting and curved off-curve matrix factorizations for Long's flux G_b, plus six-way cross-pair obstructions on Guillera's X_{5/3}

This document summarizes the verified results of Wave 3c (`Gemini 4 Carbon (High)`) in [verify_wave3c_10d_kuranishi_and_non_u_psi53.py](../challenges/track6_nl_divisor_and_sparse_s9_sp8/w3c_order10_kuranishi_and_6way_psi53/verify_wave3c_10d_kuranishi_and_non_u_psi53.py), [REPORT.md](../challenges/track6_nl_divisor_and_sparse_s9_sp8/w3c_order10_kuranishi_and_6way_psi53/REPORT.md), and [wave3c_carbon_receipt.json](../challenges/track6_nl_divisor_and_sparse_s9_sp8/w3c_order10_kuranishi_and_6way_psi53/receipts/wave3c_carbon_receipt.json), advancing `Hypothesis H3` on Long's square-root-monodromy flux `G_b` and `Hypothesis H2` on Guillera's Dwork sextic fourfold `X_{5/3}`.

## Epistemic claim grades

- `[T1]`: Exact modular or integer certificates replayed in under `45` seconds by `verify_wave3c_10d_kuranishi_and_non_u_psi53.py` (`p = 397, 433` for `G_b`; `p = 73, 229` for `X_{5/3}`).
- `[T2]`: Unconditional symbolic and algebraic proofs over `C`, `Q(zeta_12)`, and `Q(sqrt(19), zeta_12)`.
- `[T3]`: Deductions combining `[T1][T2]` identities with Villaflor's Griffiths residue formula and Polishchuk-Vaintrob's boundary-bulk Chern character formula.
- `[T4]`: Exact open structural boundaries isolated for Wave 3d.

---

## 1. Combinadic order-10 Kuranishi splitting and curved (t_6, t_8, t_9) matrix factorizations for Long's flux G_b (`[T1][T2][T3]`)

1. **Order-`9` vanishing on `{c_10 = 0}`, `8`-D order-`10` persistence on `K_8`, and exact `<K[4], K[7]>` splitting law (`Theorem A.1`, `[T1][T2]`):**
   Using a carries-free combinadic partial-sum bijection (`8,259,888` degree-`<= 60` states) with `6^5 = 7,776` residue buckets, evaluation of the Kuranishi maps `Phi_2..Phi_{10}` at `p = 397` and `p = 433` proves:
   - `Phi_2 = Phi_3 = ... = Phi_9 = 0` identically across the entire `10`-dimensional sparse hyperplane `{c_10 = 0} subset ker(H_{P(G_b)})`.
   - At order `s = 10`, `{c_10 = 0}` splits for the first time: on the `8`-dimensional subspace `K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0}` (including `44 / 45` basis-pair sums), `Phi_2 = ... = Phi_{10} = 0` holds identically.
   - By Lyapunov-Schmidt superpotential duality (`Proposition A.2`, `W_{11}^{LS}(c) = c_{10} P_{10}(c_0..c_9) + c_{10}^2 Q_9(c)`), `(Phi_{10})_0 = ... = (Phi_{10})_9 = 0` identically on `{c_10 = 0}`, while `(Phi_{10})_{10}` is gauge-invariant and equals the exact `Z[zeta_12]` single-monomial law on the unique nonvanishing pair `<K[4], K[7]>`:
     `Phi_{10}(c_4 K[4] + c_7 K[7])_{10} = (-30 - 7 zeta_12 - zeta_12^2 - 19 zeta_12^3) c_4^6 c_7^4` (`33 mod 397`, `252 mod 433`).
2. **Explicit `5`-D Dickson-Schur row-1 `M_{015}` coupling (`Proposition A.3`, `[T1][T2]`):**
   Replacing the naive `+2 tau^3 A_0 A_5` Dickson remainder (which fails at order `4` with `46 / 426` violations) by `+2 tau^3 ((1 - t_6^2) A_0 A_5 + (t_8 + t_6 t_9) A_5 L_s + (t_9 + t_6 t_8) A_0 L_s)` eliminates all ambient Hodge violations across orders `1..6` simultaneously (`0 / 426`) on `5`-D `(s, tau, t_6, t_8, t_9)`, and `(1 - tau^6)^{1/2}` rescaling drops order-`7` residuals from `54` to `36`.
3. **Curved three-parameter `(t_6, t_8, t_9)` off-curve matrix-factorization realization with `t_8 t_9 != 0` (`Theorem A.4`, `[T1][T2][T3]`):**
   When `+4 t_8 t_9 x_0^3 x_5^3` curvature is active (`t_8 t_9 != 0`), `(0, 5)` `2`-planes hit the nonzero resultant `t_8^2 - 2 t_6 t_8 t_9 + t_9^2` and fuse into `72` degree-`3` cubic cones, while `216` `(0, 1)` and `(5, 1)` Schur `2`-planes deform unobstructed and `24` universal Cholesky-Kummer degree-`9` complete-intersection surfaces with radical `eta^3 = -i (2 Delta - 1)^{-1}` span the `4` remaining `(2, 2, 2)` character blocks. A constant-weight combination of `97` of these `312` `4 x 4` Koszul matrix factorizations matches `P_GM(G_b)` across all `75 / 75` character blocks (`2,396` series equations at `p = 397`; `1,797` at `p = 433`) and instantiates as an exact `F_p` polynomial factorization on totally-split curved fibers `(6, 6, 11) mod 397` (`4 t_8 t_9 = 264 != 0`) and `(20, 20, 23) mod 433` (`4 t_8 t_9 = 108 != 0`).

---

## 2. Six-way cross-pair surfaces, higher-rank matrix factorizations, and 3+3 split obstructions on Guillera's X_{5/3} (`[T1][T2][T3]`)

1. **Macaulay Gorenstein criterion and five `6`-way cross-pair `(2, 2, 3)` surfaces (`Proposition B.1`, `[T1][T2][T3]`):**
   On smooth `X_{5/3}`, `P * ch(D_4(Z)) = 0` in `R(F_{5/3})_{12 + d}` iff `P in (I_{Kos})_d`. Five explicit `(2, 2, 3)` complete-intersection surfaces with zero `u_k = x_k y_k` dependence (`Z_triple` over `Z`, `Z_flex` over `Q(sqrt(19), zeta_12)`, and three `Z_bitan` Hesse-bitangent roots `lambda in {-2/3, (9 +- sqrt(57))/2}`) give nonzero primitive classes `ch(D_4) != 0` in `R(F_{5/3})_{12}`, yet satisfy `dim (K_{D_4})_6 = 356 / 462`, `m in (K_{D_4})_6`, `m * ch(D_4) = 0` in `R_{18}`, and `lam_{5/3}(ch(D_4)) = 0`.
2. **Exact `3 + 3` Coordinate-Split Complete-Intersection Obstruction (`Theorem B.2`, `[T1][T2]`):**
   Across all `10` `3 + 3` coordinate partitions `{z_0..z_5} = V_A union V_B`, every decomposition `F_{5/3} = f_1(V_A) g_1(V_A) + f_2(V_B) g_2(V_B) + f_3 g_3` either has a pure `V_A`/`V_B` factor dividing `m`, or reduces to the smooth Hesse plane sextic `E_{25/3}(V_B) = f_2 g_2 - (1/12) H_B^2` (`a_1 a_2 = 3`, `m == (5/3) m_B^2 mod I_{Kos}`), where `(Z/2Z)^3` socle parity forces `m_B^2 in (f_2, g_2, H_B)_6 subset (I_{Kos})_6` and `lam_{5/3}(ch(D_4)) = 0`.
3. **Ranks `r in {6, 7, 8, 12}` (`[T1][T2]`):**
   Constructs a universal `6 x 6` Buchsbaum-Eisenbud `5 x 5` skew-Pfaffian Shamash matrix factorization (`(K_{D_6^{Pf}})_6 subset (P_0..P_4, h_0..h_4)_6`), proves hypersurface linkage homotopy collapse (`r = 6, 7 -> 4`), proves `<= 5`-generator smoothness exclusion and `k >= 4` Koszul tensor supertrace vanishing (`12 x 12` `D_{12}^{det}`), and proves triangular `8 x 8` extension `m^2`-nilpotence (`m * ch(D_8) = 0` in `R_{18}`, verified with calibrated tangent `P^3` slices against `9` planted faults across Targets A and B).

---

## 3. Open boundaries for Wave 3d (`[T4]`)

1. Order-`11` and order-`12` Kuranishi persistence or splitting of `8`-D `K_8 = K_join + K_cube + <K[2], K[3]>`, non-cube degree-`6` integration of `6`-D `K_join + K_cube`, and explicit algebraic cycles realizing `P_GM(G_b)` along `<K[2], K[3]>`.
2. Codimension-`3` Gorenstein `5 x 5` skew-symmetric Pfaffian surfaces `Z_{Pf} = V(Pf_4(M)) subset X_{5/3}` (`dim (P, h)_6 <= 180 << 462`) and genuinely `>= 4`-variable-entangled non-split complete intersections with `m notin I_{Kos}`.
