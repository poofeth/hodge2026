# Wave 2h distinct-ray third-order Massey (`m_3 = 0`) complex, Bott block-stabilizer hierarchy, and 2-shell `E_8` plane lifting

Date: 2027-01-01. Executable verification suite: `python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2h_eightfold_m3_and_nonbinary_spin27.py` (`5 / 5` pure-stdlib suites `1a..1c, 2a..2b` plus planted-fault negative controls in `6.4s`, writing `challenges/track2_nonsplit_eightfold_complex/receipts/wave2h_t4h_receipt.json`).

---

## 1. Scope, epistemic grades, and attributions

Following [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), this package advances two non-overlapping targets:

1. **Hypothesis `H4.2` (Track 2, Non-Split Quartic-CM Eightfold `A_a x A_b`):** Building an indecomposable graded twisted complex on `A_a x A_b` (outside `Zheng 2612.04681 / 2612.05395 / 2612.07734` and `Long 2612.13330`) whose consecutive `A_a` steps switch distinct null-cone rays so the 2-step obstruction `Phi_{3D}^{4D}` vanishes identically (`Wave 2g`), and solving multi-channel Heisenberg-Jacobi theta `delta^2 = 0` jointly with all `36` third-order Massey equations `m_3 = 0`.
2. **Hypothesis `H4.1` (Track 6, `Spin(2, 7)` Non-Binary Block-Schur and 2-Shell `E_8` Flags):** Determining the exact Bott-periodicity block-stabilizer hierarchy `sp(2m) (+) R` beyond `BINARY.md` (`m = 1`, dim `11 < 15`), proving the rotation-invariance vs conormal layer-mass incompatibility for coupled Schur shears, and classifying all `1,200` rays and `89,860` planes of 2-shell primitive `E_8` (`|v|^2 in {2, 4}`) through Level `0 -> 1 -> 2`.

Every result carries an explicit `[T1]` or `[T2]` epistemic tag:

- **`[T1]`**: Exact `Fraction` RREF, Phase-1 Simplex Farkas certificate, or deterministic complex/modular evaluation verified in `verify_wave2h_eightfold_m3_and_nonbinary_spin27.py`.
- **`[T2]`**: Complete mathematical proof for the stated complex or quiver family paired with planted-fault negative controls.

---

## 2. Explicit 4-term unsplit distinct-ray complex `K^*_base` solving `delta^2 = 0` and all 36 `m_3 = 0` equations (`[T1]`/`[T2]`)

1. **Integral `Z[omega]` ray pullbacks and totally positive ordered 3D web (`Suite 1a`, `[T1]`):**
   - On `A_a^{(v)} = E_omega^2` (`omega = (1 + i sqrt(3)) / 2`), the three null-cone rays `u_1 = (1, 1, 0)`, `u_2 = (1, -1, 0)`, `u_3 = (2, 1, 1)` arise as exact integral `Z[omega]`-morphism pullbacks of the principal polarization (`pi_1(z_1, z_2) = z_1 + z_2`, `pi_2(z_1, z_2) = z_1 - z_2`, `2 pi_3^* L_E = H_a(u_3)` for `pi_3(z_1, z_2) = bar{omega} z_1 + z_2`, error `2.22e-16`, Gram determinants `4, 2, 6, 12`).
   - Using `vals4_pos = {0, 1, 2, 2 + sqrt(2)}` paired with `pts16`, an integer `25 x 16` witness `R_int` (`108 / 400` nonzeros, `max |entry| = 216`) realizes `ch = 96(W_1 + W_2)` (`4 / 625` nonzero entries).
2. **4-term non-Koszul distinct-ray complex and Schur indecomposability (`Suite 1b`, `[T1]`/`[T2]`):**
   - On the 3-ray cube `{0, 1}^3` with asymmetric `A_b` degrees on `E_i` (`K^0` rank `1` at `(0, 0)`; `K^1` total rank `7` across `(u_1, 2), (u_2, 3), (u_3, 2)`; `K^2` ranks `(r_{12}, r_{13}, r_{23})` across `(u_1 + u_2, 6), (u_1 + u_3, 5), (u_2 + u_3, 6)`; `K^3` rank `1` at `(u_1 + u_2 + u_3, 9)`), every 2-step path switches distinct `A_a` rays (`u_i -> u_j, i != j`), so `Phi_{3D}^{4D} = 0` holds identically for both `{delta, Theta}` and `[delta, Theta]` (`<= 5.55e-16`).
   - Full row rank on the orthonormal face kernels forces `dim End_theta(K^*) = 1` across `(7, 7, 7)`, `(8, 7, 8)`, and `(11, 7, 11)`, ruling out any direct-sum homology splitting (`h^* = (0, 0, 22, 0)` at `K^2 = (11, 7, 11)`).
3. **Sharp 3-face joint nullity threshold for `(delta^2 = 0 AND m_3 = 0)` and 5-term `E^*` (`Suites 1a, 1c`, `[T1]`/`[T2]`):**
   - Adding the third ray shifts the Gaussian peak `z^*_{123, a} != z^*_{12, a}`, activating `36` complex third-order Massey constraints `m_3 = 0` (`4` normal operators across all `9` output theta channels of `d_b = 9`) alongside `46` equations for `delta^2 o delta^1 = 0` (`82` total equations):

| Variant | `K^*` ranks | Joint shape / rank / nullity | `res(delta^2)` | `res(m_3)` | `d^2` face norms `(F12, F13, F23)` | 3-face connected |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `K2_7_7_7` | `(1, 7, 21, 1)` | `82 x 70`, rk `68`, null `2` | `1.84e-16` | `6.44e-17` | `(0.0000, 1.0100, 0.0000)` | No (`F13` collapse) |
| `K2_8_7_8` | `(1, 7, 23, 1)` | `82 x 76`, rk `69`, null `7` | `1.94e-16` | `8.88e-17` | `(0.2310, 1.0392, 0.8486)` | Yes (minimal threshold) |
| `K2_11_7_11` (`K^*_base`) | `(1, 7, 29, 1)` | `82 x 94`, rk `70`, null `24` | `1.46e-16` | `3.92e-17` | `(0.4542, 0.7097, 0.8496)` | Yes (`22`-D 3-face core) |

   - Because `rk(K^*_base) = 22 != 0`, `ch(K^*_base) = 22(1 + N)` is invertible in the `625`-dimensional cohomology ring (`N^6(W_1 + W_2) = 0`), producing an explicit 5-term complex `E^*` (`288` positive + `277` negative Galois-closed line-bundle twists on `130 x 144` slopes) with `ch(E^*) = lcm_c (W_1 + W_2)` and exact `A X B^T = 0` on all four normal operators.
   - **Exact remaining step for `H4.2`:** Connecting positive and negative twists of `K^*_base` (on a compact twist set where `rk = 0`, `c_1 = 0`, `A X B^T = 0`, and `[ch_2]_{2,2} = c(W_1 + W_2)`) via inter-summand holomorphic theta arrows `delta_cross : E^p -> E^{p+1}` and checking `m_4`.

---

## 3. Bott block-stabilizer hierarchy and 2-shell `E_8` Level `0 -> 1 -> 2` classification (`[T1]`/`[T2]`)

1. **Bott-periodicity block-stabilizer ceiling and rotation vs layer-mass incompatibility (`Suite 2a`, `[T1]`/`[T2]`):**
   - For `m` coupled quaternionic coordinates per site, local stabilizers lie in `sp(2m) (+) R` of real dimension `8 m^2 + 2 m + 1` acting on `C^{4m}`:
     - `m = 1` (`dim 11`, `C^4`): `so(5)` (`dim 10`), ceiling `4 / 7` (`BINARY.md`).
     - `m = 2` (`dim 37`, `C^8`): breaks 1-column `(m_0, m_1, m_2)` moment collapse (`2 x 2` skew-Hermitian quaternionic Schur complement) and embeds `so(6) = su(4)` (`dim 15`), raising the algebraic ceiling to `5 / 7`.
     - `m = 3` (`dim 79`, `C^{12}`): still `5 / 7` because `Spin(7)` has Frobenius-Schur indicator `+1` on `V_7` and `S_8`, requiring `7 (+) 7 = C^{14}` for a faithful symplectic action.
     - `m = 4` (`dim 137`, `C^{16}`): first block size embedding `so(8)` (`dim 28`, `7 / 7`) and preserving `W = H^4 subset H^8` under `Cl_{0,5} = M_4(C) -> M_4(H)`.
   - Off-site Schur couplings (`K_{12} != 0`) require `SO(2)` rotation invariance of `W(a) = sum_k P_k a^{2k}`, forcing binomial weights `P_k = binom(m, k)`, incompatible with conormal layer masses `(1, 4, 1)` at `m = 2` and `(1, 12, 30, 12, 1)` at `m = 4` (dropping coupled `D_4 x D_4` from `5 / 7` to `2 / 7`), whereas uncoupled `m = 4` `D_4` (`48` vertices) and full-8D `D_4 x D_4` (`2,304` vertices, `K = I_8`) achieve `5 / 7` unaveraged null directions with `b^2 = 0`.
2. **Palindromic self-dual integrality floor (`m_0 m_8 >= 41`) and exact 2-shell `E_8` plane solutions (`Suite 2b`, `[T1]`/`[T2]`):**
   - On primitive unimodular `E_8` (`|v|^2 in {2, 4}`), Level 1 (`|v|^2 = 4 ==> h m_0 >= 32/5`) and dual Level 7 (`d_{v^perp} = 4 ==> m_8 / h >= 32/5`) multiply to `m_0 m_8 >= 1024 / 25 = 40.96 ==> m_0 m_8 >= 41`, ruling out `m_0 = m_8 in {1..6}` (`sharp palindromic floor m_0 = m_8 = 7`). At `m_0 = 2`, loopless lines lock `lambda_W in {0, 1}`, while `2 x 2` non-scalar line loops (`m_0 = 2`) and `3 x 3` loopless lines (`m_0 = 3, m_v = 2`) give exact universal `lambda_W = 1/2` matrix escapes.
   - Enumerating all `1,200` rays (`120 s2`, `120 s4_axis`, `960 s4_diag`) and all `89,860` planes (`20` geometric classes, `191` nonzero outgoing matrix equations of rank `15`) proves via `Fraction` RREF and Phase-1 Simplex that `s2`, `s4_diag`, and `d_W = 12` pure-`s4` triangles are all mandatory, and yields an exact sparse 6-class nonnegative zero-gauge Level `0 -> 1 -> 2` solution lifting integrally to primitive `E_8` at `h = 1, m_0 = m_8 = 5,760` (`m_{s2} = 96, m_{s4a} = 32, m_{s4d} = 8`).
