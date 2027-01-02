# Wave 3e report on order-15 K_9 orbifold integrability, all-orders 6-D Dickson-Schur resummation, surface-cone matrix factorizations, and non-tensor surfaces on Guillera's fourfold

## Epistemic claim tags and executive summary

We use four epistemic claim tags throughout this report:

- `[T1]` marks deterministic computational certificates executed in exact modular or integer arithmetic by `verify_wave3e_k9_allorders_and_nontensor_psi53.py` (`97.17s` wall time) and recorded in `receipts/wave3e_carbon_receipt.json`.
- `[T2]` marks unconditional mathematical theorems proved symbolically or analytically over `C`, `Q`, `Q(i)`, or `Q(zeta_12)`.
- `[T3]` marks deductions that combine `[T1]` and `[T2]` identities with external comparison theorems in algebraic geometry (Polishchuk-Vaintrob's boundary-bulk Chern character formula for matrix factorizations and Villaflor's Griffiths residue formula for complete intersections).
- `[T4]` marks open mathematical boundaries that remain beyond the results proved in this report.

We summarize our findings for Target A (`Hypothesis H3`, Long's Fermat sextic flux `G_b` at `p = 397` and `p = 433`) and Target B (`Hypothesis H2`, Guillera's Dwork-like sextic fourfold `X_{5/3}` at `p = 73`, `p = 229`, and characteristic `0`):

- `[T1, T2]` Under `gamma_05(x) = (omega x_0, x_1, x_2, x_3, x_4, omega^2 x_5)` in `SL_6(C)`, `B_6` splits into character spaces of dimensions `(162, 132, 132)` and `P(G_b)` (`367` terms) splits as `(109, 129, 129)`. The primitive Hodge numbers of `X_0` split as `h^{4,0} = (1, 0, 0)`, `h^{3,1} = (162, 132, 132)`, `h^{2,2}_{prim} = (611, 570, 570)`, `h^{1,3} = (162, 132, 132)`, and `h^{0,4} = (1, 0, 0)`. On the `162`-dimensional invariant deformation space `B_6^{(05)}`, the charge-`1` and charge-`2` eigenbundles carry level-`1` variations of Hodge structure with `h^{4,0} = h^{0,4} = 0` identically. On the `52`-dimensional cubic-orbifold subring `B_6^{Gamma_27}` fixed by `Gamma_27 = mu_3^3` acting on `(x_0, x_1, x_5)`, all `15` active character blocks of `G_b` have zero projection onto `H^{4,0}` and `H^{0,4}`, and `ker(H_0|_{B_6^{Gamma_27}})` equals the `7`-dimensional subspace `<K[0], K[1], K[2], K[6], K[7], K[8], K[9]>`.
- `[T1, T2]` We extend our multi-threaded C++20 combinadic Kuranishi evaluator to `MAX_DEG = 96` (`57,940,519` combinadic states at degree `90`). At both `p = 397` and `p = 433`, `Phi_2 = ... = Phi_15 = 0` holds identically on the `9`-dimensional `gamma_05`-orbifold subspace `K_9^{(05)} = {c_4 = c_10 = 0}`. Every lift `y_1` through `y_14` stays inside `B_6^{(05)}` (`max support = 153`, satisfying `273 * 14 = 3,822` vanishing cokernel equations per prime), and `max support = 45` holds on the `7`-dimensional `Gamma_27` subspace. Testing `{c_10 = 0}` with `c_4 != 0` along `2 K[4] + 3 K[7]` falsifies unrestricted `{c_10 = 0}` all-orders tangential vanishing at exact order `s = 13`. Specifically, `(Phi_s)_{0..9} = 0` holds for `s = 2` to `12`, while `(Phi_13)_{3,4,7,8,10} != 0` turns on at `s = 13` because the unkilled order-`10` residual `(Phi_10)_10 != 0` feeds back into the Lyapunov-Schmidt reduced superpotential `W_14^{LS}|_{c_10 = 0} != 0`. At `s = 14`, all `11` components of `Phi_14` become nonzero at both primes.
- `[T1, T2]` We derive the closed-form `3 x 3` Dickson-Schur inverse-Gram resummation on `{x_0, x_1, x_5}` with `D_tau = (1 - tau^6 (1 - t_6^2))^{1/2}` and `mu_tau = 1 / (D_tau - tau^3 t_6) = (D_tau + tau^3 t_6) / (1 - tau^6)` coupled to `kappa(s, sigma) = (1 - sigma^3 / s^2) / (1 + sigma^3)` on `{x_2, x_3, x_4}`. This closed-form degree-`6` family integrates the full `6`-dimensional `K_join + K_cube` space `(s, sigma, tau, t_6, t_8, t_9)` to all orders and proves `dim HL(G_b, 0) >= 6` unconditionally `[T2]`. In C++20 verification at `p = 397` and `p = 433`, this family achieves `0 / 426` ambient Hodge violations across all orders `1` to `15` `[T1]` and resolves Wave 3d's `54 / 426` order-`9` truncation boundary.
- `[T1, T2, T3]` We factor `K[2]` and the decoupled `9`th orbifold direction `K7_tilde = K[7] - (-1/2 + sqrt(3) i / 6) K[2] + (sqrt(3)/3 - i) K[0]` modulo `Jac(F_0)_6` over `Q(zeta_12)` into products of three linear forms and one `4`-variable cubic. We combine `90` linear-hyperplane cones `K_1(x_a - r x_b, g)` and `30` cubic-pair cones `K_1(x_a^3 -+ i x_b^3, x_a^3 +- i x_b^3)` tensored with `4`-variable surface line-span maximal Cohen-Macaulay (MCM) modules (`dim L_4 = 61`). This `120`-cone family matches `P(G_b)` across all `75 / 75` character blocks along `K7_tilde` (`2,587` unobstructed MCMs, `rank = 667`), raw `K[7]` (`1,487` unobstructed MCMs, `rank = 517`), `5 K[2] + 7 K[3] + 11 K[7]` (`709` MCMs, `rank = 338`), and generic `9`-dimensional combinations in `K_9^{(05)}` (`303` MCMs, `rank = 127`) at both `p = 397` and `p = 433`.
- `[T1, T2, T3]` On Guillera's fourfold `X_{5/3}`, we derive over `Z` two universal non-tensor `8 x 8` reduced Shamash matrix factorizations for codimension-`3` Cohen-Macaulay surfaces (`Betti 1, 6, 8, 3`, zero `K_1` tensor factor). The first construction `(Q_8^{EN}, R_8^{EN})` resolves `2 x 4` determinantal Eagon-Northcott surfaces `V(minors_2(A_{2x4}))`, and the second construction `(Q_8^{chain}, R_8^{chain})` resolves `4`-component `3`-generator-coupled chain linkages `I_chain = (u_1, u_2 r_2, u_3) cap (u_1 q_2, r_2, g_3)`. Instantiating both on `6`-way cross-pair `Z_{flex,cross} subset X_{5/3}` at `p = 73` and `p = 229` gives `pruned_rank = 8`, `0 / 36` and `0 / 28` two-element factor ideals containing `m = z_0 z_1 z_2 z_3 z_4 z_5`, `m notin (K_univ)_6` without `Jac(F_{5/3})_5`, and nonzero primitive Chern characters `ch(D_8^{EN}) != 0` (`12` terms in `R_{12}`) and `ch(D_8^{chain}) != 0` (`6` terms in `R_{12}`). Coupling `K_univ` with the differentiation homotopies `(d_j Q_8, d_j R_8)` of `Jac(F_{5/3})_5` produces the closed-form `Q`-rational relation `(-74480 / 2187) m in (K_univ + Jac(F_{5/3}))_6`. That relation gives entrywise-verified `8 x 8` six-variable null-homotopies for `m I_8` and forces `m * ch(D) = 0` in `R_{18}` and `lam_{5/3}(ch(D)) = 0`.
- `[T1, T2]` On the `26`-codimension `(2, 2, 2, 2, 2)` linear `5 x 5` skew-Pfaffian locus (`generic dim P_6 = 356`, `dim(P, h)_6 = 436 < 462`), Reynolds averaging proves that `F_{5/3} in (P_0(M), ..., P_4(M))_6` in `S_6` reduces without loss of generality to `H`-contragredient quartic cofactors `h` whenever `M(z)` is `H`-equivariant and `gcd(|H|, p) = 1`. Across `E_8 rtimes S_3^{(+)}`, `E_8 rtimes S_3^{(-)}`, `6`-parameter `E_8 rtimes C_3` (`H subset G_Dwork rtimes S_6`), and Horrocks-Mumford `F_20^{(+i)} subset S_6`, exact cokernel syzygies and Groebner bases over `F_73` and `Qbar` (`QQ` and `QQ(i)`) prove that zero non-degenerate solutions exist at fixed `psi = 5/3`. On `F_20^{(+i)}`, the cokernel ideal equals the primary square `p_0^2 = (b_1 + (1 + i) b_4, b_2 + (1 - i)/2 b_4, b_5)^2` supported strictly at the rank-`2` Pfaffian base locus `[-2(1+i) : -(1-i) : 2 : 0]` where `P_0 = ... = P_4 = 0`, so base-locus saturation returns `[1]`. A planted positive control `F_planted` with `m notin (P*, h*)_6` (`dim = 435`) is recovered cleanly on the Schur gauge transversal.

---

## Target A on Hypothesis H3 and Long's Fermat sextic flux

### Character grading under `gamma_05` and `Gamma_27`, order-15 integrability on `K_9^{(05)}`, and order-13 breakdown on `{c_10 = 0}`

Let `X_0 = V(F_0) subset P^5` denote the Fermat sextic fourfold `F_0 = x_0^6 + x_1^6 + x_2^6 + x_3^6 + x_4^6 + x_5^6`, and let `omega = zeta_12^4` denote a primitive cube root of unity. Define the diagonal automorphism
```
gamma_05(x_0, x_1, x_2, x_3, x_4, x_5) = (omega x_0, x_1, x_2, x_3, x_4, omega^2 x_5) in SL_6(C)
```
of determinant `omega * omega^2 = 1`, together with the `27`-element cubic-orbifold group
```
Gamma_27 = { (omega^{a_0} x_0, omega^{a_1} x_1, x_2, x_3, x_4, omega^{a_5} x_5) : (a_0, a_1, a_5) in (Z/3Z)^3 } subset GL_6(C).
```

Theorem A.1 establishes the `gamma_05` and `Gamma_27` Hodge decomposition, dual-prime order-`15` integrability on `K_9^{(05)}`, and the exact order-`13` breakdown of unrestricted `{c_10 = 0}` tangential vanishing `[T1, T2]`:

1. Under `chi_05(m) = (m_0 - m_5) mod 3`, the `426`-monomial Griffiths basis `B_6 = R(F_0)_6` splits as `dim B_6^{(0)} = 162`, `dim B_6^{(1)} = 132`, and `dim B_6^{(2)} = 132` `[T1, T2]`. Because `det(gamma_05) = 1`, `gamma_05` preserves the projective volume form `Omega_0`, so the residue basis `x^a Omega_0 / F_0^{k+1}` of `H^{4-k, k}_prim(X_0)` carries charge `(a_0 - a_5) mod 3`. Across Hodge bidegrees `(4-k, k)` for `k = 0, 1, 2, 3, 4`, the primitive cohomology decomposes as:
   - `h^{4,0}(X_0) = (1, 0, 0)` and `h^{0,4}(X_0) = (1, 0, 0)`.
   - `h^{3,1}(X_0) = (162, 132, 132)` and `h^{1,3}(X_0) = (162, 132, 132)`.
   - `h^{2,2}_{prim}(X_0) = (611, 570, 570)`.

   Long's flux representative `P(G_b)` (`367` nonzero monomials in `R(F_0)_12`) is not `gamma_05`-invariant and splits across the three characters as `{0: 109, 1: 129, 2: 129}`. As a result, the `426 x 426` symmetric linearized Griffiths Hessian `H_0` mixes all three `gamma_05`-sectors with block ranks `[[147, 132, 132], [132, 127, 129], [132, 129, 127]]`. The `426 x 162` column restriction `H_0[:, B_6^{(0)}]` has rank `153` and `9`-dimensional kernel
   ```
   K_9^{(05)} = ker(H_0) cap B_6^{(0)} = span(K[0], K[1], K[2], K[3], K[5], K[6], K[7], K[8], K[9]) = {c_4 = c_10 = 0}.
   ```
   The two non-orbifold kernel generators split across `gamma_05`-charges as `{0: 25, 1: 9, 2: 9}` for `K[4]` (`43` terms) and `{0: 116, 1: 84, 2: 89}` for `K[10]` (`289` terms).
2. For every `gamma_05`-invariant deformation `y in B_6^{(05)}`, `gamma_05` acts holomorphically on `X_y = V(F_0 + y)` and splits the Gauss-Manin bundle into three parallel sub-VHSs `H^4_prim(X_y)_{chi = 0, 1, 2}` where `h^{4,0}_{chi = 1} = h^{0,4}_{chi = 1} = h^{4,0}_{chi = 2} = h^{0,4}_{chi = 2} = 0` identically `[T2]`. However, `G_b = G_b^{(0)} + G_b^{(1)} + G_b^{(2)}` imposes `162 + 132 + 132 = 426` Hodge `(1, 3)` conditions on the `162` coordinates of `B_6^{(05)}` (`426 - 153 = 273` cokernel constraints), so `gamma_05`-invariance of `y_1 in B_6^{(05)}` alone does not kill `Phi_s`. A generic point `PlantedFault_A1_Rand_B6_05` in `B_6^{(05)}` fails at `s = 2` with all `11` entries of `Phi_2` nonzero and `y_2` escaping `B_6^{(05)}` `[T1]`. Seven of the nine basis vectors (`K[0], K[1], K[2], K[6], K[7], K[8], K[9]`) also lie in the `52`-dimensional `Gamma_27`-invariant cubic space `B_6^{Gamma_27} = Q(zeta_12)[x_0^3, x_1^3, x_5^3, x_2, x_3, x_4] cap B_6` (`rank(H_0[:, B_6^{Gamma_27}]) = 45`). On `B_6^{Gamma_27}`, `X_y / Gamma_27` is a weighted hypersurface in `P(3, 3, 3, 1, 1, 1)` and `G_b` has `15` active `(Z/3Z)^3` blocks with zero projection onto the `(1, 1, 1)` `H^{4,0}` and `(2, 2, 2)` `H^{0,4}` blocks `[T1, T2]`.
3. Evaluating the iterative Lyapunov-Schmidt recursion through order `s = 15` (`degree <= 90`, `57,940,519` combinadic states) at both `p = 397` (`u = 157`) and `p = 433` (`u = 64`) on generic `9`-dimensional points of `K_9^{(05)}` and `7`-dimensional points of `ker(H_0) cap B_6^{Gamma_27}` certifies `Phi_2 = Phi_3 = ... = Phi_14 = Phi_15 = 0` across all `11` components `[T1]`. Every lift `y_1, ..., y_14` stays strictly inside `B_6^{(05)}` (`max |supp(y_s)| = 153` on `K_9^{(05)}` and `max |supp(y_s)| = 45` on the `7`-D `Gamma_27` subspace, satisfying all `273 * 14 = 3,822` off-image cokernel constraints at each prime) `[T1]`.
4. On `{c_10 = 0}` with `c_4 != 0` (tested along `2 K[4] + 3 K[7]` at `p = 397` and `p = 433`), `(Phi_s)_{0..9} = 0` holds only for `s = 2` to `12`, while `(Phi_s)_10 != 0` turns on at `s = 10, 11, 12` with `[362, 372, 262] mod 397` and `[7, 340, 289] mod 433` `[T1]`. Because the Lyapunov-Schmidt lift `y_10 = -H_piv^{-1} (R_10 / 2)_piv` only solves the `415` pivot equations, it leaves an unkilled order-`10` ambient residual proportional to `(Phi_10)_10 != 0`. That residual feeds back three orders later into `W_14^{LS}|_{c_10 = 0} != 0` and turns on five nonzero components at `s = 13` `[T1, T2]`:
   - At `p = 397`, `Phi_13(2 K[4] + 3 K[7]) = [0, 0, 0, 266, 380, 0, 0, 376, 184, 0, 190]`.
   - At `p = 433`, `Phi_13(2 K[4] + 3 K[7]) = [0, 0, 0, 406, 47, 0, 0, 274, 364, 0, 417]`.

   At `s = 14`, all `11` entries of `Phi_14(2 K[4] + 3 K[7])` become nonzero at both primes `[T1]`.

| Query slice | Prime `p` | Orders tested | `Phi_s` result | Max `|supp(y_s)|` and `B_6^{(05)}` confinement |
| --- | --- | --- | --- | --- |
| `9D_K9_orbifold` (`{c_4 = c_10 = 0}`) | `397, 433` | `s = 2` to `15` | `0` (`all 11 comps, orders 2 to 15`) | `153` (`y_1..y_14 in B_6^{(05)} = True`) |
| `7D_Gamma27_orbifold` (`{c_3 = c_4 = c_5 = c_10 = 0}`) | `397, 433` | `s = 2` to `15` | `0` (`all 11 comps, orders 2 to 15`) | `45` (`y_1..y_14 in B_6^{Gamma_27} = True`) |
| `Pair_K4_K7_c10_0` (`2 K[4] + 3 K[7]`) | `397, 433` | `s = 2` to `14` | `s = 10 to 12` comp `10` only; `s = 13` comps `3,4,7,8,10`; `s = 14` all `11` nonzero | `415` (`escapes B_6^{(05)}`) |
| `PlantedFault_A1_Rand_B6_05` | `397, 433` | `s = 2` to `3` | `s = 2` all `11` comps nonzero | `415` (`escapes B_6^{(05)}` at `s = 2`) |

### All-orders 6-D `(s, sigma, tau, t_6, t_8, t_9)` Dickson-Schur resummation

Wave 3d integrated `5`-dimensional `(s, sigma, t_6, t_8, t_9)` through order `10` via `kappa(s, sigma) = (1 - sigma^3 / s^2) / (1 + sigma^3)` and integrated `6`-dimensional `K_join + K_cube` through order `8` before hitting `54 / 426` `tau^9` ambient violations at order `9`. Theorem A.2 resolves that boundary to all orders in closed algebraic form `[T1, T2]`.

Let `A_j = x_j^3`, `A_1_tilde(tau) = x_1^3 + 3 tau x_0 x_1 x_5`, and `A_4_tilde(sigma) = x_4^3 + 3 sigma x_2 x_3 x_4`. Define the normalized `{x_2, x_3, x_4}` linear form
```
L_{s, sigma} = ((1 + sigma^3) / (1 - sigma^3 / s^2))^{1/2} (A_2 + A_3 - (i / s) A_4_tilde(sigma)),
```
and on `{x_0, x_1, x_5}` define the radical and reciprocal Schur multiplier
```
D_tau(tau, t_6)  = (1 - tau^6 (1 - t_6^2))^{1/2},
mu_tau(tau, t_6) = 1 / (D_tau - tau^3 t_6) = (D_tau + tau^3 t_6) / (1 - tau^6),
```
with six coupling functions
```
C_01 = t_9,
C_15 = t_8,
C_1L = -t_6,
C_05 = tau^3 (1 - t_6^2) + 2 t_8 t_9 + t_6 D_tau,
C_0L = mu_tau (t_8 + tau^3 t_9),
C_5L = mu_tau (t_9 + tau^3 t_8).
```
Define the `6`-parameter degree-`6` family `F_{6D}(s, sigma, tau, t_6, t_8, t_9)` by
```
F_{6D} = F_{234}(s, sigma)
         + (x_0^6 + x_1^6 + x_5^6 + 6 tau x_0 x_1^4 x_5 + 9 tau^2 x_0^2 x_1^2 x_5^2)
         + 2 C_05 A_0 A_5 + 2 C_15 A_1_tilde(tau) A_5 + 2 C_01 A_0 A_1_tilde(tau)
         + 2 (C_0L A_0 + C_1L A_1_tilde(tau) + C_5L A_5) L_{s, sigma}.
```

1. Under the Dickson substitutions `v_1 - v_2 = x_1`, `v_1 v_2 = tau x_0 x_5` (`v_1^6 + v_2^6 = x_1^6 + 6 tau x_0 x_1^4 x_5 + 9 tau^2 x_0^2 x_1^2 x_5^2 + 2 tau^3 A_0 A_5`, `v_1^3 - v_2^3 = A_1_tilde(tau)`) and `w_1 - w_2 = x_4`, `w_1 w_2 = sigma x_2 x_3`, the six couplings satisfy three exact quadratic Schur relations verified symbolically in `SymPy` (`verify_symbolic_identities`) `[T2]`:
   - `C_01 (C_0L - tau^3 C_5L) - C_15 (C_5L - tau^3 C_0L) = 0`.
   - `(C_05 - tau^3 - 2 C_01 C_15) C_0L + (C_15 + tau^3 C_01) C_1L = 0`.
   - `(C_01^2 - C_15^2) + (C_0L^2 - C_5L^2) - 2 C_1L (C_01 C_0L - C_15 C_5L) = 0`.

   These three relations preserve the constant Gram-period matrix of the deformed Fermat cubes `(v_1^3, v_2^3, A_0, A_5, A_2, A_3, w_1^3, w_2^3)` on the open analytic neighborhood `|sigma^3| < min(1, |s|^2)` and `|tau^3| < 1 / (1 + |t_6|)`. Therefore `G_b` remains of Hodge type `(2, 2)` to all orders on `F_{6D}`, and `dim HL(G_b, 0) >= 6` holds unconditionally `[T2]`.
2. Expanding `F_{6D}` to order `15` along `(s_c, sig_c, tau_c, t_6, t_8, t_9) = (-2, 3, 5, 7, 11, 13)` in C++20 (`VERIFY_6D_POLY`) yields `0 / 426` ambient Hodge violations at every order `1` through `15` at both `p = 397` and `p = 433` `[T1]`. Wave 3d's order-`8` approximation (`PlantedFault_A2_OldOrd8Trunc`) passes orders `1` to `8` and fails with `54 / 426` violations at order `9`, while omitting `mu_tau` (`PlantedFault_A3_OmitMuTau`, `mu_tau -> 1`) fails with `46 / 426` violations at order `5` and `90 / 426` at order `6` `[T1]`.

### Factorization of `K[2]` and `K7_tilde` and `75 / 75` surface-cone MCM realization on `K[7]` and `K_9^{(05)}`

Let `u = zeta_12` with `i = u^3` and `sqrt(3) = 2 u - i`. Modulo `Jac(F_0)_6`, `K[2]` (`18` terms) and the decoupled `9`th orbifold vector `K7_tilde = K[7] - (-1/2 + sqrt(3) i / 6) K[2] + (sqrt(3)/3 - i) K[0]` factor into three linear hyperplanes in `(x_2, x_3, x_4)` times a cubic in `(x_0^3` or `x_5^3, x_2, x_3, x_4)` as follows `[T1, T2]`:
```
K[2]     == (x_2 - u x_4)(x_2 - u^5 x_4)(x_3 - u^5 x_4)(x_5^3 + x_2^2 x_4 + i x_3^3)  (mod Jac(F_0)_6),
K7_tilde == (x_2 + i x_4)(x_3 + i x_4)(x_3 - u x_4) Q_3(x_0^3, x_2, x_3, x_4)        (mod Jac(F_0)_6).
```

Proposition A.3 establishes global `75 / 75` surface-cone MCM realization along `K7_tilde`, `K[7]`, `<K[2], K[3], K[7]>`, and generic `9`-D `K_9^{(05)}` `[T1, T2, T3]`. Because `Q_3(x_0^3, x_2, x_3, x_4)` carries `x_0^3` with no linear `(x_0, x_5)` divisor while `K[2]` carries `x_5^3`, pair-factored complete intersections, `4`-variable Segre `(1, 2, 1)` complete intersections, and `6 x 6` Hilbert-Burch `(2, 1)` curve cones fall short of the `75`-block span of `P(G_b)` on `K[7]`. We construct `120` tensor-cone families on `X_0` by pairing the `61`-dimensional Fermat `4`-variable line-residue MCM basis `L_4 subset B_4[8]` on the complementary `4`-fold `V(sum_{k notin {a,b}} x_k^6)` with two factor types:

- `90` linear-hyperplane factors `K_1(x_a - r x_b, (x_a^6 + x_b^6)/(x_a - r x_b))` across the `15` coordinate pairs `{a, b}` and `6` roots `r^6 = -1`.
- `30` cubic-pair factors `K_1(x_a^3 -+ i x_b^3, x_a^3 +- i x_b^3)` across the `15` pairs `{a, b}`, whose Koszul ideal `(x_a^3, x_b^3)` annihilates every `x_0^3, x_1^3, x_5^3` term in `K_9^{(05)}`.

At both `p = 397` and `p = 433`, the unobstructed first-order subspace of these `90 + 30` surface-cone MCM families matches `P(G_b)` across all `75 / 75` character blocks on every tested slice of `K_9^{(05)}`:

| Tangent direction | Unobstructed MCMs (`p = 397, 433`) | Deduplicated residue rank | Global `75 / 75` `P(G_b)` match |
| --- | --- | --- | --- |
| `K7_tilde` (decoupled `9`th orbifold) | `2,587` | `667` | `True` |
| `K[7]` (raw `25`-term basis vector) | `1,487` | `517` | `True` |
| `5 K[2] + 7 K[3] + 11 K[7]` | `709` | `338` | `True` |
| Generic `9`-D `K_9^{(05)}` combination | `303` | `127` | `True` |
| `PlantedFault_A4` (`90` linear cones only on `K[7]` / `9`-D `K_9^{(05)}`) | `775` / `71` | `441` / `51` | `False` / `False` |
| `PlantedFault_A5` (dense non-orbifold `K[10]`) | `5` | `3` | `False` |

---

## Target B on Hypothesis H2 and Guillera's Dwork-like sextic fourfold

### Universal `8 x 8` `2 x 4` Eagon-Northcott and `4`-component `3`-coupled chain-linkage matrix factorizations

On Guillera's Dwork-like sextic fourfold `X_{5/3} = V(F_{5/3}) subset P^5` (`F_{5/3} = z_0^6 + z_1^6 + z_2^6 + z_3^6 + z_4^6 + z_5^6 - 10 m`, `m = z_0 z_1 z_2 z_3 z_4 z_5`), Wave 3d's reduced `6 x 6` Hilbert-Burch matrix factorization `D_6^{HB} = D_3^{HB} (x) K_1(f_3, g_3)` carried a `2 x 2` `K_1` tensor factor with `m in (f_3, g_3)_6`. Any single-step Gorenstein residual linkage `((W_1, W_2, F_{5/3}) : (u_1, u_2, u_3))` of a complete intersection `V(u_1, u_2, u_3) subset X_{5/3}` prunes two units in `underline{MCM}(S / (F_{5/3}))` to a degree-suspended `4 x 4` Koszul matrix factorization (`[O_{Z_link}] = -[O_{Z_0}]`). Similarly, any zero-unit `7 x 7 -> 6 x 6` Northcott linkage `F_{5/3} = h_1 W_1 + h_2 W_2 + h_3 W_3 + det(B)` (`h_4 = 1`) embeds into a `6 x 6` skew-symmetric Pfaffian matrix whose Laplace expansion lies inside the `5 x 5` Buchsbaum-Eisenbud Pfaffian locus.

To eliminate every `K_1` tensor factor and every `2`-element `m`-ideal while retaining codimension-`3` Cohen-Macaulay support (`Betti 1, 6, 8, 3`, Cohen-Macaulay type `3`, non-Gorenstein), we derive two universal reduced `8 x 8` Shamash matrix factorizations over `Z` (`verify_symbolic_identities`):

1. For any `2 x 4` matrix `A_{2x4} = [[a_0, a_1, a_2, a_3], [b_0, b_1, b_2, b_3]]` with `2 x 2` minors `M_{ij} = a_i b_j - a_j b_i` and `F = M_{01} + h M_{23}`, pruning the single unit `h_01 = 1` from the `9 x 9` Eagon-Northcott Shamash resolution (`t_0 = 0`, `t_1 = 0`) produces the closed-form `Z`-matrices `(Q_8^{EN}, R_8^{EN})` `[T2]`. They satisfy `Q_8^{EN} R_8^{EN} = R_8^{EN} Q_8^{EN} = F I_8` with `Q_8^{EN}(0) = R_8^{EN}(0) = 0` whenever `a_i(0) = b_i(0) = h(0) = 0`. Four sparse `{0, +-1}` constant `8 x 8` homotopy pairs `(H_0, H_1)` (`4` to `5` nonzero entries each) prove `(a_0, a_1, b_0, b_1) subset K_{D_8^{EN}}` over `Z[a_0..b_3, h]`.
2. For any `3`-term decomposition `F = u_1 q_1 q_2 + u_2 r_1 r_2 + u_3 g_3`, consider the `4`-component linked union
   ```
   Z_chain = V(u_1, u_2, u_3) cup V(u_1, r_2, u_3) cup V(u_1, r_2, g_3) cup V(q_2, r_2, g_3) subset V(F).
   ```
   Merging pairs gives `Z_chain = V(u_1, u_2 r_2, u_3) cup V(u_1 q_2, r_2, g_3)`, whose sum ideal `(u_1, r_2, u_3, g_3)` defines a codimension-`4` complete intersection curve. By the Mayer-Vietoris depth lemma, `S / I_chain` is Cohen-Macaulay of codimension `3` with `6`-generator intersection ideal `I_chain = (u_1 r_2, u_1 q_2, u_2 r_2, u_1 g_3, r_2 u_3, u_3 g_3)` and `(1, 6, 8, 3)` free resolution `[T2]`. No single generator in `{u_1, q_1, q_2, u_2, r_1, r_2, u_3, g_3}` vanishes on all `4` components (`zero` single-factor constant homotopies over `Z`), so no `K_1` tensor factor exists. Pruning the single unit on `u_3 g_3` yields `(Q_8^{chain}, R_8^{chain})` over `Z` with `Q_8^{chain}(0) = R_8^{chain}(0) = 0` and `16` universal quadratic and cubic syzygy-homotopy generators `K_univ` (`u_2 r_1, u_2 r_2, r_1 r_2`, and their companion products).

Theorem B.1 evaluates `D_8^{EN}` and `D_8^{chain}` on `6`-way cross-pair `Z_{flex,cross} subset X_{5/3}` (`ix = (0, 3, 4)`, `iy = (1, 2, 5)`) `[T1, T2, T3]`. Here `g_{1,x} = q_1 q_2` and `g_{2,fl} = r_{1,fl} r_{2,fl}` both split over `Z[1/3, omega]` into quadric pairs while `u_3, g_3 = sqrt(3)(X_h - (5/3) Y_h) -+ (28 sqrt(19) / 27) z_5^3` split at both `p = 73` and `p = 229`. Setting `A_{2x4} = [[u_3 + (z_0 + z_1) u_1, u_2, q_1, z_0 + z_1], [-g_{2,fl}, g_3, g_3, q_2]]` with `h = u_1` for `D_8^{EN}`, and `(u_1, q_1, q_2, u_2, r_{1,fl}, r_{2,fl}, u_3, g_3)` for `D_8^{chain}`, we certify two results at `p = 73` and `p = 229`:

1. Both `D_8^{EN}` and `D_8^{chain}` satisfy `pruned_rank = 8` `[T1]`. Across all `C(9, 2) = 36` two-element entry ideals of `D_8^{EN}` and all `C(8, 2) = 28` two-element factor ideals of `D_8^{chain}`, `0 / 36` and `0 / 28` contain `m`. In addition, the multi-generator algebraic surface-homotopy subideals `(K_univ)_6` (`dim = 265` for `D_8^{EN}` and `dim = 188` for `D_8^{chain}`) satisfy `m notin (K_univ)_6` `[T1]`.
2. Evaluating the Polishchuk-Vaintrob supertrace gives nonzero primitive classes `ch(D_8^{EN}) != 0` (`12` normal-form terms in `R(F_{5/3})_{12}`) and `ch(D_8^{chain}) != 0` (`6` normal-form terms in `R(F_{5/3})_{12}`) `[T1, T3]`. Every matrix factorization of `F_{5/3}` also carries the canonical differentiation homotopies `((1/6) d_j Q_8, (1/6) d_j R_8)` for `df_j = z_j^5 - (5/3)(m / z_j) in Jac(F_{5/3})_5 subset K_D`. Combining `(u_2 r_1, u_2 r_2, r_1 r_2) subset K_univ` (`span(A_y^2 - B_y alpha, B_y^2 - alpha A_y, alpha^2 - A_y B_y)` with `alpha = (25/9) z_5^2`) with `z_1 df_1` and `z_5 df_5` gives the exact `Q`-rational identity
   ```
   A_y (A_y^2 - B_y alpha) - alpha (alpha^2 - A_y B_y) - (z_1 df_1 - (15625 / 729) z_5 df_5) = (-74480 / 2187) m,
   ```
   where `-74480 / 2187 = -5 (5^6 - 3^6) / 3^7 != 0` because `psi^6 = (5/3)^6 != 1` `[T2]`. Assembling the `8 x 8` homotopy matrices gives entrywise-verified `6`-variable null-homotopies `Q_8 H_1 + H_0 R_8 = R_8 H_0 + H_1 Q_8 = m I_8` for both `D_8^{EN}` and `D_8^{chain}`. Consequently, `m * ch(D) = 0` holds in `R(F_{5/3})_{18}` and `lam_{5/3}(ch(D)) = 0` holds at both `p = 73` and `p = 229` `[T1, T2, T3]`.

| Non-tensor codim-`3` MF on `X_{5/3}` | Pruned rank | `2`-element `m`-ideals | `m in (K_univ)_6` (no `Jac`) | `m in (K_D)_6` (`8 x 8` homotopy) | `ch(D)` terms in `R_12` | `m * ch(D)` in `R_18` | `lam_{5/3}(ch)` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `D_8^{EN}(Z_{flex,cross})` (`2 x 4` Eagon-Northcott) | `8` | `0 / 36` | `False` (`dim = 265`) | `True` (verified `p = 73, 229`) | `12` (`!= 0`) | `0` | `0` |
| `D_8^{chain}(Z_{flex,cross})` (`4`-comp `3`-coupled linkage) | `8` | `0 / 28` | `False` (`dim = 188`) | `True` (verified `p = 73, 229`) | `6` (`!= 0`) | `0` | `0` |

### Groebner and primary decomposition on `(2, 2, 2, 2, 2)` linear `5 x 5` skew-Pfaffian subspaces at fixed `psi = 5/3`

On the `(2, 2, 2, 2, 2)` grading (`deg M_{ij} = 1`, `deg P_a = 2`, `deg h_a = 4`), generic `5 x 5` linear skew matrices achieve `dim(P)_6 = 356` and `dim(P, h)_6 = 436 < 462` (`26` codimension).

Lemma B.2 establishes Reynolds reduction to `H`-contragredient cofactors `h` `[T2]`. Let `H subset G_Dwork rtimes S_6` be a finite symmetry subgroup fixing `F_{5/3}`, and let `M(z)` be an `H`-equivariant `5 x 5` linear skew matrix whose Pfaffian vector satisfies `P(g . z) = T_g P(z)` (`T_g in GL_5`). Over any field `K` with `gcd(|H|, char(K)) = 1` (including `Qbar` and `F_73` for `|H| in {10, 20, 24, 48}`), if `F_{5/3}(z) = h(z)^T P(z)` holds for unconstrained quartics `h in S_4^5`, then averaging over `H` yields `F_{5/3}(z) = h_tilde(z)^T P(z)` where `h_tilde(z)^T = (1 / |H|) sum_{g in H} h(g . z)^T T_g` lies in the `H`-contragredient subspace. Eliminating `h_tilde` therefore decides containment `F_{5/3} in (P_0(M), ..., P_4(M))_6` in the full `462`-dimensional ring `S_6` without loss of generality `[T2]`.

Theorem B.3 certifies exact Groebner and primary-decomposition emptiness on `E_8 rtimes S_3^{(+-)}`, `E_8 rtimes C_3`, and Horrocks-Mumford `F_20^{(+i)}` at fixed `psi = 5/3`, together with planted positive-control recovery `[T1, T2]`:

1. On `E_8 rtimes S_3^{(+)}` and `E_8 rtimes S_3^{(-)}` (`H subset G_Dwork rtimes S_6`, `|H| = 48`, projective `S_4`, `3` parameters `(c_0 : u_0 : v_0) in P^2`, generic `dim(P, h)_6 = 436`), `E_8 subset G_Dwork` flips signs on pairs `(z_{2a}, z_{2a+1})` while `S_3` cycles pairs and swaps `z_{2a} <-> z_{2a+1}`. The linear system has `25` orbit equations in `29` contragredient `h`-variables, generic matrix rank `17`, and `8` polynomial left-syzygies `L(c_0, u_0, v_0) A = 0`. Evaluating `L_0 . b(5/3)` produces the polynomial obstruction `+-24 c_0^13 (u_0 - v_0)^{12} (u_0 + v_0)^9 = 0` (and exponents `(9, 12)` for `S_3^{(-)}`), which vanishes only on the rank-collapse locus `c_0 (u_0^2 - v_0^2) = 0`. Saturating against `c_0 (u_0^2 - v_0^2)` gives reduced Groebner basis `[1]` over both `QQ` (`Qbar`) and `GF(73)` `[T1, T2]`.
2. On `6`-parameter `E_8 rtimes C_3` (`H subset G_Dwork rtimes S_6`, projective `A_4`, `(a_0 : a_1 : u_0 : v_0 : w_0 : t_0) in P^5`, generic `dim(P, h)_6 = 436`), all five Pfaffians `P_0, ..., P_4` vanish on the `2`-plane `Pi_{(a_0, a_1)} = {(-a_1 xi_0, a_0 xi_0, -a_1 xi_1, a_0 xi_1, -a_1 xi_2, a_0 xi_2)} subset P^5`, whereas `F_{5/3}|_{Pi} = (a_0^6 + a_1^6)(xi_0^6 + xi_1^6 + xi_2^6) + 10 a_0^3 a_1^3 xi_0^2 xi_1^2 xi_2^2`. Reduced lex Groebner bases of `[a_0^6 + a_1^6, 10 a_0^3 a_1^3]` over both `QQ` and `GF(73)` contain `a_1^9` and `a_0^6 + a_1^6`, which forces `a_0 = a_1 = 0` (`P_3 = P_4 = 0`, where `P_0..P_2` vanish at `(1, 0, 0, 0, 0, 0)` while `F_{5/3} = 1 != 0`) `[T1, T2]`.
3. On Horrocks-Mumford `F_20^{(+i)} = C_5 rtimes C_4 subset S_6` (`|H| = 20` acting on `z_0..z_4` and fixing `z_5`, `4` parameters `[b_1 : b_2 : b_4 : b_5] in P^3`, generic `dim(P, h)_6 = 436`), eliminating the `38` `C_4`-invariant `h_0`-parameters (`36` orbit equations, rank `26` due to `12` Koszul-Pfaffian syzygies `M P = 0`) produces `6` quadratic left-syzygies over `Q(i)`. At `psi = 5/3`, the `6` cokernel polynomials generate an ideal whose reduced lex Groebner basis over `Q(i)` (`I^2 = -1`) and `GF(73)` (`I = 27`) equals the primary square
   ```
   I_cok(F_20^{(+i)}) = p_0^2 = (b_1 + (1 + i) b_4,  b_2 + ((1 - i) / 2) b_4,  b_5)^2
   ```
   (`[b_1^2 - 17 b_1 b_4 - 19 b_4^2, b_1 b_2 - 13 b_1 b_4 + 28 b_2 b_4 + b_4^2, b_1 b_5 + 28 b_4 b_5, b_2^2 - 26 b_2 b_4 + 23 b_4^2, b_2 b_5 - 13 b_4 b_5, b_5^2] mod 73`). Its unique primary root `[-2(1+i) : -(1-i) : 2 : 0] == [45 : 13 : 1 : 0] mod 73` is the rank-`2` degeneration point of `M(z)` where `P_0 = P_1 = P_2 = P_3 = P_4 = 0` identically. Saturating against `p_0` (or `b_5`) gives `[1]` over both `Q(i)` (`Qbar`) and `GF(73)` `[T1, T2]`.
4. Under `F_20`, `C^5 = V_1 (+) V_4` admits by Schur's lemma a `1`-parameter equivariant basis-change gauge `R_mu in GL_5(C)^{F_20}` that traces a `1`-D conic orbit in `P^3` with identical `(P_0, ..., P_4)`. Feeding a planted `F_20^{(+i)}`-invariant sextic `F_planted` at `b* = (1, 2, 3, 5)` (`dim(P*, h*)_6 = 435 < 462`, `m notin (P*, h*)_6`, `PosCtrl_B2`) into the cokernel Groebner solver returns `[b_1 + 3 b_2 - 7, b_2^2 - b_2 - 2, b_4 - 3, b_5 - 5]` over `GF(73)` on the Schur gauge transversal `b_4 = 3, b_5 = 5`, recovering `b* = (1, 2, 3, 5)` `[T1, T2]`.

---

## Open mathematical boundaries `[T4]`

1. Theorem A.2 proves `dim HL(G_b, 0) >= 6` unconditionally to all orders on `K_join + K_cube`, and Theorem A.1 certifies `Phi_2 = ... = Phi_15 = 0` (`3,822` vanishing `B_6^{(05)}` cokernel constraints per prime) on all `9` dimensions of `K_9^{(05)}` at `p = 397` and `p = 433` while isolating the `s = 13` breakdown of `{c_10 = 0}` when `c_4 != 0`. Proving analytically that `(Phi_s)_10 = 0` and `y_s in B_6^{(05)}` persist for all `s >= 16` along the three non-join directions `K[2], K[3], K[7]` (e.g. via a closed-form weighted `P(3, 3, 3, 1, 1, 1)` period symmetry on `7`-D `B_6^{Gamma_27}` together with `K[3]`) remains open `[T4]`.
2. Theorem B.3 rules out `(2, 2, 2, 2, 2)` linear `5 x 5` skew-Pfaffian solutions on `X_{5/3}` across the symmetry-invariant subspaces `E_8 rtimes S_3^{(+-)}`, `E_8 rtimes C_3`, and `F_20^{(+i)}` over `F_73` and `Qbar`. The unconstrained asymmetric `26`-codimension `(2, 2, 2, 2, 2)` locus (`dim_P M_Pf approx 435` in `P^{461}`) remains open `[T4]`. Theorem B.1 shows that on `8 x 8` `D_8^{EN}` and `D_8^{chain}` built from `Z_{flex,cross}`, `m notin (K_univ)_6` holds on the surface syzygy ideal alone, and `m` enters `(K_D)_6` only through the `(u_2 r_1, u_2 r_2, r_1 r_2) + Jac(F_{5/3})_5` relation `(-74480 / 2187) m`. Constructing a non-tensor surface or higher-rank matrix factorization on `X_{5/3}` whose `K_univ` avoids pure `(z_1^2, z_2^2, z_5^2)` power-difference triples modulo `Jac(F_{5/3})_5` also remains open `[T4]`.
