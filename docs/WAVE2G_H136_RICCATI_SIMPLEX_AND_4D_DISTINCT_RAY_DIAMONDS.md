# Wave 2g thread 4g report on full H_{136} quaternionic Riccati covariance flows and multi-path Phi_{3D}-balanced diamonds

Epistemic claim tags (per [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md)): `[T1]` exact rational/polynomial and finite-field (`F_{1000000009}`) certificates verified in `challenges/track2_nonsplit_eightfold_complex/verify_wave2g_riccati_and_4d_diamonds.py`; `[T2]` complete mathematical proofs for the Mukai-Orlov `alpha = 1` determinant weight (`Mukai 1981`), 4-irrep Zero-Cross-Term drift polynomials and radical attractors, 4D Bargmann-Fock Hermitian parallel sum `R_a`, Rank-1 Distinct-Ray Null-Cone Vanishing Theorem, and `M = 6` full-4D ray-phase diamond threshold on the non-split `Q(sqrt(2), sqrt(-3))` Weil eightfold (outside `Severn 2610.00387v2`; Sharp Line 1 reduction conditional on `Santini 2612.11244` and `Zheng 2612.06044` residual split-corestriction benchmark `[T3]`).

This report documents the constructive results, exact obstruction theorems, and verified numerical receipts for Wave 2g thread 4g of `poofeth/hodge2026`. Every claim and control is verified by the standalone pure Python stdlib script `verify_wave2g_t4g.py` (`exit 0`) and recorded in `receipts/wave2g_t4g_receipt.json`.

## Executive summary

We attacked two interlocking constructive frontiers bridging Wave 2f and Wave 3.

1. On `E_i^{16}` in full `H_{136}`, we extended the `LIMIT.md` Realization Lemma to all 136 dimensions via the exact Mukai-Orlov Fourier-Mukai autoequivalence `Phi_g = Phi_P^{-1} o (tensor L_{-U_0}) o Phi_P` for `g = [[I_{16}, 0], [U_0, I_{16}]]` (`U_0 in H_{136} cap M_{16}(Z[i])`). Because every invertible slope `M in H_{136}` has paired `+-lambda` eigenvalues and constant WIT index `8` (verified across 10 random invertible matrices in `H_{136}`), `Phi_g` maps every vertex to cohomological degree `0` while transforming `M -> M(I_{16} + s U M)^{-1}` with exact geometric weight `det_C(I_{16} + s U M)^1 = |Det_H(I_8 + s U M)|^2` (`alpha = 1`), reproducing all 8 exact rational checkpoints of `09_limit.json` on `H_2 (x) Sym_8`. By contrast, the over-weighted exponent `|det_C(I_{16} + s U M)|^2` (`alpha = 2`) mismatches all 8 checkpoints of `09_limit.json` and immediately pierces the `TRACE_BOUND.md` and `TRIANGLE.md` walls at target `Z` (`dt3 = -205/588`, `de2 = -19/14`, `dell = -302/147`, with exact critical exponents `alpha_crit = 1439/1010, 61/40, 988/645, 139/90`). We proved an exact Zero-Cross-Term Theorem (`max_err = 0.0` against 16 x 16 matrix quartics) showing that on any Pauli-diagonal covariance, every `U in H_{136}` induces an exact conic combination of the 4 irrep drift fields (`V_7, V_{21}, V_1, V_{35}`). On the 4-irrep `Spin(7) x SO(3)` simplex, the geometric `alpha = 1` flow strictly preserves `TRIANGLE.md` inward (target `Z` attains the global boundary minima `dt3 = 5/12` and `de2 = 3/2`), possesses exact invariant hyperplanes (`2 v_{21} - v_1 - v_{35} = 0` for `V_7`; `v_7 = v_{21}` for `V_1` and `V_{35}`), and converges to closed-form quadratic radical attractors (`b^* = (-31 + sqrt(1321))/6`, `cos^2_Z = 0.526041` for `V_7`; `a^* = (-11 + sqrt(241))/6`, `cos^2_Z = 0.382945` for `V_1`). On the `s_1 = 0` slice, no isotropic `U in H_{136}` increases `cos^2_Z` above `0.701511`, so isotropic flow degrades both `CYCLE.md` (`0.880993`) and `LIMIT.md` (`0.977222`). Breaking `Spin(7)` symmetry via the quaternionic lift `H60 = H(4) (x) Sym_4(R)` populates all 136 modes (`7/7` of `V_7`, `21/21` of `V_{21}`, `3/3` of `V_1`, `105/105` of `V_{35}`), yet satisfies the exact trace-kernel identity `x_{H60}(t) = x_{LIMIT}(t) + x_1(t) (1, 3, 1, -5)` (`|diff cos^2_Z| <= 3.33e-16`), locking to the exact `LIMIT.md` ceiling `(68437 + 351 sqrt(249))/75700 = 0.9772217513` with `0/136` positive full-`H_{136}` directions at both `v_lim` and its out-of-`Sym_8` `Spin(7)` swap mixture.

2. On the non-split quartic-CM eightfold `A_a x A_b` (`K = Q(sqrt(2))`, `d_a = 1`, `d_b = 68`), we derived the exact 4D Bargmann-Fock pairing formula `Phi_{3D}^{4D}(kappa) = v_a^t (M_1(kappa) - M_2(kappa)) v_b` using the Hermitian matrix parallel sum `R_a = H_{a1}(H_{a1} + H_{a2})^+ H_{a2}` (verified to `3.04e-14` by independent eigenbasis-factorized 4D Gaussian quadrature). We proved the Rank-1 Distinct-Ray Null-Cone Vanishing Theorem: any 2-step corner switching between two distinct rays of the mandatory 3D 3-ray null-cone web (`u_1 = (1, 1, 0)`, `u_2 = (1, -1, 0)`, `u_3 = (2, 1, 1)`) satisfies `R_a = 0` identically, even for non-orthogonal `(u_1, u_3)` (`|quad| = 7.72e-15`, `|Phi_{k23}| = 1.21e-16`, `|Phi_{k14}| = 1.48e-17`), cancelling all four normal operators simultaneously. We proved exact rational indefinite `(+, -)` Fock sector truncation (`L_kappa(|0, 0, 0, 1>) = 0` for `k_{23}` and `k_{14}`) and constructed the mixed-place `q_b = 1` Galois-conjugate catalyst pair `b_1 = (1 + sqrt(2), 10, 0)` (`q = (0, 1, 1)`) plus `b_2 = (1 - sqrt(2), 10, 0)` (`q = (1, 0, 1)`), whose sum `(2, 20, 0)` restores `q = (1, 1, 2)` matching horizontal `pts16 -> pts16`. On non-distinct full-rank steps, we established exact path thresholds: skew-balanced paths (`a_1 + b_1 = a_2 + b_2` in `K`) vanish identically at `v_1` and `v_2`; on the 1D scalar model, generic 3-path `K`-diamonds fail (`det = 0.086271`), Galois-symmetric 3-path diamonds reduce to one equation, and generic 4-path `K`-diamonds cancel both `v_1` and `v_2` (`max_res = 6.94e-18`); in full 4D where `k_{23}` and `k_{14}` decouple by ray phases `(1, -1, exp(-i pi / 3))`, 4-path and 5-path diamonds are full rank (`4/4`, `5/5`) and `M = 6` paths is the sharp threshold (`rk = 5/5`, `null = 1`, `max_res = 2.49e-16`). Finally, we constructed an explicit `25 x 21` coupled `(3D 3-ray null-cone web) x (pts20 U {b_odd})` witness realizing exact `ch(K) = W_1 + W_2` (`4/625` nonzero entries) and `A X B^T = 0` on all four normal operators (`v_1, v_2` for `k_{23}, k_{14}`), fixing a hidden Wave 2f off-plane sign in `X_{k23}`, and proved via exact Heisenberg-Jacobi theta tensors that intermediate multiplicity spaces unlock positive all-channel joint nullity (`null = 2, 11, 14` for 1D `D = 5, 6, 7`; `null = 11` for 2D `3 x 3`).

---

## Frontier 1: Full H_{136} quaternionic Riccati covariance flow on the 4-irrep simplex

### 1.1 Mukai-Orlov realization in full H_{136} and the determinant exponent theorem

In Chart 2 (`eps = J_2 (x) I_8` on `C^2 (x) C^8`), the 136 Hermitian Pauli words `E_a` satisfying `E_a^dagger = E_a` and `E_a eps = -eps conj(E_a)` satisfy `E_a^2 = I_{16}` and split into `[7, 21, 3, 105]` basis words across `(V_7, V_{21}, V_1, V_{35})` (`verify_1a`). Because `M eps = -eps conj(M)` pairs every eigenvalue `+lambda` of `M` with `-lambda` via `v -> eps conj(v)`, every invertible `M in H_{136}` has signature `(8, 8)` and constant WIT index `8` (verified across 10 random invertible matrices in `H_{136}` by Hermitian congruence inertia).

To extend the `LIMIT.md` Realization Lemma from `H_2 (x) Sym_8` to full `H_{136}`, start with any finite irreducible `b^2 = 0` system `(D, b)` of hyperholomorphic bundles on `E_i^{16}` with slopes `M_I in H_{136}` and ranks `r_I`. Pull back by `[k]`, twist by the unimodular hyperholomorphic line `L_{H_2 (x) I_8}` so every shifted slope `M_tilde_I = k^2 M_I + H_2 (x) I_8` is invertible modulo a large prime `d`, and push forward by `[d]_*`. Because every `M_tilde_I` is invertible mod `d`, no nonzero deck shift `zeta in E[d]^{16}` fixes any vertex type, preserving irreducibility by the descent proof of `LIMIT.md`. Applying the exact Orlov-Mukai autoequivalence `Phi_g = Phi_P^{-1} o (tensor L_{-U_0}) o Phi_P` for `g = [[I_{16}, 0], [U_0, I_{16}]]` (`U_0 in H_{136} cap M_{16}(Z[i])`, factoring `U_0 = U_1 + U_2` into invertible summands if singular) keeps `b^2 = 0`, irreducibility, and cohomological degree `0` (as the `+8` and `-8` WIT shifts cancel while `I_{16} + t s U M_I` stays invertible).

By Riemann-Roch on `E_i^{16}`, a semi-homogeneous bundle of rank `r` and slope `M in H_{136}` has Euler characteristic `chi = r det_C(M)`. Thus `Phi_g` maps

`M -> M (I_{16} + s U M)^{-1}`, `p -> const * p * det_C(I_{16} + s U M)^alpha` with exact geometric exponent `alpha = 1`.

Because `(I_{16} + s U M) eps = eps conj(I_{16} + s U M)` is quaternionic linear, `det_C(I_{16} + s U M) = |Det_H(I_8 + s U M)|^2 >= 0` is already the square of the quaternionic Study determinant. Restricting to `M = H_2 (x) S_8` and `U = H_2 (x) U_8` gives `I_{16} + s U M = I_2 (x) (I_8 + s U_8 S_8)`, so `det_C(I_{16} + s U M)^1 = det_R(I_8 + s U_8 S_8)^2`, matching `LIMIT.md` Eq. (2) identically. Taking `alpha = 2` (`|det_C(I_{16} + s U M)|^2`) instead yields `det_R(I_8 + s U_8 S_8)^4` and breaks realizability.

For a Pauli-diagonal Gaussian `M = sum_{a=1}^{136} m_a E_a` (`E[m_a m_b] = v_a delta_{ab}`) and `U = E_u`, Wick expansion of Eq. (3) in `LIMIT.md` cancels all `alpha^2` terms identically and leaves the exact closed-form `O(s^2)` drift

`Delta v_c(E_u) = 2 v_c (2 S_u + chi(u, c) S_c) - 64 alpha v_u v_c - 16 alpha chi(u, c) v_c^2 + 2 sum_{E_a E_u E_b = +- E_c} v_a v_b`,

where `S_u = sum_a v_a chi(a, u)` and `chi(a, b) in {+1, -1}` is the Pauli commutation sign.

1. At `alpha = 1`, averaging `Delta v_c(E_u) / 8` over `U in B = {HYYI, HYXY, HYHY}` reproduces all `8 / 8` exact rational rows of `09_limit.json` verbatim. At `alpha = 2`, all `8 / 8` rows mismatch.
2. For any general linear combination `U = sum_u c_u E_u in H_{136}` acting on a Pauli-diagonal covariance `v`, all cross-terms between distinct Pauli words `u != w` vanish identically (`Delta v_c(U) = sum_u c_u^2 Delta v_c(E_u)`). Against independent brute-force `16 x 16` matrix quartics on `U = HYYI + 2 XIII`, the maximum error is `0.0`, while planting a wrong linear weight (`2` instead of `2^2 = 4`) raises the error to `66.0`.

### 1.2 Exact 4-irrep simplex drift, critical exponents, and TRIANGLE.md invariance

By the Zero-Cross-Term Theorem and `Spin(7) x SO(3)` invariance, every `O(s^2)` Riccati drift on the 4-irrep invariant simplex `x = (k_7, k_{21}, s_1, s_{35}) / N` (`x_r = d_r v_r / sum_s d_s v_s`, `d = (7, 21, 3, 105)`) is an exact nonnegative combination of the four irrep basis drifts (`verify_1b`). Averaging over all `u` in each irrep gives uniform exact rational polynomials across every mode `c` in each irrep (stored in full in `receipts/wave2g_t4g_receipt.json`).

Evaluating the exact normalized simplex drift `dx / dt` at target `Z = (5/16, 1/16, 0, 10/16)` (`v` proportional to `(15, 1, 0, 2)`) separates `alpha = 1` from `alpha = 2` sharply.

| Irrep `U` | `alpha` | `dx_7 / dt` at `Z` | `dx_1 / dt` at `Z` | `d(8 tau_3 / N) / dt` | `d(8 e_2 / N) / dt` | `d(8 ell / N) / dt` |
|---|---:|---:|---:|---:|---:|---:|
| `V_7` | `1` | `-143/3136` | `+55/4704` | `+5/12` | `+3/2` | `+7/3` |
| `V_{21}` | `1` | `-1305/3136` | `+125/4704` | `+35/12` | `+25/2` | `+55/3` |
| `V_1` | `1` | `-2315/4032` | `+23/504` | `+175/36` | `+91/6` | `+224/9` |
| `V_{35}` | `1` | `-139/576` | `+1/48` | `+23/12` | `+41/6` | `+32/3` |
| `V_7` (fault) | `2` | `+83/1344` | `+55/4704` | `-205/588` | `-19/14` | `-302/147` |

At `alpha = 1`, all four irreps push `Z` strictly inward (`dt3 > 0`, `de2 > 0`, `dell > 0`), decrease `x_7`, and generate nonzero `V_1` weight (`dx_1 > 0`). Because the drift is linear in `alpha`, target `Z` under `U in V_7` crosses each barrier at an exact rational critical exponent:

- `dx_7 / dt = 0` at `alpha_crit(x_7) = 1439/1010 = 1.424752`,
- `d(e_2) / dt = 0` at `alpha_crit(e_2) = 61/40 = 1.525000`,
- `d(ell) / dt = 0` at `alpha_crit(ell) = 988/645 = 1.531783`,
- `d(tau_3) / dt = 0` at `alpha_crit(tau_3) = 139/90 = 1.544444`.

Sampling 10,000 points across each boundary face of `TRIANGLE.md` (`tau_3 = 0` and `e_2 = 7 tau_0 + 2 tau_1 - tau_3 = 0`) confirms strict inward forward-invariance for all four irreps at `alpha = 1`. Target `Z` itself attains the global boundary minima (`min dt3 = 0.416943` vs `5/12 = 0.416667`, `min de2 = 1.500043` vs `3/2 = 1.5`).

### 1.3 Exact algebraic fixed points and the isotropic simplex horizon barrier

The exact `alpha = 1` drift polynomials admit exact invariant affine hyperplanes (`verify_1c`).

1. For `U in V_7`, the hyperplane `2 v_{21} - v_1 - v_{35} = 0` is identically invariant (`2 dv_{21} - dv_1 - dv_{35} = 0`). Substituting `v = (a, b, 2b - 1, 1)` decouples `7 (dv_{21} - b dv_{35}) = -24 b^3 - 320 b^2 - 504 b + 720 = -8 (b + 3)(3 b^2 + 31 b - 30)` completely from `a`, yielding the exact quadratic radical fixed point `b^* = v_{21}^* / v_{35}^* = (-31 + sqrt(1321)) / 6 = 0.8909272818`, `v_1^* / v_{35}^* = (-34 + sqrt(1321)) / 3 = 0.7818545636`, and `a^* = v_7^* / v_{35}^* = 1.3913734181` (solving `42 a^2 - (24 b^{*2} + 524 b^* + 336) a + (186 b^{*2} - 24 b^* + 936) = 0`).
2. For `U in V_1` and `U in V_{35}`, the `SO(8)` symmetry of `V_7 (+) V_{21}` (`dim = 28`) makes the hyperplane `v_7 = v_{21}` identically invariant (`dv_7 = dv_{21}`). For `U in V_1`, substituting `v = (a, a, b, 1)` cancels `b` identically from `dv_7 - a dv_{35} = 0`, leaving `3 a^3 + 20 a^2 + 23 a - 30 = (a + 3)(3 a^2 + 11 a - 10) = 0`, hence `a^* = (-11 + sqrt(241)) / 6 = 0.7540291160` and `b^* = 1.4515051599` (solving `b^2 - (12 a^{*2} + 96 a^* + 102) b + (28 a^{*2} + 245) = 0`).

| Irrep `U` | Fixed point `x^* = (k_7, k_{21}, s_1, s_{35}) / N` | `v^* / v_{35}^*` | `cos^2_Z(x^*)` | `tau_3 / tau_0` | Residual |
|---|---|---|---:|---:|---:|
| `V_7` | `(0.071723, 0.137778, 0.017273, 0.773226)` | `(1.391373, 0.890927, 0.781855, 1.0)` | `0.52604123` | `1.876726` | `6.38e-16` |
| `V_{21}` | `(0.046092, 0.156454, 0.017898, 0.779556)` | `(0.886895, 1.003480, 0.803595, 1.0)` | `0.40684993` | `1.952384` | `6.73e-16` |
| `V_1` | `(0.040456, 0.121368, 0.033376, 0.804799)` | `(0.754029, 0.754029, 1.451505, 1.0)` | `0.38294501` | `2.773445` | `1.70e-16` |
| `V_{35}` | `(0.052108, 0.156324, 0.023359, 0.768210)` | `(1.017455, 1.017455, 1.064235, 1.0)` | `0.42246452` | `2.080026` | `6.73e-16` |

Because `-64 v_u v_c` damps high-variance `V_7` modes whenever `U` averages uniformly across all 7 of `V_7`, the isotropic 4-irrep flow exhibits a sharp horizon barrier. On the `s_1 = 0` slice of `TRIANGLE.md`, no isotropic `U in H_{136}` increases `cos^2_Z` above `0.701511` (`x = (0.143, 0.232, 0, 0.625)`). At `CYCLE.md` (`cos^2_Z = 0.880993`) and at the `LIMIT.md` endpoint (`cos^2_Z = 0.977222`), all four irrep drifts satisfy `d(cos^2_Z) / dt < 0` (`-0.109833` to `-0.552793` at `CYCLE.md`; `-0.045073` to `-0.310171` at `LIMIT.md`), pulling every high-score isotropic covariance downward toward `0.526041`.

### 1.4 Anisotropic full-H_{136} lifting and exact H60 trace-kernel equivalence to LIMIT.md

To test whether anisotropic full-`H_{136}` flows beat `LIMIT.md`'s `(68437 + 351 sqrt(249)) / 75700 = 0.9772217513`, we lifted `LIMIT.md`'s 2-bit seed from `Sym_2(R) (x) Sym_4(R)` (`36` modes) to the full quaternionic complex-symmetric seed `H60 = H(4) (x) Sym_4(R)` (`60` modes in `H_{136}`: `A_6` has `4/7` of `V_7` and `2/21` of `V_{21}` at variance `3`; `T_{54}` has `54/105` of `V_{35}` at variance `1`) (`verify_1d`).

1. Under `U in B = {HYYI, HYXY, HYHY}`, `H60` immediately activates all `136 / 136` modes of `H_{136}` (`[7, 21, 3, 105]`). At `t = 0`, its exact rational irrep drift satisfies `dv(H60) - 4 dv(LIMIT) = (120, 360, 120, -600) = 120 (1, 3, 1, -5)`. Because `(1, 3, 1, -5)` lies in the exact kernel of the 4-irrep trace map `tau`, the entire RK2 trajectory satisfies `x_{H60}(t) = x_{LIMIT}(t) + x_1(t) (1, 3, 1, -5)` (`max |cos^2_Z(H60) - cos^2_Z(LIMIT)| = 3.33e-16`, `max kernel ratio err = 4.88e-14`), landing on the exact same algebraic ceiling `0.9772217513` (`tau_3 / tau_0 = 0.539962`).
2. `LIMIT.md`'s endpoint `v_lim` is already invariant under the `SO(3)` color-cycle lift `(I + i Q_1 + i Q_2 + i Q_3) / 2` (max difference `< 1e-12`). Mixing `v_lim` with its `Spin(7)` transposition `XIII <-> HXII` produces an explicit out-of-`Sym_8` covariance (`[6, 2, 0, 48]` active modes). Testing all `136` Pauli directions at both `v_lim` and this `Spin(7)` swap mixture yields `0 / 136` positive `d(cos^2_Z) / dt` directions.
3. Reproducing `CUBE.md`'s exact finite law (`83167/87104 = 0.9548011572`) and flowing its sign-averaged diagonal covariance along `U = HXII` climbs to `0.96298665` (`tau_3 / tau_0 = 0.660942`), remaining below `0.9772217513`.
4. Planted-fault seed control: artificially relaxing the realizable `q = 2` embedding ratio `A / T = 3` to `A / T = 5` immediately jumps to `cos^2_Z = 0.99522783`. Together with our Wave 2f Plucker-Bogomolov bound on 2-bit seeds (`(Var(H) + Var(X)) / (Var(I) + Var(H) + Var(X)) <= 2/3`, saturated by `LIMIT.md`), this isolates the `A / T = 3` initial seed ratio as the barrier holding the anisotropic `H_{136}` flow at `0.9772217513`.

---

## Frontier 2: Multi-path Phi_{3D}-balanced diamonds on the 3D null-cone web x catalyst / b_odd slopes

### 2.1 Exact 4D Bargmann-Fock pairing, distinct-ray vanishing, and indefinite b_odd truncation

On `A_a^{(v)} x A_b^{(v)}` at each real place `v in {v_1, v_2}`, pass to the Kähler-orthonormal coordinates `(z_1, z_2, z_3, z_tilde_4)` (`z_tilde_4 = sqrt(68) z_4`) of `L_1 = L_a + L_b`, in which `H_a(a) = [[a_0, a_1 + i sqrt(3) a_2], [a_1 - i sqrt(3) a_2, a_0]]` and `H_b^{orth}(b) = [[b_0, (b_1 + i sqrt(3) b_2)/sqrt(68)], [(b_1 - i sqrt(3) b_2)/sqrt(68), b_0]]`. The two normal Kodaira-Spencer operators are symmetric: `L_{k23}` couples `(z_2, z_3)` with `c_a + c_b = 2`, and `L_{k14}` couples `(z_1, z_tilde_4)` with `c_a + c_b = 2 / sqrt(68)` (`verify_2a`).

For a 2-step composition of positive-semidefinite curvatures `(H_{a1}, H_{b1})` and `(H_{a2}, H_{b2})` with `H_{a1} + H_{a2} > 0` and `H_{b1} + H_{b2} > 0`, completing the square in the 4D Gaussian integral yields the exact matrix parallel-sum formula

`Phi_{3D}^{4D}(kappa) = v_a^t (M_1(kappa) - M_2(kappa)) v_b`,

where `v_a = R_a^t (conj(c_{1a}) - conj(c_{2a}))`, `R_a = H_{a1} (H_{a1} + H_{a2})^+ H_{a2}` (and similarly for `b`), and `M_j(kappa)` sums `(c_a + c_b) (U_a[p, r] conj(U_a[i_a, r])) (U_b[q, s] conj(U_b[i_b, s])) / (lambda_r + mu_s)` strictly over strictly positive eigenvalues `lambda_r > 0, mu_s > 0`. Independent eigenbasis-factorized 4D Gaussian quadrature confirms this formula on full-rank 3D web steps `(u_1 + u_3)` and `(u_2 + 2 u_3)` to `3.04e-14`.

Four structural consequences follow directly from this exact 4D operator.

1. **Rank-1 Distinct-Ray Null-Cone Vanishing Theorem:** Whenever step 1 and step 2 on `A_a` lie on two distinct rays of the mandatory 3D 3-ray null-cone web (`u_1 = (1, 1, 0)`, `u_2 = (1, -1, 0)`, `u_3 = (2, 1, 1)`), writing `H_{a1} = lambda_1 u_i u_i^dagger` and `H_{a2} = lambda_2 u_j u_j^dagger` with `U = [u_i, u_j]` invertible gives `R_a = H_{a1} (U U^dagger)^{-1} H_{a2} = 0_{2 x 2}` identically. Even for the non-orthogonal pair `(u_1, u_3)`, independent 4D quadrature gives `|quad| = 7.72e-15` and `|Phi_{k23}| = 1.21e-16`, `|Phi_{k14}| = 1.48e-17`. Any 2-step corner switching between distinct positive null-cone rays on `A_a` cancels `Phi_{3D}` identically on all four normal operators and all theta channels.
2. **4D `k_{23}` versus `k_{14}` Ray-Phase Decoupling:** While `(c_a + c_b)` factors out globally on a 1D diagonal slice, in full 4D the operators `k_{23}` and `k_{14}` sample `(z_2, z_3)` versus `(z_1, z_tilde_4)`. On same-ray steps paired with a catalyst on `A_b`, the ratio `(Phi_{k14} / Phi_{k23}) / (((conj(c_{1b,1}) - conj(c_{2b,1})) / (conj(c_{1b,0}) - conj(c_{2b,0}))) / sqrt(68))` equals the exact ray phase `exp(-i theta_u)`: `+1` on `u_1 = (1, 1, 0)`, `-1` on `u_2 = (1, -1, 0)`, and `exp(-i pi / 3) = 0.5 - 0.866025 i` on `u_3 = (2, 1, 1)`. Thus `k_{23}` and `k_{14}` decouple into linearly independent complex equations across the three web rays.
3. **Indefinite `(+, -)` Fock Sector Truncation:** In exact rational Fock space for `l_a > 0` and `l_b = -mu_b < 0`, the harmonic ground state is the `(0, 1)`-form `|0, 0, 0, 1>` (`dbar{z}_b`), on which `nabla_{z_b} = partial_{z_b}` annihilates `|0>` and `dbar{z}_b ^ dbar{z}_b = 0`. Hence `L_kappa(|0, 0, 0, 1>) = 0` identically for both `k_{23}` and `k_{14}`. Only strictly positive eigenvalues contribute to `Theta_ex`.
4. **Mixed-Place `q_b = 1` Galois-Conjugate Catalyst Pair:** To compose `q_b = 1` arrows back into horizontal `pts16 -> pts16` Dolbeault degree `q = (1, 1, 2)`, pair `b_1 = (1 + sqrt(2), 10, 0)` (eigenvalues `[3.627, 1.202]` at `v_1`, `[0.798, -1.627]` at `v_2`, `q = (0, 1, 1)`) with its Galois conjugate `b_2 = (1 - sqrt(2), 10, 0)` (`q = (1, 0, 1)`). Their sum `b_1 + b_2 = (2, 20, 0)` has eigenvalues `[4.425, -0.425]` and `q = (1, 1, 2)` at both real places, while `b_1` has rank-2 active `M_1` at `v_1` and rank-1 active `M_1` at `v_2` (swapped on `b_2`).

### 2.2 Multi-path Galois balancing thresholds (1D scalar versus full 4D)

For paths `p = 1 to M` with `delta^2 = 0` weights `sum_p eps_p = 0` over `K = Q(sqrt(2))`, simultaneous cancellation of `Phi_{3D}` at `v_1` and `v_2` obeys sharp path thresholds (`verify_2b`).

| Regime and diamond geometry | Equations | Rank | Nullity | Simultaneous `v_1, v_2` solution | Max residual |
|---|---:|---:|---:|---|---:|
| Skew-balanced diagonal (`a_1 + b_1 = a_2 + b_2` in `K`) | `1` path | N/A | N/A | Yes (identically `0`) | `< 1e-15` |
| 1D scalar `Q`-rational 3-path control (`Phi_{v1} = Phi_{v2}`) | `3` | `2` | `1` | Yes (`det = 0`) | `0.0` |
| 1D scalar generic `K = Q(sqrt(2))` 3-path diamond | `3` | `3` | `0` | No (`|det| = 0.086271`) | N/A |
| 1D scalar Galois-symmetric 3-path (`p_3 = sigma(p_2)`, `eps = (-2, 1, 1)`) | `3` | `2` | `1` | Yes (tuned `center_scale = 0.670526`) | `< 1e-15` |
| 1D scalar generic `K = Q(sqrt(2))` 4-path diamond | `3` | `3` | `1` | Yes (cancels `k_{23}, k_{14}` at `v_1, v_2`) | `6.94e-18` |
| Full 4D 3D-web x catalyst generic 4-path diamond | `5` | `4` | `0` | No (decoupled `k_{23}, k_{14}`) | N/A |
| Full 4D 3D-web x catalyst generic 5-path diamond | `5` | `5` | `0` | No | N/A |
| Full 4D 3D-web x catalyst generic 6-path diamond | `5` | `5` | `1` | Yes (all 5 complex eqs) | `2.49e-16` |
| Full 4D 6-path planted fault (flip sign of `eps_6`) | `5` | `5` | `0` | Fails (`min_res = 0.028203`) | `0.028203` |

On the 1D scalar slice where `(c_a + c_b)` factors out, generic 3-path `K`-irrational diamonds fail by Galois independence (`|det| = 0.086271`), whereas 4-path diamonds always balance both `v_1` and `v_2` (`max_res = 6.94e-18`). In full 4D on full-rank 3D-web steps, ray-phase decoupling splits `k_{23}` and `k_{14}` into five independent complex linear constraints (`delta^2`, `k_{23}` at `v_1, v_2`, `k_{14}` at `v_1, v_2`), raising the generic path threshold cleanly from `M = 4` to `M = 6` (`max_res = 2.49e-16`).

### 2.3 Coupled 25 x 21 (3D web x pts21) witness and multi-channel Heisenberg-Jacobi theta tensors

To confirm that `ch_2(K)|_{W_1, W_2} != 0` and all four diagonal normal equations hold simultaneously on the actual 3D 3-ray null-cone web paired with `pts21 = pts20 U {b_odd}`, we extracted a 25-point full-rank subset `web25` of the 64-point 3D web (`u_1 = (1, 1, 0), u_2 = (1, -1, 0), u_3 = (2, 1, 1)`) and built the exact coupled `25 x 21` rank matrix `R` over `F_{P_2}` (`P_2 = 1000000009`) (`verify_2c`).

1. The full 625-coordinate Chern matrix `E_a R E_b^T` has exactly 4 nonzero entries (`(10, 10) = 3`, `(15, 15) = -1`, `(2, 2) = 3`, `(3, 3) = -1`), realizing `ch(K) = W_1 + W_2` with zero leakage into any other degree or Hodge component.
2. Evaluating `A_web25 * X * B_pts21^T` across all four normal operators (`v_1 k_{23}`, `v_1 k_{14}`, `v_2 k_{23}`, `v_2 k_{14}`) gives `0` nonzero entries on all four. Planting a single `+1` fault on the `b_odd` entry `(0, 20)` raises all four matrices from `0` to `280` nonzero entries.
3. This off-plane 3D web check exposed a hidden sign bug in Wave 2f's `X_{k23}` block (`c_0 - d_0` instead of `-c_0 + d_0`, which vanished identically on Wave 2f's horizontal `c_0 = d_0 = 0` `pts16` grid). Restoring the wrong `+c_0 - d_0` sign plants `30` nonzero entries on `v_1 k_{23}` and `v_2 k_{23}`.
4. Finally, on actual Jacobi theta functions `theta_{d, mu}` on `E_i` (`chi = D > 1`), the multiplication tensor `C(d_1, d_2)` is even under path reversal (`|C_{12} - C_{21}| = 0.0`) while the derivative projection `D_proj(d_1, d_2)` is odd (`|D_{12} + D_{21}| = 2.70e-20`). Because `1 / (a_1 + b_1) - 1 / (a_2 + b_2)` also reverses sign, a 2-path asymmetric reverse diamond solving `delta^2 = 0` makes the two `Phi_{3D}` terms add instead of cancel. Moreover, `D_proj / C` varies across output channels `m_3 in Z / D Z`. Allowing intermediate multiplicity spaces `V_p` (bilinear tensor inputs across splits) overcomes this multi-channel rigidity, yielding strictly positive simultaneous `delta^2 = 0` and `Phi_{3D} = 0` joint nullity on every tested degree: `D = 5` (`inputs = 10`, `rk_joint = 8`, `null = 2`), `D = 6` (`inputs = 22`, `rk_joint = 11`, `null = 11`), `D = 7` (`inputs = 28`, `rk_joint = 14`, `null = 14`), and 2D `(A, B) = (3, 3)` (`inputs = 16`, `channels = 9`, `rk_delta2 = 4`, `rk_joint = 5`, `null = 11`).

## Verification and reproducibility

Run the standalone pure Python stdlib verifier from the repository root:

```bash
python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2g_riccati_and_4d_diamonds.py
```

The command exits with code `0` and writes `challenges/track2_nonsplit_eightfold_complex/receipts/wave2g_t4g_receipt.json`.
