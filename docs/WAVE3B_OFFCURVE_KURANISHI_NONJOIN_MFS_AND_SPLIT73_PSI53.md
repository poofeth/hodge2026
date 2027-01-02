# Wave 3b off-curve Kuranishi germs, 207-block non-join matrix factorizations of Long's flux, and split-prime cross-paired obstructions on Guillera's fourfold

This document summarizes the Wave 3b results for Hypothesis `H3` (Long's Fermat sextic flux `G_b` off Long's 1-parameter curve) and Hypothesis `H2` (Guillera's Dwork-like sextic fourfold `X_{5/3}` at `Q(sqrt(19), zeta_12)`-split primes `p = 73, 229`), certified by [challenges/track6_nl_divisor_and_sparse_s9_sp8/w3b_offcurve_kuranishi_and_split73_psi53/verify_wave3b_offcurve_kuranishi_and_split73_psi53.py](../challenges/track6_nl_divisor_and_sparse_s9_sp8/w3b_offcurve_kuranishi_and_split73_psi53/verify_wave3b_offcurve_kuranishi_and_split73_psi53.py) and [challenges/track6_nl_divisor_and_sparse_s9_sp8/w3b_offcurve_kuranishi_and_split73_psi53/receipts/wave3b_carbon_receipt.json](../challenges/track6_nl_divisor_and_sparse_s9_sp8/w3b_offcurve_kuranishi_and_split73_psi53/receipts/wave3b_carbon_receipt.json).

---

## 1. Epistemic claim tags and prior-art attributions

Every claim below carries one of our four standard epistemic tags:

- `[T1]`: Exact modular or integer certificate verified deterministically by `verify_wave3b_offcurve_kuranishi_and_split73_psi53.py` (with an embedded multi-threaded C++20 evaluator compiled on demand into `.build_cache/`).
- `[T2]`: Unconditional mathematical theorem proved symbolically over `C`, `Q(zeta_12)`, or `Q(sqrt(19), zeta_12)`.
- `[T3]`: Deduction combining `[T1]` and `[T2]` identities with cited external algebraic-geometry comparison formulas (`Villaflor 2021` for complete-intersection Griffiths residues and `Polishchuk-Vaintrob 2012` / `Kapustin-Li 2003` for boundary-bulk matrix-factorization Chern characters).
- `[T4]`: Exact open boundary left untouched by our theorems and finite controls.

**Prior-art attributions:** Long's 1-parameter Fermat-sextic curve and the `38`-term cycle `G_b` over `Q(zeta_12)` are due to Christopher Long ([hexagon:2612.02809](https://hexagonmath.org/abs/2612.02809), [hexagon:2612.08093](https://hexagonmath.org/abs/2612.08093), and [hexagon:2612.12762](https://hexagonmath.org/abs/2612.12762), which also highlights the `4 + 1` Hodge split of the 5D Dwork block `V_0` at Guillera's `psi = 5/3` over `Q(sqrt(19))`). Matrix factorizations of smooth hypersurfaces and linkage resolutions follow `Eisenbud 1980`, `Shamash 1969`, `Peskine-Szpiro 1974`, `Buchsbaum-Eisenbud 1977`, and `Orlov 2009`.

---

## 2. Target A (`H3`): Order-6 Kuranishi vanishing on `{c_10 = 0}`, all-orders 4-D and 3-D subvarieties, and 207-block off-curve non-join MF realization

Let `F_0(x) = sum_{j=0}^5 x_j^6` be the Fermat sextic fourfold, let `B_6` be the `426`-monomial basis of `R(F_0)_6`, and let `P(G_b) in R(F_0)_12` be the Griffiths residue polynomial of Long's flux `G_b`. At `p = 397` and `p = 433`, the `426 x 426` symmetric IVHS matrix `H_0 = H_{P(G_b)}` has rank `415` and an `11`-dimensional kernel `K = ker(H_0)` with RREF basis supports `[1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]` `[T1]`, where `K[0..9]` span the `10`-dimensional sparse hyperplane `{c_10 = 0}` and `K[10]` is the unique dense vector (`289` terms).

1. **Gauge invariance and vanishing of `Phi_5, Phi_6` across `{c_10 = 0}` (`[T1, T2]`):**
   Because `Phi_2 = Phi_3 = 0` on `K` and `Phi_4(c_0, ..., c_10) = c_10^2 Phi_4(K[10])`, the differential `(d Phi_4)_kappa` vanishes identically at every `kappa in {c_10 = 0}`. Hence `Phi_5|_{{c_10 = 0}}` is independent of all kernel gauge choices `eta_2, eta_3, eta_4 in K`, and once `Phi_5|_{{c_10 = 0}} = 0`, `Phi_6|_{{c_10 = 0}}` is likewise invariant under all gauge shifts `eta_2 in {c_10 = 0}` and `eta_3, eta_4, eta_5 in K` (`Prop A.1`). Evaluating `66` structured and pseudo-random directions in `{c_10 = 0}` plus `K[10]` at both `p = 397` and `p = 433` confirms `Phi_2 = Phi_3 = Phi_4 = Phi_5 = Phi_6 = 0` on `66 / 66` vectors in `{c_10 = 0}` (versus nonzero `Phi_4(K[10])` at both primes) `[T1]`.
2. **Closed-form all-orders `4`-D cross-triple cube-quadric and `3`-D Dickson-Long Hodge subvarieties (`[T1, T2]`):**
   - Setting `A_j = x_j^3`, `Q_s(A_2, A_3, A_4) = A_2^2 + A_3^2 + A_4^2 + (1 - s^2) A_2 A_3 - i ((1 - s^2) / s) (A_2 + A_3) A_4`, and `L_s = A_2 + A_3 - (i / s) A_4`, the `4`-parameter non-join sextic family
     `F_{s, t_6, t_8, t_9}(x) = A_0^2 + A_1^2 + A_5^2 + Q_s(A_2, A_3, A_4) + 2 (t_6 + 2 t_8 t_9) A_0 A_5 + 2 t_8 A_1 A_5 + 2 t_9 A_0 A_1 + 2 (t_8 A_0 - t_6 A_1 + t_9 A_5) L_s`
     integrates `K_cube = <K[1], K[6], K[8], K[9]>` and keeps the Gauss-Manin parallel transport of `G_b` of pure type `(2, 2)` to all orders over `C` (`Thm A.3`; `0 / 426` violations through order `8` at `p = 397, 433`, whereas omitting `+4 t_8 t_9 A_0 A_5` triggers `48 / 426` violations at order `2`).
   - Coupling the degree-6 Dickson summand `f_tau(x_0, x_1, x_5) = x_0^6 + x_5^6 + (x_1^3 + 3 tau x_0 x_1 x_5)^2 + 2 tau^3 x_0^3 x_5^3` to the 2-parameter Dickson-Long plane sextic `g_{s, sigma}(x_2, x_3, x_4)` integrates the `3`-D join tangent `K_join = <K[0], K[1], K[5]>` to all orders (`Thm A.4`; `0 / 426` violations through order `8`, whereas omitting the Dickson-Long cross-term triggers `40 / 426` violations at order `2`).
3. **Constructive `207`-block non-join Rank-4 Koszul MF realization of `G_b` off Long's curve (`[T1, T2, T3]`):**
   Along the off-curve non-join pencil `F_t(x) = sum_{j=0}^5 x_j^6 + 2 t (x_0^3 x_5^3 - x_1^3 (x_2^3 + x_3^3 - i x_4^3))` (`v_1 = K[6]`), we construct `504` explicit non-join `4 x 4` Koszul matrix factorizations (`216` `(0, 5)` planes, `216` `(0, 1)` and `(5, 1)` Schur planes, and `72` `(0, 5)` Kummer cubic surfaces with radical `(1 - 2 t^2)^{-1/3}`). Their Griffiths-Polishchuk-Vaintrob series keep constant rank `313` across `3,095` linear equations (`t^0..t^4` at `p = 397`) and `1,857` equations (`t^0..t^2` at `p = 433`), and an explicit constant-weight combination of **`207` non-join blocks** (`110 + 49 + 36` non-join planes + `12` Kummer cubic surfaces) matches `P_GM(G_b)(t)` identically at every order and instantiates without `t`-truncation on finite off-curve fibers `t_0 = 6 mod 397` (`32` split fibers) and `t_0 = 20 mod 433` (`28` split fibers) (`Thm A.5`).

---

## 3. Target B (`H2`): Geometric plane-freeness of `X_{5/3}`, non-ternary `Z_19` MFs at ranks `4, 6, 7, 8`, and the multi-pair torus obstruction

Let `F_{5/3}(x_0, y_0, x_1, y_1, x_2, y_2) = sum_{k=0}^2 (x_k^6 + y_k^6) - 10 u_0 u_1 u_2` (`u_k = x_k y_k`) define Guillera's smooth sextic fourfold `X_{5/3} subset P^5`, and let `lam_{5/3}` be the `Jac(F_{5/3})`-invariant `28`-monomial `V_0` period functional (`lam_{5/3}(m^2) = 1`, `m = u_0 u_1 u_2`).

1. **Geometric `2`-plane-freeness over `C` and structural rank floor (`[T2]`):**
   By Vandermonde independence of `6`-th powers on constituent lines `{l_r = 0} subset Lambda`, `X_{5/3}` contains **zero geometric `2`-planes** over `C` and over `F_p_bar` for every `p > 7` (`Prop B.1`). By Jacobi's derivative formula and Eagon-Northcott determinantal height bounds (`ht I_{r-1}(Q_r) <= 4 < 6`), every nontrivial reduced matrix factorization of a smooth hypersurface in `P^5` has rank `r >= 4`, and Buchsbaum-Eisenbud Gorenstein parity excludes cyclic codimension-3 Cohen-Macaulay surface Shamash rank `r = 5`, leaving `r in {4, 6, 7, 8, ...}` (`Prop B.2`).
2. **Non-ternary cross-paired `Q(sqrt(19), zeta_12)` surface `Z_19` and explicit closed-form MFs at ranks `4, 6, 7, 8` (`[T1, T2, T3]`):**
   Using the norm-1 unit `alpha = (125 + 28 sqrt(19)) / 27` (`125^2 - 19 * 28^2 = 27^2`) and `L_k(u) = u_0 + omega^k u_1 + (5/3) omega^{2k} u_2`, Guillera's sextic splits over `Q(sqrt(19), zeta_12)` as
   `F_{5/3} = ((x_0^3 - y_0^3) - i (x_1^3 - y_1^3))((x_0^3 - y_0^3) + i (x_1^3 - y_1^3)) + L_1(u) (2 L_0(u) L_2(u)) + (x_2^3 - alpha y_2^3)(x_2^3 - alpha^{-1} y_2^3)`.
   At the split primes `p = 73` (`psi = 26, sqrt(19) = 26, alpha = 37`) and `p = 229` (`psi = 78, sqrt(19) = 83, alpha = 184`):
   - `Z_19` is a degree-`18` complete-intersection surface whose unique quadric `f_2 = L_1(u)` has **full `6 x 6` Hessian rank `6`**, proving `Z_19` cannot factor through Wave 2k's ternary pullback `pi^* W` under any `GL_6` coordinate change.
   - From `Z_19` we instantiate explicit reduced matrix factorizations `(Q_r, R_r)` of `F_{5/3}` across all four ranks **`r in {4, 6, 7, 8}`** (`r = 4` Koszul, `r = 6` `(1, 4, 5, 2)` single-linkage Shamash on degree-30 `Z'_30`, `r = 7` universal `(1, 4, 6, 3)` `0`-shared-generator linkage Shamash on degree-78 `Z'_78`, and `r = 8` coupled non-split extension of the two `L_1, L_2` branches), all with nonzero `8`-term reduced Chern characters on the odd-exponent `S_6`-orbit `(0, 1, 2, 2, 3, 4)` (`51 mod 73`, `12 mod 229`) and `lam_{5/3}(ch(D_r)) = 0` (`Thm B.3`).
   - Independently, `m = u_0 u_1 u_2` lies in the `340`-dimensional scalar homotopy annihilator `(K_{Z_19})_6` (`x_0^2 x_1^2 x_2^2 notin (K_{Z_19})_6`), so Macaulay Gorenstein pairing against `[m^2] in R(F_{5/3})_12^T` forces `m^2 * ch(D_4) = 0` in `R(F_{5/3})_24`.
3. **Exact Multi-Pair Torus and Cross-Paired Pullback Obstruction Theorem (`[T1, T2]`):**
   Because every monomial in `supp(lam_{5/3})` obeys `a_0 == b_0 == a_1 == b_1 == a_2 == b_2 (mod 6)` while `det d(u_k, P) / d(x_k, y_k) = (y_k d_{y_k} - x_k d_{x_k}) P` shifts `b_k - a_k != 0`, **`lam_{5/3}(-STr((dD)^6) / 720) = 0` holds for arbitrary-rank matrix factorizations** across all three cross-paired pullback classes (`Thm B.4`, verified exhaustively on all `56 + 3 + 11 = 70` ambient top-forms at `p = 73, 229`):
   - Pair-swap-even cubic-fourfold pullbacks `Pi_2 = (u_0, q_0, u_1, q_1, u_2, q_2)` (`q_k = x_k^2 + y_k^2`, killed by `tau_0`-oddness of `det d Pi_2`);
   - Three-pair cross-paired pullbacks `Pi_{2,2,2} = (u_0, p_0, u_1, p_1, u_2, p_2)` (`deg p_k = 3`, killed by `(x_k, y_k)`-degree `3` torus parity on `>= 2` pairs); and
   - Two-pair `7`-generator subalgebras `A_7 = C[u_0, p_0, u_1, p_1, u_2, f_3, g_3]` containing `Z_19` (killed because minimal `a_0 == b_0, a_1 == b_1 (mod 6)` saturation requires degree `12 > 9`).

---

## 4. Exact open scope (`[T4]`) and reproduction

- **Remaining `H3` boundary (`[T4]`):** Determine whether the full `10`-D formal germ `{c_10 = 0}` integrates to a single `10`-D algebraic subvariety of `B_6` past order `6` on mixed `K_join + K_cube + <K[2], K[3], K[4], K[7]>` combinations, and extend the `207`-block off-curve non-join MF realization to simultaneous `t_8 t_9 != 0` curved fibers.
- **Remaining `H2` boundary (`[T4]`):** Any matrix factorization `D` on `X_{5/3}` with `lam_{5/3}(ch(D)) != 0` must satisfy `m notin (K_D)_6` and entangle `x_j` directly with `x_k` or `y_k` (`j != k`) across at least two pairs rather than factoring through `(u_k, p_k(x_k, y_k))`, `pi^* W`, or linkage from `Z_19`.

```bash
python3 -B challenges/track6_nl_divisor_and_sparse_s9_sp8/w3b_offcurve_kuranishi_and_split73_psi53/verify_wave3b_offcurve_kuranishi_and_split73_psi53.py
```
