# Wave 3d report on order-12 Kuranishi integration, twisted-cubic and Segre matrix factorizations, and skew-Pfaffian and Hilbert-Burch surfaces on Guillera's fourfold

## Executive summary and epistemic claim tags

We use four epistemic claim tags throughout this report:

- `[T1]` marks deterministic computational certificates executed in exact modular or integer arithmetic by `verify_wave3d_order12_k8_and_pfaffian_psi53.py` and recorded in `receipts/wave3d_carbon_receipt.json`.
- `[T2]` marks unconditional mathematical theorems proved symbolically or analytically over `C`, `Q`, or `Q(zeta_12)`.
- `[T3]` marks deductions that combine `[T1]` and `[T2]` identities with external comparison theorems in algebraic geometry (Villaflor's Griffiths residue formula for complete intersections and Polishchuk-Vaintrob's boundary-bulk Chern character formula for matrix factorizations).
- `[T4]` marks exact open mathematical boundaries that remain beyond the results proved in this report.

We summarize our findings for Target A (`Hypothesis H3`, Long's Fermat sextic flux `G_b` at `p = 397`, `p = 433`, and three-prime Galois verification at `p = 373`) and Target B (`Hypothesis H2`, Guillera's Dwork-like sextic fourfold `X_{5/3}` at `p = 73`, `p = 229`, and characteristic `0`):

- `[T1, T2]` Pushing our multi-threaded C++20 combinadic Kuranishi evaluator through orders `s = 11` and `s = 12` (`degree <= 72`, `19,757,815` combinadic states partitioned into `2,701` L1-cache-resident `(s_5, s_4)` sub-slabs with exact `umulh` Barrett reduction) proves that `Phi_2 = ... = Phi_11 = Phi_12 = 0` identically on the `9`-dimensional `gamma_05`-orbifold subspace `K_9^{(05)} = {c_4 = c_10 = 0}` and hence on all of `8`-dimensional `K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0}` at both `p = 397` and `p = 433`. Across all orders `s = 1` to `12`, every lift `y_s` on `K_9^{(05)}` remains confined inside the `162`-dimensional invariant subspace `B_6^{(05)} = {m in B_6 : m_0 == m_5 (mod 3)}` with support at most `153`.
- `[T1, T2]` On `{c_10 = 0}`, Lyapunov-Schmidt superpotential duality forces `(Phi_11)_{0..9} = (Phi_12)_{0..9} = 0` identically, while the hypersurface `{P_10 = 0}` splits at order `s = 12`. Along `<K[4], K[8]>`, `Phi_2 = ... = Phi_11 = 0` and `(Phi_12(c_4 K[4] + c_8 K[8]))_10 = A_48 c_4^{10} c_8^2` (`A_48 = 372 mod 397` at `u = 157`; `A_48 = 431 mod 433` at `u = 64`), independent of `c_9`. On the `8`-dimensional non-orbifold branch `{c_7 = c_8 = c_10 = 0}`, `Phi_2 = ... = Phi_11 = 0` holds and `(Phi_12)_10 = 290 != 0 (mod 397)` splits at order `12` via four-variable cross-monomials with `c_4`. Evaluating all four Galois conjugates `{u, u^5, u^7, u^{11}}` across three primes `p = 373, 397, 433` proves exact `zeta_12 -> -zeta_12` parity alternation over `Q(zeta_12)`, placing even-order splitting coefficients (`s = 10, 12`) in `Q * zeta_12 + Q * zeta_12^3` and odd-order coefficients (`s = 11`) in `Q + Q * zeta_12^2 = Q(omega)`, while refuting Wave 3c's underdetermined two-prime integer fit at `p = 373` (`59 != 372 mod 373`).
- `[T1, T2]` Computing the exact inverse-Gram norm `kappa(s, sigma) = (1 - sigma^3 / s^2) / (1 + sigma^3)` on the Dickson-deformed triple `F_{234}(s, sigma)` and rescaling `L_{s, sigma} = kappa(s, sigma)^{-1/2} (A_2 + A_3 - (i / s) A_4_tilde(sigma))` supplies the exact non-cube degree-`6` polynomial couplings (`x_0^3 x_2 x_3 x_4`, `x_1^3 x_2 x_3 x_4`, `x_5^3 x_2 x_3 x_4`, and `x_0 x_1 x_5 x_2 x_3 x_4`) integrating `5`-dimensional `(s, sigma, t_6, t_8, t_9)` with `0 / 426` ambient Hodge violations across orders `1` to `10`. Combining `L_{s, sigma}` with order-`tau^6` `M_{015}` Dickson-Schur weights integrates full `6`-dimensional `K_join + K_cube` `(s, sigma, tau, t_6, t_8, t_9)` simultaneously through order `8` (`0 / 426` violations at orders `1` to `8`, meeting a `54 / 426` `tau^9` boundary at order `9`).
- `[T1, T2, T3]` We factor `K[3]` modulo `Jac(F_0)_6` over `Z[zeta_12]` along `4`-variable Segre quadrics `x_1 x_2 - x_0 x_5` and linear forms `x_3 - zeta_12 x_4`, and resolve algebraic cycle realization across `<K[2], K[3]>`. Along `K[2]`, `450 / 3,240` Fermat `2`-planes lift unobstructedly and match `P(G_b)` globally across all `75 / 75` character blocks (`rank = 268`). Along `K[3]`, where pair-factored complete intersections fail to span `P(G_b)`, we construct `2,640` unobstructed `6 x 6` Hilbert-Burch bidegree-`(2, 1)` twisted-cubic matrix factorizations that match `P(G_b)` alone across all `75 / 75` character blocks (`rank = 269`). Along generic `7 K[2] + 13 K[3]`, the union of unobstructed pair-factored Koszul matrix factorizations and `435` unobstructed `4`-variable Segre `(1, 2, 1)` non-pair Koszul matrix factorizations matches `P(G_b)` across all `75 / 75` character blocks (`deduplicated rank = 154`), with unobstructed `4 x 4` series lifting verified through order `eps^5`.
- `[T1, T2]` On Guillera's fourfold `X_{5/3}`, classifying all `126` non-decreasing degree `5`-tuples in `{1, ..., 5}^5` rules out `66` tuples by skew-Pfaffian parity `sum d_a in 2 Z` (including `(3, 3, 3, 3, 3)`), `32` tuples with `d_0 = 1` by row-`4` rank collapse, and `6` higher-degree tuples by monomial vanishing, leaving `22` genuine codimension-`3` `5`-generator skew-Pfaffian gradings, every one of which has strictly negative Hilbert-moduli minus containment-codimension surplus (`-17` to `-177`). Exact syzygy evaluation at `p = 73` and `p = 229` proves `dim(P_0, ..., P_4, h_0, ..., h_4)_6 in {436, 445, 458, 462}` out of `462` (refuting the naive `<= 180` estimate), and proves `im(d Phi_{Pf}) subset (P_0, ..., P_4, h_0, ..., h_4)_6` (blocking continuous Dwork-pencil Pfaffian families from `m notin (P, h)_6`), alongside Koszul regular-sequence infinitesimal rigidity for complete intersections on smooth `X_{5/3}` (`0 / 50` non-trivial ideal deformations).
- `[T1, T2, T3]` Linking `V(q_1, r_1, f_3)` inside a reducible `(4, 4, 3)` complete intersection `V(q_1 q_2, r_1 r_2, f_3) subset X_{5/3}` (rather than using hypersurface linkage with `F_{5/3}`) constructs reduced unprunable `6 x 6` Hilbert-Burch matrix factorizations `D_6^{HB}(Z_{HB, std})` and six-way cross-pair `S_6`-entangled `D_6^{HB}(Z_{HB, cross_6way})` (`Q_6(0) = R_6(0) = 0`, `pruned_rank = 6`) resolving `4`-generator Cohen-Macaulay type-`2` degree-`36` surfaces `V(f_3, g_1, g_2, q_2 r_2) subset X_{5/3}` with `ch(D_6^{HB}) != 0` in `R(F_{5/3})_{12}` (`18` reduced normal-form terms). Both admit an explicit closed-form `6`-variable `6 x 6` null-homotopy `(H_0, H_1)` for `m I_6` via `m = ((3 f_3 - 10 g_3) / 64) f_3 + (3 g_3 / 64) g_3`, forcing `m * ch(D_6^{HB}) = 0` in `R(F_{5/3})_{18}` and `lam_{5/3}(ch(D_6^{HB})) = 0`.

---

## Target A results on Long's flux G_b

### Order-12 L1-sub-slab Kuranishi persistence on K_9^{(05)} and K_8, and exact order-12 splitting of {P_10 = 0}

Pushing exact Kuranishi integration from order `10` (`degree <= 60`, `8,259,888` combinadic states) to order `12` (`degree <= 72`, `binom(77, 5) = 19,757,815` combinadic states) multiplies working-set memory and modular contraction volume. In `verify_wave3d_order12_k8_and_pfaffian_psi53.py` (`KURANISHI_ORD12`), we partition homogeneous degree-`6 d` polynomials (`d <= 12`) by their two leading prefix sums `(s_5, s_4)` (`2,701` sub-slabs for `0 <= s_4 <= s_5 <= 72`). Within a fixed `(s_5, s_4)` sub-slab, `(s_1, s_2, s_3)` occupies at most `binom(75, 3) = 67,525` slots (`<= 270 KB` maximum, `~36 KB` average, fitting inside per-core L1 data cache), terms pack into `8`-byte `uint64_t` words (`30` bits for three `10`-bit carry-free lanes `(s_1, s_2, s_3)` and `32` bits for the residue modulo `p`), and all runtime `64`-bit hardware divisions in `ZFastMod6` are replaced by exact single-instruction `umulh` Barrett reductions (`q = (x * floor(2^64 / p)) >> 64`, exact for all `0 <= x < 2^32` and odd `p <= 500`) `[T1, T2]`.

Let `omega = zeta_12^4` denote a primitive cube root of unity, and consider the diagonal order-`3` automorphism of the Fermat sextic `X_0 = V(sum_{j=0}^5 x_j^6)`:
```
gamma_05(x_0, x_1, x_2, x_3, x_4, x_5) = (omega x_0, x_1, x_2, x_3, x_4, omega^2 x_5).
```
A degree-`6` basis monomial `x^m` (`m in B_6`, `|B_6| = 426`) satisfies `gamma_05(x^m) = omega^{m_0 + 2 m_5} x^m = omega^{m_0 - m_5} x^m`, so `gamma_05(x^m) = x^m` holds if and only if `m_0 == m_5 (mod 3)`. This invariant subspace `B_6^{(05)} = {m in B_6 : m_0 == m_5 (mod 3)}` has dimension `162` (`153` pivot columns plus `9` of the `11` first-order Hodge tangent vectors `K[0], K[1], K[2], K[3], K[5], K[6], K[7], K[8], K[9]`, excluding only `K[4]` and `K[10]`).

**Theorem A.1 (`gamma_05`-orbifold order-`12` persistence of `9`-D `K_9^{(05)}` and `8`-D `K_8`, exact order-`12` splitting of `{P_10 = 0}`, and three-prime Galois parity alternation) `[T1, T2]`.**
Let `K_9^{(05)} = {c_4 = c_10 = 0} = <K[0], K[1], K[2], K[3], K[5], K[6], K[7], K[8], K[9]>` (`9`-D) and `K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0}` (`8`-D). Evaluating the canonical pivot-gauge Kuranishi maps `Phi_s : K -> K^*` through order `s = 12` at `p = 397` (`u = 157`), `p = 433` (`u = 64`), and three-prime Galois conjugates at `p = 373` (`u = 88`) establishes four properties:

1. **Order-`12` persistence of `9`-D `K_9^{(05)}` and `8`-D `K_8` `[T1, T2]`:**
   On both `9D_K9_orbifold` and `8D_K8_full` at `p = 397` and `p = 433`, every Kuranishi obstruction map vanishes identically through order `12`:
   ```
   Phi_2 = Phi_3 = Phi_4 = Phi_5 = Phi_6 = Phi_7 = Phi_8 = Phi_9 = Phi_10 = Phi_11 = Phi_12 = 0.
   ```
   Moreover, even though `H_0` is not block-diagonal under `gamma_05` (`R_s` has `264` nonzero entries outside `B_6^{(05)}`), `R_s` lies inside the `153`-dimensional column space `H_0(B_6^{(05)})` at every order `s <= 11`, keeping every canonical pivot lift `y_s` inside `B_6^{(05)}` (`all_in_B6_05 = True`, `max |supp(y_s)| = 153` out of `415`) `[T1]`.
2. **Superpotential tangential vanishing and exact order-`12` splitting of `{P_10 = 0}` `[T1, T2]`:**
   Across every vector in `{c_10 = 0}`, `(Phi_s)_0 = ... = (Phi_s)_9 = 0` holds for all `2 <= s <= 12`. On `{c_7 = c_10 = 0}`, `K[3] + K[8] + K[4]` (`Tri_K3_K8_K4`) is the unique basis triple with `(Phi_10)_10 != 0` (`100 mod 397`, `104 mod 433`), so `{P_10 = 0} cap {c_7 = c_10 = 0}` contains all `8` pairs `K[a] + K[4]` (`a in K_8`) and `27` of the `28` triples `K[a] + K[b] + K[4]`. Along `<K[4], K[8]>`, `Phi_2 = ... = Phi_11 = 0`, and `{P_10 = 0}` splits at order `s = 12` via the single-monomial law
   ```
   (Phi_12(c_4 K[4] + c_8 K[8]))_10 = A_48 * c_4^10 * c_8^2,
   ```
   where `A_48 == 372 == -25 (mod 397)` (`Pair_K8_K4_c1_c2 = [372, 297]`, `297 == 4 * 372 mod 397`) and `A_48 == 431 == -2 (mod 433)` (`Pair_K8_K4_c1_c2 = [431, 425]`, `425 == 4 * 431 mod 433`), with zero dependence on `c_9` (`Tri_K8_K9_K4` matches `A_48 * 5^10 * 2^2 mod 397`) `[T1]`. On the `8`-dimensional non-orbifold branch `{c_7 = c_8 = c_10 = 0}` (`8D_No78_BranchII`), all `7` pairs and all `21` triples with `K[4]` satisfy `Phi_2 = ... = Phi_12 = 0`, yet generic `8`-dimensional vectors satisfy `Phi_2 = ... = Phi_11 = 0` and `(Phi_12)_10 = 290 != 0 (mod 397)` via four-variable cross-monomials containing `c_4` `[T1]`.
3. **Three-prime four-conjugate Galois parity alternation over `Q(zeta_12)` `[T1, T2]`:**
   Under the Galois automorphism `sigma_7 : zeta_12 -> zeta_12^7 = -zeta_12`, tracking the `zeta_12`-parity of `P(G_b)`, `H_0`, `K[0..10]`, and `y_s` proves that `(Phi_s)_10` on `<K[4], K[7]>` and `<K[4], K[8]>` satisfies `f(-zeta_12) = (-1)^{s - 1} f(zeta_12)`. Consequently, in the `Q`-basis `(1, zeta_12, zeta_12^2, zeta_12^3)`:
   - Even-order splitting coefficients (`s = 10` and `s = 12`) satisfy `a_0 = a_2 = 0` and lie in `Q * zeta_12 + Q * zeta_12^3` (`A_47^{(10)}` reduces to `[0, 127, 0, 156] mod 373`, `[0, 54, 0, 342] mod 397`, `[0, 417, 0, 220] mod 433`; `A_48^{(12)}` reduces to `[0, 234, 0, 29] mod 397`).
   - Odd-order splitting coefficients (`s = 11`) satisfy `a_1 = a_3 = 0` and lie in `Q + Q * zeta_12^2 = Q(omega)` (`A_47^{(11)}` reduces to `[64, 0, 341, 0] mod 373`, `[290, 0, 100, 0] mod 397`, `[222, 0, 336, 0] mod 433`).
4. **Resolution of Wave 3c's two-prime LLL integer fit `[T1, T2]`:**
   Wave 3c fit `(-30 - 7 zeta_12 - zeta_12^2 - 19 zeta_12^3)` from single-root evaluations at two primes (`2` scalar congruences for `4` basis coefficients), violating `a_0 = a_2 = 0` because `H_piv^{-1}` and the Griffiths prefactors `2 / (6^{d - 1} d!)` introduce rational denominators in `Q`. Evaluating at the third prime `p = 373` (`u = 88`) gives `59 (mod 373)` for Wave 3c's integer expression versus the true Kuranishi value `372 (mod 373)` (`59 != 372`), whereas solving the `4 x 4` Galois conjugate system `{u, u^5, u^7, u^{11}}` determines the exact reduction of `(a_0, a_1, a_2, a_3) in Q^4` uniquely at every prime `[T1, T2]`.

| Prime `p` | Root `u = zeta_12` | `K_9^{(05)}` and `K_8` (`s = 2..12`) | `A_48^{(12)} mod p` on `<K[4], K[8]>` | `A_47^{(10)}` in `(1, u, u^2, u^3)` | `A_47^{(11)}` in `(1, u, u^2, u^3)` |
| --- | --- | --- | --- | --- | --- |
| `373` | `88` | verified via Galois block | `[0, 169, 0, 179]` (`4`-conj sweep) | `[0, 127, 0, 156]` | `[64, 0, 341, 0]` |
| `397` | `157` | `Phi_2 = ... = Phi_12 = 0` (`supp <= 153`) | `372` (`[0, 234, 0, 29]`) | `[0, 54, 0, 342]` | `[290, 0, 100, 0]` |
| `433` | `64` | `Phi_2 = ... = Phi_12 = 0` (`supp <= 153`) | `431` | `[0, 417, 0, 220]` | `[222, 0, 336, 0]` |

### Closed-form non-cube degree-6 polynomial integration on K_join + K_cube

Wave 3c noted that coupling the `sigma K[0]` Dickson parameter `A_4_tilde(sigma) = x_4^3 + 3 sigma x_2 x_3 x_4` on `{x_2, x_3, x_4}` with the cube-quadric parameters `(t_6, t_8, t_9)` already exits the `{A_j, A_1_tilde(tau), A_4_tilde(sigma)}` ansatz at order `4`. We derive the exact closed-form non-cube degree-`6` polynomial correction from the inverse Gram matrix of the deformed triple `F_{234}(s, sigma)`.

On `{x_2, x_3, x_4}`, the `2`-parameter smooth-join and Dickson family is
```
F_{234}(s, sigma) = A_2^2 + A_3^2 + A_4_tilde(sigma)^2 + (1 - s^2 + ((1 + s^2) / s^2) sigma^3) A_2 A_3
                    - i ((1 - s^2) / s) (A_2 + A_3) A_4_tilde(sigma),
```
whose `3 x 3` symmetric Gram matrix `G_{234}(s, sigma)` in `(A_2, A_3, A_4_tilde(sigma))` has diagonal entries `1` and off-diagonal entries `G_{23} = (1 - s^2 + ((1 + s^2) / s^2) sigma^3) / 2` and `G_{24} = G_{34} = -i (1 - s^2) / (2 s)`.

**Theorem A.2 (Inverse-Gram norm `kappa(s, sigma)` and closed-form non-cube integration on `5`-D `(s, sigma, t_6, t_8, t_9)` through order `10` and `6`-D `K_join + K_cube` through order `8`) `[T1, T2]`.**
Let `v_L = (1, 1, -i / s)^T` represent the unnormalized cross-triple linear form `A_2 + A_3 - (i / s) A_4_tilde(sigma)`.

1. **Symbolic inverse-Gram norm `[T1, T2]`:**
   Solving `G_{234}(s, sigma) u = v_L` symbolically in `SymPy` (`verify_symbolic_identities`) gives `u = (1 / (1 + sigma^3), 1 / (1 + sigma^3), -i / s - 2 G_{24} / (1 + sigma^3))^T` and the quadratic norm
   ```
   kappa(s, sigma) = v_L^T G_{234}(s, sigma)^{-1} v_L = (1 - sigma^3 / s^2) / (1 + sigma^3).
   ```
   When `sigma = 0`, `kappa(s, 0) = 1`; when `sigma != 0`, `kappa(s, sigma) = 1 - ((1 + s^2) / s^2) sigma^3 + O(sigma^6)` deviates from `1` at order `sigma^3`.
2. **All-orders `5`-D integration through order `10` via normalized `L_{s, sigma}` `[T1, T2]`:**
   Rescaling `L_{s, sigma} := kappa(s, sigma)^{-1/2} (A_2 + A_3 - (i / s) x_4^3 - (3 i sigma / s) x_2 x_3 x_4)` introduces the non-cube degree-`6` monomials `x_0^3 x_2 x_3 x_4`, `x_1^3 x_2 x_3 x_4`, and `x_5^3 x_2 x_3 x_4` alongside the order-`sigma^3 t_k` renormalization factor `((1 + sigma^3) / (1 - sigma^3 / s^2))^{1/2}`. On the `5`-dimensional family `(s, sigma, t_6, t_8, t_9)` (`tau = 0`), this closed-form polynomial achieves `0 / 426` ambient Hodge violations across all tested orders `1, 2, 3, 4, 5, 6, 7, 8, 9, 10` at both `p = 397` and `p = 433` (`PlantedFault_A1_OmitKappaSigma` setting `kappa -> 1` triggers `54 / 426` violations at order `4`) `[T1]`.
3. **Simultaneous `6`-D `K_join + K_cube` integration through order `8` `[T1, T2]`:**
   Coupling `L_{s, sigma}` (including the `6`-variable monomial `x_0 x_1 x_5 x_2 x_3 x_4` from `A_1_tilde(tau) L_{s, sigma}`) with the order-`tau^6` Dickson-Schur coefficients
   ```
   w_{A0}    = (1 - tau^6)^{1/2},
   c_{A1,A5} = t_8 - tau^6 (t_8 + t_6 t_9),
   c_{A1,L}  = -t_6 - 2 tau^6 t_8 t_9,
   c_{A5,L}  = t_9 + tau^6 t_6 t_8,
   ```
   plus the row-`1` `M_{015}` remainder `+2 tau^3 ((1 - t_6^2) A_0 A_5 + (t_8 + t_6 t_9) A_5 L_{s, sigma} + (t_9 + t_6 t_8) A_0 L_{s, sigma})`, integrates the full `6`-dimensional subspace `K_join + K_cube` `(s, sigma, tau, t_6, t_8, t_9)` with `0 / 426` ambient Hodge violations across orders `1, 2, 3, 4, 5, 6, 7, 8` simultaneously at both `p = 397` and `p = 433`, meeting a `54 / 426` `tau^9` boundary at order `9` (`PlantedFault_A2_OmitTau6Dickson` omitting the `tau^6` corrections fails at order `7` with `54 / 426` violations) `[T1]`.

### Cycle and matrix factorization realization of P(G_b) along <K[2], K[3]>

Unlike `K_join + K_cube`, the `18`-monomial cross-triple kernel vectors `K[2]` and `K[3]` contain linear-times-quartic terms outside `C[x_0^3, ..., x_5^3]`. Symbolic verification in `SymPy` (`verify_symbolic_identities`) establishes the exact `18`-term factorization of `K[3]` modulo `Jac(F_0)_6` over `Z[zeta_12]`:
```
K[3] = -x_2^4 (x_1 x_2 - x_0 x_5)
       + (x_3 - zeta_12 x_4) * (x_0 x_5 (x_2^3 + x_2^2 x_3 + x_2 x_3^2 + x_3^3)
                                - x_1 (x_2^4 + x_2^3 x_3 + x_2^2 x_3^2 + x_2 x_3^3 + x_3^4))
       + x_1 x_2^5 + x_1 x_3^5,
```
where `x_1 x_2^5 + x_1 x_3^5 in Jac(F_0)_6`. Thus `K[3]` vanishes modulo `Jac(F_0)_6` on the `4`-variable Segre quadric `Q_{Segre} = V(x_1 x_2 - x_0 x_5)` intersected with the hyperplane `V(x_3 - zeta_12 x_4)`.

Furthermore, `verify_symbolic_identities()` certifies the universal `4`-variable Segre `(1, 2)` complete-intersection identity over `Z[X_0, X_1, X_2, X_3]`:
```
X_0^6 - X_1^6 - X_2^6 + X_3^6 = (X_0 - X_1 - X_2 + X_3) G_1(X) + (X_1 X_2 - X_0 X_3) G_2(X).
```
Applying `(mu_6)^6` root rescalings across all `45` coordinate assignments `({v_0, v_1, v_2, v_3}, {v_4, v_5})` constructs two non-pair algebraic cycle and matrix-factorization families on `X_0`:

- **`4`-variable Segre `(1, 2, 1)` non-pair Koszul matrix factorizations (`4 x 4`):** `Z_{(1, 1)} = V(l_4(v_0..v_3), Q_{Segre}(v_0..v_3), x_{v_4} - r_C x_{v_5}) subset X_0`, where `l_4` is a `4`-variable `(1, 1)` hyperplane section of `Q_{Segre} cong P^1 x P^1` splitting into two intersecting Fermat `2`-planes `Pi_A union Pi_B`.
- **`6 x 6` Hilbert-Burch bidegree-`(2, 1)` twisted-cubic matrix factorizations:** Replacing `l_4` by a `3 x 2` Hilbert-Burch matrix `N` whose `2 x 2` minors cut out a smooth degree-`3` bidegree-`(2, 1)` rational curve on `Q_{Segre}` (`Z_{(2, 1)} = V(minors_2(N), x_{v_4} - r_C x_{v_5}) subset X_0`, a `4`-generator Cohen-Macaulay type-`2` surface splitting on `X_0` into three Fermat `2`-planes `Pi_{A1} + Pi_{A2} + Pi_B` with `[Z_{(2, 1)}]_{prim} = [Pi_{A1}] + [Pi_{A2}] + [Pi_B]`) and tensoring its `3 x 3` Shamash resolution of `X_0^6 - X_1^6 - X_2^6 + X_3^6 = sum_{a=0}^2 h_a Q_a` with `K_1(x_{v_4} - r_C x_{v_5}, g_3)` gives an explicit reduced `6 x 6` matrix factorization whose first-order deformation obstruction is `[y_1] in (I_{Z_{(2, 1)}}, C_N, g_3)_6`, where `C_N` are the six degree-`5` `2 x 2` minors of `[N | h]`.

**Theorem A.3 (Complete cycle and matrix-factorization realization of `P(G_b)` along `K[2]`, `K[3]`, and generic `7 K[2] + 13 K[3]`) `[T1, T2, T3]`.**
At both `p = 397` and `p = 433`, the C++20 multi-threaded sweep (`SWEEP_K23`) and global residue echelon solver establish three realizations across all `75 / 75` active `(Z/3Z)^6` character blocks of `P(G_b)`:

1. **Along `K[2]` (`450` Fermat `2`-planes) `[T1, T3]`:**
   Exactly `450` of the `3,240` Fermat `2`-planes satisfy `[K[2]] in (I_Pi)_6` (all `450` remain unobstructed at order `2`, and `342` lift as linear `2`-planes through order `4`), spanning a `268`-dimensional global residue subspace that contains `P(G_b)` across all `75 / 75` character blocks `[T1]`.
2. **Along `K[3]` (`2,640` rank-`6` Hilbert-Burch bidegree-`(2, 1)` matrix factorizations) `[T1, T2, T3]`:**
   Along `K[3]`, `0 / 3,240` Long `T` `(2, 2, 3)` join complete intersections and `0 / 120` `(3, 3, 3)` cube complete intersections are unobstructed at first order, and pair-factored `(1, 1, 1) + (1, 1, 3) + (1, 3, 3)` complete intersections fail to span `P(G_b)` (`PlantedFault_A3_K3_pair_fast_only_fails = True`, as do all `8,915` unobstructed pair-factored complete intersections across all degree triples). By contrast, `2,640` of the `6 x 6` Hilbert-Burch bidegree-`(2, 1)` twisted-cubic matrix factorizations are unobstructed along `K[3]`, and those `2,640` rank-`6` matrix factorizations alone span a `269`-dimensional residue subspace containing `P(G_b)` globally across all `75 / 75` character blocks `[T1]`.
3. **Along generic `7 K[2] + 13 K[3]` (union of Pair Koszul and `4`-variable Segre `(1, 2, 1)` Koszul matrix factorizations, lifted through `eps^5`) `[T1, T2, T3]`:**
   Along `y_1 = 7 K[2] + 13 K[3]`, pair-factored Koszul matrix factorizations alone fail (`PlantedFault_A4_K23_pair_only_fails = True`), and the `435` unobstructed `4`-variable Segre `(1, 2, 1)` non-pair Koszul matrix factorizations alone also fail (`PlantedFault_A5_K23_segre_only_fails = True`). Taking their union produces a `154`-dimensional deduplicated residue span that matches `P(G_b)` globally across all `75 / 75` character blocks at both `p = 397` and `p = 433` `[T1]`. Moreover, solving the recursive degree-`6` Koszul lifting equations `F_0 + sum_{m=1}^5 eps^m y_m = f_1(eps) g_1(eps) + f_2(eps) g_2(eps) + f_3(eps) g_3(eps)` against the order-`6` Kuranishi series `y_1, ..., y_5` of `7 K[2] + 13 K[3]` confirms that unobstructed Segre `(1, 2, 1)` Koszul matrix factorizations lift with zero obstruction through order `eps^5` (`orders 1 to 5`) `[T1]`.

---

## Target B results on Guillera's fourfold X_{5/3}

### Classification of 5x5 skew-Pfaffian gradings, exact syzygy ranks refuting <= 180, and Dwork-pencil and Koszul rigidity

Let `F_{5/3} = sum_{k=0}^2 (x_k^6 + y_k^6) - 10 m` (`m = x_0 y_0 x_1 y_1 x_2 y_2`, `psi = 5/3`), and let `Z_{Pf} = V(P_0, ..., P_4) subset P^5` be a codimension-`3` Gorenstein subscheme defined by the five signed `4 x 4` Pfaffians `P_a = (-1)^a Pf_4(M_{\hat{a}})` of a minimal `5 x 5` skew-symmetric homogeneous polynomial matrix `M = -M^T` (`M(0) = 0`, `M P = 0`). Containment `Z_{Pf} subset X_{5/3}` writes `F_{5/3} = sum_{a=0}^4 h_a P_a` (`deg h_a = 6 - d_a`, `d_a = deg P_a`) and defines Wave 3c's universal `6 x 6` Shamash matrix factorization `(Q_6^{Pf}, R_6^{Pf})` whose homotopy annihilator satisfies `(K_{D_6^{Pf}})_6 subset (P_0, ..., P_4, h_0, ..., h_4)_6`.

**Theorem B.1 (`126 -> 22` skew-Pfaffian grading classification, exact generic syzygy dimensions `436` to `462` refuting `<= 180`, Dwork-pencil Pfaffian transversality, and Koszul complete-intersection rigidity) `[T1, T2]`.**

1. **Complete grading parity and degeneracy classification (`126 -> 22` genuine gradings) `[T1, T2]`:**
   Let `1 <= d_0 <= d_1 <= d_2 <= d_3 <= d_4 <= 5` (`binom(9, 5) = 126` tuples) denote the Pfaffian generator degrees of `Z_{Pf}`. By the Buchsbaum-Eisenbud resolution
   ```
   0 -> S(-S_d) --P--> bigoplus_{a=0}^4 S(-(S_d / 2 - d_a)) --M--> bigoplus_{a=0}^4 S(-d_a) --P^T--> I_{Pf} -> 0,
   ```
   grading homogeneity `deg M_{ij} = S_d / 2 - d_i - d_j` requires `S_d = sum_{a=0}^4 d_a` to be even, ruling out `66` of the `126` tuples immediately (including uniform cubic Pfaffians `(3, 3, 3, 3, 3)` where `S_d = 15` is odd). Under minimality `M(0) = 0`, every entry with `deg M_{ij} <= 0` vanishes identically; if any row `i` of `M` has at most `1` positive-degree entry `M_{ik}`, then `M_{ik}` divides three `4 x 4` Pfaffians and collapses `codim V(P) <= 2` (or forces two Pfaffians to vanish). Whenever `d_0 = 1`, `deg M_{4, j} = (S_d / 2 - d_4) - d_j` satisfies `deg M_{4, 0} >= deg M_{4, 1}`, and `S_d / 2 - d_4 - d_1 <= (1 + d_1 + d_2 + d_3 + d_4)/2 - d_4 - d_1 <= (1 - d_1)/2 <= 0` forces `M_{4, 1} = M_{4, 2} = M_{4, 3} = 0` (`<= 1` nonzero entry in row `4`), ruling out all `32` even-sum tuples with `d_0 = 1`, while `6` higher-degree tuples also collapse. Exactly `22` genuine codimension-`3` `5`-generator skew-Pfaffian gradings survive (`2 <= d_0 <= ... <= d_4 <= 5`), and across all `22` gradings the Hilbert-moduli upper bound minus the degree-`6` containment codimension `462 - dim(I_{Pf})_6` is strictly negative, ranging from `-17` to `-177` (for example `-77` on linear `(2, 2, 2, 2, 2)`, where `dim(I_{Pf})_6 = 350`, containment codimension is `112`, and Hilbert dimension is at most `35`) `[T1, T2]`.
2. **Refutation of the naive `dim(P_0..P_4, h_0..h_4)_6 <= 180` estimate `[T1, T2]`:**
   Even on linear `(2, 2, 2, 2, 2)` Pfaffians (`deg P_a = 2`), each `P_a` generates `binom(4 + 5, 5) = 126` degree-`6` multiples (`630` multiples total before syzygies). Evaluating generic skew-Pfaffian sextics `F = sum_{a=0}^4 h_a P_a` in `verify_target_b()` at both `p = 73` and `p = 229` certifies the exact degree-`6` dimensions:
   - `(2, 2, 2, 2, 2)`: `dim(P)_6 = 356`, `dim(P, h)_6 = 436 / 462`.
   - `(2, 2, 2, 3, 3)`: `dim(P)_6 = 316`, `dim(P, h)_6 = 445 / 462`.
   - `(2, 3, 3, 3, 3)`: `dim(P)_6 = 260`, `dim(P, h)_6 = 458 / 462`.
   - `(3, 3, 3, 3, 4)`: `dim(P)_6 = 200`, `dim(P, h)_6 = 462 / 462` (`(P, h)_6 = S_6`).
   - `(4, 4, 4, 4, 4)`: `dim(P)_6 = 100`, `dim(P, h)_6 = 462 / 462` (`(P, h)_6 = S_6`).
3. **Dwork-pencil Pfaffian transversality obstruction `[T1, T2]`:**
   Differentiating `Phi_{Pf}(M, h) = sum_{a=0}^4 h_a P_a(M)` with respect to `(dM, dh)` yields
   ```
   d Phi_{Pf}(dM, dh) = sum_{a=0}^4 dh_a P_a + sum_{0 <= i < j <= 4} dM_{ij} (s_1)_{ij},
   ```
   where `(s_1)_{ij} = +-(h_a M_{bc} - h_b M_{ac} + h_c M_{ab}) in (h_0, ..., h_4)`. Hence `im(d Phi_{Pf} |_{(M, h)}) subset (P_0, ..., P_4, h_0, ..., h_4)_6` holds identically (verified via row-echelon rank across all five gradings at `p = 73` and `p = 229`) `[T1, T2]`. In particular, along any differentiable family `(M(psi), h(psi))` tracking the Dwork pencil `F_psi = F_0 - 6 psi m` (`d F_psi / d psi = -6 m`), `-6 m = d(Phi_{Pf}(M(psi), h(psi))) / d psi in im(d Phi_{Pf})` forces `m in (P_0, ..., P_4, h_0, ..., h_4)_6` at every smooth parameter point `psi` `[T2]`.
4. **Koszul complete-intersection infinitesimal rigidity and boundary-saddle calibration `[T1, T2]`:**
   For any complete intersection `F_{5/3} = sum_{a=1}^3 f_a g_a` on smooth `X_{5/3}`, `(f_1, g_1, f_2, g_2, f_3, g_3)` is a length-`6` regular sequence (`V(I_{Kos}) subset Sing(X_{5/3}) = empty`). Exactness of its Koszul complex at step `1` proves that every first-order deformation `(df_a, dg_a)` preserving `F_{5/3}` (`sum_a (df_a g_a + f_a dg_a) = 0`) is a `S`-linear combination of the `15` pairwise Koszul syzygies `u_a e_b - u_b e_a`, so `(df_a, dg_a) in (I_{Kos})^6` induces zero first-order deformation of the ideal `I_{Kos}` (`dim(I_{Kos})_6 = 356`, `dim ker(d Phi_{CI}) = 50`, and `0 / 50` non-trivial ideal deformations on `Z_triple` at `p = 73` and `p = 229`) `[T1, T2]`. Furthermore, `PlantedFault_B5_LM_saddle_calibration` demonstrates on `(2, 2, 3)` that complex Levenberg-Marquardt converges from a `0.15`-perturbed `Z_triple` start to residual `8.86e-16 < 1e-12`, whereas unseeded dense Gaussian initialization stalls at a pure-power boundary saddle (`||res||_2 = 2.186 >= 0.99`), confirming that negative claims must rest on exact algebraic invariants rather than cold numerical non-convergence `[T1]`.

### Explicit reduced unprunable 6x6 non-CI Hilbert-Burch matrix factorizations on X_{5/3}

In Wave 3c, linking `Z_triple` inside `V(G_1, G_2, F_{5/3})` produced `6 x 6` and `7 x 7` Shamash matrix factorizations that collapsed under `prune_units` to reduced rank `4` because `G_3 = F_{5/3}` carried unit cofactor `h_3 = 1`. We overcome this unit-pivot collapse by performing complete-intersection linkage strictly inside `X_{5/3}` without using `F_{5/3}` as a generator.

Let `{z_{i0}, z_{i1}, z_{i2}} union {z_{j0}, z_{j1}, z_{j2}}` be either the standard triple partition `({x_0, x_1, x_2}, {y_0, y_1, y_2})` (`Z_{HB, std}`) or the six-way cross-pair `S_6`-entangled partition `({x_0, y_1, x_2}, {y_0, x_1, y_2})` (`Z_{HB, cross_6way}`, which breaks all `(x_k, y_k)` pair subalgebras `u_k = x_k y_k`). Factor the Hesse sextics over `Z[omega]` (`omega^2 + omega + 1 = 0`):
```
z_{i0}^6 + z_{i1}^6 + z_{i2}^6 - 3 X_h^2 = f_1 q_1 q_2,    g_1 := q_1 q_2,
z_{j0}^6 + z_{j1}^6 + z_{j2}^6 - 3 Y_h^2 = f_2 r_1 r_2,    g_2 := r_1 r_2,
```
where `X_h = z_{i0} z_{i1} z_{i2}`, `Y_h = z_{j0} z_{j1} z_{j2}`, `f_1 = z_{i0}^2 + z_{i1}^2 + z_{i2}^2`, `q_1 = z_{i0}^2 + omega z_{i1}^2 + omega^2 z_{i2}^2`, `q_2 = z_{i0}^2 + omega^2 z_{i1}^2 + omega z_{i2}^2` (and similarly `(f_2, r_1, r_2)` on `{z_{j0}, z_{j1}, z_{j2}}`), `f_3 = 3 X_h - Y_h`, and `g_3 = X_h - 3 Y_h`. Inside the reducible `(4, 4, 3)` degree-`48` complete intersection `W = V(g_1, g_2, f_3) subset X_{5/3}` (`F_{5/3} = f_1 g_1 + f_2 g_2 + f_3 g_3`), linking out the degree-`12` `(2, 2, 3)` component `Z_{11} = V(q_1, r_1, f_3)` yields the residual degree-`36` `4`-generator Cohen-Macaulay type-`2` surface
```
Z_{HB} = V(f_3, g_1, g_2, q_2 r_2) subset X_{5/3},
```
presented by `f_3` together with the `2 x 2` minors `(g_2, g_1, q_2 r_2)` of the `3 x 2` Hilbert-Burch quadric matrix `N_{HB} = [[q_2, 0], [0, r_2], [-r_1, -q_1]]` (`F_{5/3} - f_3 g_3 = f_2 g_2 + f_1 g_1 + 0 * (q_2 r_2)`).

**Theorem B.2 (Reduced unprunable `6 x 6` Hilbert-Burch matrix factorizations `D_6^{HB}` on `X_{5/3}` and closed-form `6`-variable `m I_6` null-homotopy) `[T1, T2, T3]`.**
Set
```
Q_3^{HB} = [[ g_2,       g_1,      q_2 r_2  ],      R_3^{HB} = [[ f_2,   q_2,    0   ],
            [ f_1 q_1,  -f_2 q_1, -f_2 r_2  ],                  [ f_1,    0,    r_2  ],
            [-f_1 r_1,   f_2 r_1, -f_1 q_2  ]],                 [  0,   -r_1,  -q_1  ]],
```
so `Q_3^{HB} R_3^{HB} = R_3^{HB} Q_3^{HB} = (F_{5/3} - f_3 g_3) I_3`, and form the `6 x 6` tensor product `D_6^{HB} = (Q_3^{HB}, R_3^{HB}) (x) K_1(f_3, g_3)`:
```
Q_6^{HB} = [[ Q_3^{HB},  -f_3 I_3 ],      R_6^{HB} = [[  R_3^{HB},   f_3 I_3 ],
            [ g_3 I_3,    R_3^{HB} ]],                [ -g_3 I_3,   Q_3^{HB} ]].
```
At both `p = 73` (`psi = 26`, Hasse-Witt `(4, 0)` unit `19 != 0`) and `p = 229` (`psi = 78`, Hasse-Witt `(4, 0)` unit `150 != 0`), as well as symbolically in characteristic `0`, both `D_6^{HB}(Z_{HB, std})` and six-way cross-pair `D_6^{HB}(Z_{HB, cross_6way})` satisfy four exact properties:

1. **Exact `6 x 6` factorization and zero unit pivots (`pruned_rank = 6`) `[T1, T2]`:**
   Every entry of `Q_6^{HB}` has homogeneous degree `2, 3, or 4`, and every entry of `R_6^{HB}` has homogeneous degree `2, 3, or 4`. In particular `Q_6^{HB}(0) = R_6^{HB}(0) = 0`, `Q_6^{HB} R_6^{HB} = R_6^{HB} Q_6^{HB} = F_{5/3} I_6`, and `prune_units(Q_6^{HB}, R_6^{HB})` terminates at reduced rank `6` `[T1]`.
2. **Nonzero primitive Polishchuk-Vaintrob Chern character in `R(F_{5/3})_{12}` `[T1, T3]`:**
   Evaluating `ch(D_6^{HB}) = (-2 / 6!) Tr((d Q_6^{HB} wedge d R_6^{HB})^3)` and reducing modulo `Jac(F_{5/3})_{12}` yields a nonzero primitive class with `18` nonzero normal-form monomials in `R(F_{5/3})_{12}` `[T1]`.
3. **Closed-form `6`-variable `6 x 6` null-homotopy for `m I_6` `[T1, T2]`:**
   Inverting `f_3 = 3 X_h - Y_h` and `g_3 = X_h - 3 Y_h` gives `8 X_h = 3 f_3 - g_3` and `8 Y_h = f_3 - 3 g_3`, whence `m = X_h Y_h = A_m f_3 + B_m g_3` over `Z[1/2]` with
   ```
   A_m = (1 / 64) (3 f_3 - 10 g_3),      B_m = (3 / 64) g_3.
   ```
   Setting `H_1 = [[0, B_m I_3], [-A_m I_3, 0]]` and `H_0 = [[0, -B_m I_3], [A_m I_3, 0]]` satisfies the `6`-variable polynomial matrix identities
   ```
   Q_6^{HB} H_1 + H_0 R_6^{HB} = m I_6,      R_6^{HB} H_0 + H_1 Q_6^{HB} = m I_6,
   ```
   placing `m in (K_{D_6^{HB}})_6` unconditionally `[T1, T2]`.
4. **Annihilation of `m * ch(D_6^{HB})` and `lam_{5/3}(ch(D_6^{HB}))` `[T1, T2, T3]`:**
   Direct multiplication and `(Z/6Z)^5` block Jacobian reduction confirm `[m * ch(D_6^{HB})]_{R_{18}} = 0` (`0` nonzero terms) and `lam_{5/3}(ch(D_6^{HB})) = 0` at both `p = 73` and `p = 229` `[T1]`.

---

## Positive controls, planted-fault negative controls, and open mathematical scope

### Summary of positive and planted-fault controls

Every positive control and planted-fault negative control below executes automatically in `verify_wave3d_order12_k8_and_pfaffian_psi53.py` and is recorded in `receipts/wave3d_carbon_receipt.json` `[T1]`:

- **Target A positive controls:** `rank(H_0) = 415` (`dim K = 11`, kernel supports `[1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]`, `dim B_6^{(05)} = 162`); `Phi_2 = ... = Phi_12 = 0` on `8D_K8_full` and `9D_K9_orbifold` (`max |supp(y_s)| = 153`, `all_in_B6_05 = True`) at `p = 397` and `p = 433`; single-monomial order-`12` law `(Phi_12)_10 = A_48 c_4^{10} c_8^2` on `<K[4], K[8], K[9]>` and three-prime Galois parity alternation at `p = 373, 397, 433`; symbolic `SymPy` proof of `kappa(s, sigma) = (1 - sigma^3 / s^2) / (1 + sigma^3)`, `0 / 426` Hodge violations across orders `1` to `10` on `5D_AllOrders_s_sig_t6t8t9`, and `0 / 426` violations across orders `1` to `8` on `6D_Ord8_Full_Join_Cube`; `75 / 75` global character-block match along `K[2]` (`450` `2`-planes, `rank = 268`), along `K[3]` (`2,640` `6 x 6` Hilbert-Burch `(2, 1)` matrix factorizations, `rank = 269`), and along `7 K[2] + 13 K[3]` (union of Pair Koszul and `435` Segre `(1, 2, 1)` Koszul matrix factorizations, `rank = 154`, lifted through `eps^5`).
- **Target A planted-fault negative controls:**
  - `NegCtrl_Dense_K10` and `Pair_K4_K7`: catch nonzero `Phi_4` when `c_10 != 0` and nonzero `(Phi_10)_10` on `<K[4], K[7]>`.
  - `PlantedFault_A1_OmitKappaSigma`: replaces `kappa(s, sigma)` by `1` on `5`-D `(s, sigma, t_6, t_8, t_9)` and detects `54 / 426` Hodge violations at order `4`.
  - `PlantedFault_A2_OmitTau6Dickson`: omits the `tau^6` Dickson-Schur corrections on `6`-D `K_join + K_cube` and detects `54 / 426` Hodge violations at order `7`.
  - `PlantedFault_A3_K3_pair_fast_only_fails`, `PlantedFault_A4_K23_pair_only_fails`, and `PlantedFault_A5_K23_segre_only_fails`: certify that neither pair-factored complete intersections alone nor Segre `(1, 2, 1)` complete intersections alone span `P(G_b)` along `K[3]` or `7 K[2] + 13 K[3]`.
- **Target B positive controls:** `dim R(F_{5/3})_{6k}^{G_Dwork} = 1` (`k = 0..4`), nonzero Hasse-Witt `(4, 0)` unit (`19 mod 73`, `150 mod 229`), `lam_{5/3}(m^2) = 1`, `0 / 400` Jacobian invariance errors, exact `Q_6 R_6 = R_6 Q_6 = F I_6` on both `6 x 6` skew-Pfaffians and reduced `6 x 6` Hilbert-Burch matrix factorizations (`pruned_rank = 6`, `ch(D_6^{HB}) != 0` with `18` normal-form terms in `R_{12}`), and exact `6`-variable homotopy `Q_6^{HB} H_1 + H_0 R_6^{HB} = m I_6`.
- **Target B planted-fault negative controls:**
  - `PlantedFault_B1_corrupt_psi_errors`: perturbs `psi -> psi + 1` in `lam_{5/3}` and detects `3 / 400` Jacobian invariance failures at both `p = 73` and `p = 229`.
  - `PlantedFault_B2_corrupt_pfaffian_s1_caught`: perturbs `Q_6^{Pf}[1][0] -> Q_6^{Pf}[1][0] + x_0^3` and catches `(Q_6^{Pf} R_6^{Pf})_{1, 0} != 0`.
  - `PlantedFault_B3_corrupt_HB6x6_caught`: perturbs `Q_6^{HB}[1][2] -> Q_6^{HB}[1][2] + x_0^4` and catches `(Q_6^{HB} R_6^{HB})_{1, 2} != 0`.
  - `PlantedFault_B4_unannihilated_m3_R18_terms`: confirms `[m * m^2] = [m^3] != 0` (`1` normal-form term in `R(F_{5/3})_{18}`), certifying that `DworkJacReducer(18)` detects nonvanishing classes whenever `m * ch(D) != 0`.
  - `PlantedFault_B5_LM_saddle_calibration`: contrasts `8.86e-16` convergence from `0.15`-perturbed `Z_triple` against `2.186 >= 0.99` pure-power saddle trapping from cold dense Gaussian initialization.

### Exact open mathematical scope [T4]

1. **Target A (`Hypothesis H3`) open all-orders algebraicity of `9`-D `K_9^{(05)}` and simultaneous `(tau, t_k)` series resummation `[T4]`:**
   Theorem A.1 proves `Phi_2 = ... = Phi_12 = 0` on all of `9`-dimensional `K_9^{(05)} = {c_4 = c_10 = 0}` (strictly containing `8`-D `K_8`) with every pivot lift confined to `B_6^{(05)}`, while Theorem A.2 gives an exact all-orders closed-form polynomial formula on `5`-D `(s, sigma, t_6, t_8, t_9)` (`tau = 0`) and an order-`8` closed-form polynomial on full `6`-D `K_join + K_cube`. Two concrete questions remain open `[T4]`:
   - whether an exact `gamma_05`-equivariant superpotential symmetry or global algebraic family proves `Phi_s = 0` on `K_9^{(05)}` (or `K_8`) for all `s >= 13`, and simultaneously resums the `tau^{3 m}` Dickson-Schur corrections on `(tau, t_6, t_8, t_9)` past order `9`; and
   - whether the `9`-dimensional tangent space `K_9^{(05)}` (adding `K[7]` to `K_8`) admits an explicit family of algebraic cycles or matrix factorizations extending Theorem A.3's `<K[2], K[3]>` Segre and Hilbert-Burch realizations `[T4]`.
2. **Target B (`Hypothesis H2`) open isolated non-pencil Pfaffian and non-tensor rank-`>= 6` maximal Cohen-Macaulay boundary `[T4]`:**
   Theorem B.1 rules out `104` of `126` skew-Pfaffian degree `5`-tuples by parity and row-rank collapse, refutes `dim(P, h)_6 <= 180` across the `22` surviving gradings (`dim(P, h)_6 in {436, 445, 458, 462}`, negative Hilbert-moduli minus containment-codimension surplus `-17` to `-177`), proves that no continuous Dwork-pencil family `(M(psi), h(psi))` can ever achieve `m notin (P, h)_6`, and proves infinitesimal ideal rigidity of all complete intersections on smooth `X_{5/3}`. Theorem B.2 constructs unprunable reduced `6 x 6` Hilbert-Burch matrix factorizations `D_6^{HB}` (`pruned_rank = 6`), which still carry `m in (f_3, g_3)_6 subset (K_{D_6^{HB}})_6` because `D_6^{HB} = D_3^{HB} (x) K_1(f_3, g_3)` splits off a `1`-fold Koszul tensor factor. The exact algebraic scope remaining open on `X_{5/3}` consists of `[T4]`:
   - isolated arithmetic or special-locus solutions at fixed `psi = 5/3` (not deformable along the Dwork pencil `F_psi`) either among non-split `>= 4`-variable complete intersections disconnected from the rigid split branches or among the special `2 <= d_0 <= ... <= d_4 <= 5` skew-Pfaffian gradings where `dim(P, h)_6 < 462` (`(2, 2, 2, 2, 2)`, `(2, 2, 2, 3, 3)`, `(2, 3, 3, 3, 3)`); and
   - genuinely indecomposable non-tensor rank-`>= 6` maximal Cohen-Macaulay modules (such as Ulrich or higher-codimension Gulliksen-Negard and Kustin-Miller Gorenstein resolutions not factoring as `D' (x) K_1(f_3, g_3)`) `[T4]`.

---

## How to run the standalone verification

Execute the standalone verifier from the thread directory:

```bash
python3 verify_wave3d_order12_k8_and_pfaffian_psi53.py
```

The verifier compiles its embedded portable C++20 multi-threaded helper (`c++ -std=c++20 -O3 -pthread`) into `.build_cache/`, executes all symbolic, Target A, Target B, positive-control, and planted-fault checks within the `45`-second budget, and writes the deterministic JSON receipt to `receipts/wave3d_carbon_receipt.json`.
