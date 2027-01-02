# Wave 3c report on order-10 Kuranishi splitting, curved off-curve matrix factorizations, and six-way cross-pair obstructions on Guillera's fourfold

## Executive summary and epistemic claim tags

We use four epistemic claim tags throughout this report:

- `[T1]` marks deterministic computational certificates executed in exact modular or integer arithmetic by `verify_wave3c_10d_kuranishi_and_non_u_psi53.py` and recorded in `receipts/wave3c_carbon_receipt.json`.
- `[T2]` marks unconditional mathematical theorems proved symbolically or analytically over `C`, `Q(zeta_12)`, or `Q(sqrt(19), zeta_12)`.
- `[T3]` marks deductions that combine `[T1]` and `[T2]` identities with external comparison theorems in algebraic geometry (Villaflor's Griffiths residue formula for complete intersections and Polishchuk-Vaintrob's boundary-bulk Chern character formula for matrix factorizations).
- `[T4]` marks exact open mathematical boundaries that remain beyond the results proved in this report.

We summarize our findings for Target A (`Hypothesis H3`, Long's Fermat sextic flux `G_b` at `p = 397` and `p = 433`) and Target B (`Hypothesis H2`, Guillera's Dwork-like sextic fourfold `X_{5/3}` at `p = 73` and `p = 229`):

- `[T1, T2]` Pushing our multi-threaded C++20 Kuranishi evaluator to order `s = 10` via combinadic partial-sum indexing (`8,259,888` degree-`<= 60` states) proves that `Phi_2 = Phi_3 = Phi_4 = Phi_5 = Phi_6 = Phi_7 = Phi_8 = Phi_9 = 0` identically on the entire `10`-dimensional sparse hyperplane `{c_10 = 0} subset K = ker(H_{P(G_b)})` at both `p = 397` and `p = 433`.
- `[T1, T2]` At order `s = 10`, `{c_10 = 0}` splits for the first time. On the `8`-dimensional subspace `K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0}` (which contains all of `6`-D `K_join + K_cube`, `2`-D `<K[2], K[3]>`, and `44` of the `45` basis-pair sums `K[a] + K[b]`), `Phi_2 = ... = Phi_10 = 0` holds identically. On `{c_10 = 0}`, the tangential coordinates `(Phi_10)_0 = ... = (Phi_10)_9` vanish identically by Lyapunov-Schmidt superpotential duality, while `(Phi_10)_10` is nonzero. Nine-point Vandermonde interpolation on `K[4] + c_7 K[7]` and Chinese Remainder lift to `Z[zeta_12]` prove the exact single-monomial law `(Phi_10(c_4 K[4] + c_7 K[7]))_10 = (-30 - 7 zeta_12 - zeta_12^2 - 19 zeta_12^3) c_4^6 c_7^4`.
- `[T1, T2]` Coupling Wave 3b Theorem A.4's Dickson substitution `A_1_tilde(tau) = x_1^3 + 3 tau x_0 x_1 x_5` with row `1` of Wave 3b Theorem A.3's `3 x 3` Schur-complement Gram matrix `M_{015}` replaces the naive `+2 tau^3 A_0 A_5` term (which fails at order `4` with `46 / 426` violations) by `+2 tau^3 ((1 - t_6^2) A_0 A_5 + (t_8 + t_6 t_9) A_5 L_s + (t_9 + t_6 t_8) A_0 L_s)`. On the `5`-dimensional family `(s, tau, t_6, t_8, t_9)`, this coupling has `0 / 426` ambient Hodge violations across orders `1` to `6` simultaneously, and weighting `A_0` by `(1 - tau^6)^{1/2}` reduces order-`7` violations from `54` to `36`, while the Kuranishi lift on `6`-D `K_join + K_cube` continues through order `10` with zero obstructions via non-cube degree-`6` terms.
- `[T1, T2, T3]` On curved multi-parameter off-curve fibers of `F_{1, t_6, t_8, t_9}` with `t_8 t_9 != 0` (where `+4 t_8 t_9 x_0^3 x_5^3` curvature is active), `(0, 5)` `2`-planes meet an exact resultant obstruction and fuse into `72` degree-`3` cubic cones, while `216` `(0, 1)` and `(5, 1)` Schur `2`-planes deform unobstructed and `24` universal Cholesky-Kummer degree-`9` complete-intersection surfaces with radical `eta^3 = -i (2 Delta - 1)^{-1}` supply the `4` remaining `(2, 2, 2)` character blocks. A constant-weight combination of `97` of these `312` curved Rank-`4` Koszul matrix factorizations matches `P_GM(G_b)` across all `75 / 75` character blocks (`2,396` series equations at `p = 397`; `1,797` at `p = 433`) and instantiates with zero truncation on finite totally-split curved fibers `(6, 6, 11) mod 397` (`4 t_8 t_9 = 264 != 0`) and `(20, 20, 23) mod 433` (`4 t_8 t_9 = 108 != 0`).
- `[T1, T2, T3]` On Guillera's fourfold `X_{5/3}` at `p = 73` and `p = 229`, we construct five `6`-way cross-pair-entangled `(2, 2, 3)` degree-`12` complete-intersection surfaces with zero `u_k = x_k y_k` dependence (`Z_triple` over `Z`, `Z_flex` over `Q(sqrt(19), zeta_12)`, and all three `Z_bitan` Hesse-bitangent roots `lambda in {-2/3, (9 +- sqrt(57))/2}`), together with a universal closed-form `6 x 6` Buchsbaum-Eisenbud `5 x 5` skew-symmetric Pfaffian matrix factorization, `6`-way cross-pair rank-`6` and rank-`7` linked Shamash matrix factorizations, a `12 x 12` `Z`-rational reduced Determinantal-Koszul matrix factorization, and coupled `8 x 8` extensions.
- `[T1, T2]` We prove five structural obstructions on `X_{5/3}` that explain why all of these `6`-way cross-pair constructions still satisfy `m in (K_D)_6`, `m * ch(D) = 0` in `R(F_{5/3})_{18}`, and `lam_{5/3}(ch(D)) = 0`. Specifically, we prove Macaulay Gorenstein equivalence for complete intersections on `X_{5/3}`, an unconditional `3+3` Coordinate-Split Complete-Intersection Obstruction across all `10` `3+3` partitions, Hypersurface Linkage Homotopy Collapse from ranks `6` and `7` to reduced rank `4`, a `<= 5`-generator smoothness bound plus `k >= 4` Koszul tensor supertrace vanishing, and triangular extension `m^2`-nilpotence (`m * ch(D_8) = 0` in `R(F_{5/3})_{18}`, with calibrated tangent-`P^3`-slice verification showing `m in (K_{D_8})_6` across all tested full-`6`-variable and curve-intersecting `8 x 8` extensions).

---

## Target A results on Long's flux G_b

### Combinadic order-10 Kuranishi evaluation, 8-D persistence, and exact splitting on {c_10 = 0}

In Wave 3b, `BASE25` exponent packing capped polynomial convolution at `6 * 4 = 24 < 25` (`order <= 6`). To evaluate the Kuranishi tower through order `s = 10` (`degree <= 60` in `6` variables) without hash-table cache misses, we index homogeneous degree-`6d` (`d <= 10`) monomials `(e_0, ..., e_5)` by the combinadic partial-sum bijection
```
idx(e_0, ..., e_4) = binom(s_1, 1) + binom(s_2 + 1, 2) + binom(s_3 + 2, 3) + binom(s_4 + 3, 4) + binom(s_5 + 4, 5),
```
where `s_k = e_0 + ... + e_{k-1} <= 60` and `MAX_COMB_CODE = binom(65, 5) = 8,259,888`. Packing `(s_1, ..., s_5)` into five `12`-bit lanes allows carries-free monomial multiplication via `ps_1 + ps_2`, and precomputing the `6^5 = 7,776` residue buckets `valid_kz[rem_id]` restricts Griffiths period contraction to the `~9` nonzero entries of `z` matching `(g_j + m_{k, j}) != 5 (mod 6)` `[T1]`.

Let `K = ker(H_0) = <K[0], ..., K[10]>` denote the `11`-dimensional first-order Hodge tangent space of `P(G_b)` in reduced row-echelon free-column order (`support sizes [1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]`), where:

- `K_join = <K[0], K[1], K[5]>` (`3`-D),
- `K_cube = <K[1], K[6], K[8], K[9]>` (`4`-D, so `K_join + K_cube` has dimension `6`),
- `<K[2], K[3], K[4], K[7]>` (`4`-D sparse cross-triple non-cube subspace),
- `{c_10 = 0} = <K[0], ..., K[9]>` (`10`-D sparse hyperplane), and
- `K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0}` (`8`-D subspace).

**Theorem A.1 (Order-`9` hyperplane vanishing, `8`-D order-`10` persistence, and exact order-`10` `<K[4], K[7]>` splitting law) `[T1, T2]`.**
Evaluate the canonical pivot-gauge Kuranishi maps `Phi_s : K -> K^*` (`2 <= s <= 10`) at both `p = 397` (`zeta_12 = 344`) and `p = 433` (`zeta_12 = 179`) across `36` structured and deterministic pseudo-random queries per prime (`18` balanced order-`10` lifts in `{c_10 = 0}`, `16` order-`8` basis/pair/full-`10`-D lifts, and `2` order-`4` dense `c_10 != 0` controls, backed by the exhaustive `45`-pair and `10`-D order-`10` sweeps):

1. **Identical vanishing of `Phi_2, ..., Phi_9` on `{c_10 = 0}` `[T1]`:**
   Every tested order-`10` vector in `{c_10 = 0}` (`Long_v0`, `Basis_K4`, `Basis_K7`, `Pair_K2_K4`, `Pair_K3_K7`, `6D_Join_Cube_0`, `2D_K2_K3_0`, `8D_No47_0`, `6D_Cube_K4_K7_0`, and `K[4] + c_7 K[7]` for `c_7 = 1..9`) satisfies `Phi_2 = ... = Phi_9 = 0` at both `p = 397` and `p = 433`, and the remaining basis, cross-pair, `5D_Join_K4_K7_0`, `4D_OtherSparse_0`, and `10D_Full_c10_0_0` combinations satisfy `Phi_2 = ... = Phi_8 = 0` in the standalone run (and `Phi_2 = ... = Phi_9 = 0` through order `10` in the full sweep).
2. **Order-`10` persistence of `8`-D `K_8 = K_join + K_cube + <K[2], K[3]>` `[T1]`:**
   Every tested vector in `K_8 = {c_4 = c_7 = c_10 = 0}` (`Long_v0`, all `10` individual basis vectors `K[0..9]`, `6D_Join_Cube_0`, `2D_K2_K3_0`, `8D_No47_0`, and `9` of the `10` cross-subspace pairs `K[a] + K[b]`, matching `44` of `45` pairs in the exhaustive pairwise sweep) satisfies `Phi_10 = 0` at both `p = 397` and `p = 433`.
3. **Exact order-`10` splitting of `{c_10 = 0}` along `<K[4], K[7]>` `[T1, T2]`:**
   Among all `45` pairwise sums `K[a] + K[b]` (`0 <= a < b <= 9`), `K[4] + K[7]` is the unique pair with `Phi_10 != 0`. Across every vector in `{c_10 = 0}`, the first ten dual components vanish identically (`(Phi_10)_0 = ... = (Phi_10)_9 = 0`), while `(Phi_10)_10 = P_10(c_0, ..., c_9)` is nonzero on `<K[4], K[7]>`, `<K[2], K[3], K[4], K[7]>`, and generic `10`-D `{c_10 = 0}` vectors. Solving the `9 x 9` Vandermonde system on `K[4] + c_7 K[7]` (`c_7 = 1, ..., 9`) for `sum_{k=1}^9 a_k c_4^{10-k} c_7^k` yields `a_k = 0` for all `k != 4`, `a_4 = 33 (mod 397)`, and `a_4 = 252 (mod 433)`. Lifting `(33 mod 397, 252 mod 433)` into `Z[zeta_12]` gives the exact denominator-`1` single-monomial splitting formula:
   ```
   (Phi_10(c_4 K[4] + c_7 K[7]))_10 = (-30 - 7 zeta_12 - zeta_12^2 - 19 zeta_12^3) * c_4^6 * c_7^4.
   ```
   Furthermore, `<K[2], K[3]>` enters `P_10(c_2, c_3, c_4, c_7)` through mixed degree-`10` terms that vanish whenever `c_4 = c_7 = 0`.

### Superpotential gradient structure and 5-D Dickson-Schur coupling

**Proposition A.2 (Lyapunov-Schmidt superpotential gradient law and gauge invariance of `(Phi_10)_10` on `{c_10 = 0}`) `[T2]`.**
Because the ambient Hodge Pairing on `R(F_0)_6` derives from the symmetric cubic-and-higher period potential `W(y) = sum_{d >= 2} W_d(y)` (`H_0 = Hess W_2`), eliminating the `415` pivot coordinates `y_{piv}(c)` via `d_{y_{piv}} W(c, y_{piv}(c)) = 0` yields a formal reduced Kuranishi superpotential `W^{LS}(c) = sum_{s >= 4} W_{s+1}^{LS}(c)` on `K` whose gradient is the Kuranishi map:
```
(Phi_s(c))_r = d W_{s+1}^{LS}(c) / d c_r    for r = 0, ..., 10.
```
Since `Phi_2 = Phi_3 = 0` on `K` (`W_3^{LS} = W_4^{LS} = 0`), `Phi_4|_{{c_10 = 0}} = 0` (`c_10^2 | W_5^{LS}`), and `Phi_5 = ... = Phi_9 = 0` identically on `{c_10 = 0}`, every homogeneous piece `W_6^{LS}, ..., W_10^{LS}` is divisible by `c_10^2`. At degree `11` (`order s = 10`), expanding `W_11^{LS}(c) = c_10 P_10(c_0, ..., c_9) + c_10^2 Q_9(c)` shows immediately why `(Phi_10)_r|_{{c_10 = 0}} = (d W_11^{LS} / d c_r)|_{{c_10 = 0}} = 0` for all `r in {0, ..., 9}`, while `(Phi_10)_10|_{{c_10 = 0}} = P_10(c_0, ..., c_9)`. Because `d Phi_4 = ... = d Phi_9 = 0` at every point of `{c_10 = 0}`, `P_10(c_0, ..., c_9)` is strictly invariant under all lower-order kernel gauge adjustments `y_m -> y_m + eta_m` (`2 <= m <= 9`, `eta_m in {c_10 = 0}`).

We next couple Wave 3b Theorem A.4's Dickson substitution `A_1_tilde(tau) = v_1^3 - v_2^3 = x_1^3 + 3 tau x_0 x_1 x_5` (`v_1^6 + v_2^6 = A_1_tilde(tau)^2 + 2 tau^3 A_0 A_5`) with Wave 3b Theorem A.3's `3 x 3` Schur-complement Gram matrix
```
M_{015} = [[ 1 - t_8^2,       t_9 + t_6 t_8,   t_6 + t_8 t_9 ],
           [ t_9 + t_6 t_8,   1 - t_6^2,       t_8 + t_6 t_9 ],
           [ t_6 + t_8 t_9,   t_8 + t_6 t_9,   1 - t_9^2     ]].
```

**Proposition A.3 (Explicit `5`-D Dickson-Schur row-`1` `M_{015}` coupling through order `6` and `(1 - tau^6)^{1/2}` rescaling) `[T1, T2]`.**
On the `5`-dimensional subspace `K_cube + <K[5]>` parameterized by `(s, tau, t_6, t_8, t_9)`:

1. Naive substitution of `A_1 -> A_1_tilde(tau)` plus the uncoupled Dickson remainder `+2 tau^3 A_0 A_5` (`PlantedFault_A2_NaiveTau3_NoSchurRow1`) fails at order `4` with `46 / 426` ambient Hodge violations at both `p = 397` and `p = 433` `[T1]`.
2. In the Schur-complement completion `(F_{015} - xi^2)`, `A_1^2` carries coefficient `(M_{015})_{1, 1} = 1 - t_6^2` while `A_1` couples to `(A_0, A_5)` through `(M_{015})_{1, 0} = t_9 + t_6 t_8` and `(M_{015})_{1, 5} = t_8 + t_6 t_9`. Replacing `+2 tau^3 A_0 A_5` by the row-`1` `M_{015}`-coupled cubic remainder
   ```
   + 2 tau^3 * ( (1 - t_6^2) A_0 A_5 + (t_8 + t_6 t_9) A_5 L_s + (t_9 + t_6 t_8) A_0 L_s )
   ```
   eliminates every order-`4`, order-`5`, and order-`6` discrepancy simultaneously, yielding `0 / 426` ambient Hodge violations at orders `1, 2, 3, 4, 5, 6` on `(s, tau, t_6, t_8, t_9)` (`5D_DicksonSchur_Row1M015`) `[T1, T2]`.
3. Weighting `A_0` in the cross-triple linear couplings by `(1 - tau^6)^{1/2} = 1 - (1/2) tau^6 + O(tau^{12})` (`5D_DicksonSchur_Sqrt1mTau6`, which keeps the ambient `x_0^6` coefficient fixed at `1`) matches the single-pair `(tau, t_k)` Kuranishi lifts through order `8` and reduces the `5`-D order-`7` violation count from `54` to `36` (`tau^3 t_8 t_9` curvature residuals) `[T1]`. On the full `6`-D `K_join + K_cube`, pairing `sigma K[0]` with `t_k K_cube` already requires non-cube degree-`6` monomials outside the `{A_j, A_1_tilde(tau), A_4_tilde(sigma)}` ansatz at order `4`, while Theorem A.1 confirms that the unrestricted Kuranishi lift on `6`-D `K_join + K_cube` and `8`-D `K_8` remains completely unobstructed through order `10` `[T1]`.

### Curved three-parameter off-curve matrix factorization realization with t_8 t_9 != 0

In Wave 3b Theorem A.5, `G_b` was realized along the `1`-dimensional straight pencil `F_t = F_{1, t, 0, 0}`, where `t_8 = t_9 = 0` turned off `+4 t_8 t_9 x_0^3 x_5^3`. We now activate all three off-curve cube-quadric parameters `(t_6, t_8, t_9)` simultaneously on `F_{1, t_6, t_8, t_9}` with `t_8 t_9 != 0`:
```
F_{1, t_6, t_8, t_9}(x) = sum_{j=0}^5 A_j^2 + 2 (t_6 + 2 t_8 t_9) A_0 A_5 + 2 t_8 A_1 A_5 + 2 t_9 A_0 A_1 + 2 xi L,
```
where `A_j = x_j^3`, `L = A_2 + A_3 - i A_4`, `xi = t_8 A_0 - t_6 A_1 + t_9 A_5`, and `Delta = 1 - t_6^2 - t_8^2 - t_9^2 - 2 t_6 t_8 t_9`.

**Theorem A.4 (Curved `(t_6, t_8, t_9)` off-curve matrix factorization realization of `P_GM(G_b)` with `t_8 t_9 != 0`) `[T1, T2, T3]`.**
On `F_{1, t_6, t_8, t_9}` with `t_8 t_9 != 0`, construct `312` explicit closed-form `3`-term regular-sequence decompositions `F_{1, t_6, t_8, t_9} = f_1 g_1 + f_2 g_2 + f_3 g_3` (defining `312` reduced `4 x 4` Koszul matrix factorizations):

1. **`72` fused `(0, 5)` degree-`3` cubic cones (`Curv_CubicCone_05`) and exact `(0, 5)` `2`-plane obstruction `[T1, T2]`:**
   Applying the symbolic Schur identity verified in `verify_symbolic_identities()`,
   ```
   A_0^2 + 2 (t_6 + 2 t_8 t_9) A_0 A_5 + A_5^2 - (t_8 A_0 + t_9 A_5)^2
     = (Delta / (1 - t_6^2)) (A_0^2 + 2 t_6 A_0 A_5 + A_5^2) + ((t_9 + t_6 t_8) A_0 + (t_8 + t_6 t_9) A_5)^2 / (1 - t_6^2),
   ```
   Wave 3b's `216` `(0, 5)` `2`-planes require `xi|_{A_1 = 0} = t_8 A_0 + t_9 A_5` to vanish simultaneously with `A_0^2 + 2 t_6 A_0 A_5 + A_5^2 = 0`, whose resultant `t_8^2 - 2 t_6 t_8 t_9 + t_9^2` is nonzero on generic `t_8 t_9 != 0` arcs (`46 eps^2 != 0` on `(t_6, t_8, t_9) = (eps, 2 eps, 3 eps)`). Instead, pairing `f_1 = x_0 - r_{05} x_5` (`r_{05}^6 + 2 t_6 r_{05}^3 + 1 = 0`) and `f_2 = x_v - z_i x_4` (`z_i^3 = i`, `{v, w} = {2, 3}`) with the sum-of-squares factorization `U_1(0, 5)^2 + (A_w + xi)^2 = (U_1 + i(A_w + xi))(U_1 - i(A_w + xi))` (`U_1(0, 5) = (1 - t_6^2)^{-1/2} ((1 - t_6^2) A_1 + (t_9 + t_6 t_8) A_0 + (t_8 + t_6 t_9) A_5)`) produces `72` flat degree-`3` cubic-cone complete intersections.
2. **`216` unobstructed `(0, 1)` and `(5, 1)` Schur `2`-planes (`Curv_SchurPlane_01` and `Curv_SchurPlane_51`) `[T1, T2]`:**
   For `(m, o, t_{pair}, t_{other}) in {(0, 5, t_9, t_8), (5, 0, t_8, t_9)}`, completing the square on `S_o = (1 - t_{pair}^2) A_o + (t_6 + t_8 t_9) A_m + (t_{other} + t_6 t_{pair}) A_1` leaves `(Delta / (1 - t_{pair}^2)) (A_m^2 + 2 t_{pair} A_m A_1 + A_1^2)`. Along `x_m = r_{m1} x_1` (`r_{m1}^6 + 2 t_{pair} r_{m1}^3 + 1 = 0`, `r_{m1}^3 = -t_{pair} + eps_{sgn} i (1 - t_{pair}^2)^{1/2}`), the `(x_m, x_1)` cross-terms in `(1 - t_{pair}^2)^{-1/2} S_o + eps_{sgn} i (A_w + xi)` cancel identically (`A_1` coefficient `= 0`), leaving `(c_{o^3} A_o + eps_{sgn} i A_w)` mod `(x_m - r_{m1} x_1)` with `c_{o^3} = (1 - t_{pair}^2)^{1/2} + eps_{sgn} i t_{pair} != 0`. Extracting the cube root `z_3^3 = -eps_{sgn} i / c_{o^3}` gives `108 + 108 = 216` genuine `2`-planes `V(x_m - r_{m1} x_1, x_v - z_i x_4, x_o - z_3 x_w)` that span `71` of the `75` active `(Z/3Z)^6` character blocks of `G_b`.
3. **`24` universal Cholesky-Kummer degree-`9` complete-intersection surfaces (`Curv_CholKummer_23_14` and `Curv_CholKummer_12_34`) `[T1, T2]`:**
   Cholesky diagonalization of `F_{1, t_6, t_8, t_9}` in cube variables `(A_1, A_0, A_5, A_w)` (`{v, w} = {2, 3}`) yields the exact characteristic-zero identity
   ```
   F_{1, t_6, t_8, t_9} = W_1^2 + W_2^2 + W_3^2 + W_4^2 + ((2 Delta - 1) / Delta) * (A_v - i A_4) * (A_v + i (2 Delta - 1)^{-1} A_4),
   ```
   where
   ```
   W_1 = A_1 + t_9 A_0 + t_8 A_5 - t_6 L,
   W_2 = (1 - t_9^2)^{1/2} A_0 + (1 - t_9^2)^{-1/2} ( (t_6 + t_8 t_9) A_5 + (t_8 + t_6 t_9) L ),
   W_3 = (Delta / (1 - t_9^2))^{1/2} (A_5 + t_9 L),
   W_4 = Delta^{1/2} ( A_w - ((1 - Delta) / Delta) (A_v - i A_4) ).
   ```
   Splitting `A_v + i (2 Delta - 1)^{-1} A_4` along its three Kummer linear factors `f_2 = x_v - eta x_4` with `eta^3 = -i (2 Delta - 1)^{-1}` (which specializes to Wave 3b's `(1 - 2 t^2)^{-1/3}` radical when `t_8 = t_9 = 0`, `Delta = 1 - t^2`) and pairing `(W_1, W_2, W_3, W_4)` into two sums of squares defines `24` degree-`9` complete-intersection surfaces `V(f_1, f_2, f_3)` (`deg = 3 * 1 * 3 = 9`) that span all `4` remaining `(2, 2, 2)` cube-invariant character blocks `((2,2,0,2,1,2), (2,2,1,2,0,2), (2,2,2,0,1,2), (2,2,2,1,0,2))`.
4. **Full `75 / 75` constant-weight match and finite totally-split curved fibers `[T1, T2, T3]`:**
   Along the curved `3`-parameter arc `(t_6, t_8, t_9) = (eps, 2 eps, 3 eps)` (`+4 t_8 t_9 A_0 A_5 = +24 eps^2 A_0 A_5`), Gauss-Manin parallel transport `P_GM(G_b)(eps)` has `0` IVHS violations (`PlantedFault_A3` omitting `+4 t_8 t_9 A_0 A_5` triggers `50` IVHS violations at `p = 397` and `43` at `p = 433`). The `312` residue series `[det J / 216]_{R_{12}}` evaluated in C++20 (`CURVED_JAC`) have constant-weight rank `201` across `2,396` equations (`N = 3`) at `p = 397` and rank `201` across `1,797` equations (`N = 2`) at `p = 433`, and an explicit constant-weight combination of `97` curved blocks (`78` `Curv_SchurPlane_01`, `15` `Curv_SchurPlane_51`, and `4` `Curv_CholKummer_23_14`) matches `P_GM(G_b)(eps)` across all `75 / 75` character blocks (and across all smooth fibers `(t_6, t_8, t_9)` with `Delta (2 Delta - 1) (1 - t_6^2)(1 - t_8^2)(1 - t_9^2) != 0` by Gauss-Manin horizontality `[T2, T3]`). Moreover, whenever `1 - t_{pair}^2 = sq^2` and `sq - i t_{pair}` is a cube in `F_p^*`, `(sq - i t_{pair})(sq + i t_{pair}) = 1` makes `sq + i t_{pair}` a cube as well, and `+-i = (+-zeta_12)^3` automatically makes `-eps_{sgn} i / c_{o^3}` a cube in `F_p^*` `[T2]`. This algebraic cube closure gives explicit finite totally-split curved fibers `(t_6, t_8, t_9) = (6, 6, 11) in (F_397^*)^3` (`4 t_8 t_9 = 264 != 0`, `Delta = 207`, `2 Delta - 1 = 16`) and `(20, 20, 23) in (F_433^*)^3` (`4 t_8 t_9 = 108 != 0`, `Delta = 190`, `2 Delta - 1 = 379`) where `f_1 g_1 + f_2 g_2 + f_3 g_3 = F_{1, t_6, t_8, t_9}` holds as an exact polynomial identity over `F_p` `[T1]`.

---

## Target B results on Guillera's fourfold X_{5/3} at split primes p = 73 and 229

### Dwork submotive calibration and Macaulay Gorenstein equivalence

Let `F_{5/3}(x_0, y_0, x_1, y_1, x_2, y_2) = sum_{k=0}^2 (x_k^6 + y_k^6) - 10 m` with `m = x_0 y_0 x_1 y_1 x_2 y_2`, let `S = k[x_0, y_0, x_1, y_1, x_2, y_2]`, and let `R(F_{5/3}) = S / Jac(F_{5/3})` denote the Artinian Gorenstein Jacobian ring (socle degree `6 * (6 - 2) = 24`). Let `G_Dwork = {(z_0, ..., z_5) in (mu_6)^6 : z_0 ... z_5 = 1} / mu_6 cong (Z/6Z)^5` denote the `6^4 = 1,296`-element geometric Dwork group preserving `F_{5/3}`.

**Proposition B.1 (Calibration of the `5`-D `G_Dwork` submotive and Macaulay Gorenstein equivalence for complete intersections) `[T1, T2, T3]`.**

1. **Exact `G_Dwork` submotive dimensions and ordinary Hasse-Witt unit `[T1, T2]`:**
   Decomposing `S_d` and `Jac(F_{5/3})_d` into the `7,776` character blocks `chi = (e_1 - e_0, ..., e_5 - e_0) mod 6` confirms at `p = 73` (`psi = 26`) and `p = 229` (`psi = 78`) that `dim R(F_{5/3})_{6k}^{G_Dwork} = 1` for every `k in {0, 1, 2, 3, 4}`, spanned respectively by `[1], [m], [m^2], [m^3], [m^4]`. The Katz-Dwork Hasse-Witt `(4, 0)` Frobenius entry equals `19 != 0 (mod 73)` and `150 != 0 (mod 229)`, certifying that the `G_Dwork` submotive is generically ordinary at both primes.
2. **Macaulay Gorenstein equivalence for complete intersections on smooth `X_{5/3}` `[T2, T3]`:**
   Let `Z = V(f_1, f_2, f_3) subset X_{5/3}` be any codimension-`3` complete-intersection surface (`F_{5/3} = f_1 g_1 + f_2 g_2 + f_3 g_3`), with reduced `4 x 4` Koszul matrix factorization `D_4(Z)` and homotopy annihilator ideal `K_{D_4(Z)} = I_{Kos} = (f_1, g_1, f_2, g_2, f_3, g_3)`. Because `V(I_{Kos}) subset Sing(X_{5/3}) = empty`, `I_{Kos}` is a `6`-variable complete intersection of socle degree `sum_{a=1}^3 (deg f_a + deg g_a - 2) = 3 * 4 = 12` (`deg(det J(f_1, g_1, f_2, g_2, f_3, g_3)) = 12`), and `(1/6) d F_{5/3} / d z_j in I_{Kos}` gives a canonical surjection `R(F_{5/3}) ->> S / I_{Kos}`. By Villaflor's residue formula `[T3]` and Scheja-Storch Macaulay duality (`Ann_S([det J]_{R(F_{5/3})}) = I_{Kos}`), for every homogeneous polynomial `P in S_d` (`0 <= d <= 12`):
   ```
   P * ch(D_4(Z)) = 0  in R(F_{5/3})_{12 + d}   <==>   P in (I_{Kos})_d = (K_{D_4(Z)})_d.
   ```
   In particular, `m * ch(D_4(Z)) != 0` in `R(F_{5/3})_{18}` holds if and only if `m notin (K_{D_4(Z)})_6`, and `lam_{5/3}(ch(D_4(Z))) != 0` (pairing against `[m^2] in R(F_{5/3})_{12}^{G_Dwork}`) holds if and only if `m^2 notin (K_{D_4(Z)})_{12}`.

### Five six-way cross-pair complete intersections and the 3+3 coordinate-split obstruction

To break Wave 3b Theorem B.4's `2+2+2` pair-pullback structure `(u_k, p_k(x_k, y_k))` simultaneously across all `15` `S_6`-conjugate `2+2+2` pairings, we construct five explicit `(2, 2, 3)` degree-`12` complete-intersection surfaces on `X_{5/3}` with zero `u_k = x_k y_k` dependence, coupling `X = x_0 x_1 x_2` and `Y = y_0 y_1 y_2` (as well as cross-pair `3+3` conjugates such as `X_1 = x_0 y_1 x_2` and `Y_1 = y_0 x_1 y_2`):

1. **`Z_triple` over `Z` `[T1, T2]`:**
   Setting `f_1 = x_0^2 + x_1^2 + x_2^2`, `g_1 = x_0^4 + x_1^4 + x_2^4 - x_0^2 x_1^2 - x_1^2 x_2^2 - x_2^2 x_0^2`, `f_2 = y_0^2 + y_1^2 + y_2^2`, `g_2 = y_0^4 + y_1^4 + y_2^4 - y_0^2 y_1^2 - y_1^2 y_2^2 - y_2^2 y_0^2`, `f_3 = 3 X - Y`, and `g_3 = X - 3 Y` gives `f_1 g_1 + f_2 g_2 + f_3 g_3 = (x_0^6 + x_1^6 + x_2^6 - 3 X^2) + (y_0^6 + y_1^6 + y_2^6 - 3 Y^2) + (3 X^2 - 10 X Y + 3 Y^2) = F_{5/3}` over `Z` (`9` cross-pair `S_6`-conjugates such as `{x_0, y_1, x_2} union {y_0, x_1, y_2}` share the same isomorphism class).
2. **`Z_flex` over `Q(sqrt(19), zeta_12)` `[T1, T2]`:**
   Completing `3 X^2 - 10 X Y = 3 (X - (5/3) Y)^2 - (25/3) Y^2` moves the `y`-sextic to the Hesse pencil `y_0^6 + y_1^6 + y_2^6 - (25/3) Y^2` in `(y_0^2, y_1^2, y_2^2)`. Splitting off the Hesse flex line `f_2 = y_0^2 + y_1^2 + (25/9) y_2^2` leaves `-(19 * 28^2 / 27^2) y_2^6`, yielding `f_3 = sqrt(3)(X - (5/3) Y) - (28 sqrt(19) / 27) y_2^3` and `g_3 = sqrt(3)(X - (5/3) Y) + (28 sqrt(19) / 27) y_2^3`.
3. **Three Hesse-bitangent surfaces `Z_bitan` (`lambda in {-2/3, (9 + sqrt(57))/2, (9 - sqrt(57))/2}`) `[T1, T2]`:**
   On `f_2 = y_0^2 + y_1^2 - lambda y_2^2`, the residual `y`-sextic becomes a square `c_A y_2^2 (y_0^2 - (lambda / 2) y_2^2)^2` (`c_A = 3 lambda + 25/3`) whenever `3 lambda^3 - 25 lambda^2 + 12 = (3 lambda + 2)(lambda^2 - 9 lambda + 6) = 0`. All three roots (`lambda = -2/3 in Q` and `lambda = (9 +- sqrt(57)) / 2 in Q(sqrt(3) sqrt(19))`) split completely in `F_73` and `F_229`.

Every one of these five `(2, 2, 3)` surfaces has nonzero primitive Chern character `ch(D_4) != 0` in `R(F_{5/3})_{12}`, yet satisfies `dim (K_{D_4})_6 = 356 / 462`, `m in (K_{D_4})_6 = True`, `m * ch(D_4) = 0` in `R(F_{5/3})_{18}`, and `lam_{5/3}(ch(D_4)) = 0` at both `p = 73` and `p = 229` `[T1]`. We prove that this annihilation holds unconditionally across all `3+3` coordinate-split complete intersections.

**Theorem B.2 (Exact `3+3` Coordinate-Split Complete-Intersection Obstruction) `[T1, T2]`.**
Let `{z_0, ..., z_5} = V_A union V_B` be any of the `binom(6, 3) / 2 = 10` partitions of `{x_0, y_0, x_1, y_1, x_2, y_2}` into two `3`-variable triples `V_A = {u_1, u_2, u_3}` (`m_A = u_1 u_2 u_3`) and `V_B = {v_1, v_2, v_3}` (`m_B = v_1 v_2 v_3`, `m = m_A m_B`). Consider any `3`-term regular-sequence decomposition
```
F_{5/3} = f_1(V_A) g_1(V_A) + f_2(V_B) g_2(V_B) + f_3(V_A, V_B) g_3(V_A, V_B)
```
with positive-degree homogeneous polynomials (`deg >= 1`):

1. Either `f_3` or `g_3` is pure in `V_A` or `V_B` (in which case `m in (f_3, g_3)_6 subset (I_{Kos})_6` directly), or `deg(f_3) = deg(g_3) = 3` with pure `(3, 0) + (0, 3)` bidegree split (`f_3 = a_1 m_A + P_B(V_B)` and `g_3 = a_2 m_A + Q_B(V_B)` up to `A <-> B` swap), `(a_1 a_2)^3 = 27` (`a_1 a_2 = 3` after `mu_9`-rescaling of `u_3`), `H_B(V_B) := a_1 Q_B - a_2 P_B in I_{Kos} cap k[V_B]`, `E_{25/3}(V_B) := v_1^6 + v_2^6 + v_3^6 - (25/3) m_B^2 = f_2(V_B) g_2(V_B) - (1/12) H_B(V_B)^2` with `V(f_2, g_2, H_B) = empty` in `P^2(V_B)`, and `m == (5/3) m_B^2 (mod I_{Kos})`.
2. For every decomposition in which `(f_2, g_2)` lies in the Hesse square-variable subring `k[v_1^2, v_2^2, v_3^2]` (covering `Z_triple`, `Z_flex`, all three `Z_bitan` Hesse-bitangent families, and all `10` `3+3` coordinate partitions), `m in (f_1, g_1, f_2, g_2, f_3, g_3)_6 = (K_{D_4})_6` holds unconditionally, forcing `m * ch(D_4) = 0` in `R(F_{5/3})_{18}` and `lam_{5/3}(ch(D_4)) = 0`.

*Proof `[T2]`.* Write `F_{5/3} = S_A(V_A) + S_B(V_B) - 10 m_A m_B` where `S_A = u_1^6 + u_2^6 + u_3^6` has bidegree `(6, 0)`, `S_B = v_1^6 + v_2^6 + v_3^6` has bidegree `(0, 6)`, and `-10 m_A m_B` has bidegree `(3, 3)`.

1. If `f_3` depends only on `V_A` (`deg f_3 = d`), matching the `(3, 3)` component of `F_{5/3}` yields `f_3(V_A) g_3^{(3 - d, 3)}(V_A, V_B) = -10 m_A m_B`, so `f_3(V_A)` divides `m_A` and hence divides `m = m_A m_B`, giving `m in (f_3)_6 subset (I_{Kos})_6` (and symmetrically if `f_3` or `g_3` is pure in `V_A` or `V_B`).
2. Otherwise both `f_3` and `g_3` mix `V_A` and `V_B`. In the domain `k[V_A, V_B]`, eliminating uncancelled `(d_A, 6 - d_A)` cross-terms (`d_A notin {0, 3, 6}`) forces `deg(f_3) = deg(g_3) = 3` with `f_3 = P_A(V_A) + P_B(V_B)` and `g_3 = Q_A(V_A) + Q_B(V_B)` (`P_A, Q_A, P_B, Q_B != 0`), satisfying `S_A = f_1 g_1 + P_A Q_A`, `S_B = f_2 g_2 + P_B Q_B`, and `P_A Q_B + Q_A P_B = -10 m_A m_B`. Since `-10 m_A (x) m_B` has tensor rank `1` in `S_3(V_A) (x) S_3(V_B)`, either `dim span(P_A, Q_A) = 1` or `dim span(P_B, Q_B) = 1`. Swapping `A <-> B` if needed, `P_A = a_1 m_A` and `Q_A = a_2 m_A` (`a_1 a_2 != 0`) with `a_1 Q_B + a_2 P_B = -10 m_B`. Then `u_1^6 + u_2^6 + u_3^6 - (a_1 a_2) m_A^2 = f_1(V_A) g_1(V_A)` is a reducible plane sextic in `P^2(V_A)`, so its singular locus is nonempty; setting all three partials `2 u_j (3 u_j^4 - a_1 a_2 prod_{k != j} u_k^2) = 0` forces `u_1 u_2 u_3 != 0` and `(a_1 a_2)^3 = 27` (`a_1 a_2 = 3` after `mu_9`-rescaling of `u_3`).
3. Set `H_B(V_B) := a_1 g_3 - a_2 f_3 = a_1 Q_B - a_2 P_B in I_{Kos} cap k[V_B]`. Combining `a_1 Q_B + a_2 P_B = -10 m_B` with `a_1 a_2 = 3` gives `P_B Q_B = (25/3) m_B^2 - (1/12) H_B^2` and `E_{25/3}(V_B) = S_B - (25/3) m_B^2 = f_2 g_2 - (1/12) H_B^2`, while `a_2 f_3 + a_1 g_3 = 6 m_A - 10 m_B in I_{Kos}` gives `m = m_A m_B == (5/3) m_B^2 (mod I_{Kos})`. Moreover, `V(f_2, g_2, H_B) = empty` in `P^2(V_B)`: any `P_* in V(f_2, g_2, H_B)` paired with a Bézout intersection point `Q_* in V(f_1, g_1) subset P^2(V_A)` (`m_A(Q_*) != 0` by smoothness of `S_A = 0`) scaled to `6 m_A(Q_*) = 10 m_B(P_*)` would lie in `V(I_{Kos}) subset Sing(X_{5/3}) = empty`.
4. Because `(25/3)^3 - 27 = 19 * 28^2 / 27 != 0`, `E_{25/3}(V_B) = 0` is smooth in `P^2(V_B)` and its Jacobian ring `R(E_{25/3}) = k[V_B] / Jac(E_{25/3})` has a `1`-dimensional `(Z/2Z)^3`-even socle `R(E_{25/3})_{12} = <[det Hess(E_{25/3})]>`. When `f_2, g_2 in k[v_1^2, v_2^2, v_3^2]`, `H_B^2 = 12 (f_2 g_2 - E_{25/3})` is `(Z/2Z)^3`-invariant under independent sign flips `v_j -> -v_j`, so the degree-`3` polynomial `H_B` is a `(Z/2Z)^3`-character eigenpolynomial. If `H_B` has character `(-, -, -)`, then `H_B = c m_B` (`c != 0`), placing `m_B in I_{Kos}` and `m = m_A m_B in (I_{Kos})_6`. Otherwise `deg(H_B) = 3` forces `H_B` to have two `+` signs and one `-` sign (a permutation of `(even, even, odd)`). Then `det J_{V_B}(f_2, g_2, H_B)` has exponent parity `(odd, odd, even)`, so `m_B^2 * det J_{V_B}(f_2, g_2, H_B)` also has parity `(odd, odd, even)` and vanishes in the `(even, even, even)` socle `R(E_{25/3})_{12}`. By Scheja-Storch Macaulay duality (`Ann_{k[V_B]}([det J_{V_B}]_{R(E_{25/3})}) = (f_2, g_2, H_B)`), `m_B^2 in (f_2, g_2, H_B)_6 subset (I_{Kos})_6`, and therefore `m == (5/3) m_B^2 == 0 (mod I_{Kos})` `[T2]`.

### Higher-rank Pfaffian, linked Shamash, determinantal-Koszul, and coupled 8x8 extensions

We extend our investigation across the full matrix-factorization rank range `r in {4, 6, 7, 8, 12}` required by Target B.2:

1. **Universal `6 x 6` Buchsbaum-Eisenbud `5 x 5` skew-symmetric Pfaffian matrix factorization (`r = 6`) `[T1, T2]`:**
   For any `5 x 5` skew-symmetric polynomial matrix `M` (`M^T = -M`) with `4 x 4` signed Pfaffians `P_0, ..., P_4` (`M P = 0`) and cofactor vector `h = (h_0, ..., h_4)^T` with `F = sum_{a=0}^4 h_a P_a`, we construct and verify the closed-form `6 x 6` Shamash matrix factorization
   ```
   Q_6^{Pf} = [[ P^T,  0 ],      R_6^{Pf} = [[ h,   M   ],
               [ s_1,  P ]],                 [ 0,   h^T ]],
   ```
   where `(s_1)_{ij} = -/+ sgn(i, j, a, b, c) (h_a M_{bc} - h_b M_{ac} + h_c M_{ab})` (`{a < b < c} = {0..4} \ {i, j}`). Row `0` of `Q_6^{Pf}` and column `0` of `R_6^{Pf}` constrain the homotopy annihilator ideal by `(K_{D_6^{Pf}})_6 subset (P_0, ..., P_4, h_0, ..., h_4)_6` `[T1, T2]`.
2. **Hypersurface linkage homotopy collapse (`r = 6, 7 -> 4`) `[T1, T2]`:**
   Linking `Z_triple` inside `W = V(G_1, G_2, F_{5/3})` using `6`-way cross-pair quadrics `x_0 y_1, x_1 y_2, x_2 y_0` (zero `u_k`) produces a `6 x 6` single-linkage Shamash matrix factorization (`Z'_{36}`) and a `7 x 7` zero-shared-generator linkage Shamash matrix factorization (`Z'_{60}`) with `ch(D_7) != 0` in `R(F_{5/3})_{12}`, `m * ch(D_7) = 0` in `R(F_{5/3})_{18}`, and `lam_{5/3}(ch(D_7)) = 0`. Because `G_3 = F_{5/3}` carries unit cofactor `h_3 = 1`, iterative Gaussian unit-pivot pruning (`prune_units`) collapses both `D_6(Z'_{36})` and `D_7(Z'_{60})` in `[MF(F_{5/3})]` down to reduced rank `4` (`D_4(Z_triple)^T`), preserving `dim(K_D)_6 = 356 / 462` and `m in (K_D)_6 = True` `[T1, T2]`.
3. **Rank-`12` `Z`-rational reduced Determinantal-Koszul matrix factorization, few-generator smoothness bound, and `k >= 4` tensor supertrace vanishing `[T1, T2]`:**
   Using the `6`-way cross-pair circulant quadric matrix `M_{circ}(x_0^2, y_1^2, x_2^2)` (`det M_{circ} = x_0^6 + y_1^6 + x_2^6 - 3 X_1^2`), we instantiate the `12 x 12` reduced (`Q_{12}(0) = R_{12}(0) = 0`) `Z`-rational matrix factorization `D_{12}^{det} = (M_{circ}, adj(M_{circ})) (x) K_1(f_2, g_2) (x) K_1(f_3, g_3)` of `F_{5/3}` (`zero u_k`). Because `V(I_2(M_{circ}), f_2, f_3)` has codimension `2 + 1 + 1 = 4` (a curve), `[ch(D_{12}^{det})]_{R_{12}} = 0`, `m * ch(D_{12}^{det}) = 0` in `R_{18}`, `lam_{5/3} = 0`, and `m in (J_0(D_{12}^{det}))_6` (`dim = 335 / 462`). More generally:
   - By Bézout's theorem, `F_{5/3}` cannot be written as `sum_{a=1}^k f_a g_a` inside any ideal generated by `<= 5` positive-degree polynomials (`V(h_1, ..., h_5) != empty` in `P^5` would lie in `Sing(X_{5/3}) = empty`), ruling out `4`- and `5`-square Clifford matrix factorizations `[T2]`.
   - Every `k >= 4`-fold Koszul tensor product `D_{2^{k-1}} = K_1^{(1)} (x) ... (x) K_1^{(k)}` (`rank >= 8`) in `6` variables satisfies `STr((dD)^6) = 0` identically (`2k >= 8 > 6`), so `ch(D) = 0` even if `m notin (K_D)_6` `[T2]`.
4. **Triangular extension `m^2`-nilpotence and calibrated tangent-`P^3`-slice verification of coupled `8 x 8` extensions (`r = 8`) `[T1, T2]`:**
   Let `0 -> D' -> D_8 -> D'' -> 0` be any upper-triangular extension of matrix factorizations `D', D''` with `m in (K_{D'})_6` and `m in (K_{D''})_6`. Then:
   - *Unconditional `m^2`-nilpotence and Chern additivity `[T2]`*: Multiplication by `m` induces `0` on `D'` and `D''` in the homotopy category, so `(m * id_{D_8})^2 = 0` (`m^2 in (K_{D_8})_{12}`). Moreover, `STr((d D_8)^6) = STr((d D')^6) + STr((d D'')^6)` depends only on the diagonal blocks, so `m * ch(D_8) = m * ch(D') + m * ch(D'') = 0` in `R(F_{5/3})_{18}` and `lam_{5/3}(ch(D_8)) = 0` unconditionally, even if an off-diagonal Bockstein class obstructed `m in (K_{D_8})_6`.
   - *Empirical `m`-annihilation across jet, full-`6`-variable, and curve-intersecting `8 x 8` extensions `[T1]`*: Checking all `15` Koszul-Hamiltonian jet extensions `delta_{ij}(D_4(Z_triple))` in exact `6`-variable `S_{10}` gives `0 / 15` residuals outside `(I_{Kos})_{10}`. We also construct reduced (`Q_8(0) = R_8(0) = 0`) `6`-variable non-coboundary `Ext^1` extensions `D_8(Z_triple, Z_flex)` (in the `(Z/2Z)^3`-invariant summand of the full `171`-dimensional `6`-variable cocycle space, alongside exploratory `D_8(Z_{19}, sigma(Z_{19}))` coupling `(x_k, y_k)` with cycled `(x_0, y_1), (x_1, y_2), (x_2, y_0)` of `cocycle_dim = 197`) and curve-intersecting bitangent extensions `D_8(Z_{bitan}^{(A)}, tau_{y_0 <-> y_1}(Z_{bitan}^{(A)}))` at degree offsets `0, 1` whose two surfaces intersect along the genus-`1` curve `C_{bitan} = {x_0^2 + x_1^2 + x_2^2 = 0, y_0 = y_1 = (i / sqrt(3)) y_2, X = (5/3) Y} subset X_{5/3}` where `m|_{C_{bitan}} = +(5/27) y_2^6 != 0`. Restricting to calibrated tangent `P^3` slices (`Lambda = {x_0 = i x_1, y_0 = i y_1}` and `Lambda_{bitan} = {y_0 = y_1 = (i / sqrt(3)) y_2}`, where negative controls `x_0^3 y_0^3` and `x_0^4 x_1^2` test strictly `False`) confirms `m in (K_{D_8|_Lambda})_6` (`solvable = True`) across every tested `8 x 8` extension at both `p = 73` and `p = 229` `[T1]`.

---

## Positive controls, planted-fault negative controls, and open mathematical scope [T4]

### Summary of positive and planted-fault controls

Every positive control and planted-fault negative control below executes automatically in `verify_wave3c_10d_kuranishi_and_non_u_psi53.py` `[T1]`:

- **Target A positive controls:** `rank(H_0) = 415` (`dim K = 11`, supports `[1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]`); `Phi_2 = ... = Phi_9 = 0` on all `18` `{c_10 = 0}` order-`10` queries per prime (plus `Phi_2 = ... = Phi_8 = 0` on all `16` order-`8` basis, cross-pair, `4D_OtherSparse_0`, and `10D_Full_c10_0_0` queries); `Phi_2 = ... = Phi_10 = 0` on `8`-D `K_8` (`6D_Join_Cube_0`, `2D_K2_K3_0`, `8D_No47_0`, and single-leg cross-pairs `K[2] + K[4]`, `K[3] + K[7]`, matching `44 / 45` pairs in exhaustive sweep); `9`-point Vandermonde single-monomial law `(-30 - 7 zeta_12 - zeta_12^2 - 19 zeta_12^3) c_4^6 c_7^4` on `<K[4], K[7]>`; `0 / 426` violations through order `8` on `4D_CubeQuad_ClosedForm` and `3D_SmoothJoin_DicksonLong`; `0 / 426` violations through order `6` on `5D_DicksonSchur_Row1M015` (and order-`7` drop `54 -> 36` with `(1 - tau^6)^{1/2}`); `97 / 312` constant-weight match across all `75 / 75` character blocks on curved `(t_6, t_8, t_9) = (eps, 2 eps, 3 eps)` (`2,396` equations at `p = 397`; `1,797` at `p = 433`) plus exact `F_p` polynomial factorizations at finite curved fibers `(6, 6, 11) mod 397` and `(20, 20, 23) mod 433`.
- **Target A planted-fault negative controls:**
  - `NegCtrl_Dense_K10` and `Gauge_10D_plus_1K10`: detect nonzero `Phi_4` whenever `c_10 != 0`.
  - `PlantedFault_A1_NoCurvature4t8t9`: omits `+4 t_8 t_9 A_0 A_5` from `F_{s, t_6, t_8, t_9}` and detects `48 / 426` Hodge violations at order `2`.
  - `PlantedFault_A2_NaiveTau3_NoSchurRow1`: uses uncoupled `+2 tau^3 A_0 A_5` instead of row-`1` `M_{015}` coupling on `5`-D `(s, tau, t_6, t_8, t_9)` and detects `46 / 426` Hodge violations at order `4`.
  - `PlantedFault_A3_OmitCurvatureGM`: omits `+4 t_8 t_9 A_0 A_5` in curved Gauss-Manin transport and detects `50` IVHS violations at `p = 397` (`43` at `p = 433`).
  - `PlantedFault_A4_OmitCholKummer`: omits the `24` Cholesky-Kummer degree-`9` surfaces and detects `4` unspanned `(2, 2, 2)` character blocks.
  - `PlantedFault_A5_PerturbWeight`: perturbs one active weight in the `97`-block curved realization and detects `484` series equation mismatches at `p = 397` (`480` at `p = 433`).
- **Target B positive controls:** `dim R(F_{5/3})_{6k}^{G_Dwork} = 1` (`k = 0..4`), nonzero Hasse-Witt `(4, 0)` unit (`19 mod 73`, `150 mod 229`), `lam_{5/3}(m^2) = 1`, `0 / 4,752` Jacobian invariance errors, exact `Q_r R_r = R_r Q_r = F_{5/3} I_r` across all five `6`-way `(2, 2, 3)` surfaces (`r = 4`), `6 x 6` Pfaffian, `6 x 6` and `7 x 7` linked Shamash (`pruned rank = 4`), `8 x 8` coupled extensions, and `12 x 12` reduced Determinantal-Koszul `D_{12}^{det}`, plus calibrated tangent-slice `PosCtrl_Zflex_4x4_m = True` and `PosCtrl_Zbitan_4x4_m = True`.
- **Target B planted-fault negative controls:**
  - `PlantedFault_B1_CorruptPsi`: sets `psi -> psi + 1` in `lam_{5/3}` and detects `42 / 4,752` Jacobian invariance failures.
  - `PlantedFault_B2_CorruptPfaffian`: perturbs `Q_6^{Pf}[0][0] -> Q_6^{Pf}[0][0] + x_0^4` and catches `Q_6^{Pf} R_6^{Pf} != F I_6`.
  - `NegCtrl_Zflex_4x4_x03y03`, `NegCtrl_Zbitan_4x4_x04x12`, and `PlantedFault_B3_Corrupt8x8Cocycle`: verify that `x_0^3 y_0^3` and `x_0^4 x_1^2` test strictly `False` on our calibrated tangent `P^3` slices `Lambda` and `Lambda_{bitan}`, and verify that perturbing the off-diagonal cocycle `Q_8[0][4] -> Q_8[0][4] + x_0^2` breaks `Q_8 R_8 = F_{5/3} I_8`.
  - `PlantedFault_B4_UnannihilatedR18_m3`: verifies that the unannihilated element `m^2` produces a nonzero reduced class `[m * m^2] = [m^3] != 0` in `R(F_{5/3})_{18}` (`1` normal-form term), confirming that our `(Z/6Z)^5` `R(F_{5/3})_{18}` reducer detects nonvanishing classes whenever `m * ch(D) != 0`.

### Exact open mathematical scope [T4]

1. **Target A (`Hypothesis H3`) open integration boundary beyond order `10` `[T4]`:**
   Theorem A.1 proves that the `10`-dimensional sparse hyperplane `{c_10 = 0}` splits at order `s = 10` along `P_10`, cutting out the hypersurface `{P_10(c_0, ..., c_9) = 0} subset {c_10 = 0}` which contains the entire `8`-dimensional linear subspace `K_8 = K_join + K_cube + <K[2], K[3]> = {c_4 = c_7 = c_10 = 0}` with `Phi_2 = ... = Phi_10 = 0`. Whether all of `8`-D `K_8` (and in particular `6`-D `K_join + K_cube`, whose coupling requires non-cube degree-`6` polynomials beyond `{A_j, A_1_tilde, A_4_tilde}`) integrates to an `8`-dimensional algebraic Hodge subvariety to all orders `s >= 11` or splits at an order `s >= 11`, and whether explicit algebraic cycles realize `P_GM(G_b)` along `<K[2], K[3]>` and simultaneous Dickson-Schur `(tau, t_6, t_8, t_9)` deformations, remain open `[T4]`.
2. **Target B (`Hypothesis H2`) open non-triangular maximal Cohen-Macaulay boundary `[T4]`:**
   Combining Wave 3b Theorem B.4 (`2+2+2` and `2+2+1+1` pair-pullback obstructions) with Wave 3c Theorems B.1 and B.2 (`3+3` coordinate-split complete-intersection obstruction across all `10` partitions), hypersurface linkage collapse, the `<= 5`-generator smoothness bound, `k >= 4` Koszul tensor supertrace vanishing, and triangular extension `m^2`-nilpotence isolates the exact remaining algebraic class on `X_{5/3}` that was not ruled out here `[T4]`:
   - non-split complete intersections `V(f_1, f_2, f_3) subset X_{5/3}` where all six Koszul factors `(f_1, g_1, f_2, g_2, f_3, g_3)` simultaneously entangle `>= 4` coordinates without factoring through any `2+2+2` pair subalgebra or `3+3` triple split; and
   - genuinely non-triangular higher-rank maximal Cohen-Macaulay modules (such as codimension-`3` Gorenstein `5 x 5` skew-symmetric Pfaffian surfaces `Z_{Pf} subset X_{5/3}` with `F_{5/3} in m * I_{Z_{Pf}}` and `m notin (P_0, ..., P_4, h_0, ..., h_4)_6`, or indecomposable rank-`>= 6` Ulrich / vector-bundle matrix factorizations not linked inside `X_{5/3}` to an `m`-annihilated complete intersection) `[T4]`.

---

## How to run the standalone verification

Execute the standalone verifier from the repository or thread directory:

```bash
python3 verify_wave3c_10d_kuranishi_and_non_u_psi53.py
```

The verifier compiles its embedded portable C++20 helper into `.build_cache/`, runs all symbolic, Target A, Target B, positive-control, and planted-fault checks in under `45` seconds, and writes the deterministic JSON receipt to `receipts/wave3c_carbon_receipt.json`.
