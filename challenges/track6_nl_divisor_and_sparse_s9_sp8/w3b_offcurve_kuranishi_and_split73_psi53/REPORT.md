# Wave 3b report on off-curve Kuranishi germs and split-prime cross-paired matrix factorizations

## Executive summary and epistemic claim tags

We use four epistemic tags throughout this report:

- `[T1]` marks deterministic computational certificates executed in exact modular or integer arithmetic by `verify_wave3b_offcurve_kuranishi_and_split73_psi53.py` and recorded in `receipts/wave3b_carbon_receipt.json`.
- `[T2]` marks unconditional mathematical theorems proved symbolically or analytically over `C`, `Q(zeta_12)`, or `Q(sqrt(19), zeta_12)`.
- `[T3]` marks deductions that combine `[T1]` and `[T2]` identities with external comparison theorems in algebraic geometry (Villaflor's Griffiths residue formula for complete intersections and Polishchuk-Vaintrob's boundary-bulk Chern character formula for matrix factorizations).
- `[T4]` marks exact open boundaries that remain beyond the theorems proved here.

We summarize our main findings for Target A (`H3`, Long's Fermat sextic flux `G_b`) and Target B (`H2`, Guillera's Dwork-like sextic fourfold `X_{5/3}`):

- `[T1, T2]` On the `11`-dimensional first-order Hodge tangent space `K = ker(H_{P(G_b)})` at the Fermat sextic `F_0 = sum_{j=0}^5 x_j^6`, the fourth-order Kuranishi map `Phi_4` is divisible by `c_10^2`, so its differential `d Phi_4` vanishes identically along the `10`-dimensional sparse hyperplane `{c_10 = 0}`. Consequently `Phi_5` is gauge-invariant on `{c_10 = 0}`, and across `66` structured and pseudo-random test vectors at both `p = 397` and `p = 433`, both `Phi_5` and `Phi_6` vanish identically on `{c_10 = 0}`.
- `[T1, T2]` We solve the all-orders Hodge locus equations in closed form on two multi-parameter off-curve algebraic subvarieties inside `{c_10 = 0}`. The first is a `4`-dimensional cross-triple cube-quadric subvariety `F_{s, t_6, t_8, t_9}(x)` that includes the second-order curvature term `+4 t_8 t_9 x_0^3 x_5^3`. The second is a `3`-dimensional smooth join subvariety `F_{s, sigma, tau}(x) = f_tau(x_0, x_1, x_5) + g_{s, sigma}(x_2, x_3, x_4)` built from degree-`6` Dickson polynomials coupled to Long's sum-of-squares gauge. Both closed-form families pass all `426` ambient Hodge equations through order `8` at `p = 397` and `p = 433` with zero violations.
- `[T1, T2, T3]` Along the off-curve non-join pencil `F_t(x) = sum_{j=0}^5 x_j^6 + 2 t (x_0^3 x_5^3 - x_1^3 (x_2^3 + x_3^3 - i x_4^3))`, we construct `504` explicit non-join Rank-4 Koszul matrix factorizations (`432` non-join planes and `72` non-join Kummer cubic surfaces with radical `(1 - 2 t^2)^(-1/3)`). A constant-weight combination of `207` of these non-join blocks matches the Gauss-Manin parallel transport `P_GM(G_b)(t)` across all `619` active reduced monomials through `t^4` at `p = 397` (`3,095` linear equations) and through `t^2` at `p = 433` (`1,857` equations, with exploratory verification through `t^6` across `4,333` equations at both primes) and instantiates directly on finite off-curve fibers `t_0 = 6 mod 397` and `t_0 = 20 mod 433`.
- `[T1, T2]` On Guillera's fourfold `X_{5/3} = {sum_{k=0}^2 (x_k^6 + y_k^6) - 10 x_0 y_0 x_1 y_1 x_2 y_2 = 0}`, we prove over `C` that `X_{5/3}` contains zero geometric `2`-planes, and we prove by Eagon-Northcott determinantal height bounds and Buchsbaum-Eisenbud Gorenstein parity that `X_{5/3}` admits no reduced matrix factorizations of rank `1`, `2`, or `3`, and no cyclic codimension-3 Cohen-Macaulay surface Shamash matrix factorization of rank `5`.
- `[T1, T2, T3]` At the `Q(sqrt(19), zeta_12)`-split primes `p = 73` (`psi = 26`) and `p = 229` (`psi = 78`), we construct the degree-`18` complete-intersection surface `Z_19` on `X_{5/3}` using the norm-`1` unit `alpha = (125 + 28 sqrt(19)) / 27`. Its unique quadric generator `f_2 = x_0 y_0 + omega x_1 y_1 + (5/3) omega^2 x_2 y_2` has full Hessian rank `6`, which proves that `Z_19` cannot factor through Wave 2k's ternary pullback `pi^* W` under any `GL_6` coordinate change. From `Z_19` we instantiate explicit closed-form matrix factorizations of `F_{5/3}` for all four target ranks `r in {4, 6, 7, 8}` with nonzero primitive Chern characters in `R(F_{5/3})_{12}`, and every one evaluates to `lam_{5/3}(ch(D_r)) = 0`.
- `[T1, T2]` We prove an exact Multi-Pair Torus and Cross-Paired Pullback Obstruction Theorem that explains why `lam_{5/3}` vanishes on `Z_19` and its rank-`4, 6, 7, 8` lifts. On each pair `(x_k, y_k)` with `u_k = x_k y_k`, the `2 x 2` Jacobian `det d(u_k, p_k) / d(x_k, y_k) = (y_k d_{y_k} - x_k d_{x_k}) p_k` kills the diagonal torus weight `a_k = b_k`. This torus shift forces `lam_{5/3}(ch(D)) = 0` for all arbitrary-rank matrix factorizations factoring through pair-swap-even cubic-fourfold pullbacks `Pi_2`, three-pair pullbacks `Pi_{2,2,2}`, or two-pair `7`-generator cross-paired subalgebras `A_7 = <u_0, p_0, u_1, p_1, u_2, f_3, g_3>`.

---

## Target A results on Long's flux G_b

### Gauge invariance and vanishing of Phi_5 and Phi_6 on the sparse hyperplane {c_10 = 0}

Let `F_0(x) = sum_{j=0}^5 x_j^6` denote the Fermat sextic fourfold, let `B_6` denote the `426`-monomial standard basis `{x^m : sum m_j = 6, 0 <= m_j <= 4}` of `R(F_0)_6`, and let `P(G_b) in R(F_0)_{12}` denote the Griffiths residue polynomial of Long's `38`-term algebraic cycle `G_b` over `Q(zeta_12)`. At `p = 397` and `p = 433`, the `426 x 426` symmetric IVHS matrix `H_0 = H_{P(G_b)}` has rank `415` and an `11`-dimensional kernel `K = ker(H_0)` `[T1]`. In reduced row-echelon free-column order, the `11` basis vectors `K[0], ..., K[10]` have monomial support sizes `[1, 3, 18, 18, 43, 1, 4, 25, 4, 4, 289]` `[T1]`:

- `K[0] = x_2 x_3 x_4^4` and `K[5] = x_0 x_1^4 x_5` are single-monomial intra-triple tangent directions, and `K[1]` spans Long's curve tangent `x_2^3 x_3^3 - i (x_2^3 + x_3^3) x_4^3` (proportional to `L^2` mod `Jac(F_0)_6`, where `L = x_2^3 + x_3^3 - i x_4^3`). Together `<K[0], K[1], K[5]>` form the `3`-dimensional join tangent `K_join`.
- `K[6], K[8], K[9]` are `4`-term cross-triple cube quadrics proportional over `Q(i)` to `A_0 A_5 - A_1 L`, `A_1 A_5 + A_0 L`, and `A_0 A_1 + A_5 L`, where `A_j = x_j^3`. Together `<K[1], K[6], K[8], K[9]>` form the `4`-dimensional cube-quadric tangent `K_cube`.
- `K[2], K[3], K[4], K[7]` are sparse cross-triple polynomial directions of supports `18, 18, 43, 25`. Together `K[0..9]` span the `10`-dimensional hyperplane `{c_10 = 0} subset K`.
- `K[10]` is the unique dense basis vector (`289` terms).

**Proposition A.1 (Gauge invariance of `Phi_5` and `Phi_6` on `{c_10 = 0}`) `[T2]`.**
Let `y(eps) = sum_{s >= 1} eps^s y_s` be an arc in `B_6` solving the formal Hodge locus equations `2 H_0 y_s + R_s(y_1, ..., y_{s-1}) = 0` through order `s - 1` with `y_1 = kappa in K`, where `Phi_s(kappa) = [R_s]_K in K^*` denotes the order-`s` Kuranishi obstruction. Because `Phi_2 = 0` and `Phi_3 = 0` identically on `K` and `Phi_4(c_0, ..., c_10) = c_10^2 Phi_4(K[10])`, the differential `(d Phi_4)_kappa : K -> K^*` vanishes identically at every `kappa in {c_10 = 0}`. Adjusting the second-order lift `y_2 -> y_2 + eta_2` by any `eta_2 in K` changes `Phi_5(kappa)` by `(d Phi_4)_kappa(eta_2) = 0`. Therefore `Phi_5|_{{c_10 = 0}}` does not depend on kernel gauge choices at orders `2, 3, 4`. Once `Phi_5|_{{c_10 = 0}} = 0`, its tangential differential `(d Phi_5)_kappa` vanishes along `{c_10 = 0}`, which makes `Phi_6(kappa)` invariant under all gauge changes `eta_2 in {c_10 = 0}` and `eta_3, eta_4, eta_5 in K`.

**Certificate A.2 (Order-`6` Kuranishi sweep across `p = 397` and `p = 433`) `[T1]`.**
Using the multi-threaded C++20 evaluator compiled by `verify_wave3b_offcurve_kuranishi_and_split73_psi53.py`, we evaluate `(Phi_2, Phi_3, Phi_4, Phi_5, Phi_6)` on `67` vectors per prime. These `67` vectors comprise `66` vectors in `{c_10 = 0}` (Long's tangent `v_0`, all `10` basis vectors `K[0..9]`, all `45` pairwise sums `K[a] + K[b]`, and `10` deterministic pseudo-random vectors across `3D_Join`, `4D_CubeQuad`, `6D_Join_CubeQuad`, `4D_OtherSparse`, and full `10D` `{c_10 = 0}`) together with `1` control vector `K[10]`:

- Every one of the `66` vectors in `{c_10 = 0}` satisfies `Phi_2 = Phi_3 = Phi_4 = Phi_5 = Phi_6 = 0` at both `p = 397` and `p = 433`.
- The control vector `K[10]` reproduces `Phi_2 = Phi_3 = 0` and nonzero `Phi_4(K[10]) = (0, 0, 0, 65, 0, 0, 0, 172, 0, 0, 387)` at `p = 397` and `(0, 0, 0, 293, 0, 0, 0, 82, 0, 0, 193)` at `p = 433`.
- Additional exploratory lifts in `.build_cache/complete_step1ab.py` confirm `Phi_7 = Phi_8 = 0` on each of the four sparse non-cube directions `K[2], K[3], K[4], K[7]` at `p = 397`.

### Closed-form 4-D cross-triple cube-quadric Hodge subvariety

We integrate the `4`-dimensional tangent subspace `K_cube = <K[1], K[6], K[8], K[9]>` in closed form to all orders.

**Theorem A.3 (All-orders `4`-D cross-triple cube-quadric Hodge locus) `[T1, T2]`.**
Set `A_j = x_j^3`, `a(s) = (1 - s^2) / 2`, `b(s) = -i (1 - s^2) / (2 s)`, `Q_s(A_2, A_3, A_4) = A_2^2 + A_3^2 + A_4^2 + 2 a(s) A_2 A_3 + 2 b(s) (A_2 + A_3) A_4`, and `L_s = A_2 + A_3 - (i / s) A_4`. For all `(s, t_6, t_8, t_9)` in a neighborhood of `(1, 0, 0, 0)` in `C^4`, the non-join `4`-parameter family of sextic fourfolds
```
F_{s, t_6, t_8, t_9}(x) = A_0^2 + A_1^2 + A_5^2 + Q_s(A_2, A_3, A_4)
                        + 2 (t_6 + 2 t_8 t_9) A_0 A_5 + 2 t_8 A_1 A_5 + 2 t_9 A_0 A_1
                        + 2 (t_8 A_0 - t_6 A_1 + t_9 A_5) L_s
```
keeps the Gauss-Manin parallel transport of Long's flux `G_b` of pure Hodge type `(2, 2)` to all orders over `C`.

*Proof sketch `[T2]`.* Under the cube-variable Gaussian contour integral representation of the period pairing on `F_{s, t_6, t_8, t_9}(x)`, rescale `W_4 = A_4 / s`. In `(A_2, A_3, W_4)` coordinates, Long's `3 x 3` Gram matrix becomes `M_tilde = ((1 + s^2) / 2) I_3 + ((1 - s^2) / 2) e e^T` where `e = (1, 1, -i)^T` satisfies `e^T e = 1 + 1 - 1 = 1`. Thus `e` is an eigenvector of `M_tilde` with eigenvalue `(1 + s^2)/2 + (1 - s^2)/2 = 1` independent of `s`, and `e^T (A_2, A_3, W_4)^T = L_s`. Completing the square on `Q_s(A_2, A_3, A_4) + 2 xi L_s` with `xi = t_8 A_0 - t_6 A_1 + t_9 A_5` subtracts `xi^2 e^T M_tilde^{-1} e = xi^2` for every `s`:
```
(A_0^2 + A_1^2 + A_5^2 + 2 (t_6 + 2 t_8 t_9) A_0 A_5 + 2 t_8 A_1 A_5 + 2 t_9 A_0 A_1) - (t_8 A_0 - t_6 A_1 + t_9 A_5)^2
  = (1 - t_8^2) A_0^2 + (1 - t_6^2) A_1^2 + (1 - t_9^2) A_5^2
    + 2 (t_6 + t_8 t_9) A_0 A_5 + 2 (t_8 + t_6 t_9) A_1 A_5 + 2 (t_9 + t_6 t_8) A_0 A_1.
```
This residual `3 x 3` Gram matrix `M_{015}` has determinant `Delta^2` with `Delta = 1 - t_6^2 - t_8^2 - t_9^2 - 2 t_6 t_8 t_9` and exact inverse
```
M_{015}^{-1} = Delta^{-1} * [[ 1,   -t_9, -t_6],
                             [-t_9,  1,   -t_8],
                             [-t_6, -t_8,  1  ]].
```
Every diagonal entry of `M_{015}^{-1}` equals `Delta^{-1}`, and the off-diagonal signs couple linearly to `(t_6, t_8, t_9)`. This inverse structure preserves Long's contour period ratios identically across all active `(Z/3Z)^6` character blocks. When `s = 1` and `t_8 t_9 = 0`, `F_{1, t_6, t_8, 0}` and `F_{1, t_6, 0, t_9}` form straight `2`-planes in `B_6`.

*Computational verification `[T1]`.* At `(a, t_6, t_8, t_9) = (3 eps, 5 eps, 7 eps, 11 eps)`, `verify_wave3b_offcurve_kuranishi_and_split73_psi53.py` confirms `0 / 426` ambient Hodge violations at every order `1` to `8` at both `p = 397` and `p = 433`. Omitting the quadratic curvature term `+4 t_8 t_9 A_0 A_5` (Planted Fault A1) produces `48 / 426` Hodge violations at order `2` at both primes.

### Closed-form 3-D smooth join Dickson-Long Hodge subvariety

The two intra-triple monomials `K[5] = x_0 x_1^4 x_5` and `K[0] = x_2 x_3 x_4^4` fail to integrate linearly at order `2`, because they are first-order tangents to degree-`6` Dickson curves rather than straight lines.

**Theorem A.4 (All-orders `3`-D smooth join Dickson-Long Hodge locus) `[T1, T2]`.**
Define the degree-`6` Dickson join summand on `(x_0, x_1, x_5)` via `x_1 = v_1 - v_2, v_1 v_2 = tau x_0 x_5` (`v_1^6 + v_2^6`):
```
f_tau(x_0, x_1, x_5) = x_0^6 + x_5^6 + (x_1^3 + 3 tau x_0 x_1 x_5)^2 + 2 tau^3 x_0^3 x_5^3
                     = x_0^6 + x_5^6 + x_1^6 + 6 tau x_0 x_1^4 x_5 + 9 tau^2 x_0^2 x_1^2 x_5^2 + 2 tau^3 x_0^3 x_5^3,
```
and define the `2`-parameter Dickson-Long plane sextic on `(x_2, x_3, x_4)` via `x_4 = w_1 - w_2, w_1 w_2 = sigma x_2 x_3`:
```
g_{s, sigma}(x_2, x_3, x_4)
  = ((1 + s^2) / 2) * (x_2^6 + x_3^6 + (w_1^6 + w_2^6) / s^2)
    + ((1 - s^2) / 2) * (x_2^3 + x_3^3 - (i / s) * (w_1^3 - w_2^3))^2
  = x_2^6 + x_3^6 + (x_4^3 + 3 sigma x_2 x_3 x_4)^2
    + (1 - s^2 + ((1 + s^2) / s^2) * sigma^3) * x_2^3 x_3^3
    - i * ((1 - s^2) / s) * (x_2^3 + x_3^3) * (x_4^3 + 3 sigma x_2 x_3 x_4).
```
Then `F_{s, sigma, tau}(x) = f_tau(x_0, x_1, x_5) + g_{s, sigma}(x_2, x_3, x_4)` integrates the entire `3`-dimensional join tangent `K_join = <K[0], K[1], K[5]>` and satisfies all `426` ambient Hodge equations for `G_b` through order `8` at both `p = 397` and `p = 433` (`0 / 426` violations) `[T1, T2]`. Dropping the Dickson-Long cross-term `-3 i sigma ((1 - s^2) / s) x_2 x_3 (x_2^3 + x_3^3) x_4` (Planted Fault A2) triggers `40 / 426` Hodge violations at order `2` at both primes `[T1]`.

Geometrically, at `tau != 0` the `T`-type quadric-cone surfaces on `f_tau(x_0, x_1, x_5)` deform via Cardano's depressed cubic `(lambda + 2 tau)^3 - 3 tau^2 (lambda + 2 tau) = mu + mu^{-1}`. This cubic root `lambda` gives the exact factorization `(x_1^2 - lambda x_0 x_5) g_1 + (x_0^3 + mu x_5^3)(x_0^3 + mu^{-1} x_5^3) = f_tau` `[T2]`. In `w7`, the first-order check `H_m K[5] = 0` on all `138` Fermat component cycles measured first-order cohomological persistence. Genuine `2`-planes on `(x_0, x_1, x_5)` break at `tau != 0` and deform into higher-degree algebraic cycles `[T2]`.

### Constructive 207-block non-join matrix factorization realization of G_b off Long's curve

We test directly whether explicit non-join algebraic cycles and Rank-`4` Koszul matrix factorizations realize the Gauss-Manin parallel transport `P_GM(G_b)(t)` along the off-curve non-join pencil
```
F_t(x) = sum_{j=0}^5 x_j^6 + 2 t (x_0^3 x_5^3 - x_1^3 (x_2^3 + x_3^3 - i x_4^3)),
```
which corresponds to `s = 1, t_8 = t_9 = 0, t_6 = t` in Theorem A.3 (`v_1 = K[6]`, transverse to the `38`-dimensional join locus in `B_6`).

**Theorem A.5 (Off-curve non-join matrix factorization realization of `G_b`) `[T1, T2, T3]`.**
On `F_t(x)`, construct `504` explicit non-join `3`-term regular-sequence decompositions `F_t = f_1 g_1 + f_2 g_2 + f_3 g_3` (equivalently `504` reduced `4 x 4` Koszul matrix factorizations `Q_m(t) R_m(t) = F_t(x) I_4`):

1. `216` non-join `(0, 5)` planes: `(f_1, g_1)` splits `x_0^6 + 2 t x_0^3 x_5^3 + x_5^6` along its `6` analytic roots `r_{05}(t)`; `(f_2, g_2)` splits `(x_v^3 - i x_4^3)(x_v^3 + i x_4^3 - 2 t x_1^3)` along the `3` cube roots of `+i` for `v in {2, 3}`; and `(f_3, g_3)` splits `x_1^6 - 2 t x_1^3 x_w^3 + x_w^6` (`{v, w} = {2, 3}`) along its `6` analytic roots.
2. `108` non-join `(0, 1)` Schur planes and `108` non-join `(5, 1)` Schur planes: rewriting `F_t` in Schur-complement form `(1 - t^2)(x_m^6 + x_1^6) + (x_o^3 + t x_m^3)^2 + (x_2^3 - t x_1^3)^2 + (x_3^3 - t x_1^3)^2 + (x_4^3 + i t x_1^3)^2` (`{m, o} = {0, 5}`) yields `216` non-join `2`-planes `V(x_m - w x_1, x_v - z_i x_4, x_o - z_3 x_w)`.
3. `72` non-join `(0, 5)` Kummer cubic surfaces: after splitting `x_0^6 + 2 t x_0^3 x_5^3 + x_5^6`, completing the square on `x_w^3` in `x_2^6 + x_3^6 + x_4^6 - t^2 (x_2^3 + x_3^3 - i x_4^3)^2` leaves `(1 - t^2)^{-1} (x_4^3 + i x_v^3)(x_4^3 - i (1 - 2 t^2) x_v^3)`, whose Kummer branch `x_v - eta(t) x_4` (`eta(t)^3 = -i (1 - 2 t^2)^{-1}`) pairs with the sum of squares `U_{sq}(t)^2 + V_{sq}(t)^2 = (U_{sq} + i V_{sq})(U_{sq} - i V_{sq})` to define `72` non-join cubic surfaces `V(f_1, f_2, f_3) subset X_t` of degree `3`.

Let `P_m(t) = [det J(f_1, g_1, f_2, g_2, f_3, g_3) / 216]_{R(F_t)_{12}}` denote each block's Griffiths residue series (`[T3]` via Villaflor / Polishchuk-Vaintrob normalization). Then:

- `[T1]` Across all `75` active `(Z/3Z)^6` character blocks, hard-coding-free Gauss-Manin parallel transport `P_GM(G_b)(t)` along `F_t` has `0` IVHS violations through `t^4` at `p = 397` and `t^2` at `p = 433` (and through `t^6` in exploratory checks), whereas flipping `A_0 A_5 - A_1 L` to `A_0 A_5 + A_1 L` (Planted Fault A3) produces `58` IVHS violations at `p = 397` and `48` at `p = 433`.
- `[T1]` At both `p = 397` and `p = 433`, the `504` non-join residue series `P_m(t)` have constant-weight rank `313` at `t^0` (`619` equations) and keep the exact same rank `313` from `t^0` to `t^4` at `p = 397` (`3,095` equations) and `t^0` to `t^2` at `p = 433` (`1,857` equations), as well as from `t^0` to `t^6` (`4,333` equations) in exploratory runs. An explicit constant-weight combination of `207` non-join blocks (`110` from `(0, 5)` planes, `49` from `(0, 1)` Schur planes, `36` from `(5, 1)` Schur planes, and `12` from `(0, 5)` Kummer cubic surfaces) equals `P_GM(G_b)(t)` identically at every tested order.
- `[T2, T3]` Because each flat family of algebraic cycles `[Z_m(t)]_{prim} in H^4_{prim}(X_t)` is horizontal for the Gauss-Manin connection (`nabla_{d/dt} [Z_m(t)]_{prim} = 0`) on `U = {t in C : t^2 notin {1/2, 1}}`, any constant-weight combination matching `[G_b]_{prim}` at `t = 0` coincides with the parallel-transported class `G_b(t)` on every smooth fiber `X_t` (`t in U`) by ODE uniqueness.
- `[T1]` At `32` finite off-curve fibers `t_0 in F_397 \ {0}` (including `t_0 = 6`) and `28` finite off-curve fibers `t_0 in F_433 \ {0}` (including `t_0 = 20`), all square-root and cube-root radicals split in `F_p`, and `f_1(t_0) g_1(t_0) + f_2(t_0) g_2(t_0) + f_3(t_0) g_3(t_0) = F_{t_0}(x)` holds as an exact polynomial identity with zero `t`-truncation.

---

## Target B results on Guillera's fourfold X_{5/3} at split primes p = 73, 229

### Geometric plane-freeness and structural rank bounds on X_{5/3}

Let `F_{5/3}(x_0, y_0, x_1, y_1, x_2, y_2) = sum_{k=0}^2 (x_k^6 + y_k^6) - 10 u_0 u_1 u_2` with `u_k = x_k y_k`, and let `X_{5/3} = {F_{5/3} = 0} subset P^5` denote Guillera's smooth sextic fourfold at `psi = 5/3`. We first prove two unconditional structural theorems governing subvarieties and reduced matrix factorizations on `X_{5/3}`.

**Proposition B.1 (Geometric `2`-plane-freeness of `X_{5/3}`) `[T2]`.**
Over `C` (and over `F_p_bar` for every prime `p > 7`), `X_{5/3}` contains zero `2`-planes `P^2 subset X_{5/3}`.

*Proof `[T2]`.* Suppose `Lambda cong P^2 subset X_{5/3}`. On `Lambda`, the degree-`6` product `u_0 u_1 u_2|_Lambda` splits into six linear forms `l_1 ... l_6`. Restricting `F_{5/3}|_Lambda = 0` to any constituent line `L = {l_r = 0} subset Lambda` forces `sum_{k=0}^2 (x_k(s, t)^6 + y_k(s, t)^6) = 0` identically on `L cong P^1` while at least one coordinate vanishes on `L`. That restriction leaves a sum of `m <= 5` sixth powers of linear forms equal to zero on `P^1`. By Vandermonde independence of pairwise non-proportional `6`-th powers on `P^1` (valid whenever `p > 7`), the nonvanishing linear forms on `L` must group into proportional pairs `z_a = c z_b` with `c^6 = -1` (or canceling triples). Carrying this pairing across the lines `{x_k|_Lambda = 0}` and `{y_k|_Lambda = 0}` forces `u_0 u_1 u_2|_Lambda = 0` identically on `Lambda`, say `x_2|_Lambda = 0`. Then `sum_{k=0}^1 (x_k^6 + y_k^6) + y_2^6 = 0` on `Lambda cong P^2` expresses `0` as a sum of `5` sixth powers of linear forms in `3` variables. Two pairs of those linear forms must be proportional and the fifth must vanish identically on `Lambda`. The remaining `4` linear forms on `Lambda cong P^2` then span at most `2` independent linear forms on `P^2`, which contradicts `dim Lambda = 2`.

**Proposition B.2 (Lower bound `r >= 4` and exclusion of cyclic surface rank `r = 5`) `[T2]`.**
Let `X = {F = 0} subset P^5` be any smooth hypersurface of degree `d >= 3`.

1. Every nontrivial reduced homogeneous matrix factorization `(Q_r, R_r)` of `F` (`Q_r(0) = R_r(0) = 0`, `Q_r R_r = R_r Q_r = F I_r`) satisfies `r >= 4`. Furthermore, `det(Q_r) = c F^k` with `2 <= k <= r - 2`.
2. No cyclic codimension-`3` Cohen-Macaulay surface ideal `I_Z subset k[x_0, ..., y_2]` with `F in m * I_Z` produces an Eisenbud-Shamash matrix factorization of rank `r = 5`; the admissible cyclic codimension-`3` surface Shamash ranks are `r in {4, 6, 7, 8, ...}`.

*Proof `[T2]`.* Because `X` is smooth, `F` is irreducible, so `det(Q_r) det(R_r) = F^r` and `Q_r(0) = R_r(0) = 0` imply `det(Q_r) = c F^k` with `1 <= k <= r - 1`. If `k = 1`, Jacobi's derivative formula `dF = c^{-1} Tr(adj(Q_r) dQ_r)` shows that every point of `V(I_{r-1}(Q_r)) subset P^5` lies in `Sing(X)`. By the Eagon-Northcott height theorem, the ideal `I_{r-1}(Q_r)` of `(r - 1) x (r - 1)` minors of an `r x r` matrix of positive-degree forms has height at most `(r - (r - 1) + 1)^2 = 4 < 6`. Hence `V(I_{r-1}(Q_r))` has dimension `>= 1` in `P^5`, which contradicts `Sing(X) = empty`. By symmetry `r - k != 1`, so `2 <= k <= r - 2`, which forces `r >= 4`. For a codimension-`3` Cohen-Macaulay ideal `I_Z` with minimal graded resolution `(1, b_1, b_2, b_3)`, Euler characteristic `1 - b_1 + b_2 - b_3 = 0` gives Shamash rank `r = 1 + b_2 = b_1 + b_3` (`b_1 >= 3, b_3 >= 1`). Achieving `r = 5` requires `(b_1, b_2, b_3) = (3, 4, 2)` or `(4, 4, 1)`. The first is impossible because `3` generators in codimension `3` form a regular sequence with Koszul Betti numbers `(1, 3, 3, 1)`, and the second is impossible by the Buchsbaum-Eisenbud structure theorem, which requires every codimension-`3` Gorenstein ideal (`b_3 = 1`) to have an odd number of minimal generators `b_1 in {3, 5, 7, ...}`.

### The Q(sqrt(19), zeta_12) non-ternary surface Z_19 and explicit rank-4, 6, 7, 8 matrix factorizations

Wave 2k worked at `p = 97`, where `(19 / 97) = -1` made `Q(sqrt(19))` inert. At the split primes `p = 73` (`psi = 5/3 = 26 mod 73`, `zeta_12 = 3`, `sqrt(19) = 26`, `alpha = 37`, `alpha^{-1} = 2`) and `p = 229` (`psi = 5/3 = 78 mod 229`, `zeta_12 = 18`, `sqrt(19) = 83`, `alpha = 184`, `alpha^{-1} = 173`), both `Q(sqrt(19))` and `Q(zeta_12)` split completely in `F_p` `[T1]`.

**Theorem B.3 (Non-ternary cross-paired `Q(sqrt(19), zeta_12)` surface `Z_19` and closed-form rank-`4, 6, 7, 8` matrix factorizations) `[T1, T2, T3]`.**
Define the norm-`1` algebraic number `alpha = (125 + 28 sqrt(19)) / 27` in `Q(sqrt(19))`, which satisfies `alpha * alpha^{-1} = 1` (`alpha^{-1} = (125 - 28 sqrt(19)) / 27`) and `alpha + alpha^{-1} = 250 / 27` (`125^2 - 19 * 28^2 = 15625 - 14896 = 729 = 27^2`). Let `omega = zeta_12^4` (`omega^2 + omega + 1 = 0`), `i = zeta_12^3`, and
```
L_k(u) = u_0 + omega^k u_1 + (5/3) omega^{2k} u_2    for k in {0, 1, 2},   where u_j = x_j y_j.
```
Since `L_0(u) L_1(u) L_2(u) = u_0^3 + u_1^3 + (125 / 27) u_2^3 - 5 u_0 u_1 u_2`, Guillera's polynomial admits the exact `3`-term cross-paired decomposition over `Q(sqrt(19), zeta_12)`:
```
F_{5/3} = ((x_0^3 - y_0^3) - i (x_1^3 - y_1^3)) * ((x_0^3 - y_0^3) + i (x_1^3 - y_1^3))
        + (L_1(u)) * (2 L_0(u) L_2(u))
        + (x_2^3 - alpha y_2^3) * (x_2^3 - alpha^{-1} y_2^3)
        = f_1 g_1 + f_2 g_2 + f_3 g_3.
```
This decomposition defines a degree-`18` complete-intersection surface `Z_19 = V(f_1, f_2, f_3) subset X_{5/3}` and yields four explicit matrix factorizations `(Q_r, R_r)` of `F_{5/3}` coupling all `6` variables across ranks `r in {4, 6, 7, 8}`:

1. Rank `4` (`4 x 4` reduced Koszul matrix factorization `(Q_4, R_4)`, `Q_4(0) = R_4(0) = 0`) `[T1, T2]`:
   - The unique degree-`2` minimal generator of `I_{Z_19}` is `f_2 = L_1(u)`, whose `6 x 6` Hessian matrix is block-anti-diagonal with determinant `-64 * (5/3)^2 != 0` (Hessian rank `6` at `p = 73` and `p = 229`). Under Wave 2k's ternary map `pi(x, y) = (x_0, x_1, x_2, v(y), q(y), b(y))`, any pulled-back quadric depends linearly on `(x_0, x_1, x_2, v(y))` plus `q(y)` and cannot pair `(x, y)` with full Hessian rank `6` without breaking the ternary projection locus (`dim d pi_p <= 4` wherever `d q_p, d b_p` drop rank on `V(v)`). Consequently this rank-`6` Hessian together with Proposition B.1 proves that `Z_19` cannot factor through `pi^* W` under any `GL_6` coordinate change `[T1, T2]`.
   - The Polishchuk-Vaintrob boundary-bulk character `ch(D_4) = -STr((dD_4)^6) / 720` reduces to `8` nonzero normal-form terms in `R(F_{5/3})_{12}` (`[Z_19]_{prim} != 0`) and attains a nonzero sum on the odd-exponent `S_6`-orbit `(0, 1, 2, 2, 3, 4)` (`51 mod 73` and `12 mod 229`, an orbit untouched by Wave 2k's even-exponent witnesses) `[T1]`.
   - Furthermore, the scalar homotopy annihilator ideal `(K_{Z_19})_6 = (f_1, g_1, f_2, g_2, f_3, g_3)_6` has dimension `340` out of `462` (`x_0^2 x_1^2 x_2^2 notin (K_{Z_19})_6`), and contains `m = u_0 u_1 u_2` `[T1, T2]`. Specifically, `span(f_3, g_3) = span(x_2^3, y_2^3)` places `u_2^3 = x_2^3 y_2^3` in `(f_3, g_3)_6`, while `(25 / 9) u_2^3 - u_0 u_1 u_2` vanishes at both points of `V(L_1, L_0 L_2) subset P^2_u` and hence lies in `(f_2, g_2)_6`. Because `R(F_{5/3})_{12}^T` is `1`-dimensional and spanned by `[m^2]`, Macaulay Gorenstein duality represents `lam_{5/3}` by multiplication against `c_psi m^2` into `R(F_{5/3})_{24}`. Thus `m in (K_{Z_19})_6` gives `m * ch(D_4) = 0` in `R(F_{5/3})_{18}`, which forces `m^2 * ch(D_4) = 0` in `R(F_{5/3})_{24}` and provides an independent Gorenstein proof that `lam_{5/3}(ch(D_4)) = 0` `[T1, T2]`.
2. Rank `6` (`6 x 6` `(1, 4, 5, 2)` Peskine-Szpiro single-linkage Shamash matrix factorization `(Q_6, R_6)`) `[T1, T2]`:
   Linking `Z_19` inside the complete intersection `W_{48} = V(f_2, (x_0 + y_0) f_1 + u_2 f_2 + (x_1 + y_1) f_3, F_{5/3})` (`deg W_{48} = 48`, sharing `1` minimal generator `f_2`) defines a degree-`30` codimension-`3` Cohen-Macaulay residual surface `Z'_{30} subset X_{5/3}` with minimal resolution `(1, 4, 5, 2)`. Folding its resolution via Eisenbud's unit-pruned Shamash homotopies yields `Q_6 R_6 = R_6 Q_6 = F_{5/3} I_6` with `8` nonzero reduced terms in `R(F_{5/3})_{12}` (`[Z'_{30}]_{prim} = -[Z_19]_{prim} != 0`) and `lam_{5/3}(ch(D_6)) = 0` at `p = 73, 229`.
3. Rank `7` (`7 x 7` `(1, 4, 6, 3)` universal Peskine-Szpiro linkage Shamash matrix factorization `(Q_7, R_7)`) `[T1, T2]`:
   For any `a = (a_1, a_2, a_3)^T`, `3 x 3` polynomial matrix `C`, `G = C a`, `Delta = det(C)`, and `F = h^T G - h_4 Delta`, we prove the universal closed-form `7 x 7` matrix factorization identity `Q_7 R_7 = R_7 Q_7 = F I_7` over `Z[C_{ij}, a_k, h_k, h_4]` given by
   ```
   d_1 = [G^T, -Delta],   d_2 = [[ [G]_x, cof(C) ], [ 0, a^T ]],   d_3 = [[ C ], [ -[a]_x ]],
   s_0 = [[ h ], [ h_4 ]],   s_1 = [[ -[h]_x, 0 ], [ -h_4 C^T, C^T h ]],   s_2 = [ a h^T - h_4 adj(C), [C^T h]_x ],
   Q_7 = [[ d_1, 0 ], [ s_1, d_3 ]],   R_7 = [[ s_0, d_2 ], [ 0, s_2 ]].
   ```
   Instantiating `a = (f_1, f_2, f_3)^T` with `0` shared generators (`deg G_1 = deg G_2 = 4, G_3 = F_{5/3}`) links `Z_19` to a degree-`78` surface `Z'_{78} subset X_{5/3}` of resolution `(1, 4, 6, 3)`. This construction produces `Q_7 R_7 = R_7 Q_7 = F_{5/3} I_7`, `8` nonzero reduced terms in `R(F_{5/3})_{12}`, and `lam_{5/3}(ch(D_7)) = 0` at `p = 73, 229`.
4. Rank `8` (`8 x 8` reduced non-split coupled extension matrix factorization `(Q_8, R_8)`, `Q_8(0) = R_8(0) = 0`) `[T1, T2]`:
   Coupling the two Galois-conjugate `Z_19` branches `(Q_4^{(1)}, R_4^{(1)})` (`f_2^{(1)} = L_1(u)`) and `(Q_4^{(2)}, R_4^{(2)})` (`f_2^{(2)} = L_2(u)`) via the positive-degree chain map `(Phi, Psi)` built from `phi_1 = L_0(u)` (`deg 2`) and `psi_1 = -2 L_0(u)^2` (`deg 4`) yields a reduced `8 x 8` matrix factorization `Q_8 R_8 = R_8 Q_8 = F_{5/3} I_8` with zero constant entries, `8` nonzero reduced terms in `R(F_{5/3})_{12}`, and `lam_{5/3}(ch(D_8)) = 0` at `p = 73, 229`.

### Exact multi-pair torus and cross-paired pullback obstruction theorem

We extract the exact Jacobian and torus invariance theorem that forces `lam_{5/3} = 0` across three cross-paired pullback hierarchies of arbitrary matrix size `2r x 2r`.

**Theorem B.4 (Multi-pair torus and cross-paired pullback obstruction beyond `pi^* W`) `[T1, T2]`.**
Let `lam_{5/3} : C[x_0, y_0, x_1, y_1, x_2, y_2]_{12} -> C` be the `Jac(F_{5/3})`-invariant Dwork-Guillera period functional supported on the `28` `T`-invariant monomials (`(2,2,2,2,2,2)` with weight `1`; `6` permutations of `(7,1,1,1,1,1)` with weight `psi`; `15` permutations of `(6,6,0,0,0,0)` and `6` permutations of `(12,0,0,0,0,0)` with weight `psi^2`), where `psi = 5/3`. Every monomial `(a_0, b_0, a_1, b_1, a_2, b_2)` in `supp(lam_{5/3})` satisfies the `3`-torus congruence
```
a_0 == b_0 == a_1 == b_1 == a_2 == b_2   (mod 6).
```
For each pair `(x_k, y_k)` (`k in {0, 1, 2}`), let `u_k = x_k y_k` and `E_k^- = y_k d_{y_k} - x_k d_{x_k}`, so `E_k^-(x_k^{a_k} y_k^{b_k}) = (b_k - a_k) x_k^{a_k} y_k^{b_k}` and `det d(u_k, P) / d(x_k, y_k) = E_k^-(P)`. Let `D = [[0, Q], [R, 0]]` be a matrix factorization of `F_{5/3}` of arbitrary rank `r >= 4`. Then `lam_{5/3}(-STr((dD)^6) / 720) = 0` holds unconditionally in each of the following three non-ternary cross-paired classes:

1. **Pair-swap-even cubic-fourfold pullbacks `Pi_2 = (u_0, q_0, u_1, q_1, u_2, q_2)` (`q_k = x_k^2 + y_k^2`):**
   Although `F_{5/3} = sum_{k=0}^2 (q_k^3 - 3 q_k u_k^2) - 10 u_0 u_1 u_2` is a smooth cubic fourfold `W_3 subset P^5`, every matrix factorization `D = Pi_2^* D_0` pulled back from `C[u_0, q_0, u_1, q_1, u_2, q_2]` has `STr((dD)^6) = P(u, q) det(d Pi_2)` where `P(u, q)` is even under `tau_0 : x_0 <-> y_0` while `det(d Pi_2) = 8 prod_{k=0}^2 (y_k^2 - x_k^2)` is odd under `tau_0`. Since `lam_{5/3}` is `tau_0`-invariant, `lam_{5/3}(STr((dD)^6)) = 0` (and in fact every `tau_0`-even functional vanishes on `Pi_2^*`).
2. **Three-pair cross-paired pullbacks `Pi_{2,2,2} = (u_0, p_0(x_0, y_0), u_1, p_1(x_1, y_1), u_2, p_2(x_2, y_2))` (`deg p_k = 3`):**
   Here `STr((dD)^6) = M(u, p) prod_{k=0}^2 E_k^-(p_k)`, where `deg(prod E_k^-(p_k)) = 9` leaves `deg M = 3`. Thus `M` is a linear combination of `p_0, p_1, p_2`. In every term, at least two pairs `k` receive only `u_k^0 E_k^-(p_k)` of `(x_k, y_k)`-degree `3`. Those two pairs satisfy `b_k - a_k in {-3, -1, +1, +3}` (`b_k - a_k != 0 mod 6`), so `lam_{5/3} = 0`.
3. **Two-pair `7`-generator cross-paired subalgebras `A_7 = C[u_0, p_0, u_1, p_1, u_2, f_3, g_3]` (`p_0 = x_0^3 - y_0^3`, `p_1 = x_1^3 - y_1^3`, `f_3 = x_2^3 - alpha y_2^3`, `g_3 = x_2^3 - alpha^{-1} y_2^3`):**
   This subalgebra contains `Z_19` and every higher-rank matrix factorization constructed inside `A_7` (including our rank-`4` Koszul `D_4` and rank-`8` coupled extension `D_8`; our rank-`6` and rank-`7` linked surfaces `Z'_{30}` and `Z'_{78}` also evaluate to `lam_{5/3} = 0` because geometric linkage satisfies `[Z']_{prim} = +-[Z_19]_{prim}` in `R(F_{5/3})_{12}`). Every `6`-form pulled back from `A_7` factors in `(x_0, y_0, x_1, y_1)` through `E_0^-(p_0) E_1^-(p_1) = -9 (x_0^3 + y_0^3)(x_1^3 + y_1^3)` times a polynomial in `(u_0, p_0, u_1, p_1, u_2, f_3, g_3)` of complementary degree `<= 6`, and in `(x_2, y_2)` through `d G_a ^ d G_b` (`G_a, G_b in {u_2, f_3, g_3}`), whose coefficient has degree `>= 2 + 3 - 2 = 3` in `(x_2, y_2)`. Therefore the `(x_0, y_0, x_1, y_1)` factor has total degree `<= 12 - 3 = 9`. However, the minimal multiple of `(x_0^3 + y_0^3)(x_1^3 + y_1^3)` inside `C[u_0, p_0, u_1, p_1]` satisfying `a_0 == b_0 (mod 6)` and `a_1 == b_1 (mod 6)` is `p_0(x_0^3 + y_0^3) p_1(x_1^3 + y_1^3) = (x_0^6 - y_0^6)(x_1^6 - y_1^6)` of degree `12 > 9`. Hence zero monomials in `supp(lam_{5/3})` can appear `[T2]`.

*Exhaustive ambient verification `[T1]`.* At both `p = 73` and `p = 229`, `verify_wave3b_offcurve_kuranishi_and_split73_psi53.py` evaluates `lam_{5/3}` on all `56` basis degree-`12` top-forms of `Pi_2`, all `3` basis degree-`12` top-forms of `Pi_{2,2,2}`, and all `11` basis degree-`12` top-forms of `A_7`. All `70` evaluations equal `0` at both primes.

---

## Positive controls, planted-fault negative controls, and open scope [T4]

### Summary of positive and planted-fault controls

All positive and planted-fault negative controls are executed automatically on every run of `verify_wave3b_offcurve_kuranishi_and_split73_psi53.py` `[T1]`:

- Target A positive controls: `rank(H_0) = 415` (`dim K = 11`); `66 / 66` directions in `{c_10 = 0}` satisfy `Phi_2 = ... = Phi_6 = 0` at `p = 397, 433`; `0 / 426` violations through order `8` on `F_{s, t_6, t_8, t_9}` and `F_{s, sigma, tau}`; `0` IVHS violations on `P_GM(G_b)(t)`; exact `207`-block constant-weight match across `3,095` series equations at `p = 397` (`1,857` at `p = 433`) and exact polynomial factorizations at finite off-curve fibers `t_0 = 6 mod 397` and `t_0 = 20 mod 433`.
- Target A planted-fault negative controls:
  - `NegCtrl_Dense_K10`: evaluates `K[10]` (`c_10 = 1`) and confirms nonzero `Phi_4(K[10])` at both `p = 397` and `p = 433`.
  - `Planted Fault A1`: omits `+4 t_8 t_9 A_0 A_5` from `F_{s, t_6, t_8, t_9}` and detects `48 / 426` Hodge violations at order `2`.
  - `Planted Fault A2`: omits the Dickson-Long cross-term `-3 i sigma ((1 - s^2) / s) x_2 x_3 (x_2^3 + x_3^3) x_4` from `g_{s, sigma}` and detects `40 / 426` Hodge violations at order `2`.
  - `Planted Fault A3`: flips `A_0 A_5 - A_1 L` to `A_0 A_5 + A_1 L` in the off-curve Gauss-Manin pencil and detects `58` IVHS violations at `p = 397` and `48` at `p = 433`.
  - `Planted Fault A4`: perturbs one active weight `w_{m_0} -> w_{m_0} + 1` in the `207`-block realization and detects `596` mismatched series coefficients at `p = 397` (`372` at `p = 433`).
- Target B positive controls: `lam_{5/3}(m^2) = 1 != 0` (`B0`); `0 / 4,752` Jacobian invariance errors at `p = 73, 229`; `Hess(f_2)` rank `6`; exact `Q_r R_r = R_r Q_r = F_{5/3} I_r` and nonzero `8`-term reduced Chern characters for all four ranks `r in {4, 6, 7, 8}`.
- Target B planted-fault negative controls:
  - `Planted Fault B1`: changes `psi -> psi + 1` in `lam_{5/3}` and detects broken `Jac(F_{5/3})`-invariance (`42` nonzero Jacobian evaluations out of `4,752` at each prime).
  - `Planted Fault B2`: perturbs `Q_6[0][0] -> Q_6[0][0] + x_0^2` in the rank-`6` linked Shamash matrix factorization and catches `Q_6 R_6 != F_{5/3} I_6`.
  - `Planted Fault B3`: tests a synthetic unannihilated candidate `m^2` against `lam_{5/3}` and confirms `lam_{5/3}(m * m) = 1 != 0`, whereas `m in (K_{Z_19})_6` annihilates `ch(D_4)` against `m^2` (with `x_0^2 x_1^2 x_2^2 notin (K_{Z_19})_6` confirming properness of `(K_{Z_19})_6`).

### Exact open mathematical scope [T4]

1. **Target A (`H3`) remaining global boundary `[T4]`:**
   Theorems A.3 and A.4 integrate `K_cube` (`4`-D) and `K_join` (`3`-D) in closed form to all orders, and Certificate A.2 shows `Phi_5 = Phi_6 = 0` on the entire `10`-D hyperplane `{c_10 = 0}` (with `Phi_7 = Phi_8 = 0` on `K[2], K[3], K[4], K[7]`). Determining whether the full `10`-dimensional formal germ `{c_10 = 0}` integrates to a single `10`-dimensional algebraic subvariety of `B_6` or splits at an order `s >= 7` on mixed combinations of `K_join + K_cube + <K[2], K[3], K[4], K[7]>` remains open `[T4]`. Extending the `207`-block non-join matrix factorization realization of `G_b` from the `1`-D off-curve pencil `F_t` to simultaneous `(t_6, t_8, t_9)` fibers where `t_8 t_9 != 0` also remains open `[T4]`.
2. **Target B (`H2`) remaining non-pair-pullback boundary `[T4]`:**
   Theorem B.4 restricts any matrix factorization on `X_{5/3}` achieving `lam_{5/3}(ch(D)) != 0` to constructions that satisfy `m notin (K_D)_6` and break the `2 x 2` pair-pullback structure `(u_k, p_k(x_k, y_k))` simultaneously across at least two of the three pairs `(x_k, y_k)`. In such a candidate, the defining entries must couple `x_j` with `x_k` (`j != k`) directly rather than through `u_j = x_j y_j` and `p_j(x_j, y_j)`, and cannot arise by geometric linkage or triangular extension from `Z_19` or ternary pullbacks `pi^* W` `[T4]`. Constructing or obstructing such `6`-way cross-pair-entangled surfaces or higher-rank maximal Cohen-Macaulay sheaves on `X_{5/3}` is the exact next step for Hypothesis `H2` `[T4]`.

---

## Reproducing the standalone verification

Run the standalone verifier from the repository or working directory:

```bash
python3 verify_wave3b_offcurve_kuranishi_and_split73_psi53.py
```

The script compiles its embedded portable C++20 helper into `.build_cache/`, executes all Target A and Target B positive and planted-fault checks in under `30` seconds, and writes the deterministic JSON receipt to `receipts/wave3b_carbon_receipt.json`.
