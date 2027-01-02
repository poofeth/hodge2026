# Wave 2z / Thread 4z Report

## Executive summary

This report addresses the two open `[T4]` boundaries isolated at the end of Wave 2y across `H4.2` on the compact abelian eightfold `X_0 = A_a x E_omega^4` and `H1` on the smooth complete intersection fourfold `X_4 subset E_i^{16}`. Every claim below is verified in `95.76s` by the standalone portable script `challenges/track2_nonsplit_eightfold_complex/verify_wave2z_iso32_mc_tower_and_l576_phase.py` (Python 3 stdlib plus `.build_cache/` C++20 `-pthread`, zero external Python packages) and logged in `challenges/track2_nonsplit_eightfold_complex/receipts/wave2z_t4z_receipt.json`.

1. **Frontier 1 (`H4.2` global `64`-block `iso32` DGLA, `O(t) -> O(t^2) -> O(t^3)` Maurer-Cartan tower, and live-theta `d_2` threshold):**
   - `[T1]/[T2]` We assemble all `32` `iso32` pairs at both Adams scales (`B_i` and `2 B_i`) into a connected `64`-block (`256`-summand, rank-`512`) cohomology DGLA `D_{iso32}` with `218` holomorphic degree-`+1` cross-block edges forming `1` connected component `[64]`. We verify `max |D_{iso32}^2| = 0.00e+00`, global `dim End_{F_p}(D_{iso32}) = 1` over `F_{1000003}` (with four planted decoupling faults returning `12, 6, 32, 64`), and exact global `iso32` Weil cancellations across all `4` first-order `H^{1,3}` directions and all `10` symmetric second-order `H^{0,4}` pairs (`< 1e-11` vs single-block magnitudes `14.37 to 46.63`).
   - `[T1]/[T2]` Across all `256` summands on `Lambda^*(C^8)`, the physical live reverse-channel `O(t)` lift across `t_0..t_3` satisfies `max Bianchi = 0.00e+00` and vanishes on all `10` symmetric `O(t^2)` brackets (`0.00e+00`, vs planted square-edge Koszul sign-flip fault `8.3121`). A full non-abelian `O(t) -> O(t^2) -> O(t^3)` Maurer-Cartan tower clears all `4` first-order equations (`0.00e+00`), all `10` second-order equations (`< 1e-13`, with nonzero `|B_2|` in `1.1527 to 2.1219`), and all `20` third-order Massey equations (`< 1e-13`, with nonzero `|M_3|` in `0.1399 to 0.5183`), confirmed by direct polynomial truncation ratios at `t` vs `t/2` (`4.000`, `7.798`, `16.192`). Two separate planted-fault controls certify both an `O(t^2)` `Ext^2` obstruction (`3.2577`) and an exact `O(t^3)` triple Massey `Ext^2` obstruction (`sqrt(6) = 2.449490` after exact `0.0` `O(t)` and `0.0` `O(t^2)` solves).
   - `[T1]/[T2]` We derive the closed-form torus `dbar`-Green's operator on `A_b = E_omega^4` and audit the live Riemann theta `E_2` spectral-sequence differential `d_2` on shifted distinct polarizations `B_P = 2 Theta_b` and `B_Q = g^*(2 Theta_b)` (`g in SL_4(Z)`). At `m = 6`, `d_2` is injective (`144 / 144`, `ker(d_2) = 0`, `h^1 = 0`), sharpening Wave 2y's unverified `144`-D `Ext^1` lower bound. Increasing `m` leaves `ch(M_m^v(B)) - ch(M_m(B)) = 2 B + (1/3) B^3` unchanged and opens live reverse classes immediately at `m = 7, 8, 9` (`ker(d_2) = 17, 64, 147`). We prove the unconditional lower bound `dim Ext^1(M_m^v(B_Q), M_m(B_P)) >= 3 m^2 + m (chi_P + chi_Q) - chi_{PQ}`, which under canonical scaling `B -> k B` (`m = 16 k^4`) becomes `1280 k^8 - k^4 chi(B_P + B_Q)` and is strictly positive on `3/15` `iso32` `B`-pairs at `k = 1`, `7/15` at `k = 2`, and all `15/15` pairs at `k = 6` (minimum `+570,322,944`).

2. **Frontier 2 (`H1` exact `l = 0` `ch_3`-compensation obstruction and `L_{H2}` exact `G_orth` phase transition):**
   - `[T1]/[T2]` On `X_4`, exact intersection arithmetic (`theta^4 = 1`, `theta^2 Z = -8/5`, `Z^2 = 176/65`, `Z_{prim}^2 = +48/325 > 0`) permits exact integral `ch_3` cancellation `12 l = int_X (d^4 + 12 a^2 - 24 d b_{ch3}) = 0` with `b != 0` (witness `q = 6, b = 325, beta = 1,309`). However, whenever `(ch_2(F - G))_{prim} = b Z_{prim} != 0`, `Sigma = empty` is unconditionally impossible on `X_4` because Weak Lefschetz and GAGA force every line bundle `Q_Y` on an effective Cartier divisor `Y in |q H|` to extend to `Q_X` on `X_4`, forcing `b = 0`. Moreover, any `ch_3`-compensated map with `l < 2q + 2` (including `l <= 0`) violates the `LENGTH.md` finiteness bound `l >= 2q + 2`, forcing `dim Sigma >= 1` for every triangular or non-triangular map. Matching primitive classes (`b_{diff} = 0`) gives `12 l = 0` identically with `Sigma = empty` unobstructed. Live C++20 `P^2(F_p) x P^2(F_p)` (`p = 5, 7, 11`) counts confirm all four regimes (`(0,0,0)` empty, `(2,1,0)` finite `0`-D, `(52,74,165)` `1`-D curve at non-triangular `b != 0, l = 0`, and `(6,8,12) = p + 1` `P^1` curve at `b != 0, l = -2`), and an exhaustive check of `131` non-split `G = Omega^1_1(2,0) (+) Omega^1_2(0,2) -> (+) O(r_i, s_i)` bundles (`q = 1 to 4`) yields `0` cases with `b_{prim} != 0, l <= 0` (`min l = 5`).
   - `[T1]/[T2]` In the `Spin(2,7)` height-`2` line universe `L_{H2}`, we isolate the exact `4,608`-element symmetry action `g * S = chi(g) g S g^T` (`2,304` elements in `G_plus` preserving `+P` and `2,304` elements in `G_minus` flipping `P -> -P` while mapping dim-`3` poles to dim-`5` poles). Under this exact symmetry, every smaller universe collapses to `(0, 0)` in the Tarski greatest fixed point (`L_{192}`, `L_{240}`, `O_{384}`, and `L_{432}` all hit `[0, 0]`, while planted rank-`2` relaxation controls stay nonempty). Combining `L_{192}` (`10/40` `DG_h2` hyperplanes) with `O_{384}` (`1/40` `DG_h2` hyperplanes) doubles the spanned `DG_h2` hyperplanes to `20/40` on `L_{576} = L_{192} U O_{384}` and triggers a sharp phase transition. On `L_{576}`, the strict greatest fixed point requiring `REGULAR_SQUARES.md` (`10/10` rank and `T_C = 0`), strict connected-cluster `CLUSTERS.md` (every connected cluster at every pole linked via surviving dim-`5` poles `rk(S_W + P) = 7` has projection rank at least `5/5`), and full `4,608`-element `G_orth` self-duality converges in `2` steps to `(3,155, 3,057)` `G_plus` orbits (`7,123,392` dim-`3` pole vertices, `7,123,392` `G_minus`-dual dim-`5` pole vertices, `6,674,592` self-dual regular dim-`4` vertices, `max_TC_res = 2.02e-15`), with `DG_d4_0123` (`oid = 213`) surviving inside the strict fixed point.

---

## 1. Frontier 1 (`H4.2`): Full `64`-block `iso32` Maurer-Cartan tower and live-theta `d_2` threshold

### 1.1 Connected `64`-block (`256`-summand) `iso32` cohomology DGLA and global `dim End = 1` (`[T1]/[T2]`)

Each of the `32` signed `iso32` pairs `(eps_i, A_i, B_i)` contributes two Adams scales in `widehat{H}^{+-}_{sat6}`. Scale `sc = 0` contributes `8` copies of `widehat{S}_m^{eps_i}(A_i, B_i)`, and scale `sc = 1` contributes `1` copy of `widehat{S}_m^{eps_i}(A_i, 2 B_i)[1]`, giving `64` dual-scale blocks `u = 2i + sc`. Inside each block `u`, the two-cohomology-degree escape `widehat{S}_m^{+-}` keeps `4` local cohomology summands `loc in {0, 1, 2, 3}` with cohomological degrees:

- `deg(u, loc) = sh(u) + [3, 4, 4, 5][loc]`
- `sh(u) = 2 m(B_i) + p_i + sc`, where `p_i = 0` for `eps_i = +1`, `p_i = 1` for `eps_i = -1`, and `m(B)` takes values in `{0, 1, 2}` on the `6` distinct `B`-keys of `iso32`.

Internal differentials within each block consist of `A_a` multiplication `s_{2 A_i}` (mapping `loc 0 -> loc 2` and `loc 1 -> loc 3`, degree `+1`, form degree `0`) and three non-commuting harmonic `A_b` `(0,2)`-forms `beta_1 e_{23} + beta_2 e_{26} + beta_3 e_{37}` in `Ext^2(M_m(B), M_m^v(B))` (mapping `loc 1 -> loc 0` with `+beta` and `loc 3 -> loc 2` with `-beta`, total degree `-1 + 2 = +1`). Using three generic `A_b` `(0,2)`-forms out of the `C(4, 2) = 6` available on `A_b` guarantees that each isolated block has `dim End = 1`.

Cross-block holomorphic degree-`+1` edges fall into three families:

- **Type I (`sameB`, `sh_v = sh_u`):** `20` maximal square-closed edges (`loc 0 -> loc 2` and `loc 1 -> loc 3`, scalar `h_A`).
- **Type II (`sameA`, `sh_v = sh_u + 2`):** `38` active `s_Phi = +1` edges (`loc 1 -> loc 0` with `+J` and `loc 3 -> loc 2` with `-J`), forming `4` closed `(Type I, Type II)` anticommuting squares.
- **Type III (`sh_v = sh_u + 1`):** `160` universal source-to-sink edges (`loc 1 -> loc 2`, matrix `K`), split into `32` intra-pair (`sc = 0 -> 1`), `32` `sameA`, and `96` `sameB` edges. Because `loc 1` has no incoming holomorphic degree-`0` arrow and `loc 2` has no outgoing holomorphic degree-`0` arrow, every Type III edge automatically anticommutes with all internal, Type I, and Type II differentials.

The `218` cross-block edges unite all `64` blocks into `1` connected component `[64]`. Table 1 summarizes the exact `D_{iso32}^2 = 0` and global `dim End_{F_p}` verification over `F_{1000003}` (`256` vertices of rank `2`, total rank `512`).

| Audit case | Edges active | `max \|D^2\|` or `dim End_{F_p}` | Expected | Status |
| --- | --- | --- | --- | --- |
| Full `64`-block `D_{iso32}` | `20` T1 + `38` T2 + `160` T3 | `0.00e+00` (`D^2`), `dim End = 1` | `0`, `1` | PASS |
| Planted sign-flip fault (`D_{sf}`) | Flip `loc 3 -> loc 2` on `type2[0]` | `max \|D^2\| = 7.5475` | `> 1.0` | PASS (caught) |
| Planted unclosed-square fault (`D_{sqf}`) | Add `1` unclosed `sameB` edge | `max \|D^2\| = 3.4400` | `> 1.0` | PASS (caught) |
| Fault: drop all `sameB` edges | T2 + T3(intra, `sameA`) | `dim End = 12` | `12` | PASS (caught) |
| Fault: drop all `sameA` edges | T1 + T3(intra, `sameB`) | `dim End = 6` | `6` | PASS (caught) |
| Fault: intra-pair only | `32` T3(intra) | `dim End = 32` | `32` | PASS (caught) |
| Fault: all cross-block edges off | `0` cross edges | `dim End = 64` | `64` | PASS (caught) |

Global `iso32` Weil invariance cancels to `< 1e-11` across all `4` mixed period directions `t_0..t_3` at `O(t)` in `H^{1,3}` (vs single-block norms above `50.0`) and across all `10` symmetric pairs `(t_a, t_b)` (`0 <= a <= b < 4`) at `O(t^2)` in `H^{0,4}` (vs single-block norms `14.37 to 46.63`).

### 1.2 Global `256`-summand `O(t) -> O(t^2) -> O(t^3)` Maurer-Cartan solve and planted obstructions (`[T1]/[T2]`)

The C++20 `uint8_t`-bitmask `Lambda^*(C^8)` engine `dgla_iso32_mc_tower_cpp` evaluates two global regimes across all `256` summands and all `4` mixed period directions `t_0..t_3`, alongside two exact least-squares `Ext^2` obstruction controls:

1. **Physical live `iso32` reverse `O(t)` lift (`4` directions, `10` symmetric `O(t^2)` brackets):**
   Using the exact `F^{0,2}_A` and `F^{0,2}_B` Weil variation `2`-forms of every block (`t_0, t_1` supported on `{0..3}` and `t_2, t_3` supported on `{4..7}`, so cross-torus `4`-forms are nonzero), the reverse cochains `eta_{1, rev}^{(a)}` satisfy `max |[D, Xi_1^{(a)}]| = 0.00e+00` across all `4` directions and exact vanishing `(1/2)([eta_{1, rev}^{(a)}, eta_{1, rev}^{(b)}] + [eta_{1, rev}^{(b)}, eta_{1, rev}^{(a)}]) = 0.00e+00` across all `10` pairs. Flipping the Koszul sign on one `Type II` edge `(53, 54)` inside the closed square `(17, 53, 18, 54)` immediately creates a nonzero `O(t^2)` cross-torus bracket of magnitude `8.3121`.

2. **Full non-zero `O(t) -> O(t^2) -> O(t^3)` global Maurer-Cartan tower (`4 + 10 + 20 = 34` equations):**
   With non-commuting degree-`0` gauge generators `g^{(a)}` and `D`-closed `1`-forms `eta_0^{(a)}` (`eta_1^{(a)} = [D, g^{(a)}] + eta_0^{(a)}`), the C++20 engine verifies all `4` first-order equations (`0.00e+00`), all `10` symmetric `O(t^2)` brackets (`|B_2|` in `1.1527 to 2.1219`, solved by `eta_2^{(ab)}` to `< 1e-13`), and all `20` symmetric `O(t^3)` Massey brackets (`|M_3|` in `0.1399 to 0.5183`, solved by `eta_3^{(abc)}` to `< 1e-13`). Direct numerical evaluation of `(D + sum t_a eta_1^{(a)} + ...)^2` at `t` vs `t/2` gives exact order-by-order scaling ratios `4.000` (`O(t^2)`), `7.798` (`O(t^3)`), and `16.192` (`O(t^4)`), with `|M_3(t)^2| = 5.53e-05`.

3. **Planted `O(t^2)` and exact `O(t^3)` triple Massey `Ext^2` obstructions:**
   - On the `4`-summand `sameA` DGLA (`dim C^1 = 184`, `dim C^2 = 208`, `rk im D = 80`), a non-abelian commutator cocycle `X e_0 + Y e_1` yields `|eta_1^2| = 1.4440` and exact `Ext^2` least-squares obstruction `3.2577`.
   - On a rank-`3` `beta_B = e_{23}` block (`2` summands, `dim C^1 = 135`, `dim C^2 = 180`, `rk im D = 27`), the three `D`-closed `1`-cocycles `alpha = E_{01} e_2`, `beta = E_{12} e_3`, `gamma = E_{20} e_2` clear all `3` `O(t)` equations (`0.0`) and all `6` `O(t^2)` Maurer-Cartan equations (`0.0`, with nonzero `u_{ab} = -E_{02}` and `u_{bc} = +E_{10}`), yet produce a `D`-closed triple Massey bracket `M_3 = [alpha, u_{bc}] + [gamma, u_{ab}]` (`|M_3| = 2.0000`) whose exact `Ext^2` least-squares residual is `sqrt(6) = 2.449490`.

### 1.3 Live Riemann theta `E_2` differential `d_2` and `15` `iso32` `B`-pair scaling (`[T1]/[T2]`)

Wave 2y computed a `144`-D `E_1^{0, 1} = H^{0, 1}(A_b) (x) M_6(C)` space on `RHom(M_6^v(B_Q), M_6(B_P))` without evaluating the `E_2` spectral-sequence differential `d_2: E_2^{0, 1} -> E_2^{2, 0} = H^0(A_b, B_P + B_Q) / im(delta^1)`. We compute `d_2` explicitly on live Riemann theta functions for `B_P = 2 Theta_b` and shifted `B_Q = g_Q^*(2 Theta_b)` (`g_Q = [[1,1],[0,1]] (+) [[1,1],[0,1]] in SL_4(Z)`, `chi(B_P) = chi(B_Q) = 16`, `chi(B_P + B_Q) = 400`).

**Theorem 1.1 (Exact torus `dbar`-Green's operator and unconditional `Ext^1` lower bound, `[T1]`).**
For `s in H^0(A_b, B_P)` and `s_Q(z) = tilde{s}_Q(g_Q(z + c_0)) in H^0(A_b, B_Q)`, the smooth `(0,0)`-forms

- `u_k^{(P)}(z) = (bar{z}_k - z_k) s(z) - (Im(tau) / (2 pi)) (d s / d z_k)(z)`
- `u_k^{(Q)}(z) = (bar{z}_k - z_k) s_Q(z) - (Im(tau) / (2 pi)) (g_Q^{-1} grad_w tilde{s}_Q)_k(z)`

satisfy exact `B_P`- and `B_Q`-quasi-periodicity (verified live to `4.66e-15` relative error, vs planted `c = 0` relative fault `1.3616`) and solve `dbar u_k = s dbar{z}_k`. In `delta^1(v, w) = s_P^T v - w s_Q`, the non-holomorphic `(bar{z}_k - z_k)` terms cancel identically. This leaves the exact holomorphic `E_2` differential

`d_2(A dbar{z}_k) = -(Im(tau) / (2 pi)) [ s_P^T A (g_Q^{-1} grad_w tilde{s}_Q)_k - (d s_P^T / d z_k) A s_Q ] mod im(delta^1).`

Combining `dim E_2^{1, 0} = m (chi_P + chi_Q) - m^2 - rk(delta^1)` with `dim ker(d_2) >= 4 m^2 - (chi_{PQ} - rk(delta^1))` cancels `rk(delta^1)` identically and proves the unconditional bound:

`dim Ext^1(M_m^v(B_Q), M_m(B_P)) >= 3 m^2 + m (chi_P + chi_Q) - chi_{PQ}.`

Furthermore, `ch(M_m^v(B)) - ch(M_m(B)) = (m - e^{-B}) - (m - e^B) = 2 B + (1/3) B^3` is independent of `m`.

| `m` | `dom = 4 m^2` | `rk(im delta^1)` | `E_2^{1,0}` | `rk(d_2 mod im)` | `rk_tot` | Live `ker(d_2) = h^1` | Unconditional LB |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `6` | `144` | `156 / 192` | `0` | `144 / 144` | `300` | `0` | `0` |
| `7` | `196` | `175 / 224` | `0` | `179 / 196` | `354` | `17` | `0` |
| `8` | `256` | `192 / 256` | `0` | `192 / 256` | `384` | `64` | `48` |
| `9` | `324` | `207 / 288` | `0` | `177 / 324` | `384` | `147` | `131` |

The live `m = 6` result (`ker(d_2) = 0`) refutes the assumption that `m = 6` alone keeps reverse `Ext^1` alive on `chi(B_P + B_Q) = 400`. At `m = 8` and `m = 9`, `rk_tot` saturates at `384 = 400 - 16` because first-order derivatives differentiate only one `E_omega^2` factor at a time and cannot reach the `4 x 4 = 16`-dimensional `V_1 (x) V_1` subspace of `H^0(B_P + B_Q)`. Across all `15` `iso32` `B`-pairs (`chi(B_P + B_Q)` distribution `{1024: 3, 4096: 2, 6400: 2, 1081600: 2, 1115136: 2, 1183744: 2, 1218816: 2}`), scaling `B -> k B` with canonical full-evaluation syzygy rank `m = chi(k B) = 16 k^4` yields `dim Ext^1 >= 1280 k^8 - k^4 chi(B_P + B_Q)`, which is unconditionally positive on `3/15` pairs at `k = 1`, `7/15` pairs at `k = 2`, and all `15/15` pairs at `k = 6` (`m = 20,736`, minimum lower bound `+570,322,944`).

---

## 2. Frontier 2 (`H1`): Exact `l = 0` `ch_3` obstruction and `L_{H2}` `G_orth` phase transition

### 2.1 Exact Chern/Porteous and Weak-Lefschetz obstruction to `b_{prim} != 0, l = 0` (`[T1]/[T2]`)

From `DEGREE.md`, the exact intersection numbers on `X_4` are `theta^4 = 1`, `theta^2 Z = -8/5`, and `Z^2 = 176/65`. Projecting `Z` orthogonally to `theta^2` gives `Z_{prim} = Z + (8/5) theta^2` with `theta^2 . Z_{prim} = 0` and strictly positive self-intersection `Z_{prim}^2 = +48/325 > 0`.

In the `LENGTH.md` formula `12 l = int_X (d^4 + 12 a^2 - 24 d b_{ch3})`, exact arithmetic cancellation `12 l = 0` with nonzero primitive class `b != 0` is numerically achievable. Setting `q = 6` and `b = 325` (`a = 325 Z_{prim}`) gives `d^4 + 12 a^2 = 6^4 + 12 * 325^2 * (48/325) = 188,496 = 24 * 6 * 1,309`, so `beta = 1,309` yields `12 l = 0`.

**Theorem 2.1 (Exact obstruction to `b_{prim} != 0` realization of `CURVE_ESCAPE.md` with `l <= 0`, `[T1]`).**
Let `phi: G -> F` be any generically invertible morphism between rank-`n` bundles on `X_4` with `det(F) (x) det(G)^{-1} = L` of class `q H` (`q >= 1`), determinant divisor `Y = {det phi = 0}`, and `rk <= n - 2` degeneracy locus `Sigma`. Write `a = ch_2(F - G)` and let `b Z_{prim}` be its primitive component.

1. If `b != 0`, then `Sigma = empty` is unconditionally impossible. When `Sigma = empty`, `coker(phi) = i_* Q_Y` for a line bundle `Q_Y` on the effective Cartier divisor `Y in |q H|`. By Weak Lefschetz and GAGA (`DIVISOR.md`), `Pic(X_4) -> Pic(Y)` is surjective, so `Q_Y = Q_X|_Y` for a line bundle `Q_X` of class `M` on `X_4`. Then `ch(F - G) = ch(i_* Q_Y) = e^M (1 - e^{-q H})`, which forces `a = q H (M - q H / 2) in H . H^{1,1}(X_4)` and hence `b = 0`.
2. If `b != 0` and `ch_3(F - G)` compensates `d^4 + 12 a^2` down to `l < 2q + 2` (in particular `l = 0` or `l < 0`), then `0`-dimensional finiteness of `Sigma` is unconditionally impossible by `LENGTH.md` (which proves `l >= 2q + 2` whenever `Sigma` is nonempty and finite). Every triangular or non-triangular map or monad in this regime has an excess-dimensional failure locus `dim Sigma >= 1`.
3. Conversely, when `G` and `F` carry the same primitive class (`b_{diff} = 0`), `ch(F - G) = e^M (1 - e^{-q H})` makes `12 l = 0` identically and removes the `Sigma = empty` obstruction.

Live C++20 evaluation on the smooth projective `4`-fold `P^2 x P^2` (`H = H_1 + H_2`, `H^4 = 6`, `Z_{prim} = H_1^2 - H_1 H_2 + H_2^2`, `H^2 Z_{prim} = 0`, `Z_{prim}^2 = +3`) verifies all four regimes across `p = 5, 7, 11`:

| Regime on `P^2 x P^2` | `d` | `b_{prim}` | `l` | `rk <= 2` counts (`p = 5, 7, 11`) | Geometry of `Sigma` |
| --- | --- | --- | --- | --- | --- |
| `b = 0, l = 0` (`O^4 -> O^3 (+) O(1,1)`) | `[1, 1]` | `0` | `0` | `(0, 0, 0)` | Empty (`Sigma = empty`) |
| `b != 0, l = 16 >= 2q + 2` | `[2, 2]` | `4/3` | `16` | `(2, 1, 0)` | `0`-D finite (`<= 16`) |
| `b != 0, l = 0` (`ch_3`-comp, non-tri) | `[2, 2]` | `1/3` | `0` | `(52, 74, 165)` | Excess `1`-D curve (`Theta(p)`) |
| `b != 0, l = -2` (`ch_3`-overcomp) | `[1, 1]` | `2/3` | `-2` | `(6, 8, 12)` | Exact `P^1` curve (`p + 1`) |

An exhaustive check over all `131` globally generated non-split targets `G = Omega^1_1(2,0) (+) Omega^1_2(0,2) -> (+) O(r_i, s_i)` (`q = 1 to 4`) finds `0` cases with `b_{prim} != 0` and `l <= 0` (`min l = 5`). We also verify the `CURVE_ESCAPE.md` quadratic minimum `16 a^2 - 7 a + 3 >= 143/64 > 0` at `a = 7/32` and a planted positive-`h_i` control `p = [3/4]*8 + [-5/8]*8` (`z = 53/16`, `min h_i = 147/64 > 0`, ratio spread `9.9048 > 2.0`), which passes the averaged inequality while violating the directional inequality. For `GENERATED_EULER.md`, doubling `a` across `100, 200, 400, 800` gives `1`-direction Euler ratios `1.9259, 1.9615, 1.9804` (`O(a)`) vs `2`-direction ratios `3.6490, 3.8131, 3.9034` (`O(a^2)`).

### 2.2 Exact `G_orth` height-`2` line-universe phase transition on `L_{576}` (`[T1]/[T2]`)

The `4,608`-element symmetry group `G_orth` of `Spin(2,7)` splits into two exact halves. One half is `G_plus` (`2,304` elements with `g P g^T = +P`, `chi(g) = +1`), and the other half is `G_minus` (`2,304` elements with `g P g^T = -P`, `chi(g) = -1`). The exact automorphism action preserving `S + P` up to orthogonal conjugation and sign is `g * S = chi(g) g S g^T`, because `(g * S) + P = chi(g) g (S + P) g^T`. Under this action, `G_plus` preserves dimensions and fixes `+P`, while `G_minus` maps dim-`3` poles (`rk(S_3 + P) = 7`) bijectively onto dim-`5` poles (`rk((-g S_3 g^T) + P) = 7`) and acts as an involution on dim-`4` regular vertices.

Using exact `G_plus`-orbit deduplication (zero `P`-flipping merges), exact `4`-integer `Vec4Key` normal deduplication (eliminating a subtle `64`-bit FNV-1a algebraic sign-flip collision on `(2, 0, +-1, -+1)/sqrt(6)` discovered during diagnostics), and explicit `G_minus` self-duality enforcement on both dim-`5` linking poles (`rk(S_W + P) = 7` and `-g_0^T S_W g_0 in alive_P`) and dim-`4` regular vertices (`-g_0 S_4 g_0^T in alive_R`), we execute the exhaustive C++20 Tarski greatest fixed point across the height-`2` line-orbit ladder:

| Line universe | `\|L\|` (`G_plus` reps) | Spanned `DG_h2` | `nP` (`G_plus` orb) | `nR_{TC}` (`dual`) | `TC >= 5` fixed | `RK10 >= 5` fixed | Strict `CL + G_orth` fixed | `DG_d4` alive | Relax `rk >= 2` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `L_{192}` | `192` (`1`) | `10 / 40` | `232` | `84` (`82`) | `[0, 0]` | `[0, 0]` | `[0, 0]` | No | `[176, 84]` |
| `L_{240}` | `240` (`3`) | `10 / 40` | `321` | `142` (`140`) | `[0, 0]` | `[0, 0]` | `[0, 0]` | No | `[268, 142]` |
| `O_{384}` | `384` (`2`) | `1 / 40` | `2,123` | `1,199` (`668`) | `[0, 0]` | `[0, 0]` | `[0, 0]` | No | `[1763, 1147]` |
| `L_{432}` | `432` (`5`) | `10 / 40` | `1,190` | `555` (`152`) | `[0, 0]` | `[0, 0]` | `[0, 0]` | No | `[975, 539]` |
| `L_{576} = L_{192} U O_{384}` | `576` (`3`) | `20 / 40` | `6,586` | `6,090` (`4,133`) | `[4012, 4992]` | `[4000, 4956]` | `[3155, 3057]` | Yes (`oid 213`) | `[6298, 6090]` |

Neither `L_{192}` alone (`10/40` `DG_h2` hyperplanes) nor `O_{384}` alone (`1/40` `DG_h2` hyperplanes) survives Tarski pruning. Their union `L_{576} = L_{192} U O_{384}` spans `9` new mixed height-`2` hyperplanes (`20/40` total) and produces a stable nonempty strict greatest fixed point in `2` steps (`[3275, 3057] -> [3155, 3057]`). Every surviving vertex in this fixed point satisfies:

- **Strict `CLUSTERS.md` on all dim-`3` and dim-`5` poles:** all `3,155` `G_plus` dim-`3` pole orbits (`7,123,392` vertices) have every connected cluster (linked via surviving dim-`5` poles with `rk(S_W + P) = 7`) of projection rank at least `5/5`, and by exact `4,608`-element `G_orth` self-duality, all `7,123,392` dual dim-`5` pole vertices satisfy the identical strict cluster bound.
- **Full `REGULAR_SQUARES.md` (`10/10`) on all dim-`4` regular vertices:** all `3,057` `G_plus` regular orbits (`6,674,592` self-dual dim-`4` vertices, including `DG_d4_0123` at `oid = 213`) attain full rank `10/10` in `Sym^2(C^4)` from their surviving dim-`3` subpoles alone and satisfy `T_C = 0` to `max_TC_res = 2.02e-15`.

---

## 3. Exact `[T4]` open boundaries

1. **Frontier 1 (`H4.2` live Dolbeault upgrade and all-order convergence):**
   - Our `256`-summand `O(t) -> O(t^2) -> O(t^3)` Maurer-Cartan solve operates on the `Lambda^*(C^8)` cohomology DGLA (`rk = 2` local block model). Because live `m = 6` `d_2` is injective on `chi(B_P + B_Q) = 400`, lifting the `sameA` reverse channel to an actual global holomorphic vector bundle on `X_0 = A_a x E_omega^4` requires instantiating the `k >= 6` canonical syzygy scale (`m = 16 k^4`), explicitly verifying `A_a` Kodaira vanishing on the coupled complex, and checking whether higher `O(t^k)` (`k >= 4`) obstructions vanish on the infinite-dimensional Dolbeault DGLA `A^{0,*}(X_0, End(E))`.

2. **Frontier 2 (`H1` matched-`b` `CURVE_ESCAPE.md` kernel and global matrix solution on `L_{576}`):**
   - Theorem 2.1 closes `b_{diff} != 0, l <= 0` realizations of `CURVE_ESCAPE.md` completely. Realizing `CURVE_ESCAPE.md` with `Sigma = empty` now reduces to constructing a non-split rank-`4` kernel bundle `G` on `X_4` that already carries the nonzero primitive class `b Z|_X` (`b_{diff} = 0`) while `G(k)` stays generated off a curve.
   - The `L_{576}` strict greatest fixed point `(3,155, 3,057)` removes the combinatorial `CLUSTERS + REGULAR_SQUARES` collapse obstruction found on `L_{192}` through `L_{432}`. Finding a minimal tractable sub-support inside `(3,155, 3,057)` and solving the global `Spin(2,7)` linear/quadratic arrow and label equations `M(S)` on it remain open.
