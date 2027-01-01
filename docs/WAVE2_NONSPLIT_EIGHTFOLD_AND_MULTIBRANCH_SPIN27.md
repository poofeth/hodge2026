# Wave 2 Thread 4 Report: Non-split quartic-CM Weil eightfolds (`H4b`) and multi-branch or rank-2 moving-inertia `Spin(2, 7)` correspondences (`H1b`)

Date: 2026-12-31.
Model slot: Gemini 4 Neon (XHigh), Wave 2 Thread 4 (clean-slate exploration).
Primary verifier: [challenges/track2_nonsplit_eightfold_complex/verify_wave2_nonsplit_and_multibranch.py](../challenges/track2_nonsplit_eightfold_complex/verify_wave2_nonsplit_and_multibranch.py) (`exit 0`, pure Python stdlib).

## Executive summary

This report settles the exact-scope questions isolated by the step-back review on Hypotheses `H4b` and `H1b`, separating what fails unconditionally from what survives as a concrete constructive target.

1. **Problem 1(a) (`H4b`, unstable rank-8 vector-bundle filtrations of character `8 * w42_d68` with all graded pieces of rank at least 2 and non-flat curvature):**
   - **`[T1]` / `[T2]` The 17-adic Chern-polynomial obstruction does not extend to rank at least 2 non-flat splits.** We construct smooth, full-rank-Jacobian Hensel-lifted `Z_17` solutions (even inside the place-symmetric `W' = 0` subalgebra) for `2 + 6` (lifted to `17^8`, Jacobian determinant `4 mod 17`), `3 + 5` (lifted to `17^6`, Jacobian rank `5 / 5`), and `4 + 4` (lifted to `17^6`, Jacobian rank `8 / 8`). All three two-step partitions also admit real solutions passing our coupled Hermitian-Yang-Mills (HYM) Weil-Bogomolov curvature inequalities when the first Chern class has a nonzero `H`-slope (`u != 0`). By contrast, the four-step partition `2 + 2 + 2 + 2` is strictly overdetermined in cohomology (`16` variables against `20` equations in the symmetric `W' = 0` ring; `28` against `35` asymmetric; `36` against `48` with `W'`), and its `c_L = 1 mod 17` locus fails at `c_3(L_1^[3]) = 2,176 = 17 * 128 != 0 mod 17^2`.
   - **`[T2]` New differential-geometric closure of all `H`-slope-semistable rank-8 sheaves and all balanced zero-`c_1` or negative-norm-slope unstable filtrations (commuting-holonomy rank-9 floor).** Because `ch_2(E')|_{L_1 L_2} = 0`, summing the exact HYM cross-curvature identity across the polystable graded pieces `G_s` of any locally free filtration forces `sum (u_s^2 - 2 v_s^2) / r_s >= 0`, where `c_1(G_s) = u_s(L_1 + L_2) + v_s sqrt(2)(L_1 - L_2)`. Every nontrivial filtration with `sum (u_s^2 - 2 v_s^2) / r_s < 0` (including every pure `L_1 - L_2` slope split) is impossible. When `c_1(G_s) = 0` for all `s` (which is automatically forced on every `H`-slope-semistable sheaf since `u_s = 0` gives `-2 sum v_s^2 / r_s >= 0`), the cross-curvature vanishes pointwise, the Bianchi identity forces `[F_s^(1), F_s^(2)] = 0`, and realizing `ch_3|_{L_1^[3]} != 0`, `ch_3|_{L_2^[3]} != 0`, and `ch_4|_{W_1 W_2} != 0` via traceless commuting-holonomy tensor blocks `U_a (x) V_a` requires total rank at least `9 > 8`.
   - **Exact adjacent gap left open for 1(a):** Strictly nonzero `H`-slope (`sum (u_s^2 - 2 v_s^2) / r_s > 0`) locally free `2 + 6`, `3 + 5`, or `4 + 4` filtrations whose graded pieces are genuine non-flat vector bundles of ranks `2` to `6` carrying nonzero Weil classes `W_1, W_2` over `5` to `8` parameters.

2. **Problem 1(b) (`H4b`, coupled two-term derived and Postnikov complexes extending off the 4-parameter locus `M_4` across `5` to `8` parameters):**
   - **`[T2]` Theorem 1A (exact arithmetic obstruction to 5- or 6-parameter `K`-rational `(1, 1)`-Hodge loci above `M_4`).** On the 4-parameter degeneration locus `M_4 = (H x H)^2` inside `D_{2,2} x D_{2,2}` where `h = (1, -1) (+) (1, -68)`, every nonzero off-block Kodaira-Spencer direction `kappa_perp = (k_14, k_23)` has `ker(kappa_perp U -) cap NS(A_0)_Q = span_K(L_1, L_2)`. Even on the real 6-dimensional `Sp_4^2` locus `|k_14|^2 = 68 |k_23|^2`, any nonzero solution requires `N_{F/K}(z_b / z_a) = 68`, which is impossible because `17 = (5 + 2 sqrt(2))(5 - 2 sqrt(2))` splits in `K = Q(sqrt(2))`, `Legendre(-3, 17) = -1` makes both primes above `17` inert in `F = K(sqrt(-3))`, and `v_{P_1}(68) = 1` is odd.
   - **`[T2]` Theorem 1B (exact first-order closure of all coupled two-term semi-homogeneous complexes `K_phi = [E -> F]`, Postnikov complexes `K_alpha = [E -> F[2]]`, and `Ext^1`-extensions extending off `M_4`).** By the differential-graded deformation equation `D_eps^2 = 0 mod eps^2` and Mumford-Mukai vanishing on an abelian eightfold, a pair of semi-homogeneous summands `(M_1, M_2)` with slope difference `delta = mu(M_2) - mu(M_1)` admits simultaneous nonzero `Ext^k(M_1, M_2)` and `Ext^{2-k}(M_2, M_1)` for `k in {0, 1, 2}` only if `rank(H_delta) <= 2`. Because `68` is not in `N_{F/K}(F^*)`, every nonzero `K`-rational `(1, 1)`-class on the `U_b` block `(1, -68)` has determinant `d_0^2 - 68(d_1^2 + 3 d_2^2) != 0` at both real places, hence rank `4 > 2`. First-order deformation therefore decouples block-by-block over `mu_b`, Theorem 1A kills the Weil-generating cross-term `(c_1(E_{mu_b})_a - c_1(F_{mu_b})_a) * mu_b`, and every first-order deformable two-term semi-homogeneous complex extending off `M_4` in any 5th to 8th parameter carries zero Weil class `W_1, W_2`. Replacing `d = 68` with split `d = 4 = 2^2` provides a planted-fault positive control that unblocks both Theorem 1A and Theorem 1B simultaneously.
   - **Exact adjacent gap left open for 1(b):** `m >= 3`-term Massey-coupled twisted complexes (where off-diagonal deformation terms are not `dbar`-closed) or two-term complexes whose terms `E, F` are already non-semi-homogeneous bundles on `M_4`.

3. **Problem 2 (`H1b`, two coupled moving branch points and rank-2 non-scalar moving inertia for `Spin(2, 7)`):**
   - **`[T2]` Four exact-scope obstructions proved across all 7 sparse `S_9` rows and all genus-0 cover degrees `d >= 1`:**
     1. Single-moving-scalar-branch baseline reproduced (`17/48, 5/18, 11/36, 25/72 > 0`).
     2. **Theorem 2A (equal-exponent Mobius-coupled and Prym double-cover closure):** Any family `(t - s)^(-beta) (t - g(s))^(-beta)` with `beta_1 = beta_2` and Mobius coupling `deg(g) = 1` (including every Mobius-coupled hyperelliptic or Prym double cover `y^2 = (t - s)(t - g(s)) f(t)`) has an empty mixed middle arc at disjoint collisions and at most `2` coalescent fixed points of `g`. Those two points save strictly less than `2` in Riemann-Hurwitz, forcing `2 g(C_S) > d * exc_1cut > 0`, so `g(C_S) >= 1` even as a direct summand of arbitrarily high genus.
     3. **Theorem 2B (rank-`k` pseudoreflection moving inertia closure):** Every non-central element of `Spin(2, 7)` acting on the 16D spinor representation `S_16` has minimal non-scalar corank at least `4` (and at least `8` when semisimple). Any local system with moving inertia `rank(T_s - I) <= 3` (in particular rank-2 moving inertia `rank(T_s - I) = 2`, and up to `k <= 7` on all six semisimple rows) is forced to full central collapse with exact positive Riemann-Hurwitz excesses `47/120, 17/48, 25/72, 7/18, 43/126, 67/180, 25/72 > 0`.
     4. **Theorem 2C (universal genus-0 minimal-corank LP floor closing exact 16D realizations):** Exact rational LP duality on Riemann-Hurwitz (`lambda = 18` on Rows `1, 2, 3, 5, 6, 7` and `lambda = 17` on Row `4` across all three candidate `Spin(2, 7)` Jordan lifts) proves `Delta_tot(pi^* V_16) >= 34` to `37 > 32` for every genus-0 branched cover `pi: P^1_s -> P^1_z` of every degree `d >= 1`. This universally rules out exact 16D parabolic realizations (`dim H^1_par = 16`, no extra summands) by single-branch Katz middle convolution (`rank P < 16`), by Mobius-coupled two-moving-branch families for any `beta_1, beta_2` (equal or unequal), and by rank-2 tensor moving inertia `P (x) M_s` with `rank(P) <= 8`.
   - **`[T2]` / `[T4]` Positive local Hermitian signature and Riemann-Hurwitz breakthrough for unequal-exponent two-moving-branch and rank-2 tensor direct summands:** Because `Spin(2, 7) -> Spin(2) x Spin(7)` decomposes `S_16 = S_8(Spin(7)) (x) (chi_{+a_+/2} (+) chi_{-a_+/2})`, every semisimple monodromy matrix in `Spin(2, 7)` with positive-plane eigenangle `a_+ in (0, 1/2)` satisfies the exact two-channel shift `Delta = beta_2 - beta_1 = 1 - a_+` at ramification `e = 1` with `beta_1 in (0, a_+)`. All 7 rows pass the local signature and Riemann-Hurwitz budget with strictly negative excesses (`-21/40, -7/12, -13/24, -7/12, -23/42, -31/60, -11/18`). On Row 2, the explicit degree-12 genus-0 cover `z = 1 - (s^6 - 2)^2` paired with the Mobius involution `s_2 = -s_1` and unequal exponents `beta_1 = 1/48, beta_2 = 23/24` (`Delta = 15/16`, `beta_1 + beta_2 = 47/48 != 1`) preserves all 12 singular points with zero leftover single-branch collisions, places both fixed points of `g` on smooth or trivialized fibers, avoids any 13D carrier (`GHC(6, 13, Y)`), and requires a direct-summand ambient dimension `dim H^1_par >= 84` (curve genus `g(C_s) >= 42`).

---

## Section 1: Problem 1 (`Hypothesis H4b`) in detail

### 1.1 Exact algebraic structure of `8 * w42_d68` and `det_K = 4352^2` (`[T1]` / `[T2]`)

Let `K = Q(sqrt(2))` with real places `v_1, v_2` and Galois involution `sigma(sqrt(2)) = -sqrt(2)`, let `E_0 = Q(sqrt(-3))`, and let `F = Q(sqrt(2), sqrt(-3))`. The Hermitian form `h = diag(1, 1, -1, -68)` on `F^4` has signature `(2, 2)` at both `v_1` and `v_2`, giving the 8-dimensional Shimura moduli space `D_{2,2} x D_{2,2}`.

Over `E_0 = Q(sqrt(-3))`, the trace Hermitian form `Tr_{F/E_0}(h)` on `E_0^8` has determinant
$$\det_{E_0}(\operatorname{Tr}_{F/E_0}(h)) = N_{K/\mathbb{Q}}(68) \cdot \operatorname{disc}(K/\mathbb{Q})^4 = 68^2 \cdot 8^4 = (64 \cdot 68)^2 = 4352^2 = 18{,}939{,}904.$$
Because `4352^2` is a square in `Q^*`, the degree-8 Eisenstein `(4, 4)` Weil class `W_1 W_2` is split (`Severn 2610.00387v2`). Over `F / K`, however, `17 = (5 + 2 sqrt(2))(5 - 2 sqrt(2)) = P_1 P_2` splits in `K`, and `Legendre(-3, 17) = -1` makes both primes `P_1, P_2` inert in `F / K`. Thus `v_{P_1}(N_{F/K}(F^*)) = 2 Z`, whereas `v_{P_1}(68) = 1` is odd, proving `68` is not in `N_{F/K}(F^*)`.

On the cohomology ring `Hdg^*(A, K) = A_1 (x)_K A_2`, each one-place factor `A_i` has dimension `7` over `K` with basis `{1, L_i, L_i^[2], W_i, W'_i, L_i^[3], L_i^[4]}` where `W_i = X_i + 68 Y_i`, `W'_i = sqrt(-3)(X_i - 68 Y_i)`, `L_i W_i = L_i W'_i = 0`, `W_i^2 = 136 L_i^[4]`, `(W'_i)^2 = 408 L_i^[4]`, and `W_i W'_i = 0`. A class in `A_1 (x)_K A_2` is `Q`-rational if and only if swapping `v_1 <-> v_2` applies `sigma`.

The one-place factor `z_1(L, W) = 1 + (-17 L^[2] + W) + 136 L^[3] - 799 L^[4]` of `ch(E') = 8 z_1 z_2` satisfies three exact identities verified in `verify_wave2_nonsplit_and_multibranch.py`:
1. `e^(4 L) z_1(L, W) = 1 + 4 L + (-L^[2] + W) - 4 L^[3] + L^[4] = cos(L) + 4 sin(L) + W`.
2. `z_1(L, W) = Re((1 - 4i) exp((-4 + i) L)) + W`. Since `(1 - 4i)(-4 + i)^k = 17 i (-4 + i)^(k-1)` for all `k >= 1`, the prime `17 = (-4)^2 + 1^2` divides every `L^[k]` coefficient of `z_1` for `k >= 2`.
3. `z_1(L, W) z_1(L, -W) = 1 - 34 L^[2] + 272 L^[3]` (the `L^[4]` coefficient `6 * 17^2 - 2 * 799 - 136 = 0` vanishes identically).

### 1.2 Part 1(a): Exact `Z_17`, real HYM, and commuting-holonomy audit of rank at least 2 unstable filtrations

We tested all partitions of `8` with all graded pieces of rank at least `2` (`2+6`, `3+5`, `4+4`, `2+2+4`, `2+3+3`, `2+2+2+2`). Every such filtration coarsens to a two-step exact sequence `0 -> F -> E' -> Q -> 0` of ranks `(2, 6)`, `(3, 5)`, or `(4, 4)`.

#### 1.2.1 Failure of the 17-adic valuation obstruction to close `2+6`, `3+5`, and `4+4` (`[T1]` / `[T2]`)

Modulo `17`, `W_i^2 = 136 L_i^[4] = 0 mod 17` and `(W'_i)^2 = 408 L_i^[4] = 0 mod 17`, so `c(E') = 1 - 8 W_1 - 8 W_2 + 16 W_1 W_2 mod 17`. When `F` is a line bundle or projectively flat bundle, `c_8(E'(-x L_1 - y L_2)) = 0` forces `P(x, y) = 0`, which has no `Q_17` root because `v_17(b_{ij}) = 1_{i<4} + 1_{j<4}` forces `v_17(x) = 1/4` or `v_17(y) = 1/4`.

For non-flat rank at least `2` splits, `c(F)` carries non-flat degree-2 and higher `L`-terms that kill the top Chern classes of `Q` over `F_17[L_1, L_2] / (L_1^5, L_2^5)` with invertible Hensel Jacobian mod `17`. In `verify_wave2_nonsplit_and_multibranch.py`, we construct explicit smooth `Z_17` solutions inside the strict place-symmetric `W' = 0` subalgebra for all three two-step splits:

| Rank split | Base mod 17 witness | Hensel Jacobian mod 17 | Lifted modulus verified | Non-flat check `Delta_{a_1} mod 17` |
| :--- | :--- | :--- | :--- | :--- |
| `2 + 6` | `x = 0, a = 1, b = 3, w = 2` (with `x = 17 * 9 mod 17^2`) | `det = 4 != 0` (`2 x 2` diagonal) | `17^8` | `4 != 0` |
| `3 + 5` | `x = 1, a = 2, b = 15, c_30 = 10, c_21 = 13, w = 0, dw = 14` | Full rank `5 / 5` | `17^6` | `8 != 0` |
| `4 + 4` | `F_L = 1 + u_2 + 9 u_2^2` (`u_2 = L_1^[2] + L_2^[2] + 3 L_1 L_2`) | Full rank `8 / 8` | `17^6` | `8 != 0` |

By contrast, restricted subcases fail sharply (serving as planted-fault negative controls in `verify_wave2_nonsplit_and_multibranch.py`):
- For `2 + 6` with `c_L(F) = 1 mod 17` and `W' = 0`, `c_7(Q) = 0 mod 17^3` reduces to `(w - 2)^2 = 2717 = 14 mod 17`, which has no solution because `14` is a quadratic non-residue mod `17`.
- For `2 + 6` with `c_L(F) = 1` and arbitrary `W'`, `24` asymmetric solutions appear mod `17^3`, but over `R` the exact equations `(w_i - 2)^2 + 3 (w'_i)^2 = 2717` and `(w_1 + 399.9)(w_2 + 399.9) = 17,402.51` are disjoint because `(w_1 + 399.9)(w_2 + 399.9) >= (401.9 - sqrt(2717))^2 = 122,342.66 > 17,402.51`.
- For `2 + 2 + 2 + 2`, the full factorization system `c(G_1) c(G_2) c(G_3) c(G_4) = c(E')` is strictly overdetermined (`16` variables against `20` equations symmetric `W' = 0`; `28` against `35` asymmetric; `36` against `48` with `W'`). Over `Z_17`, setting either the `L_1`-part or the `L_2`-part trivial mod `17` forces `c_3(L_i^[3]) = 0 mod 17^2`, contradicting `c_3(E')|_{L_i^[3]} = 2,176 = 17 * 128`.

#### 1.2.2 Coupled HYM-Weil-Bogomolov inequalities and the commuting-holonomy rank-9 floor (`[T2]`)

Let `G` be an `H`-polystable vector bundle of rank `r` on `A` for an ample polarization `H = L_1 + t L_2` (`t > 0`), with `c_1(G) = x L_1 + y L_2` and `c_2(G) = a_1 L_1^[2] + a_2 L_2^[2] + b L_1 L_2 + w_1 W_1 + w'_1 W'_1 + w_2 W_2 + w'_2 W'_2`. Let `A = sum_{p,q=1}^8 i A_{pq} dz_p ^ dbar(z)_q` be its HYM curvature matrix, with `P = sum_{a=1}^4 A_{aa}` and `Q = sum_{b=5}^8 A_{bb}` satisfying `t P + Q = (4/r)(t x + y) I_r`. Writing `P = (4 x / r) I_r + D` (`int tr(D) = 0`) and `Q = (4 y / r) I_r - t D`, exact trace and Cauchy-Schwarz expansion yields the three coupled HYM-Weil-Bogomolov inequalities for the discriminant components `d_{a_1} = 2 r a_1 - 2(r - 1) x^2`, `d_{a_2} = 2 r a_2 - 2(r - 1) y^2`, and `d_b = 2 r b - 2(r - 1) x y`:
1. `16 ch_2(G)|_{L_1 L_2} = (16 x y / r) - t int ||D||_F^2 - sum_{a<=4, b>=5} int ||A_{ab}||_F^2`, equivalently `d_b = (r / 8) (t int ||D||_F^2 + int ||A_{12}||_F^2) >= 0`.
2. `d_{a_1} + (1 / t) d_b >= (2 r / 3) sqrt(68 (w_1^2 + 3 (w'_1)^2))`.
3. `d_{a_2} + t d_b >= (2 r / 3) sqrt(68 (w_2^2 + 3 (w'_2)^2))`.

**Theorem 1C (Slope-norm inequality and commuting-holonomy rank-9 floor) `[T2]`:**
Let `E'` be a rank-8 vector bundle of character `8 * w42_d68` with locally free Harder-Narasimhan or Jordan-Holder graded pieces `G_1, ..., G_m` of ranks `r_s` (`sum r_s = 8`) and `c_1(G_s) = x_s L_1 + y_s L_2 = u_s (L_1 + L_2) + v_s sqrt(2) (L_1 - L_2)` (`u_s, v_s in Q`, `sum u_s = sum v_s = 0`).
1. Summing identity (1) over `s = 1, ..., m` and using `ch_2(E')|_{L_1 L_2} = 0` yields
   $$\sum_{s=1}^m \frac{u_s^2 - 2 v_s^2}{r_s} = \sum_{s=1}^m \frac{x_s y_s}{r_s} \ge 0.$$
   Every filtration with `sum (u_s^2 - 2 v_s^2) / r_s < 0` (in particular every nontrivial filtration with `u_s = 0`, where slopes lie purely along `L_1 - L_2`) is ruled out.
2. For any `H`-slope-semistable rank-8 vector bundle (`H = L_1 + L_2`), every Jordan-Holder piece has `u_s = 0`, so `-2 sum v_s^2 / r_s >= 0` forces `v_s = 0` and hence `c_1(G_s) = 0` for all `s`. More generally, for any balanced unstable filtration with `c_1(G_s) = 0` for all `s`, equality holds in identity (1), forcing `D_s = 0` and `A_{ab}^{(s)} = 0` (`a <= 4, b >= 5`) pointwise for every `s`.
3. Splitting the curvature `F^{(s)} = F^{(s,1)} + F^{(s,2)}` and the covariant exterior derivative `d_A = d_1 + d_2`, the `(2, 1)` and `(1, 2)` components of the Bianchi identity `d_A F^{(s)} = 0` force `d_2 F^{(s,1)} = 0` and `d_1 F^{(s,2)} = 0`, hence `[F^{(s,1)}, F^{(s,2)}] = 0`. By Ambrose-Singer holonomy reduction, each `G_s` decomposes into commuting-holonomy tensor blocks `U_a (x) V_a` (`sum d_a e_a = 8`) with `tr(F_a^{(1)}) = tr(F_a^{(2)}) = 0`.
4. Because `su(1) = 0` and `tr(M^3) = 0` identically on `su(2)`:
   - `ch_3(E')|_{L_1^[3]} = 1,088 != 0` requires a block with `d_a >= 3`,
   - `ch_3(E')|_{L_2^[3]} = 1,088 != 0` requires a block with `e_b >= 3`,
   - `ch_4(E')|_{W_1 W_2} = 8 != 0` requires a block with `d_c >= 2` and `e_c >= 2`.
   Exhaustive search over all factorizations of `8` in `verify_wave2_nonsplit_and_multibranch.py` confirms `0` solutions at rank `8` (minimum total rank is `min(3*3, 3*2 + 1*3, 3*1 + 1*3 + 2*2) = 9 > 8`), while the planted-fault positive control at rank `9` passes with `3` solutions (`(3, 3)`, `(3, 2) + (1, 3)`, and `(2, 3) + (3, 1)`).

When `u_s != 0` (`sum (u_s^2 - 2 v_s^2) / r_s > 0`), the cross-curvature `A_{12}^{(s)}` is no longer forced to vanish, and `verify_wave2_nonsplit_and_multibranch.py` constructs explicit real solutions for `2 + 6` (`x = 8.616`), `3 + 5` (`x = 10.554`), and `4 + 4` (`x = -9.027`) with all six coupled HYM-Weil-Bogomolov margins strictly positive and equation residuals below `2e-9`. Thus, the exact surviving gap for Problem 1(a) is strictly narrowed to nonzero-`H`-slope (`u_s != 0`) non-flat `2+6`, `3+5`, or `4+4` filtrations whose pieces are genuine algebraic rank `2` to `6` vector bundles carrying `W_1, W_2` over `5` to `8` parameters.

### 1.3 Part 1(b): Exact arithmetic and derived obstruction for coupled two-term complexes extending off `M_4` (`[T2]`)

On the 4-parameter degeneration locus `M_4 = (H x H)^2 subset D_{2,2} x D_{2,2}`, the Hermitian space `F^4` splits orthogonally as `U_a (+) U_b` with `h_a = diag(1, -1)` and `h_b = diag(1, -68)`. At each real place `v_i`, `NS(A_0)_K` jumps from `span_K(L_i)` to the 6-dimensional space spanned by `L_{i,a}, L_{i,b}, D_{i,a}, D'_{i,a}, D_{i,b}, D'_{i,b}`, where `3 D_{i,a} D_{i,b} - D'_{i,a} D'_{i,b}` cancels the mixed `(1, 1)` cross-terms and generates `6 W_i` (verified in `verify_wave2_nonsplit_and_multibranch.py`).

**Theorem 1A (No 5- or 6-parameter `K`-rational `(1, 1)`-Hodge locus above `M_4`) `[T2]`:**
At place `v_1`, an `F`-linear Kodaira-Spencer class preserving `L_1 = e_1 ^ f_1 + e_2 ^ f_2 + e_3 ^ f_3 + 68 e_4 ^ f_4` is given by `K = [[k_13, k_14], [k_23, k_24]]` acting via `e_1 -> k_13 f_3 + k_14 f_4`, `e_2 -> k_23 f_3 + k_24 f_4`, `e_3 -> k_13 f_1 + k_23 f_2`, and `e_4 -> (k_14 / 68) f_1 + (k_24 / 68) f_2`. Diagonal matrices (`k_14 = k_23 = 0`) are tangent to `M_4` and annihilate all six basis `(1, 1)`-forms. For any nonzero off-block normal vector `kappa_perp = (k_14, k_23) != (0, 0)` and any `K`-rational class `eta = c_0 L_a + d_0 L_b + Re(z_a alpha_a + z_b alpha_b)` (`c_0, d_0 in K`, `z_a, z_b in F = K(sqrt(-3))`), the condition `kappa_perp U eta = 0` in `H^{0,2}(A_0)` is equivalent to:
$$c_0 = d_0, \qquad k_{14} z_a = k_{23} z_b, \qquad k_{23} \bar z_a = \frac{k_{14}}{68} \bar z_b.$$
The determinant of the `(z_a, z_b)` system is `|k_14|^2 / 68 - |k_23|^2`. Even along the real 6-dimensional `Sp_4^2` locus `|k_14|^2 = 68 |k_23|^2`, any nonzero solution satisfies `N_{F/K}(z_b / z_a) = |z_b / z_a|^2 = |k_14 / k_23|^2 = 68`, contradicting `68 not in N_{F/K}(F^*)`. Thus `ker(kappa_perp U -) cap NS(A_0)_Q = span_K(L_1, L_2)` for every nonzero normal direction off `M_4`.

**Theorem 1B (First-order obstruction to coupled two-term semi-homogeneous and Postnikov complexes extending off `M_4`) `[T2]`:**
Let `E = bigoplus_i M_i` and `F = bigoplus_j N_j` be direct sums of line bundles or semi-homogeneous vector bundles on `A_0 in M_4`, coupled either as a two-term cochain complex `K_phi = [E -> F]` (`phi in Ext^0(E, F)`, deformed by `psi in Ext^2(F, E)`), a Postnikov complex `F[1] -> K_alpha -> E -> F[2]` (`alpha in Ext^2(E, F)`, deformed by `psi in Ext^0(F, E)`), or an `Ext^1`-extension `0 -> F -> G -> E -> 0` (`beta in Ext^1(E, F)`, deformed by `psi in Ext^1(F, E)`).
1. In the dg-deformation equation `(d + eps Theta)^2 = 0 mod eps^2`, the diagonal block obstructions `omega_E + psi o d = 0` and `omega_F + d o psi = 0` pair static morphisms of degree `k in {0, 1, 2}` strictly with `dbar`-closed opposite-direction deformation classes of degree `2 - k`.
2. For any two semi-homogeneous summands `(M, N)` on an abelian eightfold with slope difference `delta = mu(N) - mu(M)` and Hermitian signature `(p, q, z)` (`p + q + z = 8`), Mumford-Mukai vanishing gives `Ext^k(M, N) != 0` only if `q <= k <= q + z`, and `Ext^{2-k}(N, M) != 0` only if `p <= 2 - k <= p + z`. Hence simultaneous coupling requires `rank(H_delta) = p + q <= k + (2 - k) = 2` (verified exhaustively across all `k in {0, 1, 2}` and all `(p, q, z)` in `verify_wave2_nonsplit_and_multibranch.py`).
3. On the `U_b` block `(1, -68)`, any nonzero `K`-rational `(1, 1)`-class `delta_b = d_0 L_b + d_1 D_b + d_2 D'_b` has determinant `d_0^2 - 68(d_1^2 + 3 d_2^2) != 0` at both real places `v_1, v_2` (again because `68 not in N_{F/K}(F^*)`), hence total rank `2 + 2 = 4 > 2`.
4. Consequently, no coupling `(d, psi)` can connect summands with distinct `U_b`-slopes `mu_b`. The first-order deformation obstruction decouples block-by-block over `mu_b`. Taking traces on each block cancels `tr(psi o d) - tr(d o psi) = 0` and forces `kappa_perp U (c_1(E_{mu_b}) - c_1(F_{mu_b})) = 0`.
5. By Theorem 1A, every block with non-scalar `mu_b` (`(d_1, d_2) != (0, 0)`) must have virtual rank `r(mu_b) = rank(E_{mu_b}) - rank(F_{mu_b}) = 0` and `c_1(E_{mu_b})_a - c_1(F_{mu_b})_a = 0`. Therefore the Weil-generating cross-term `(c_1(E_{mu_b})_a - c_1(F_{mu_b})_a) * mu_b` in `ch_2(E_{mu_b}) - ch_2(F_{mu_b})` vanishes identically on every block, forcing `ch_2(K)|_{W_1, W_2} = 0`.

**Planted-fault positive control (`d = 4` split) `[T1]`:** Replacing `d = 68` with the split norm `d = 4 = 2^2 in N_{F/K}(F^*)`, `eta = D_a + 2 D_b` is a `K`-rational `(1, 1)`-class strictly annihilated by `(k_14 = 2, k_23 = 1)` across the 6-parameter `Sp_4^2` locus, and `delta_b = 2 L_b + D_b` has `2^2 - 4 * 1^2 = 0` (rank `1` at each place, total rank `2 <= 2`), unblocking both Theorem 1A and Theorem 1B simultaneously.

---

## Section 2: Problem 2 (`Hypothesis H1b`) in detail

Let `V_16` be the 16-dimensional `Spin(2, 7)` variation over `P^1_z \ {0, 1, inf}` for each of the `7` sparse `S_9` K3 pencils (`verify_normal_nilpotence8_and_period_rigidity.py`). At each semisimple singular point with `SO(2, 7)` vector eigenangles `(a_0, a_1, a_2, a_3)` and positive-definite 2-plane index `pos_idx`, the 16 spin weights are `(theta(eps), sigma(eps)) = ((1/2) sum eps_j a_j mod 1, eps_{pos_idx})` for `eps in {+1, -1}^4`. At `z = 1`, the monodromy has eight `0` angles of signature `(4, 4)` and eight `1/2` angles of signature `(4, 4)`.

### 2.1 Four exact-scope obstructions across all 7 sparse `S_9` rows (`[T2]`)

1. **Equal-exponent Mobius-coupled two-moving-branch families and Prym double covers (Theorem 2A):**
   Consider `P (x) (t - s_1)^(-beta_1) (t - s_2)^(-beta_2)` with `beta_1 = beta_2 = beta in (0, 1)` and Mobius coupling `s_2 = g(s_1)` (`deg(g) = 1`, `g != id`). Because `beta_1 = beta_2`, the mixed middle arc `(beta_1, beta_2)` in the two-band Hermitian signature law is empty, so every disjoint collision (`s_1 != s_2`) obeys the exact single-cut Hermitian signature law with ramification floors `(e_0, e_1, e_inf)` (`exc_1cut in {17/48, 5/18, 11/36, 25/72}`). The Mobius map `g` has at most `2` fixed points (coalescent collisions). Each coalescent point of ramification `k_p >= 1` over a branch point with single-cut floor `e_*` saves `1 - k_p / e_* < 1` from the Riemann-Hurwitz sum, so both points together save strictly less than `2`. On any degree-`d` cover `pi: C_S -> P^1_z`,
   $$2 g(C_S) = 2 + (R - 2 d) > d \cdot \operatorname{exc}_{\text{1-cut}} > 0 \implies g(C_S) \ge 1.$$
   This closes every equal-exponent Mobius-coupled curve family (in particular every Mobius-coupled hyperelliptic or Prym double cover `y^2 = (t - s)(t - g(s)) f(t)`) over `P^1_s` across all 7 rows, even when `pi^* V_16` sits as a direct summand of arbitrarily high genus.

2. **Rank-`k` pseudoreflection moving inertia (Theorem 2B):**
   If a local system `F_s` on `P^1_t \ {p_1, ..., p_n, s}` has moving monodromy `T_s` with `rank(T_s - I) = k`, then at every collision `s -> p_j`, Euler-Poincare gives `dim V_van^{(j)} = rank(T_{p_j} - I) + k + rank(T_{p_j} T_s - I) - 2 R <= k`. In `Spin(2, 7)` acting on `S_16`, flipping the sign of any single nonzero eigenangle pairs the 16 weights into 8 distinct pairs, so every non-central semisimple element has minimal non-scalar corank `delta(g) = 16 - max_lam dim ker(g - lam I) >= 8`. Even for non-semisimple elements (Row 4 at `z = inf`), a nonzero nilpotent in `so(2, 7)` acts on `S_16` with rank at least `4`, giving `delta(g) >= 4`. Therefore, any moving inertia with `k <= 3` (including rank-2 moving inertia `rank(T_s - I) = 2`, and up to `k <= 7` on all six semisimple rows) forces full central collapse at `z = 0, 1, inf`, producing the exact positive orbifold Riemann-Hurwitz excesses `47/120, 17/48, 25/72, 7/18, 43/126, 67/180, 25/72 > 0`.

3. **Universal genus-0 minimal-corank LP floor closing exact 16D realizations (Theorem 2C):**
   For any genus-0 cover `pi: P^1_s -> P^1_z` of degree `d >= 1`, Riemann-Hurwitz gives `sum_{s_* in pi^{-1}({0,1,inf})} 1 - d >= 2`. Defining `phi_*(lam) = inf_{e >= 1} (delta_*(e) - lam) / e` (attained inside `1 <= e <= ord_*` for all `lam > 0`) and `C(lam) = phi_0(lam) + phi_1(lam) + phi_inf(lam) + lam`, summing `delta_*(e) - lam >= e phi_*(lam)` yields
   $$\Delta_{\text{tot}}(\pi^* V_{16}) := \sum_{s_* \in \mathbb{P}^1_s} \delta(M_{s_*}) \ge 2 \lambda + d \cdot C(\lambda).$$
   In `verify_wave2_nonsplit_and_multibranch.py`, exact rational evaluation verifies `C(18) >= 0` on Rows `1, 2, 3, 5, 6, 7` (giving `Delta_tot >= 36` on Rows `2, 3, 5, 7` and `Delta_tot >= 36 + d >= 37` on Rows `1, 6`), and `C(17) >= 0` on Row `4` across all three candidate `Spin(2, 7)` Jordan lifts at infinity (giving `Delta_tot >= 34 + 2 d` in Case A, `34 + d` in Case B, and `>= 34` even in the worst-case semisimple Case C).
   Meanwhile, every exact 16D realization (`dim H^1_par = 16`, no extra summands) obeys `Delta_tot <= 32` under three regimes:
   - Single-branch Katz middle convolution `MC_beta(P)` with `rank(P) < 16` requires `Delta_tot < 32`.
   - Mobius-coupled two-moving-branch cohomology `H^1_par(P (x) (t - s)^(-beta_1)(t - g(s))^(-beta_2))` of dimension `16` has `sum rank(T_{p_j} - I) = 16`; because `Spin(2, 7)` weights obey the exact conjugation symmetry `(theta, sigma) <-> (-theta, -sigma)`, no pure-sign generic `s_1 -> s_2` collision (Type A3(i)) can land on a nontrivial singular fiber, so every singular fiber contributes at most `2 sum rank(T_{p_j} - I) = 32`.
   - Tensor rank-2 moving inertia `P (x) M_s` of exact dimension `16` has `Delta_tot <= 16 + 2 rank(P) <= 32` whenever `rank(P) <= 8`.
   Since `34..37 > 32`, exact 16D realizations in all three regimes are universally obstructed across all 7 rows and all degrees `d >= 1`.

### 2.2 Positive local signature and Riemann-Hurwitz breakthrough for unequal-exponent and rank-2 tensor direct summands (`[T2]` / `[T4]`)

When `beta_1 != beta_2` (unequal-exponent coupled branches `(t - s_1)^(-beta_1)(t - s_2)^(-beta_2)`, or irreducible rank-2 tensor moving inertia `P (x) M_s` with `Delta = beta_2 - beta_1`), the `Spin(2, 7) -> Spin(2) x Spin(7)` decomposition
$$\mathbb{S}_{16} \cong \mathbb{S}_8(\operatorname{Spin}(7)) \otimes \left(\chi_{+a_+/2} \oplus \chi_{-a_+/2}\right)$$
matches the two-channel local signature law identically at `e = 1` with `Delta = 1 - a_+` and `beta_1 in (0, a_+)`. Trivializing `z = 1` at `e_1 = 2` and the opposite pole at its order yields strictly negative Riemann-Hurwitz excess across all 7 sparse `S_9` rows:

| Row | 1-cut excess (`> 0`) | Rank-2 pseudoreflection excess (`> 0`) | LP universal corank floor (`> 32`) | Surviving `(e_0, e_1, e_inf)` | Global `Delta = 1 - a_+` | Surviving RH excess (`< 0`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `17/48` | `47/120` | `37` (`lam = 18`) | `(40, 2, 1)` | `11/12` | `-21/40` |
| 2 | `17/48` | `17/48` | `36` (`lam = 18`) | `(1, 2, 12)` | `15/16` | `-7/12` |
| 3 | `5/18` | `25/72` | `36` (`lam = 18`) | `(1, 2, 24)` | `8/9` | `-13/24` |
| 4 | `11/36` | `7/18` | `34` (`lam = 17`) | `(1, 2, 12)` | `7/9` | `-7/12` |
| 5 | `5/18` | `43/126` | `36` (`lam = 18`) | `(21, 2, 1)` | `7/9` | `-23/42` |
| 6 | `25/72` | `67/180` | `37` (`lam = 18`) | `(60, 2, 1)` | `8/9` | `-31/60` |
| 7 | `25/72` | `25/72` | `36` (`lam = 18`) | `(1, 2, 9)` | `23/24` | `-11/18` |

Note on Row 4: `e_inf = 12` trivializes the semisimple part of `M_inf` and leaves unipotent Jordan blocks at `s = inf`, which can be matched either by a unipotent puncture of `P` at `t = inf` or (for Case B `J_2` blocks) at a `beta_1 + beta_2 = 1` coalescent collision `s_1 = s_2 = inf`.

#### Explicit worked surviving geometry on Row 2 (`[T2]` local / `[T4]` global)

On Row 2, the degree-12 genus-0 polynomial cover
$$z = \pi(s) = 1 - (s^6 - 2)^2$$
satisfies Riemann-Hurwitz `-2 * 12 + 11 + 6 + 0 + 5 = -2` (`g = 0`):
- `s = inf` lies over `z = inf` with `e_inf = 12`, trivializing `M_inf^{12} = I`.
- The 6 roots of `s^6 = 2` lie over `z = 1` with `e_1 = 2`, trivializing `M_1^2 = I`.
- The extra critical point `s = 0` (`e = 6`) maps to the smooth fiber `z = -3`.
- The 12 singular points of `pi^* V_16` are `P = {s : s^6 = 1 or s^6 = 3}`, each with `e_0 = 1` and monodromy `M_0` (`a_+ = 1/16`, `delta = 14`).

The Mobius involution `s_2 = g(s_1) = -s_1` satisfies `-P = P` exactly (zero leftover single-branch collisions) and places both fixed points `s = 0, inf` on smooth or trivialized fibers. Setting `beta_1 = 1/48` and `beta_2 = 23/24` gives `Delta = 15/16` and `beta_1 + beta_2 = 47/48 != 1` (avoiding unipotent Jordan blocks at `s_1 = s_2`), passing the exact two-channel local signature test at cut `c = 3/32` with `r_P = 8`. By Theorem 2C, since `Delta_tot = 12 * 14 = 168`, any Mobius-coupled curve family realizing `pi^* V_16` as a motivic direct summand over `z = 1 - (s^6 - 2)^2` must have ambient parabolic cohomology dimension `dim H^1_par >= 84` (curve genus `g(C_s) >= 42`). Constructing an explicit global monodromy realization of `pi^* V_16` inside a rank at least `84` parabolic curve family (which stays in dimension `1`, completely bypassing the 13D carrier `GHC(6, 13, Y)`) is the exact surviving frontier of Hypothesis `H1b`.
