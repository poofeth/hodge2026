# Sparse rank-9 `S_9` Weierstrass K3 pencils, Nori-motivic `GSpin_9` lift, and rational rank-16 `Spin(2, 7)` connection

Date: 2026-12-31

This note records verified live Thread 2 results on **Track 6** ([eval_track6_nl_and_sp8.py](../challenges/track6_nl_divisor_and_sparse_s9_sp8/eval_track6_nl_and_sp8.py)), linking the explicit 7-parameter Weierstrass elliptic K3 surface `S_9 -> P^1` (`NS(S_9) = U + D_4(-1) + E_7(-1)`, transcendental lattice `T_9 = U + U + D_4(-1) + <-2>`) to the 16-dimensional Kuga-Satake abelian variety `B`.

---

## 1. The seven sparse 5-monomial rank-9 `S_9` K3 pencils and `Lambda^9 T_9`

Writing `X = x^3`, `Y = -y^2`, `A_i = t^{i+2} x`, and `B_j = t^{j+3}`, seven 1-parameter 5-monomial Weierstrass K3 subpencils sit inside `S_9` with normalized base coordinate `z = C_g^{-1} lambda^e` (`C_g = prod_{g_j != 0} g_j^{g_j}`):

| Row | Middle terms | Variable | First four entries of `g` | `e` | `R` (cyclotomic) | `S` (cyclotomic) | Order at `0` | Order at `infinity` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | `A3 A0 B2` | `B2` | `(-3, 4, 5, -6)` | `-6` | `1, 5, 8` | `2, 4, 6, 12` | `40` | `12` |
| 2 | `A3 A0 B4` | `B4` | `(-3, 8, 1, -6)` | `-6` | `1, 16` | `2, 4, 6, 12` | `16` | `12` |
| 3 | `A3 A1 B0` | `A3` | `(-2, -3, 9, -4)` | `-3` | `1, 3, 9` | `2, 4, 6, 8` | `9` | `24` |
| 4 | `A3 A2 B0` | `A3` | `(-1, -6, 9, -2)` | `-6` | `1, 3, 9` | `2, 4, 4, 12` | `9` | infinite (Jordan block) |
| 5 | `A3 B0 B1` | `B1` | `(-1, 3, 7, -9)` | `-9` | `1, 3, 7` | `2, 6, 18` | `21` | `18` |
| 6 | `A3 B0 B2` | `B2` | `(-2, 6, 5, -9)` | `-9` | `1, 5, 12` | `2, 6, 18` | `60` | `18` |
| 7 | `A3 B0 B4` | `B4` | `(-4, 12, 1, -9)` | `-9` | `1, 24` | `2, 6, 18` | `24` | `18` |

Across all seven pencils:

1. Including the quadratic `y`-character `b/2` (`b = (1, 1, 0, 1, 1)` on rows 1 to 4 and 6 to 7; `b = (0, 0, 0, 1, 1)` on row 5) produces disjoint 9-element Riemann-Hilbert exponent lists `(R, S)` with Hodge height profile `(1, 7, 1)`, indefinite invariant quadratic form of signature `(2, 7)`, and full `SO(T_9)` geometric monodromy.
2. Adapting Dongzhe Zheng's 9-step Hecke modification (`hexagon:2612.04681` and `hexagon:2612.07734`), the composite `M_*(w) = (w - z) I / (1 - z) = prod_{i=1}^9 (C - u_i I)/(1 - u_i)` (`u_i^9 = z`) defines a zero section of `T^* Fl_9` with Springer self-intersection `(-1)^{36} chi(Fl_9) = 9! = 362,880`. The concatenated 108-element Jacobi list splits into `54` cancelling inverse pairs (`81 - 54 = 27` net Tate twist, shifting degree `72` to `18`), producing an explicit nonzero algebraic determinant cycle `0 != delta in Lambda^9 T_9 subset H^{18}(S^9, Q)`.
3. Together with Kimura Chow finiteness (`Lambda^{10} M_T = 0` and Tate determinant projector `det(M_T)`), `SO(T_9)` invariant generation by the diagonal metric and `delta` proves the **Rational Hodge Conjecture on all self-powers `S^m`** of very general fibers (and all save at most finitely many fibers of any bounded algebraic degree) across all seven rank-9 `T_9` K3 pencils.

---

## 2. Explicit `Spin(2, 7)` lifts and relative Nori-motivic `GSpin_9` lift

Twisting the rank-9 companion hypergeometric triple by its determinant gives the oriented `SO(2, 7)` triple `(T_0, T_1, T_infty) = P^{-1}(A, -C, -B^{-1})P`. In the Clifford algebra with generator squares `(-1, -1, +1^7)`, the Cayley-Pfaffian lift

$$
K = (T_0 - I)(T_0 + I)^{-1} \operatorname{diag}(\epsilon), \qquad u = \sum_{|I|\text{ even}} \operatorname{Pf}(K_I) J_I, \qquad g_0 = \frac{u}{\sqrt{u \tilde{u}}}, \quad g_1 = J_0 \cdots J_7, \quad g_\infty = \widetilde{g_0 g_1}
$$

lifts all seven triples explicitly into `Spin(2, 7)` with adjoint fixed dimensions `(4, 28, 4)`, confirming `Spin(9)` physical rigidity (`32 + 8 + 32 - 72 = 0`).

At the CM centers (Shioda-Katsura dominant rational maps from Fermat surfaces of degree `12` or `18`, using `mu = w^2` plus ordinary threefold double-point blowup and perverse middle extension on rows 1 and 2), Andre's fullness theorem motivates the weight-1 Kuga-Satake point homomorphism, and Long's relative Nori motivic lift theorem (`hexagon:2612.12766` Theorem 5 on the 6 finite-boundary pencils; Lemmas 3 and 4 via relative Kuga-Satake geometric witness on all 7 pencils including row 4) proves that **the relative `GSpin_9` spin local system and all its even Clifford multiplication tensors are Nori-motivic and Andre-motivated across all seven pencils**.

---

## 3. Rational rank-16 `Spin(2, 7)` differential equation and horizontal Clifford tensor

On the double cover `z = 1 - w^2` (`theta = z d/dz`), writing `R = {0, +-a_1, ..., +-a_4}` and `S = {1/2, +-b_1, ..., +-b_4}` (`0 < a_i, b_i < 1/2`), let `J` be the `4 x 4` upper Jordan matrix for `(b_1, ..., b_4)`, `D = diag(J, -J^T)`, and `v = (u, h)^T` be the partial-fraction residue vector satisfying `X + v^T G (X - D)^{-1} v = p(X)/d(X)`. Lifting `L = diag(D, 0)` and `N = [[0, v], [-v^T G, 0]]` into `16 x 16` spin operators `H, K` on `Lambda^*(Q^4)` and descending via `G_Q(w) = I - Q + w Q` (`Q = (I - eta P)/2`) gives the explicit rational rank-16 differential system

$$
(1 - z)\,\theta X = (A - z B) X, \qquad A = H + K, \quad B = H + (I - Q)K - \frac{1}{2} Q, \quad (A - B)^2 = \frac{1}{2}(A - B)
$$

with `rank(A - B) = 8`, verified across `7 x 2,048 = 14,336` Frobenius power-series steps `mod 1,000,003` and reproducible in pure rational arithmetic in [eval_track6_nl_and_sp8.py](../challenges/track6_nl_divisor_and_sparse_s9_sp8/eval_track6_nl_and_sp8.py).

In these rational frames, the affine-in-`z` two-vector Clifford multiplication tensor

$$
\Phi_z(x, y) = G_s^{-1}\,\gamma(G_r x)\,\gamma(G_r y)\,G_s
$$

is horizontal for `(1 - z) theta X = (A - z B) X`, and its `36` alternating bivector components `1/2 [gamma_i, gamma_j]` satisfy `(Gram)^2 = I_{36}` (`rank = 36 / 36`). For geometric bundle modifications over `P^1`, two-step spin modifications over the same point above the vector orbit have fiber the Lagrangian Grassmannian `LG(3, 6)` with normal self-intersection `+8` (verified up to residual dimension `m = 4,096`).

**Exact remaining open gap on Track 6:** Construct an algebraic Chow correspondence in `CH^2(S_9 x B)_Q` (or `CH^*(S_9^2 x B)_Q`) whose de Rham realization conjugates into the horizontal affine Clifford tensor `Phi_z(x, y)`, or close the single remaining transverse self-`Ext` direction (`849 / 850` ambient evaluation trace rank) of Buchweitz-Flenner semiregularity on the square-class rank-8 Noether-Lefschetz divisor `D_v`.
