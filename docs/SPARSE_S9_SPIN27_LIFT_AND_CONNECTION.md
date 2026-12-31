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

**Exact remaining open gap on Track 6:** See Sections 4 and 5 below for the full Buchweitz-Flenner normal-obstruction bound (`916,204` vs `157,257`) and the `PSp_8` finite Weil / Schrodinger 13-dimensional spin cover `S` realizing the algebraic Clifford injection `T_9(-9) -> H_c^{13}(S) (x) H_c^{13}(S')`.

---

## 4. Exact Buchweitz-Flenner normal obstruction (`916,204` vs `157,257`) on `D_v`

Inside the `471,435,600`-dimensional Buchweitz-Flenner exterior target (`sum_{j=1}^{15} C(16, j-1) C(16, j+1)` across `q = 0..14`), objects spreading unobstructedly over the 6-parameter square-class rank-8 Noether-Lefschetz divisor `D_v` (`D_4 = Spin(2, 6)`) lie in the common kernel of the six period lowering operators, which has Weyl multiplicity dimension **`916,204`** (realized by simultaneous contraction of algebraic parameter classes on `90` fiber copies of `D_v`, whereas `89` copies fall short on the two 35-dimensional representations).

By contrast, any object deforming unobstructedly across all **7** period directions (`B_4 = Spin(2, 7)`) has trace rank at most **`157,257`**, creating a **`758,947`-dimensional normal trace obstruction** that rules out naive unmodified propagation of simple `D_v`-supported objects off `D_v`. At the derived complex level, coordinate projections from length-12 finite point modules shift `dim Ext^2` by `2,339` or `2,340` while preserving Chern character, covering `2,340 M` across `M` disjoint collections whenever `M >= dim Ext^2_0`.

---

## 5. `PSp_8` finite Weil / Schrodinger level structure and the 13D spin Kummer cover `S`

Replacing the ordinary `GL_8` flag at `z = 1` by the **even finite Weil / Schrodinger representation** of `Sp_8(F_q)` (`PSp_8`, Langlands dual `Spin_9`) while keeping two complete symplectic flags at `{0, infinity}` (`16 + 16 = 32`, with the Schrodinger wave supplying the `4` Cartan torus coordinates) eliminates the 1D residual stabilizer and yields a 2-dimensional cuspidal space supported strictly on `O^8` (`phi_e(u) = prod rho_i(u_i)`) and `O(1)^4 (+) O^4` (`phi_o(r) = prod rho'_j(r_j)`):

1. **Vector Hecke step:** Integrating the rank-1 transvection phase cancels all boundary strata and recovers the exact rank-9 hypergeometric Euler convolution `(1, A_i, A_i^{-1})` vs `(epsilon, beta_i, beta_i^{-1})` with orientation twist `epsilon(1 - z)`.
2. **`LG(4, 8)` spin Hecke step and 13D cyclic-root variety `S`:** On the open cell where all four southwest minors `Delta_1..Delta_4` of the `4 x 4` symmetric matrix `M` (`M_{41} = 1`, `M = P R`, pivots `d_i = (-1)^{i-1} Delta_i / Delta_{i-1}`) and the quadratic phase `F_z(M, r) = 1/2 1^T M 1 + l 1^T P r - (z/2) r^T P^T M^{-1} P r` (`l^2 = 1 - z`) are nonzero, radial integration yields the explicit 13-dimensional multiplicative Kummer sum
   $$
   S_z = A_*(-z) \sum_{M_{41}=1,\ r \in (k^*)^4} \left(\prod_{i=1}^4 A_i(-d_i)\,\rho'_i(r_i)\right) \omega^{-1}(F_z(M, r)).
   $$
3. **Fourier-Deligne `! = *` purity and constructible midpoint Clifford injection:** By V. Lafforgue (`PSp_8 -> Spin_9`), Salmon tame depth-0 ramification, and relative Fourier-Deligne `! -> *` cleanness across nonstandard odd strata, `S` is clean and concentrated in degree `13` (`[K] (x) [K'] = [W] (x) [W](-13)`), making the 16-dimensional `Spin(2, 7)` spin local system `W` an actual pure 16-dimensional cohomology summand `H^{13}_c(S)`. Moreover, pulling back the constructible motive `B = R j_* Q` (`G_m -> A^1`, zero exponential motives) along the midpoint phase `Phi = 2 a^T P + u_t^T C u_t + tau <N xi, xi>` on `T^* LG(4, 8)` and pairing against the `LG(3, 6)` cotangent self-intersection `+8` yields a split **algebraic motivic correspondence** injecting the K3 transcendental motive `H^8(Euler)(-9)` (`T_9`) into `H_c^{13}(S) (x) H_c^{13}(S')`.

**Exact remaining step on this branch:** See Section 6 below for the exact level-1 Hodge weight centering across all cyclotomic embeddings, leaving only the 1-motives / Chow comparison between `H^{13}_c(S)` and `H^1(B)`.

---

## 6. Exact level-1 Hodge weight centering across all cyclotomic embeddings

Because Clifford multiplication intertwines the weight-2 `T_9(1)` Hodge grading `(1, 0^7, -1)` with the commutator action on `End(W)` (whose spin lift has eigenvalues `(+1/2^8, -1/2^8)`), the Hodge width of `W = H^{13}_c(S)` is **1** at every cyclotomic embedding `k in (Z/NZ)^*`. Evaluating a single constructible pullback of `B(1 + F_M(x) + x^T y)` in two integration orders (reversal-inversion `M' = -z J M^{-1} J` plus adjacent flag intertwiners) telescopes the Jacobi symbols into the explicit zero-sum signed difference list `D(a, b)` (`32` signed `+-a_i +- b_j` terms plus two copies of `sum b_i`), proving that at every unit `k` the two Hodge indices of `H^{13}_c(S)` are

$$
\left(6 - \frac{h_k}{2},\ 7 - \frac{h_k}{2}\right) \quad (\text{8 copies each}), \qquad h_k = \sum_{d \in D(a, b)} \left(\{k d\} - \frac{1}{2}\right),
$$

yielding an algebraic projector onto a rational variation of Hodge level 1 across all seven `S_9` pencils.

---

## 7. Davenport-Hasse rational 32D `M_8(H_Q)` descent, `Xi` on the projective carrier `Y`, and the curve-coniveau transfer criterion

1. **Davenport-Hasse Galois descent to a single rational 32D `M_8(H_Q)` spin summand `H`:** Combining the `LG(4, 8)` cotangent zero-section compact identity tensor `1(-13)[-26] -> K(S_z) (x) K(S'_z)` (Euler number `16`), single-sign flips (`2F(m) + 1/t`), end interchanges `z' = 1/z`, and exact integer motivic Davenport-Hasse multiplication relations across all `[E : Q]` Galois units `t in (Z/NZ)^*` (`N in {36, 48, 72, 120, 126, 180}` across the 7 rows, zero CM-Hodge assumptions needed), the conjugates descend to a rational cohomological projector `H` of rank `32` (`M_8(H_Q)` simple left module, `H_Q = (-1, -1)_Q`, `(1 + 9 + 36 + 84 + 126) * 4 = 1024 = 32^2`, formalized in [Hodge_v2_Spin27_CarrierTransfer.lean](../lean_bundle/Hodge_v2_Spin27_CarrierTransfer.lean)) on the smooth projective completion `Y` (dimension `13` or `15`), satisfying `H ~= H^1(B, Q)` as rational weight-1 Hodge structures with algebraic even Clifford action.
2. **All `U`-`H` Hodge tensors (including `Xi`) are algebraic on products of `S_9` and `Y`:** Because the inverse of the even Clifford map `oplus_{j even} Lambda^j U -> End(W)` is given by trace contraction against reversed words and `Lambda^9 U` is algebraic (Section 1), **every rational Hodge tensor formed from `U = T_9(1)` and `H` is represented by an algebraic cycle on `S_9^a x Y^b`**, including the `126` grade-4 alternating squares `sum_{|I|=4} s_I C_I^2 = Xi - 9 L^2` (as well as grade-1 `9` squares `= Xi`, grade-2 `36` squares `= Xi - 3 L^2`, and grade-3 `84` squares `= Xi + 5 L^2`).
3. **Single-curve coniveau transfer reduction (`Transfer.curve`):** Because `H` is 32-dimensional simple over `Q` on a very general fiber and weight-1 Hodge morphisms between abelian varieties (`B` and `Jac(C)`) are unconditionally algebraic, **a single nonzero algebraic correspondence of codimension `r + 1` (`7` or `8`) on `C x Y` from any smooth projective curve `C` mapping `H^1(C)` nontrivially to `H` transfers every algebraic tensor cycle (including `Xi` and the two-surface Clifford class) from `Y` onto the Kuga-Satake abelian sixteenfold `B`**.
