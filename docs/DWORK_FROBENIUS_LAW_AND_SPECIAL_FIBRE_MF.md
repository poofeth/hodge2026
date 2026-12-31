# Exact Frobenius law and special-fiber `(2, 4)` matrix factorizations on the Dwork sextic fourfold pencil

Date: 2026-12-31

This note records verified live Thread 1 results on **Track 5** ([Hodge_v2_DworkFanoCensus.lean](../lean_bundle/Hodge_v2_DworkFanoCensus.lean), [verify_dwork_census.py](../challenges/track5_dwork_level4_and_monic_fano/verify_dwork_census.py), [verify_fano_transfer.py](../challenges/track5_dwork_level4_and_monic_fano/verify_fano_transfer.py), and [verify_special_fibre_mf.py](../challenges/track5_dwork_level4_and_monic_fano/verify_special_fibre_mf.py)), covering the `1,170` persistent characteristic-0 Hodge classes and `360` rank-1 level-4 `G_D`-character blocks on the Dwork sextic fourfold pencil

$$
F_\psi = x_0^6 + x_1^6 + x_2^6 + x_3^6 + x_4^6 + x_5^6 - 6\psi\,x_0 x_1 x_2 x_3 x_4 x_5 = 0 \subset \mathbb{P}^5.
$$

---

## 0. Unconditional reflection-Fano proof of all `1,170 / 1,170` persistent Dwork classes

1. **Reflection-Fano transfer (`Theorem A`):** For any coordinate transposition `tau` (such as `x_0 <-> x_1`), the isolated fixed point `(1 : -1 : 0 : 0 : 0 : 0)` in `P^5` has `F_psi = 2 != 0` and never lies on `X_psi`. Thus `tau` fixes only the smooth hyperplane divisor `D = {x_0 = x_1} cap X_psi` (`class h`), and the quotient `W = X_psi / tau` is a **smooth weighted sextic fourfold in `P(1, 1, 1, 1, 1, 2)`** avoiding the unique orbifold point `(0 : 0 : 0 : 0 : 0 : 1)`. By Riemann-Hurwitz (`K_{X_psi} = q^* K_W + D` with `K_{X_psi} = 0`), `-K_W = O_W(1)` is ample (`6 < 7`), so `W` is a smooth Fano (hence rationally connected) fourfold with primitive Hodge numbers `(0, 156, 730, 156, 0)` (while the anti-invariant level-4 piece on `X_psi` has `(1, 270, 1021, 270, 1)`). By Bloch-Srinivas / Conte-Murre, the Rational Hodge Conjecture holds in degree 4 on `W`, so `q^* q_* beta = beta + tau^* beta` is algebraic for every rational Hodge class `beta in H^{2,2}(X_psi, Q)`.
2. **Isotypic recovery across all `1,295` non-trivial `G_D`-blocks (`Theorem B`, abstract step formalized in `DworkFanoCensus.isotypic_recovery`):** Every non-constant character `chi != 1` of `G_D` (`|G_D| = 1,296`) has two unequal coordinates `a_i != a_j`, so `tau = (i j)` maps `V_chi` to `V_{chi o tau} != V_chi`. Applying the `G_D`-algebraic projector `e_chi` to `beta_chi + tau^* beta_chi` recovers `e_chi(beta_chi + tau^* beta_chi) = beta_chi`. Therefore, **on every smooth fiber `X_psi` (`psi^6 != 1`), every rational Hodge class with zero component in the 5-dimensional `G_D`-invariant block `V_0` is algebraic**.
3. **Exact `1,170` generic Hodge rank and monic Fano cover audit:** Conjugation-symmetrizing the saturated all-order Griffiths holomorphic tower (`1415 -> 1325 -> 1310 -> 1290 -> 1290`, formalized in `DworkFanoCensus.tower_saturated` and `holomorphic_excess`) closes the generic primitive Hodge rank to **exactly `1,170 = 360 + 2 * 360 + 3 * 30`**, all lying in non-constant pure blocks (`constant_characters`). Hence **all `1,170 / 1,170` persistent Hodge classes on very general fibers of the Dwork sextic fourfold pencil are unconditionally algebraic over `C`** (and by Chevalley constructibility, a fixed-shape graded matrix factorization exists over `F_p` at almost all split primes!). In addition, [verify_fano_transfer.py](../challenges/track5_dwork_level4_and_monic_fano/verify_fano_transfer.py) (`48 / 48` checks) verifies `Gram(X_L) = 3 Gram(W)` (`rank = 299`) and audits all six steps of the 55-parameter (`d = 3`) and 20-parameter (`d = 2`) monic Fano cover exhaustion `Hdg^2(X_L) = q_L^* Hdg^2(W) = Alg^2(X_L)`.
4. **Gorenstein colon-ideal jump on smooth Dwork fibers:** For every rank-1 class `x^{a-1}` on any smooth non-Fermat Dwork fiber, `S / (Jac(F_psi) : x^{a-1})` has symmetric Hilbert function `(1, 6, 21, 48, 82, 111, 122, 111, 82, 48, 21, 6, 1)` (total `660`, formalized in `DworkFanoCensus.colon_hilbert_function_total`, vs middle rank `62` at Fermat): no linear or quadratic form annihilates `x^{a-1}`, its cubic colon piece is 8-dimensional, and its first-order ambient Hodge locus has dimension `426 - 122 = 304`.

---

## 1. Exact Gauss-Manin flat section and 18-prime Frobenius law (`492,480` triples)

On every one of the `360` size-1 persistent `(2, 2)` character blocks `V_a` (`a` a permutation of `(1, 2, 3, 3, 4, 5)`), exact Jacobian reduction gives `(1 - psi^6) x^a = sum_i A_i dF_psi / dx_i` with `div(A) = (psi^5 / 2) x^{a - 1}`, yielding the rank-1 Gauss-Manin differential equation

$$
\frac{d}{d\psi}\,\omega_a = \frac{3\psi^5}{1 - \psi^6}\,\omega_a, \qquad \text{flat rational section } \sqrt{1 - \psi^6}\,\omega_a.
$$

Evaluating twisted C++20 dynamic-programming point counts and exact Fourier inversion across all `18` split primes `p == 1 mod 6` from `p = 7` through `p = 163` (`1,368` smooth fibers and `492,480` `(p, psi, a)` triples) confirms without exception:

$$
\operatorname{Tr}(\operatorname{Frob}_p \mid V_a) = p^2 \left(\frac{1 - \psi^6}{p}\right).
$$

Consequences:

1. **Quadratic base-cover obstruction on inert fibers:** Across the `708` smooth fibers where `1 - psi^6` is a quadratic non-residue mod `p`, Frobenius acts by `-p^2` on all `360` rank-1 persistent blocks, proving that **no `F_p`-rational cycle or `Q(psi)`-rational matrix factorization can have a nonzero projection onto any of the `360` blocks without adjoining `u^2 = 1 - psi^6`**.
2. **Pure rank-2 and rank-3 blocks:** All `390` pure `(2, 2)` blocks of rank `2` (`360` blocks) and rank `3` (`30` blocks), spanning the remaining `810` persistent `(2, 2)` classes, satisfy `p^2 | Tr(Frob_p)` with `|Tr| <= rank * p^2` (Tate with finite monodromy), whereas mixed `(1, 3)`-touching blocks are non-Tate (`< 15%` divisible by `p^2` at every prime).

---

## 2. Explicit characteristic-0 `(2, 4)` matrix factorizations via the `(Z/2)^5` cubic-fourfold quotient

Pairing the homogeneous coordinates as `(x_0, x_1), (x_2, x_3), (x_4, x_5)` and setting `l_i = x_{2i-2}^2 + x_{2i-1}^2`, `s_i = x_{2i-2} x_{2i-1}` (`i = 1, 2, 3`) rewrites `F_psi` identically as a cubic fourfold `Y_psi = {C_psi(l, s) = 0} subset P^5`:

$$
F_\psi = \sum_{i=1}^3 \left(l_i^3 - 3 l_i s_i^2\right) - 6\psi\,s_1 s_2 s_3 = C_\psi(l_1, l_2, l_3, s_1, s_2, s_3),
$$

exhibiting `X_psi` as a `(Z/2)^5` cover of `Y_psi` (whose `(Z/2)^5`-invariant primitive Hodge numbers are `(0, 1, 20, 1, 0)`).

Every plane `{l_i = L_i(s_1, s_2, s_3)}` (`i = 1, 2, 3`) on `Y_psi` pulls back to `X_psi` as a **degree-8 complete intersection of three quadrics** `q_i = l_i - L_i(s)` with explicit quartic cofactors `g_i = l_i^2 + l_i L_i + L_i^2 - 3 s_i^2`, satisfying `F_psi = q_1 g_1 + q_2 g_2 + q_3 g_3` identically and producing an **explicit `4 x 4` graded Koszul matrix factorization `Q^2 = F_psi I_4` with entry degrees `(2, 4)`**.

Exact resultant elimination over `Q` in [verify_special_fibre_mf.py](../challenges/track5_dwork_level4_and_monic_fano/verify_special_fibre_mf.py) proves:

1. Symmetric planes `{l_i = L_i(s)}` exist on smooth non-Fermat Dwork fibers if and only if `u = psi^6` is a root of the irreducible integer sextic
   $$
   27 u^6 - 102789 u^5 + 111871809 u^4 + 3387357449 u^3 + 60313590336 u^2 - 21166030848 u + 1073741824 = 0
   $$
   (`36` smooth non-Fermat characteristic-0 Dwork sextic fourfolds over `Qbar`, including real smooth fibers at `psi = -0.810558417733...` and `psi = +0.628386238293...`).
2. Verified across `16` split primes (`p in {19, 43, 73, 79, 109, 139, 193, 199, 229, 241, 313, 337, 349, 409, 421, 433}`), every such `4 x 4` `(2, 4)` matrix factorization projects **non-trivially onto `48` of the `360` persistent rank-1 level-4 blocks** (all `48` compatible with the `(Z/2)^5` pairing, while zero incompatible components appear).

**Exact remaining open target on Track 5:** See Section 3 below for two explicit generic-`psi` rank-6 `(2, 4)` determinantal matrix factorizations spanning `450 / 1,170` persistent classes for every `psi`, leaving explicit generic-`psi` matrix factorizations open only for the `360` rank-1 `sqrt(1 - psi^6)` classes and the second `360` half of the rank-2 classes.

---

## 3. Two explicit generic-`psi` rank-6 `(2, 4)` determinantal matrix factorizations (`450 / 1,170` for every `psi`)

Scanning the Gauss map of the `(Z/2)^5` cubic-fourfold quotient `Y_psi` isolates hyperplanes tangent at 6 nodes in general linear position (defect-1 determinantal cubic threefolds `C_psi = lambda Q + det M`), giving `6 x 6` graded Cramer/adjoint matrix factorizations

$$
A = \begin{pmatrix} M & \lambda I_3 \\ Q I_3 & -\operatorname{adj}(M) \end{pmatrix}, \qquad B = \begin{pmatrix} \operatorname{adj}(M) & \lambda I_3 \\ Q I_3 & -M \end{pmatrix}, \qquad A B = B A = F_\psi I_6
$$

with entry degrees `(2, 4)` in `x_0..x_5` valid **identically for every `psi`** ([verify_generic_fibre_mf.py](../challenges/track5_dwork_level4_and_monic_fano/verify_generic_fibre_mf.py)):

1. **Family 1 (`90 / 90` rank-3 persistent classes, over `Q(psi, sqrt(psi^2 - 1))` with `tau + 1/tau = -2 psi`):**
   $$
   F_\psi = \left(\sum_{j=0}^5 x_j^2\right)\left(l_1^2 + l_2^2 + l_3^2 - l_1 l_2 - l_2 l_3 - l_3 l_1\right) + \det\begin{pmatrix} l_1 & \tau s_3 & s_2 \\ \tau^{-1} s_3 & l_2 & s_1 \\ 3 s_2 & 3 s_1 & 3 l_3 \end{pmatrix}.
   $$
   Verified across `16` primes on generic `psi`, its 6-fold Kapustin-Li supertrace lands strictly in persistent rank-3 blocks, and its `G_D x S_6` translates span all `90 / 90` rank-3 persistent classes.
2. **Family 2 (`360 / 720` rank-2 persistent classes, over `Q(zeta_12)(psi, c)` with `c^3 - 3 c = 2 psi^3`):**
   Setting `lambda = l_1 - c s_1`, `Q = l_1^2 + c l_1 s_1 + (c^2 - 3) s_1^2`, and `sigma = psi s_1` decomposes `F_psi = lambda Q + Z_0(sigma, l_2, s_2, l_3, s_3)` where `Z_0 = 2 sigma^3 + (l_2^3 - 3 l_2 s_2^2) + (l_3^3 - 3 l_3 s_3^2) - 6 sigma s_2 s_3 = det M_0` is an explicit `psi`-independent 6-nodal defect-1 cubic determinant over `Q(zeta_12)`. Verified across `16` primes `p == 1 mod 12` on generic `psi`, its `G_D x S_6` translates span `360` of the `720` rank-2 persistent classes (`450 / 1,170` total generic coverage).
