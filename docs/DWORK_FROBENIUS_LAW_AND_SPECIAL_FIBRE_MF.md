# Exact Frobenius law and special-fiber `(2, 4)` matrix factorizations on the Dwork sextic fourfold pencil

Date: 2026-12-31

This note records verified live Thread 1 results on **Track 5** ([verify_dwork_census.py](../challenges/track5_dwork_level4_and_monic_fano/verify_dwork_census.py) and [verify_special_fibre_mf.py](../challenges/track5_dwork_level4_and_monic_fano/verify_special_fibre_mf.py)), covering the `360` persistent rank-1 level-4 `G_D`-character blocks on the Dwork sextic fourfold pencil

$$
F_\psi = x_0^6 + x_1^6 + x_2^6 + x_3^6 + x_4^6 + x_5^6 - 6\psi\,x_0 x_1 x_2 x_3 x_4 x_5 = 0 \subset \mathbb{P}^5.
$$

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

**Exact remaining open target on Track 5:** Extend from these `36` special characteristic-0 smooth non-Fermat Dwork fibers to a 1-parameter family of higher-rank or non-complete-intersection graded matrix factorizations defined over the quadratic base cover `u^2 = 1 - psi^6` (`Qbar(psi)[sqrt(1 - psi^6)]`).
