# Wave 2l characteristic-zero `Z_13` Hensel lift of the asymmetric `426 / 426` plane-free sextic fourfold, exceptional `(2, 2, 2)` closures, and `Q(sqrt(57))` `(1, 2, 3)` surfaces on Guillera's `X_{5/3}`

This document summarizes the Wave 2j / Track 4m & 5ab results on Hypothesis `H4.1` (proving characteristic-zero existence of a smooth, geometrically `2`-plane-free sextic fourfold with `dim Lie(Aut X) = 0`, maximal catalecticants `[6, 21, 56]`, and full rigid Hodge multiplication `rank(H_P : R(F)_6 -> R(F)_18) = 426 / 426`) and Hypothesis `H2` (settling `C_5`-stable `(2, 2, 2)` in all remaining smooth characteristics `p = 11, 3109, 8854169` and constructing the first nonempty `C_5`/`D_5`/`S_5`-stable `(1, 2, 3)` complete-intersection surfaces on Guillera's `X_{5/3}` over `Q(sqrt(57))`), certified by [challenges/track5_dwork_level4_and_monic_fano/w2l_char0_z13_lift_426_and_c5_123/verify_wave2j_t5j.py](../challenges/track5_dwork_level4_and_monic_fano/w2l_char0_z13_lift_426_and_c5_123/verify_wave2j_t5j.py) and [challenges/track5_dwork_level4_and_monic_fano/w2l_char0_z13_lift_426_and_c5_123/receipts/wave2j_t5j_receipt.json](../challenges/track5_dwork_level4_and_monic_fano/w2l_char0_z13_lift_426_and_c5_123/receipts/wave2j_t5j_receipt.json).

---

## 1. Epistemic claim tags and prior-art attributions

Every claim carries one of our four standard epistemic tags:

- `[T1]`: Exact algebraic certificate or proof over `F_p`, `Z / 13^k Z`, `Q`, or a number field `K`, verified deterministically by `verify_wave2j_t5j.py` and its portable C++20 drivers (`inc_jac.cpp`, `cech_h0.cpp`, `hensel13.cpp`, `verify426.cpp`, `fano2_f4.cpp`, `t2_indep.cpp`).
- `[T2]`: Computational audit with positive and planted-fault negative controls.
- `[T3]`: Exact open boundary left untouched by our theorems and searches.
- `[T4]`: Exploratory observation or structural hypothesis.

**Prior-art attributions:** Guillera's `psi = 5/3` `4 + 1` Hodge split of the 5D Dwork block `V_0` over `Q(sqrt(19))` follows Christopher Long ([hexagon:2612.12762](https://hexagonmath.org/abs/2612.12762)). Matrix factorizations of smooth hypersurfaces follow `Eisenbud 1980` and `Orlov 2009`, and Griffiths residue classes of complete intersections follow `Carlson-Griffiths 1980` and `Villaflor 2021`.

---

## 2. Task 1 (`Hypothesis H4.1`): Characteristic-zero `Z_13` Hensel lift of the asymmetric `426 / 426` plane-free sextic fourfold

Starting from Wave 2i's `F_13` witness (`14` split `(1, 1, 2)` quadric surfaces `S_1, ..., S_{14}` meeting in `22` shared ruling lines and `71` transversal intersection points, namely `43` `F_13`-points and `14` `F_{169}` conjugate pairs):

1. **Smoothness and `0`-dimensional etaleness of `Inc / (Segre x PGL_6)` over `Z_13` (`[T1]`):**
   The incidence scheme `Inc` has `664` variables (`336` surface matrix entries, `44` ruling coordinates, and `284` point coordinates) and `531` defining equations (`176` `3 x 3` ruling-coincidence minors + `355` `2 x 2` point-coincidence minors). Every equation vanishes at the witness, and the exact forward-mode Jacobian over `F_13` has **full row rank `531 / 531`** with `133`-dimensional kernel spanned `100%` by the `14 * 7 + 35 = 133` gauge generators of `Segre^14 x PGL_6` (`14 * 17 - (22 * 6 + 71) = 35 = dim PGL_6`). Thus `Inc` is smooth over `Z_13` of relative dimension `133` and `Inc / (Segre^14 x PGL_6)` is etale of dimension `0`. Across prefixes `n = 5..14`, the excess `ker - gauge` equals `(5, 5, 4, 4, 3, 1, 0, 0, 0, 0)`, matching the normal-bundle Hodge excess `E = h_Z - 35 - nb` at all ten stages `[T1, T4]`.
2. **Exact Cech cohomology `h^0(O_Z(6)) = 461`, `h^1(O_Z(6)) = 0`, and surjectivity over `Z_13` (`[T1]`):**
   All `364` triple intersections are empty in degree `6`, `rank(delta : prod H^0(O_{S_i}(6)) -> prod H^0(O_{S_i cap S_j}(6))) = 225` is surjective (`686 - 225 = 461`), and `S_6 -> H^0(O_Z(6))` (`462 -> 461`, `dim (I_Z)_6 = 1`) has a `461 x 461` unit minor over `Z_13` (planted fault gives `h^0 = 462`).
3. **Explicit `13`-adic Hensel lift through `13^{16}` and Characteristic-Zero Existence Theorem (`[T1]`):**
   Freezing the `133` non-pivot gauge slice coordinates, Newton-Hensel iteration over `Z / 13^k Z` lifts all `14` surfaces, the unique sextic `F_k in (I_{Z_k})_6` (`686 / 686` surface equations vanishing mod `13^k`), and all `14 / 14` `8 x 8` Koszul matrix factorizations `Q_{i, k}^2 = F_k I_8 (mod 13^k)` to valuation `k = 8` (`13^8 = 815,730,721`) and `k = 16` (`13^{16} = 665,416,609,183,179,841`). By Hensel's lemma over the Henselization `Z_{(13)}^h` (a direct limit of localizations `O_{K, v}` of number fields `K` at degree-`1` primes `v | 13`), properness of the Fano scheme of `2`-planes `F_2(X / Spec O_{K, v})` (whose special fiber is certified empty across two independent hyperplanes and `10 / 10` `Gr(2, 5)` F4 Schubert cells, rejecting planted `F_13` and `F_{13^3}` plane controls), and semicontinuity of `R(F)_25 = 0`, `dim Lie(Aut X) = 0`, catalecticants `[6, 21, 56]`, and `rank(H_P : R(F)_6 -> R(F)_18) = 426 / 426`, **there exists a smooth geometrically `2`-plane-free sextic fourfold `X subset P^5_K` over a number field `K subset C` satisfying `dim Lie(Aut X) = 0`, catalecticant ranks `[6, 21, 56]`, and `rank(H_P) = 426 / 426`** (`Theorem 4.4`, solving the characteristic-zero existence theorem of Hypothesis `H4.1`). Rational reconstruction at `k = 8` tested against `k = 16` shows the lift is not `Q`-rational below height `20,195` (`[T2]`).

---

## 3. Task 2 (`Hypothesis H2`): Complete smooth-characteristic closure of `C_5`-stable `(2, 2, 2)` and the `Q(sqrt(57))` `(1, 2, 3)` complete intersections on `X_{5/3}`

1. **Closing `p = 11, 3109, 8854169` on `C_5`-stable `(2, 2, 2)` (`[T1, T2]`):**
   Degree-`2` uniform left syzygies `lambda(theta)^T M(theta) == 0` (`1,020` unknowns, `1,750` equations, `123` syzygies yielding `35` polynomial certificates) generate the unit ideal `{1}` without saturation across all admissible `(b, beta_1, beta_2)` triples at `p = 11` (`F_{121}`), `p = 3109`, and `p = 8854169` (`F_{p^2}`), and independent exhaustive `F_{11}^4` / `F_{121}^4` searches confirm `0` solutions (while planted positive controls recover all `4` parameters). Combined with Wave 2i, **`X_{5/3}` carries zero `C_5`-stable (hence zero `D_5`-stable) `(2, 2, 2)` complete-intersection surfaces over the algebraic closure in every characteristic where `X_{5/3}` is smooth**.
2. **Discovery of the `Q(sqrt(57))` `C_5`/`D_5`/`S_5`-stable `(1, 2, 3)` pair `I_lambda` (`[T1, T2]`):**
   Let `e_1, ..., e_5` be the elementary symmetric polynomials in `x_0, ..., x_4`. Then `F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 ... x_5` lies in
   `I_lambda = (3 e_1 - 5 x_5, e_2 - e_1^2, e_3 - lambda e_1^3)`
   if and only if `46875 lambda^2 - 93750 lambda + 31979 = 0`, i.e., **`lambda = 1 +- (28 / 375) sqrt(57)`** (`57 = 3 * 19`, discriminant `2^6 * 3 * 5^6 * 7^2 * 19` supported strictly on the bad primes `{2, 3, 5, 7, 19}` of the Dwork pencil). Each `I_lambda` defines an explicit `8 x 8` `C_5`/`D_5`-equivariant Koszul matrix factorization over `Q(sqrt(57))` with a nonzero `198`-term Jacobian class outside `Jac(F_{5/3})_{12}`, and exhaustive `F_p` searches across all `125` `C_5` weight types at `p in {11, 31, 41, 61, 101, 131}` (up to `11.29B` nodes at `p = 131`) find `I_lambda` at `p = 41, 61` (`(57 / p) = +1`) and zero other `F_p`-rational solutions.

---

## 4. Exact open scope (`[T3]`) and reproduction

- **Remaining `H4.1 / H4.2` boundary (`[T3]`):** Determine `[K : Q]` via gauge-invariant `P^1` cross-ratios at higher `13`-adic precision, and execute blind `GL_6(Z / 13^k Z)` inverse Orlov recovery directly modulo `13^k`.
- **Remaining `H2` boundary (`[T3]`):** Evaluate `lam_{5/3}(det Jac(I_lambda))` (where `S_5` transposition antisymmetry kills `S_5`-symmetric complete intersections against `S_6`-even `lam_{5/3}`), close the `Qbar` quartic `11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176` and chiral non-`D_5` `(1, 2, 3)` orbits `(w, w)`, `(w, 4w)`, and test chiral `C_5` (non-`D_5`, non-`S_5`) `(2, 2, 3)` and linked non-Koszul surfaces where `S_5` transposition parity is broken.

```bash
python3 -B challenges/track5_dwork_level4_and_monic_fano/w2l_char0_z13_lift_426_and_c5_123/verify_wave2j_t5j.py --quick
```
