# Wave 2f: Strict blind `426 / 426` inverse Orlov recovery and `6`-square `Cl_5` / Schur closure at Guillera `psi = 5/3`

## Epistemic grading and prior-art attributions

Every claim in this document carries one of four epistemic grades:

- `[T1]` Exact mathematical proof or deterministic certificate over exact rational or finite-field arithmetic.
- `[T2]` Multi-model audited geometric or Hodge-theoretic proof with positive and planted-fault negative controls.
- `[T3]` Exact open characteristic-zero elimination boundary.
- `[T4]` Research roadmap note.

Prior-art attributions:

- **Eisenbud (1980)** and **Orlov (2009)** for graded matrix factorizations and the equivalence `D^b_sg(R_F) ~= HMF^{gr}(F)`.
- **Kapustin and Li (2003)** and **Polishchuk and Vaintrob (2012)** for the boundary Chern character `STr((dQ)^6)` in `R(F)_12`.
- **Giambelli, Thom, and Porteous** (`Fulton`, Chapter 14) for determinantal degeneracy-locus classes `[D_1(M_3)] = (c_2^2 - c_1 c_3)`.
- **Guillera (2006)** and **Long (`arXiv:2612.12762`)** for the `psi = 5/3` Ramanujan-type Dwork fiber and its `Q(sqrt(19))` `4 + 1` splitting of `V_0`.

Executable verifiers and receipts:

- `challenges/track5_dwork_level4_and_monic_fano/rigid_426_closure_and_psi53_chiral/verify_blind_426_and_cl5_psi53.py`
- `challenges/track5_dwork_level4_and_monic_fano/rigid_426_closure_and_psi53_chiral/blind_426_solver.cpp`
- `challenges/track5_dwork_level4_and_monic_fano/rigid_426_closure_and_psi53_chiral/wave2f_fast_kernels.cpp`
- `challenges/track5_dwork_level4_and_monic_fano/rigid_426_closure_and_psi53_chiral/receipts/wave2f_t5f_receipt.json`

---

## 1. Frontier 1 (Hypothesis H4.1 second half): Strict blind `426 / 426` inverse Orlov recovery (`[T1]`, `[T2]`)

Wave 2e solved the existence half of Hypothesis `H4.1` by constructing `witness_426_p13.json`: a `419`-term smooth sextic fourfold over `F_13` with full catalecticants `[6, 21, 56]`, `0 / 11,561,414,060` `F_13`-planes, `Aut_{PGL_6(F_13_bar)}(F) = {1}`, and full rigid `rank(H_P : R_6 -> R_18) = 426 / 426` (`ker(H_P) = {0}`). Wave 2f solves the blind inversion half from `(F, P_target)` alone.

1. **Full-rank multiplier shielding and degree-`7` cross-orbit cancellation (`[T1]`):** Because `rank(H_P) = 426 / 426`, `Ann_{R(F)}(P_target)_d = 0` for all `d <= 6`. In degree `7`, `299` cross-orbit cancellation syzygies enlarge `dim Ann_{R(F)}(P_target)_7` from `121` to `420`, erasing the naive colon base locus `V((I_P)_7) = empty`. Moreover, every linear power multiplier `M_{L^k P_target}` (`k = 1 to 6`) and cubic/quartic/quintic `F_{13^3}` norm multiplier `M_{N(Y) P_target}` retains the exact full generic rank string `[1, 6, 21, 56, 126, 246, 426, 246, 126, 56, 21, 6, 1]`.
2. **Exact `P^3`-slice Fano-2 second-fundamental-form solver (`[T1]`, `[T2]`):**
   - Every `2`-plane `Pi subset P^5(F_13_bar)` meets `Lambda_3 = {x_0 = 0, x_1 = 0} ~= P^3` in at least one point `v_0`. Frobenius orbit reduction cuts `10,653,254` `P^3(F_{13^3})` points to `1,609,791` fibers (`1,611,312` slice points on `V(F) cap Lambda_3`).
   - At each smooth slice point `v_0`, congruence diagonalization of the `4 x 4` tangent Hessian quadric `II_{v_0}` (`Q_{v_0}(w) = (1/2) D^2 F(v_0)(w, w)` on `P(T_{v_0} V(F) / v_0) ~= P^3`) filters non-split rank-`4` quadrics (`50%` immediate rejection), extracts exact `P^1` rulings across split rank-`4`, rank-`3` cone, and rank-`<= 2` loci, and applies degree-`6` univariate Newton interpolation GCD to recover all `33 / 33` geometric `F_{13^3}`-planes (`11 / 11` Frobenius orbits) in `21.6 s` on `12` C++20 threads.
   - Weil restriction via `3 x 3` companion matrices of `t^3 = 2` builds all `11 / 11` base-field `12 x 12` matrix factorizations `A_m B_m = B_m A_m = F I_12`, and the `1,751 x 11` overdetermined linear system in `R(F)_12` has rank `11 / 11` with `0 / 1,740` nonzero check-row residuals (`100%` post-hoc match against `witness_426_p13.json`).
3. **Adversarial `GL_6(F_13)` coordinate scramble and three planted-fault controls (`[T1]`):** Under a dense invertible change of coordinates `F^g(y) = F(g y)` (`459` terms) with two planted zero weights (`9` active orbits out of `11`), the blind solver recovers all `33` scrambled planes and returns the exact `11`-tuple of weights (`0 / 1,740` residuals). Non-algebraic `426 / 426` perturbations (`1,636 / 1,740` residuals), `12 x 12` entry corruptions, and wrong-hyperplane tests are all rejected.
4. **Open geometric boundary (`[T3]`):** `witness_426_p13.json` is `F_13`-plane-free while carrying `33` `F_{13^3}`-planes. Constructing and blind-inverting a smooth `[6, 21, 56]` `Aut(F) = {1}` `426 / 426` sextic with `F_2(X)(F_p_bar) = empty` (zero `2`-planes over the entire algebraic closure, built from `(1, 1, 2)` quadric-surface orbits) is the active Wave 2g target.

---

## 2. Frontier 2 (Hypothesis H2): `6`-square `Cl_5` supertrace uniqueness, `7`-square Schur bound over `C`, and `A_6`-chiral non-Koszul factorizations at `psi = 5/3` (`[T1]`, `[T2]`)

At Guillera's `psi = 5/3` fiber `F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0...x_5`, the `28`-monomial `V_0` functional `lam_{5/3}` annihilates all `4,752` degree-`12` Jacobian generators.

1. **Sharp `6`-square Clifford supertrace uniqueness theorem (`[T1]`):** For any Clifford factorization `(A_r, B_r)` of `m + 1` signed cubic squares, `STr_{2r}((dQ)^6) = 0` identically for every `m <= 4` (`1`-form pigeonhole) and every `m >= 6` (including `Cl_6` at `7` squares and `Cl_8` at `8` squares, via `(A, B) -> (-B, -A)` parity on `0`-`df_0` terms and anticommuting unused `6`th generator conjugation on `1`-`df_0` terms). Only `m = 5` (`6` squares, `Cl_5` `(6, 0)` over `Q(i)` or `Cl_{4,1}` `(5, 1)` over `Q`) gives nonzero `(1 / 6!) STr_8((dQ_8)^6) = -2 Tr_4(gamma_1...gamma_5) det_6(df_mu / dx_j)` (`lam_0 = 41 mod 61`, `3 mod 73` on the Fermat control).
2. **Exact-scope negative results on `(C_3 x C_3)`-graded `6`-square `Cl_5` and pure `3 x 3` quadric determinants (`[T1]`, `[T2]`):**
   - *Characteristic-zero Schur-complement `7`-square lower bound on `S_3^{(0,0)}`:* Across the entire `10`-dimensional rational kernel of `Sym^2(S_3^{(0,0)}) -> (S_6)^{C_3 x C_3}`, `det(G_0|_{U_6}) = -1349 / 64 != 0` with `K_r|_{U_6} = 0`, and polynomial elimination on the `6 x 6` Schur complement forces `t_0 = t_2 = t_3 = t_5 = t_6 = 0` and leaves `S_{0,0} = 222 / 1349 != 0`, proving `rank_C(G(t)) >= 7` for all `t in C^{10}`.
   - *Complete `(C_3 x C_3)` character-paired `6`-square closure:* Partitions `(6,0,0,0,0)` and `(4,0,0,1,0)` have `0` solutions over `C`, and exhaustive C++20 scans across all `858,669,123` pairs each for `(2,1,1,0,0)` and `(4,1,0,0,0)` over completely split `F_61` find `0` lifts.
   - *Thom-Porteous `96 H^4` singularity bound and `3 x 3` adjoint `2`-form vanishing:* Every pure `3 x 3` quadric determinant `det_3(M_3)` in `P^5` has `[D_1(M_3)] = (24^2 - 6 * 80) H^4 = 96 H^4 != 0` inside `Sing(V(det_3 M_3))`, and `Tr_3(dM ^ d adj(M)) = 0` identically kills tensor-product `(C_+, adj C_+) (x) (A_2, B_2)` supertraces.
3. **Four explicit `A_6`-chiral factorizations (`Q_4^{chiral}`, non-Koszul `Q_6^{det}`, rational `Q_8^{chiral}`, rational non-Koszul `Q_{12}^{det,rat}`) and `V_0` orthogonality (`[T1]`, `[T2]`):** Writing `F_{5/3} = det_3(M_3) + U_3 V_3` (`U_3 = 3 u_+ - 9 u_-`, `V_3 = u_+ - (1/3) u_-`) circumvents Thom-Porteous and produces smooth rank-`4` and non-Koszul rank-`6` `A_6`-chiral MFs over `Q(sqrt(-3))` plus rational Weil-restricted rank-`8` and rank-`12` MFs over `Q` with `P_Q != 0` and `P_Q((01)pt) != P_Q(pt)`. Their Kapustin-Li classes factor through `J_+ J_-` (`{4, 2, 0}` exponent multisets) and deform flatly across `psi` via `tau(psi) = -psi + sqrt(psi^2 - 1)`, forcing `lam_{5/3}(P_Q) = 0`.
4. **Concrete structures left open (`[T3]`):** Non-`(C_3 x C_3)`-graded `Cl_{4,1}` / `Cl_5` (`codim 141`) and `6 x 6` quadric Pfaffians `Pf_6(K_6) = lambda u^T M_3 u' + det_3(M_3)` (`codim 182`), specifically `(5 + 1)` `C_5 / D_5`-covariant `6 x 6` Pfaffians (`57` effective parameters vs `52` `D_5`-invariant sextic coefficients) and `psi`-isolated non-gradable `G_D` torsion configurations at `r >= 21`, remain open.
