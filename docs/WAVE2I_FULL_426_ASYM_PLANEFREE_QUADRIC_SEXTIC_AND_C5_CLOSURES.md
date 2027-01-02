# Wave 2i: Asymmetric Full-Rigid `426 / 426` Geometrically Plane-Free Quadric-Surface Sextic Fourfold, Symmetry-Free Blind `GL_6(F_13)` Solver, and Complete `C_5` / `D_5`-Stable `(1, 2, 2)` & `(2, 2, 2)` Closures at `psi = 5/3`

Executable package: [challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/verify_wave2i_t5i.py](../challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/verify_wave2i_t5i.py)
Detailed notes: [notes/task1_notes.md](../challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/notes/task1_notes.md) and [task2/notes/task2_notes.md](../challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/task2/notes/task2_notes.md)
Receipts: [wave2i_t5i_receipt.json](../challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/receipts/wave2i_t5i_receipt.json), [wave2i_t5i_receipt_quick.json](../challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/receipts/wave2i_t5i_receipt_quick.json), and [wave2i_t5i_receipt_full.json](../challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/receipts/wave2i_t5i_receipt_full.json)

## Epistemic tags and prior-art attribution

- `[T1]`: Exact certificate over a finite field, `Q`, or `Q(zeta_5)` reproduced deterministically by `verify_wave2i_t5i.py`.
- `[T2]`: Computational certificate audited against positive and planted-fault negative controls.
- `[T3]`: Exact remaining open boundary.
- `[T4]`: Exploratory roadmap note.
- **Prior-art attribution:** Generic Dwork off-`V_0` cycle existence belongs to `Chatzistamatiou 2008`, `Zheng 2612.04681`, and `rStation #163`. Matrix-factorization Chern character and Kapustin-Li supertrace formulas follow `Orlov 2009`, `Polishchuk-Vaintrob 2012`, and `Kapustin-Li 2003`.

## 1. Summary of verified results

| Target | Verified statement | Grade |
| :--- | :--- | :--- |
| Smooth asymmetric `426 / 426` witness (`data/witness_rigid426_planefree_p13.json` + 4 alternates) | `14` split `(1, 1, 2)` quadric surfaces over `F_13`, `22` shared ruling lines, `71` transversal intersection points, `h_Z = 461`, `dim (I_Z)_6 = 1`, `R(F)_25 = 0` (smooth over `F_13-bar`), `dim Lie(Aut X) = 0`, catalecticant ranks `[6, 21, 56]` | `[T1]` |
| Full Hodge rigidity | Joint normal-bundle rank `nb = 426`, `e_proj = h_Z - 35 - nb = 0`, and `rank(H_P : R_6 -> R_18) = 426 / 426` (`Ann_R(P_target)_6 = 0`) certified independently via the Jacobian ring, socle Hankel matrix, and residue functionals | `[T1]` |
| Geometric plane-freeness over `F_13-bar` | Three independent hyperplane sections (`seeds 202, 303, 404`) certified line-free over `F_13-bar` by F4 unit-ideal elimination `{1}` on all `10 / 10` Schubert cells of `Gr(2, 5)`; planted `F_13`-plane (`9 / 10`) and `F_{13^3}`-orbit (`8 / 10`) controls rejected | `[T1]`, `[T2]` |
| Symmetry-free blind `GL_6(F_13)` solver (`src/blind426.cpp`) | Recovers all `14` surfaces, `14` rank-8 (`4 x 4` block) Koszul matrix factorizations `AB = BA = F I_4`, and exact weights from `(F, P_target)` alone (`0 / 1,751` `R_12` residual plain, under dense `GL_6(F_13)` scramble, and with planted zero weight; planted non-algebraic `P` rejected at `1,600 / 1,751`) | `[T1]`, `[T2]` |
| Escape from Wave 2h `e_proj = 7` ceiling | Proves the `a_i` quadric-restriction lemma, the forced `G`-bridge net theorem for line-sharing pairs, the `E = 5` early schedule `F, L1, B12, P23:1, P14:2` (vs Wave 2h `E = 10`), and unbiased `F_{13^3}` pencil evaluation of `nb` (`1/2197` grid-singularity collision rate vs `~85%` over `F_13`) | `[T1]`, `[T2]` |
| `C_5` / `D_5`-stable `(1, 2, 2)` on Guillera's `X_{5/3}` | Classifies all `75` `C_5`-stable weight types (`20` multiplier orbits, `3` `D_5`-stable) and excludes every one in all characteristics where `X_{5/3}` is smooth | `[T1]` |
| `C_5` / `D_5`-stable `(2, 2, 2)` on Guillera's `X_{5/3}` | Classifies all `35` `C_5`-stable weight types (`10` orbits, `3` `D_5`-stable), reduces all candidates to the single `D_5`-stable multiplier orbit `{(1,1,0,0,1), (1,0,1,1,0)}`, and excludes it over `Q-bar` (Groebner basis `{1}`) and in every smooth characteristic except `p in {11, 3109, 8854169}` (with `F_11`-rational candidates also closed) | `[T1]`, `[T3]` |

## 2. Task 1: escaping the `e_proj = 7` ceiling to reach `426 / 426` (`Hypothesis H4.1`)

In [Wave 2h](WAVE2H_PLANEFREE_QUADRIC_BLIND_SOLVER_AND_PSI53_CLOSURES.md), three free split `(1, 1, 2)` quadric surfaces through six points entered the `(I_Z)_2 = 0` phase with excess `E = h_Z - 35 - nb = 10` and topped out at `rank(H_P) = 419 / 426` (`e_proj = 7`). Four structural mechanisms explain that plateau and resolve it:

1. **The `a_i` quadric rule (`[T1]`):** A quadric `Q in S_2` lies in `(I_Z)_2` if and only if `Q|_{Lambda_i} = a_i q_i` on every `P^3` span `Lambda_i`. Non-adjacent pairs whose restrictions to `Lambda_i cap Lambda_j` are non-proportional force `a_i = a_j = 0`, leaving the `4`-dimensional product space of `P^3` linear equations for `F, F`.
2. **Forced `G`-bridges (`[T1]`):** When `S_1` and `S_2` share a line `l_12 = Lambda_1 cap Lambda_2`, any two bridges between rulings of `S_1` and `S_2` that share a line with each other have bilinear form proportional to one fixed matrix `G = J K^{-T}` (`K = N_1 N_2^{-T}`) and sit inside a common net of quadrics (`dim (I_Z)_2 = 3` across `2,400` realizations).
3. **Early schedule at `E = 5` (`[T1]`, `[T2]`):** The 5-surface schedule `F, L1, B12, P23:1, P14:2` kills `(I_Z)_2` at `(h_Z, nb, E) = (193, 153, 5)`, cutting the initial excess in half from `10` to `5`. Subsequent 6-point and 7-point bridges at steps `7, 9, 10, 11` drive `E` from `5` down to `0` at `(h_Z, nb, E) = (368, 333, 0)`, and three exact 11-point one-line attachments at steps `12, 13, 14` reach `(n, L, P) = (14, 22, 71)` with `(h_Z, nb, E) = (461, 426, 0)`.
4. **Unbiased `F_{13^3}` pencil rank estimator (`[T1]`, `[T2]`):** Evaluating `nb` at a single random `F_13` sextic in `(I_Z)_6` under-reports rank because `~85%` of random `F_13` members are singular at a grid point of `Z`. Evaluating `nb` on a random `F_{13^3}` member `v_0 + t v_1 + t^2 v_2` lowers per-point degeneracy to `1 / 2197`, recovering `60%` exact independence on 5-point bridges and `28%` on `E`-lowering 6-point bridges and producing five smooth `[6, 21, 56]` witnesses (`data/witness_rigid426_planefree_p13.json` plus four in `data/alt_witnesses/`).

Notice the exact Cech dimension balance on `(n, L, P) = (14, 22, 71)`: `14 * 49 - 22 * 7 - 71 = 686 - 154 - 71 = 461 = h_Z`, and `14 * 17 - (22 * 6 + 71) = 238 - 203 = 35 = dim PGL_6`. Wave 2j tests smoothness of this gauge-sliced incidence scheme over `Z_13` and executes the `13`-adic Hensel lift toward characteristic zero (`[T3]` / `[T4]`).

## 3. Task 2: complete `C_5` / `D_5`-stable `(1, 2, 2)` and `(2, 2, 2)` analysis on `X_{5/3}` (`H2` / `H3`)

On Guillera's Dwork fiber `F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5` in `C_5`-Fourier coordinates `(x_5, u_0, u_1, u_2, u_3, u_4)` of weights `(0, 0, 1, 2, 3, 4)`:

- **Complete `(1, 2, 2)` closure (`[T1]`):** All `75` `C_5`-stable weight types (`15` with weight-0 `L = a x_5 + b u_0` and `60` with `L = u_m`) fail on coordinate-line and plane restrictions (`15 u_k^2 u_l^4` and `20 u_k^3 u_l^3`), ruling out every `C_5`- and `D_5`-stable quartic del Pezzo complete intersection in every characteristic where `X_{5/3}` is smooth.
- **Complete characteristic-zero `(2, 2, 2)` closure (`[T1]`):** Restricting to `P(W_0)` (`f = 3125 x_5^6 - 10 x_5 u_0^5 + u_0^6`) and `P(W_0 + W_k)` (`f + 2(3 u_0 - 5 x_5) u_k^5`) forces the weight tuple onto the single `D_5`-stable `(Z/5)^*` orbit `{(1,1,0,0,1), (1,0,1,1,0)}`. Restricting to `P(W_0 + W_2 + W_3)` modulo `(u_2^2, u_3^2)` produces a 3-polynomial system `(E_1, E_2, E_3)` in `Q[B_1, B_2]` with Groebner basis `{1}` and pair resultant `1980318148954606039040000 = 2^15 * 5^4 * 7^5 * 11 * 19 * 3109 * 8854169` (with `p = 19` also yielding modular Groebner basis `{1}` and `F_11`-rational points excluded by `25(c - 1)^3 = 151`). Four planted positive controls and a weight-0 invisible-on-subspaces planted fault (`96,629` filter nodes, `0` false accepts) audit the search pipeline (`[T2]`).

## 4. Reproduction

```bash
python3 -B challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/verify_wave2i_t5i.py --quick
python3 -B challenges/track5_dwork_level4_and_monic_fano/w2i_rigid426_planefree_and_c5_122_222/verify_wave2i_t5i.py
```
