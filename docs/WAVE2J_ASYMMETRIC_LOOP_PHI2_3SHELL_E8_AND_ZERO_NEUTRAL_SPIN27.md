# Wave 2j bidirectional eightfold loop cancellation (`3r > 8`, asymmetric `E^*_conn(4, 24)`), 3-shell `E_8` Level `2 -> 3 -> 4` survival (`170 / 170`), and zero-neutral-line `Spin(2, 7)` 8D seeds

Date: 2027-01-01. Executable verification suite: `python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2j_eightfold_loop_and_3shell_e8.py` (`exit 0`, pure Python standard library, `0` third-party dependencies, structured output in `challenges/track2_nonsplit_eightfold_complex/receipts/wave2j_t4j_receipt.json`).

---

## 1. Epistemic grades and prior-art attributions

Every claim below carries an explicit `[T1]` to `[T3]` grade from [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md):

- **`[T1]`**: Exact finite-dimensional linear algebra, integer/rational/`F_p` elimination, Clifford/Weyl orbit enumeration, and Bargmann-Fock polynomial contraction identities verified deterministically with planted-fault negative controls.
- **`[T2]`**: Mathematical theorem proved across all stated parameter families with positive and negative controls (attributing classical elliptic-product Fourier-Mukai equivalences to `Mukai 1981`, Theorem 2.2; stack algebraicity of universally gluable relatively perfect complexes to `Lieblich`, `arXiv:math/0502198`, Theorem 4.2.1; convergent analytic Artin approximation to `Rond`, `arXiv:1506.04717`; and contrasting non-split `Q(sqrt(2), sqrt(-3))` quartic-CM eightfolds against solved split Eisenstein `(4, 4)` Weil eightfolds in `Severn 2610.00387v2` and weak-semiregularity counterexamples on ppavs in `Tanaka 2612.11309`).
- **`[T3]`**: Conditional propagation to all powers of residual split-corestriction Mumford fourfolds outside `Zheng 2612.06044` via `Santini 2612.11244`.

---

## 2. Frontier 1 (Hypothesis `H4.2`): Bidirectional loop Massey cancellation (`m_3`, `m_4`) and asymmetric all-entry `E^*_conn(4, 24)` (`[T1]`/`[T2]`)

1. **`59 / 59` non-coboundary proof for `ker(M_B)` (`[T1]`/`[T2]`):**
   - On `K^*_base` (`K^2 = (11, 7, 11)`), the backward cocycle system `d_K^2 o B^1 = B^2 o d_K^0` (`55` theta coefficients on `F12` plus `12` on `e_3`) has shape `8 x 67`, rank `8`, and nullity `59`.
   - Any coboundary `B^1 = d_K^1 o h^1` supported on `F12` with `a`-slope `u_1 + u_2` and `b`-degree `5` comes from `h^1 = (h^1_{e1}, h^1_{e2})` (`8` parameters, since `h^2: e_3 -> F12` has non-PSD slope `u_1 + u_2 - u_3` and vanishes). Requiring `d_K^1 o h^1` to vanish on the complementary faces `(F13, F23)` (`83` components) has exact rank `8 / 8` and nullity `0`, proving that **all `59` dimensions of `ker(M_B)` are genuine non-coboundary classes in `H^2(K^*_base)`**.
2. **Single-cocycle intermediate threshold ladder (`k = 6, 10, 14, 18`) (`[T1]`):**
   - Across compact unit-multiplicity symmetric twist complexes `E^*_conn(4k)` (`k in {6, 8, 10, 12, 14, 16, 18, 20}`, satisfying exact `Q(sqrt(2))` `rk = 0`, `c_1 = 0`, `deg <= 2 A X B^T = 0`, strictly PSD 3-face residuals, and `[ch_2]_{2,2} = c(W_1 + W_2)` with `c = 4224, 3168, 5280` at `k = 12, 14, 18`), no bilinear Fock loop invariant blocks cancellation.
   - The `17` bidirectional loop equations (`B_{12} F_{21} = 0`, `Phi_{3D}^{4D}`, `m_3(F B F)`, `m_4^{lin}(F B F d_-)`, and `m_4^{quad}(F B F d_-)`) achieve full rank `17 / 17`, unlocking at `k = 6` (`BF + Phi_2`), `k = 10` (`+ m_3`), `k = 14` (`+ m_4^{tot}`), and `k = 18` (`+ m_4^{lin}` and `+ m_4^{quad}` separately, residual `9.98e-17`, planted sign-flip residual `0.198476`).
3. **Multi-cocycle phase transition (`3r > 4` and `3r > 8`) lowering separate `m_4 = 0` to `k = 12` (`[T1]`/`[T2]`):**
   - Coupling `r` linearly independent non-coboundary cocycles `B_1, ..., B_r in ker(M_B)` (`59 r` unknowns) to an orthonormal DFT basis of `W_{BF, Phi2, m3}` interacts with `K^3` (`8` `b`-theta modes) through `3` `C^8`-valued functionals per cocycle.
   - Separate cancellation `m_4^{lin} = m_4^{quad} = 0` (`64` equations) forces `B^2 = 0, d_K^2 B^1 = 0` for `r in {1, 2}` and unlocks strictly nonzero `B_alpha^1, B_alpha^2, d_K^2 B_alpha^1` precisely at `3 r > 8` (`r >= 3`): verified at `E^*_conn(48)` (`k = 12, r = 3`, rank `56`, nullity `121`, relative residual `4.44e-14`, planted fault `0.024808`, distance from `im(d_K^1)` in `[0.916, 0.941]`) and `E^*_conn(56)` (`k = 14, r = 5`, rank `64`, nullity `231`, relative residual `1.28e-16`, planted fault `0.105695`, distance from `im(d_K^1)` in `[0.823, 0.987]`), both with global pointwise `delta_tot^2 = 0` (`< 3e-14`) and `dim End_{theta, slope-pres} = 1`.
4. **Asymmetric `56`-twist `E^*_conn(4, 24)` vanishing all `16 / 16` matrix entries of `Phi_2` (`[T1]`/`[T2]`):**
   - While symmetric `n_1 = n_2 = k` layers with rank-1 `F_{21}` hit `1 + 4 k > k` (`nullity = 0` at `k = 6, 12, 18`), breaking symmetry to `E^*_conn(4, 24)` (`n_1 = 4, n_2 = 24, c_W = 14080`) leaves `(4 - 1) * 24 = 72` free entries after `F_{21} B_{12} = 0` against `67` coupled equations (`rk = 67, null = 5`), vanishing **all `16 / 16` matrix entries `(i', i)` across all `4` normal operators to `2.00e-16`** (planted fault `0.300734`) with pointwise `delta_tot^2 = 0` (`2.98e-15`) and `dim End_theta = 1` (planted disconnected fault `25`).

---

## 3. Frontier 2a (Hypothesis `H1`): 3-shell primitive `E_8` (`|v|^2 in {2, 4, 6}`, `m_0 >= 15`) full survival through Levels `2, 3, 4` (`[T1]`/`[T2]`)

| Model | Rays (`orbits`) | Plane orbits (`planes`) | Level `2 -> 3` Rounds `1..4` | `Sym^2(W^perp)` rank | Middle Level-4 self-dual `Sym^2(V^perp)` rank |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 2-shell `E_8` control (`|v|^2 in {2, 4}`) | `1,200` (`3`) | `28` (`92,020`) | `28 -> 14 -> 6 -> 2 -> 0` | Collapses (`<= 17 / 21`) | Not reached (`0` planes survive) |
| **3-shell `E_8` (`|v|^2 in {2, 4, 6}`, `m_0 >= 15`)** | **`4,560` (`5`)** | **`170` (`1,232,500`)** | **`170 -> 170 -> 170 -> 170 -> 170`** | **`21 / 21` on all `170` orbits** | **`15 / 15` (`gap = 0`) on all `5 / 5` classes (`46..62` self-dual 4-spaces)** |

- **Level `0 -> 1 -> 2` cross-shell consistency (`[T1]`):** All `5` ray orbits individually satisfy all three Level `0 -> 1` tensor identities (`p_k in {1/3, 1/3, 1/24, 1/12, 1/72} <= 5/2`). Pure shell-3 alone (`48` plane orbits) is inconsistent (`rk = 34`), whereas full 3-shell (`156` 2/3-ray orbits) is consistent (`rk = 65`) even after deleting all `14` pure-2-shell `d_W = 12` orbits.
- **Complete escape from the `EXTENSION.md` Level `2 -> 3` bottleneck (`[T1]`):** Every single one of the `170` 3-shell plane orbits (`1,232,500` planes) survives all `4` monotone outgoing-normal Clifford span pruning rounds with `30..616` admissible 3-spaces per plane (median `106`) and full rank `21 / 21` in `Sym^2(W^perp)`. In particular, the `EXTENSION.md` `P_5` witness plane (`orbit 32`, size `5,760`) jumps from `2` admissible 3-spaces / rank `17 / 21` in 2-shell to `228` admissible 3-spaces / rank `21 / 21` (`gap = 0`) in 3-shell.
- **Level `3 -> 4` and middle Level-`4` self-duality (`U` and `U^perp` both incoming-admissible) (`[T1]`):** Across `5` representative plane classes (`orb 0, 32, 50, 100, 169`), denser `|S_V| = 10` 3-spaces achieve full self-dual `Sym^2(V^perp)` rank `15 / 15` (`46..62` self-dual 4-spaces, while sparse `|S_V| = 8` 3-spaces on `orb 50, 100` prune to `6 / 15`), and the `LAYER_MASSES.md` moment ratios `A_3 / P_3 = 1155 / 251 in [1/5, 9]` and `A_4 / P_4 = 304 / 49 in [0, 42/5]` lie strictly inside the realized convex hulls.

---

## 4. Frontier 2b (Hypothesis `H1`): `20` vs `16` `P`-decoupling and zero-neutral-line non-block-diagonal 8D `Spin(2, 7)` seeds (`[T1]`/`[T2]`)

1. **Exact `20` vs `16` `P`-decoupling and hyperplane collapse theorem (`[T2]`):**
   - For any 8D symmetric involution `S = 2 P_U - I_8` (`S^2 = I_8`) under `M = d P - 2 adj(S + P)` (`P = JXJ`, signature `(4, 4)`), every subspace with `|dim U - 4| >= 2` (`dim U in {0, 1, 2, 6, 7, 8}`, verified on all `120` `E_8` shell-1 hyperplanes) has `det(S + P) = 0` and `adj(S + P) = 0`.
   - Rank-8 invertible corners (`dim U = 4`) satisfy `P M + M P = 0` (`1,353 / 1,353` verified) and contribute exclusively to the `16` `P`-anticommuting axes (`{XII, ZII, JJI, JZJ}` + `12` low axes), while rank-7 singular corners (`dim U in {3, 4, 5}`) satisfy `P adj = +- adj` (`576 / 576` `+1` on `D_8` 3-planes, `576 / 576` `-1` on `D_8` 5-planes) and contribute exclusively to the `20` `P`-commuting axes (`{III, JXJ}` + `18` low axes).
2. **Exact `1,296 / 1,296` `Spin(2, 7)` covariance with ZERO neutral-line padding (`Seed 1` & `Seed 2`, `[T1]`/`[T2]`):**
   - Moving off `D_4 x D_4` (`JZJ / u in [5/11, 6/11]`, which required `28` neutral lines `+-2^{15} h_Q` whose projectors obstructed the 7th direction in `SIX.md`) to non-block-diagonal 8D `E_8 / D_8` reflection orbits overshoots `JZJ / u` to `5` (`4 e8_half_2 + 3 orb_35p`) and realizes **exact `Spin(2, 7)` covariance across all `1,296 / 1,296` entries (`III = XII = ZII = JJI = JXJ = JZJ = 3 u`, all `30` low axes `= 1 u`, all `1,260` off-diagonals `= 0`, zero mean, `0` neutral lines)** on two explicit integer-weighted seeds:
     - **`Seed 1` (`1,354` corners, `1,012` non-block-diagonal, `201` `rk8` + `1,152` `rk7`, `u = 1 / 280`):** `2 * orb_d8m1 (192) + 24 * orb_Q (10) + 1 * orb_35p (1152)`.
     - **`Seed 2` (`2,496` corners, `1,968` non-block-diagonal, `1,344` `rk8` + `1,152` `rk7`, zero quaternionic orbit, `u = 1 / 16`):** `2 * orb_e8h2 (1152) + 3 * orb_d8m1 (192) + 3 * orb_35p (1152)`.
   - Both seeds shrink `V_const = {h in so(16) : E h E = const}` to the single rank-16 axis `span{JIII}` (eliminating the `D_4 x D_4` rank-8 split), while `[span{G[5], G[6]}, sym_comm(G[0..4])] cap V_const = span{JIII}` proves a single `32 x 32` Gaussian kernel transfers at most one axis, isolating a `Spin(2, 6)` input arrow system on `Seed 1 / Seed 2` (or the 3-shell `E_8` 9-layer LP) prior to `W_1 = ZJXJ`.
