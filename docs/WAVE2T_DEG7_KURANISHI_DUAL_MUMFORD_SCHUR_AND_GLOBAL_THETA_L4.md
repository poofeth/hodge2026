# Wave 2t Thread 4t report

This report records the mathematical proofs and programmatic audits for Wave 2t Thread 4t of `poofeth/hodge2026`. All numerical checks run in the standalone verifier `challenges/track2_nonsplit_eightfold_complex/verify_wave2t_deg7_kuranishi_dual_schur_and_theta_l4.py` using Python 3 standard library code and a portable C++20 (`-std=c++20 -O3 -pthread`) shared library cached in `.build_cache/` with zero external Python packages and zero macOS-only headers.

## Epistemic tags

We tag every claim with one of four levels:

- `[T1]` Exact algebraic, geometric, or arithmetic proof.
- `[T2]` Direct programmatic check in `challenges/track2_nonsplit_eightfold_complex/verify_wave2t_deg7_kuranishi_dual_schur_and_theta_l4.py` with positive controls and planted-fault controls, recorded in `challenges/track2_nonsplit_eightfold_complex/receipts/wave2t_t4t_receipt.json`.
- `[T3]` Quantitative scaling or rank estimate.
- `[T4]` Exact open boundary where constructive routes remain untested or unclosed.

## Executive summary

On Frontier 1 (`H1` on `E_i^{16}` and `X_4 subset B`), we audited whether `DESCENT.md` and `JETS.md`'s single central `4 x 4` determinant guarantees smoothness across the degree-`7` monomial `t_0 t_1 t_2 t_3 t_4 t_5 t_6`, and we computed exact Mumford and King slope stability across all proper invariant subobjects of Wave 2s's shared-hub `(M + 1)`-dimensional orthogonal-kernel `K_{2,4}` Schur bricks (`M = 2, 3, 4`).

- `[T1][T2]` `JETS.md`'s four properties (one fixed central `4 x 4` corank-`2` determinant with nonzero primitive pairing, a linear right inverse onto `C^7`, one unramified equisingular jet mod `m^7` with `1,716` terms, and convergent analytic `H_j` lifts agreeing mod `m_j^7`) do not force a smooth `7D` germ over `A = C[[t_0..t_6]]`. Two sequential degree-`7` obstructions separate `Spec(R)` from `Spec(A)`. First, `R = U_7 + prod m_i^7` strictly contains the hyperplane union ring `U_7 = A / (t_0 ... t_6)`, and its `3,829` extra degree-`7` tangent generators (`emb_dim(R) = 3,836`) decompose by monomial support size `s = 1..5` as `35 + 504 + 1,575 + 1,400 + 315 = 3,829` pairwise overlap discrepancies across `H_i cap H_j`. Second, on explicit `11`-node corank-`2` `4 x 4` determinant Kuranishi models (exact evaluation rank `10 / 11`, full-support defect `1`, nontrivial linear right inverse onto `C^7`, and purely linear/bilinear local perturbations verified symbolically in `Q[t_0..t_6]/m^8`), we obtain four distinct regimes. Model I yields a smooth `7D` germ when a free tangent modulus `w = -t_0..t_5` couples linearly to `t_6` (`0` error mod `m^8`). Model II-a yields an isolated `6D` degree-`7` Kuranishi hypersurface `t_0 t_1 t_2 t_3 t_4 t_5 t_6 = 0` that descends to `Spec(U_7)` with `0` overlap disagreements yet fails `A / m^8` (defect-node term `-t_0..t_6`). Model II-b yields a singular `7D` ramified double cover `w^2 - t_0..t_6 = 0` with zero unramified formal lift. Model III yields a pinched-base system `w_j t_j = 0, sum w_j = sum t_j^7` that lifts over `Spec(R)` yet fails both `Spec(U_7)` (`5` nonzero `t_j^7` discrepancies on `H_0 cap H_1`, outside the `42`-dim annihilator ideal in `(U_7)_7`) and `Spec(A)`. A planted degree-`6` perturbation immediately fails on `H_6` and mod `m^7`.
- `[T1][T2]` We proved an exact classification of all invariant subobjects of Wave 2s's primal shared-hub `(M + 1)`-dimensional `K_{2,4}` Schur brick `V_M` (`M = 2, 3, 4`). The subobject lattice `Sub(V_M)` is finite of exact cardinality `32^M + 1` (`1,023`, `32,767`, and `1,048,575` proper nonzero subobjects; Jordan-Holder length `7 M + 1`), verified directly on all `1,023` subobjects of `V_2` (`max_inv_err = 0.0`, planted non-aligned hub fault `3.0`). Inside `6D` `W(f)`, the middle kernels satisfy `K_3^{(f)} = L_3^{(f)}` and `K_4^{(f)} = L_4^{(f)}`, so `W(f)` contains two `1D` simple subobjects with a `4D` simple quotient. Under the actual `E_i^{16}` Mumford slope `deg(dim 2, 3, 4) = (0, 1, 2)` (`delta > 0`), primal `V_M` has `mu(V_M) = 10 M / (10 M + 1)`, while every proper nonzero subobject `W` has exact slope `mu(W) = 1`, making all `32^M - 1` proper nonzero subobjects destabilizing (`mu(W) - mu(V_M) = +1 / (10 M + 1)`). Primal `V_M` is strictly King-stable in the open cone `{theta_mid < 0, theta_0 > -4 M theta_mid}` (`0` destabilizing subobjects at `theta_0 = 5 M, theta_mid = -1`; wall fault `theta_0 = 4 M` produces `2^M - 1` semistable subobjects). Dualizing every arrow (`B' = C^T, C' = B^T, D' = E^T, E' = D^T`) constructs the dual shared-hub Schur brick `V_M^*` (`M = 2, 3, 4`), which preserves exact `256`-point `E_i[4]^2` `b^2 = 0` (`0.0`), cross-fan `B'^{(a)} C'^{(b)} = 0.0`, and `dim End(V_M^*) = 1` (planted `e_*`-drop fault gives `dim End = 2`; planted sign flip gives `b^2` error `2.0`), while achieving strict Mumford stability across all `32^M - 1` proper nonzero subobjects `U = W^perp` (`0` destabilizing subobjects; exact stability margin `1 / (10 M (10 M + 1))`).

On Frontier 2 (`H4.2` on compact `X_0 = A_a x E_omega^4`), we realized coupled `L = 4` bicomplexes and mixed `L = 3` complexes with actual global holomorphic Riemann theta-matrix sections, audited the multi-slot Heisenberg and Dolbeault `E_1`-obstruction systems, and computed the exact `448`-dimensional `(1, 3)` Buchweitz-Flenner Hodge filter across `O(t)` and `O(s_b)`.

- `[T1][T2]` On `A_a`, the isotropic `(2, 0, 2)` bundle `Ma1 = ((1, 0), (1, 0), (0, 0))` descends along the abelian-surface quotient `A_a -> S_2 ~= E_omega^2` (`ker_S2_err = 0.0`) to `O_{E_omega^2}(2, 4)` (`frob = [2, 4]`, `dim H^0 = 8`, diagonal `tau_2 = diag(2 omega^2, 4 omega^2)`), and all `8` global theta sections obey `16`-period Appell-Humbert quasi-periodicity to `3.945e-15` (planted semicharacter fault `2.000`). On `A_b ~= E_omega^4`, `2 Theta_b = O(2, 2, 2, 2)` lies in `NS_F(A_b)` (`frob = [2, 2, 2, 2]`, `chi = 16`, `E_integrality_err = 5.684e-14`), and all `16` sections satisfy `16`-period quasi-periodicity to `6.105e-13` (planted fault `2.000`).
- `[T1][T2]` For any global holomorphic bicomplex `(E^{k, a}, d^B(z_b), d^A(z_a))` on `X_0`, the cokernel of the `L^2`-harmonic `E_1`-obstruction system `int_{X_0} [d(z), eta(z)] dvol + F^{0,2}_t = 0` is isomorphic to `End_{quiver}(E; {B_beta}, {A_alpha})`. On Wave 2s's original `15`-vertex ranks `{0: [2,3,2,2,1], 1: [1,2,2,2,1], 2: [1,2,2,3,2]}`, requiring `d^A` active on all `3` slices `b in {2, 3, 4}` forces a constant-basis rank `[0, 1, 1, 1, 1]` subcomplex inside `C_1`, which splits `C_1` to length `L <= 2` over any integral domain `H^0(L_B)` and drops the `58`-equation rank from `57 / 58` to `51 / 58` (`codim = 7`, `incons = 1.000`). Doubling the `a = 1` slice to `{0: [2,3,2,2,1], 1: [2,4,4,4,2], 2: [1,2,2,3,2]}` (`rk = 0, c_1 = 0, c_W = 2`) yields an explicit Koszul-coupled global holomorphic `O(1, 1, 2, 2)` Schur brick (`dim End = 1`, Segre quadric error `1.072e-16`, pointwise theta errors `<= 5.551e-17`) whose `100`-equation theta-mode `E_1` system achieves `rk = 99 / 100` (`codim = 1`, `incons = 8.882e-16`; `c_1` fault `2.000`; `d^A = 0` fault drops rank to `94 / 100`, `codim = 6`, `incons = 1.000`).
- `[T1][T2][T4]` Even though `O(1, 1, 2, 2)` admits varying `dim End = 1` `L = 4` theta complexes with `448`-dimensional `E_2^{-4, 4}` Heisenberg kernel (`576 / 1,024`), our Scalar-Factorization Collapse Theorem proves that `d_1 = d_2 = 1` forces `d_4 === 0` identically across all `1,024` slots because `d^B = theta_1(w_1) theta_1(w_2) tilde{d}^B(w_3, w_4)` hits `H^0(E_omega^2, O(-2, -2)) = 0` at Step `3`. Upgrading to `2 Theta_b = O(2, 2, 2, 2)` (`chi = 16`, `4,096` slots, zero `d_i = 1` factors) constructs an explicit `15`-vertex coupled `4`-variable Koszul `L = 4` bicomplex `{0: [2,5,6,4,1], 1: [1,4,6,4,1], 2: [1,4,6,5,2]}` (`rk = 0, c_1 = 0, c_W = 2`) from `6` generic theta sections and `(e_0 wedge .)` `A`-chain maps (`dim End = 1` on `active_b = (2, 3, 4)`, pointwise theta errors `<= 8.882e-16`, `234`-equation `E_1` solve `rk = 233 / 234`, `incons = 4.441e-16`; `c_1` fault `2.000`; `d^A = 0` fault `231 / 234`, `incons = 1.000`). A full C++20 `16`-block Kummer-parity `(Z/2Z)^4` audit (`sep_err = 1.045e-14`) of `H^0(O(6,6,6,6))^n -> H^0(O(8,8,8,8))` verifies exact rank `3,709 / 4,096` (`coker = 387 = (384 - 1) + 4`) for `n = 4`, with `k_odd = 4` coker `23 = 24 - 1` witnessing nonzero `d_4: H^0(O_Z) ->> H^4(O) = C`, `n = 5` rank `4,065 / 4,096` (`coker = 31` from `H^0(O(4,4,4,4))` Koszul syzygies), and `n = 6` Koizumi saturation `4,096 / 4,096` (`coker = 0`).
- `[T1][T2][T4]` For mixed `L = 3` (`4`-term) channels `(2, 1, 2, 2)` and `(2, 2, 2, 2)`, the concrete `6`-vertex global theta complex `E_3 = [2, 3, 1]_a x [1, 1]_b` (`[2, 5, 4, 1]`, `dim End = 1`, `d^2 <= 5.551e-17`) realizes `c_W = -6` on `O(1, 0, 0, 0)` and `c_W = -8` on `O(1, 1, 0, 0)` and solves the `28`-equation `E_1` system (`rk = 27 / 28`, `incons = 0.0`) simultaneously for `O(t)` and `O(s_b)` (disabling `d^A` drops `O(s_b)` rank to `14 / 28`, `incons = 1.0`). However, computing the exact `448`-dimensional `(1, 3)` Buchweitz-Flenner contraction `kappa _| ch_2` proves that single `O(1, 0, 0, 0)` and `O(1, 1, 0, 0)` complexes fail `O(s_b)` (`norm = 0.993110` and `0.036022`) and `O(t)` (`5.157945` and `5.955882`). Across the full `96D` cross space `NS_F(A_a) x NS(E_omega^4)` and full `143D` independent `Sym^2(NS_F(A_a) + NS(E_omega^4))`, `O(s_b)` cuts `96 -> 36` and `143 -> 58` (eliminating all `10` extra directions), while `O(t)` and `(t, s_b)` cut `96 -> 4` (the `4D` `F`-Weil space `W_F`) and `143 -> 7` (`3` polar plus `4` Weil classes, all inside `NS_F`). Coupling `O(2, 2, 0, 0) + O(0, 0, 2, 2) = 2 Theta_b` inside one indecomposable `8`-vertex `L = 3` Schur brick `E_3^{bal} = [1, 1]_a x [3, (2, 2), 1]_b` (`dim End = 1` versus `5` on constant `O(1, 1, 0, 0) + O(0, 0, 1, 1)`, `c_W = -16`, `d^2 = 5.551e-17`) eliminates `kappa(s_b) _| ch_2` and `kappa(s_a) _| ch_2` identically (`0.000000`) and solves `35 / 36` `E_1` equations for both `O(s_b)` and `O(t)` (`incons <= 4.441e-16`), while leaving `O(t)` Buchweitz-Flenner balancing across all `4` Weil components open `[T4]`.

## Frontier 1 (H1: degree-7 Kuranishi smoothness and Schur-brick slope stability)

### Section 1A. Degree-7 Kuranishi smoothness audit of JETS.md

`DESCENT.md` constructs one algebraic `K_0` class `gamma in K_0(B_R)_Q` over the pinched ring `R subset prod_{i=0}^6 A_i` (`A_i = C[[t_0..t_6]] / (t_i)`), and `JETS.md` turns `gamma` into one fixed rank-`4` map `g_4: O_X^4 -> W` on `X_4 subset B` whose nodal determinant `D = (det g_4 = 0)` has a nonzero primitive pairing, a linear right inverse onto `C^7`, one unramified equisingular jet over `A / m^7` (`1,716` terms), and matching convergent analytic lifts on all `7` hyperplanes `H_j`.

#### Exact ring decomposition of `R`, `U_7`, and `A` `[T1][T2]`

Let `U_7 = A / (t_0 t_1 t_2 t_3 t_4 t_5 t_6)` be the coordinate ring of the union `union_{j=0}^6 H_j` inside `Spec(A)`. Because `R = U_7 + prod_{i=0}^6 m_i^7`, products of positive-degree elements of `R` only fill the `1,715`-dimensional agreed subspace `(U_7)_7` in degree `7`, while `R_7 = prod_{i=0}^6 (A_i)_7` has dimension `7 * comb(12, 5) = 5,544`. Decomposing the `1,716 = comb(13, 6)` degree-`7` monomials of `A` by support size `s = |supp(m)|` gives the exact structure of the `3,829` extra tangent generators of `R` (`emb_dim(R) = 7 + 3,829 = 3,836`):

| Support size `s` | Degree-`7` monomials in `A` | Visible hyperplanes `7 - s` | Disagreement dims per monomial | Total private generators in `R_7 / (m_R^2)_7` |
| :---: | :---: | :---: | :---: | :---: |
| `1` | `7` | `6` | `5` | `35` |
| `2` | `126` | `5` | `4` | `504` |
| `3` | `525` | `4` | `3` | `1,575` |
| `4` | `700` | `3` | `2` | `1,400` |
| `5` | `315` | `2` | `1` | `315` |
| `6` | `42` | `1` | `0` | `0` |
| `7` (`t_0..t_6`) | `1` | `0` (invisible) | `0` | `0` |
| Total | `1,716` | `n/a` | `n/a` | **`3,829`** |

In `U_7`, any tuple `(w_0, ..., w_6)` obeying `w_j t_j = 0` must have each `w_j` divisible by `prod_{i != j} t_i`, so `sum_{j=0}^6 w_j` lies inside the `42`-dimensional support-`6` subspace of `(U_7)_7`. On `Spec(R)`, by contrast, each `w_j` can carry arbitrary private degree-`7` branch terms from the `3,829` extra generators.

#### Four multi-node corank-`2` `4 x 4` determinant Kuranishi models `[T1][T2]`

By `DETERMINANT.md` Section 2, the equisingular deformation space `Def^{eq}(D / X_A)` is cut out by the Hessian-corrected critical values `tau_a(t, u) = f_a(x^{(a)}(t, u); t, u) = 0` across the nodes `Sigma`, where the linear evaluation map on `Sigma` has defect `1` with full support. To test whether `JETS.md`'s hypotheses force smoothness across `t_0 t_1 t_2 t_3 t_4 t_5 t_6`, we built an explicit `11`-node corank-`2` `4 x 4` determinant cascade with central matrix `diag(1, 1, [[x_1, x_2], [x_3, x_4]])` (`det H_a = 1`) at each node, `10` global section parameters `(u_1..u_5, v_1..v_5)` (`rk(L) = 10 / 11`, unique full-support cokernel `w = (1, ..., 1)`), a nontrivial linear right inverse `sigma(t)` onto `C^7`, and purely linear/bilinear local perturbations `f_a = x_1 x_4 - x_2 x_3 + L_a(u, v) + c_a(t) + alpha_a x_1 + beta_a x_4 + gamma_a x_2 + delta_a x_3`. Companion node pairs `(k, k')` enforce `u_{eff, k} = t_0 ... t_{k+1}` and `v_{eff, k} = 0` through degree `6` while feeding `u_{eff, 4} = t_0 t_1 t_2 t_3 t_4 t_5` into the defect node `11` against `beta_{11} = t_6`. Evaluating all `11` critical values symbolically in `Q[t_0..t_6] / m^8` (`3,432` monomials) produces four sharp regimes:

| Multi-node `4 x 4` Kuranishi model | Linear right inverse `C^7` | Nonzero mod `m^7` (`1,716` terms) | Nonzero on `7` `H_j` lifts | Overlap `H_i cap H_j` deg-`7` errors | Exact Kuranishi equation | Smooth `7D` germ over `A` |
| --- | :---: | :---: | :---: | :---: | --- | :---: |
| Model I (positive control, free `w x_1` at node `11`) | Yes | `0` | `[0]*7` | `0` | `0 = 0` (`w = -t_0..t_5`) | **Yes** |
| Model II-a (isolated deg-`7` hypersurface) | Yes | `0` | `[0]*7` | `0` (passes `U_7`) | `-t_0 t_1 t_2 t_3 t_4 t_5 t_6 = 0` | **No** (`6D` reducible) |
| Model II-b (free `w x_2 + w x_3` at node `11`) | Yes | `0` | `[0]*7` | `0` (passes `U_7`) | `w^2 - t_0 t_1 t_2 t_3 t_4 t_5 t_6 = 0` | **No** (ramified `7D`) |
| Model III (pinched-base `w_j t_j = 0, sum w_j = sum t_j^7`) | Yes | `0` | `[0]*7` | `5` terms on `H_0 cap H_1` | Lifts on `Spec(R)` only | **No** (fails `U_7` & `A`) |
| Planted fault: `+t_0 t_1 t_2 t_3 t_4 t_5` at node `11` | Yes | `1` | `1` on `H_6` | `0` | Caught at deg `6` on `H_6` | No (caught early) |

This proves `[T1]` that lifting `JETS.md`'s family from `Spec(R)` to a smooth `7D` germ over `Spec(A)` requires clearing two independent degree-`7` obstructions that `JETS.md`'s data do not control. Stage 1 removes the `3,829` branch overlap discrepancies to descend from `Spec(R)` to `Spec(U_7)`. Stage 2 checks that the isolated `t_0 t_1 t_2 t_3 t_4 t_5 t_6` Kuranishi obstruction in `H^2(sl(W_0))` lies in the image of lower-order tangent corrections `[T4]`.

### Section 1B. Exact Mumford and King slope stability of glued `K_{2,4}` Schur bricks

Wave 2s constructed shared-hub `(M + 1)`-dimensional orthogonal-kernel `K_{2,4}` Schur bricks `V_M` (`M = 2, 3, 4`, total ranks `21, 31, 41`) with `dim End(V_M) = 1`, `256`-point `E_i[4]^2` `b^2 = 0`, and cross-fan `B^{(a)} C^{(b)} = 0`, while noting that `V_M` contains a `6D` proper invariant subobject `W(0)`.

#### Complete classification of the finite subobject lattice `Sub(V_M)` `[T1][T2]`

Let `W <= V_M` be any invariant subrepresentation. Applying `C_1^{(f)} B_1^{(f)} = e_f (1, 0)` and `C_3^{(f)} B_3^{(f)} = e_f (0, 1)` to any `v = sum a_g e_g + a_* e_* in W_0` forces `a_f e_f in W_0` and `a_* e_f in W_0` for every `f`. If `a_* != 0`, then `W_0 = V_0` and surjectivity of `B_j^{(f)}` and `D_1^{(f)}` forces `W = V_M`. Every proper subobject therefore has `W_0 = span{e_f : f in S}` for a unique subset `S subseteq {0, ..., M - 1}`:

- When `f in S`, `W_5^{(f)} = C` is forced, and each middle vertex `j in {1..4}` independently chooses `W_j^{(f)} in {L_j^{(f)} (dim 1), V_j^{(f)} (dim 2)}`, where `L_j^{(f)} = span(B_til_j e_f)` (`2^4 = 16` choices per active fan).
- When `f notin S`, `W_5^{(f)} = 0` is forced, and each middle vertex `j in {1..4}` independently chooses `W_j^{(f)} in {0 (dim 0), K_j^{(f)} (dim 1)}`, where `K_j^{(f)} = ker(c_til_j)` is killed by both `C_j^{(f)}` and `D_j^{(f)}` (`2^4 = 16` choices per inactive fan).

Each of the `M` fans therefore has `16 + 16 = 32` discrete choices with zero continuous moduli, giving exact cardinality `|Sub(V_M)| = 32^M + 1` (`1,023`, `32,767`, and `1,048,575` proper nonzero subobjects for `M = 2, 3, 4`). Because `c_til_j B_til_j = (0, 1)` for `j = 3, 4`, we have `K_3^{(f)} = L_3^{(f)}` and `K_4^{(f)} = L_4^{(f)}` (verified by `det = 0.0` vs `> 0.5` for `j = 1, 2`). Consequently, `6D` `W(f)` is non-simple and contains the two `1D` simples `K_3^{(f)}, K_4^{(f)}` with a `4D` simple quotient `T_f` on `{0, (f, 1), (f, 2), (f, 5)}`. The Jordan-Holder composition series of `V_M` has exact length `7 M + 1` (`1` copy of `1D` hub simple `S_0`, `M` copies of `4D` `T_f`, and `6 M` copies of `1D` middle simples). On `V_2`, direct arrow-invariance checks pass across all `1,023` proper nonzero subobjects with `max_inv_err = 0.0` (planted non-aligned hub subspace `span(e_0 + e_*)` fails with error `3.0`).

#### Mumford instability of primal `V_M`, King chamber, and strictly Mumford-stable dual `V_M^*` `[T1][T2]`

On `E_i^{16}`, the polar degree `deg(L_v)` increases affinely with subspace dimension `dim(U_v) in {2, 3, 4}`. Shifting and scaling sets `deg = (0, 1, 2)` (`delta > 0`) on `(hub, mid, top)`. For any proper nonzero subobject `W` of `V_M` parameterized by `s = |S|` and `k` extra middle dimensions (`(s, k) != (0, 0)`), we have `n_0 = s`, `n_mid = 4 s + k`, and `n_top = s`, so:

`deg(W) = 0 * s + 1 * (4 s + k) + 2 * s = 6 s + k = rk(W)`, giving `mu(W) = 1` identically,

whereas `mu(V_M) = 10 M / (10 M + 1) < 1`. Thus every proper nonzero subobject destabilizes primal `V_M` by `+1 / (10 M + 1)`, with exact `2`-step Harder-Narasimhan filtration `0 subset W_{max}` (rank `10 M`, `mu = 1`) `subset V_M` (quotient `S_0 = C e_*`, rank `1`, `mu = 0`). For general King stability weights `(theta_0, theta_mid, theta_top)` normalized by `theta . dim(V_M) = 0`, `theta(W) = s (-(1/M) theta_0 - 4 theta_mid) + k theta_mid < 0` holds across all `32^M - 1` proper subobjects if and only if `theta_mid < 0` and `theta_0 > -4 M theta_mid`.

Dualizing every arrow (`B'_j = C_j^T, C'_j = B_j^T, D'_j = E_j^T, E'_j = D_j^T`) reverses the subobject lattice (`U = W^perp`, `rk(U) = 10 M + 1 - r`, `deg(U) = 10 M - r` for `r = 6 s + k in {1..10 M}`) while preserving every `E_i[4]^2` `b^2 = 0` identity and cross-fan orthogonality `B'^{(a)} C'^{(b)} = (B^{(b)} C^{(a)})^T = 0`. For every proper nonzero subobject `U` of `V_M^*`, `mu(U) = 1 - 1 / (10 M + 1 - r) < 1 - 1 / (10 M + 1) = mu(V_M^*)`, placing the `1D` simple `S_0^* = C e_*^*` (`mu = 0`) as the unique minimal socle. Exhaustive C++20 audits across all `32^M - 1` subobjects verify every bound:

| Fans `M` | Rank / JH len | Proper nonzero subobjects `32^M - 1` | `mu(V)` | Primal `V_M` Mumford destab (`mu(W) - mu(V)`) | Primal `V_M` King interior / wall fault | Dual `V_M^*` `b^2`, cross, `End` | Dual `V_M^*` Mumford destab (exact margin) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `2` | `21` / `15` | `1,023` | `20/21` | `1,023 / 1,023` (`+1/21`) | `0` (`max -1.0`) / `3` | `0.0`, `0.0`, `1` | **`0 / 1,023`** (`1/420`) |
| `3` | `31` / `22` | `32,767` | `30/31` | `32,767 / 32,767` (`+1/31`) | `0` (`max -1.0`) / `7` | `0.0`, `0.0`, `1` | **`0 / 32,767`** (`1/930`) |
| `4` | `41` / `29` | `1,048,575` | `40/41` | `1,048,575 / 1,048,575` (`+1/41`) | `0` (`max -1.0`) / `15` | `0.0`, `0.0`, `1` | **`0 / 1,048,575`** (`1/1640`) |

Planted faults on `V_2^*` confirm that dropping `e_*` raises `dim End` from `1` to `2` and flipping one arrow sign raises the `E_i[4]^2` `b^2` error from `0.0` to `2.0`.

## Frontier 2 (H4.2 on compact X_0 = A_a x E_omega^4: global theta L = 4 and mixed L = 3)

### Section 2A. Global holomorphic Riemann theta realization of coupled `L = 4` bicomplexes

#### Exact theta spaces on `A_a` and `A_b ~= E_omega^4` `[T1][T2]`

On `A_a`, the isotropic `(2, 0, 2)` bundle `Ma1 = ((1, 0), (1, 0), (0, 0))` has exact Frobenius divisors `[2, 4]`. Projecting along `(z_0 + z_1, z_2 + z_3)` kills the `4`-dimensional kernel lattice (`ker_S2_err = 0.0`) and gives an exact diagonal Siegel period matrix `tau_2 = diag(2 omega^2, 4 omega^2)`, proving `A_a -> S_2 ~= E_omega^2` with `Ma1 = O_{E_omega^2}(2, 4)` (`dim H^0 = 8`). Evaluating all `8` global theta sections on all `16` periods of `Lambda = O_F^4` verifies Appell-Humbert quasi-periodicity to `3.945e-15` (planted semicharacter flip fault `2.000`). On `A_b ~= E_omega^4`, `2 Theta_b = ((1, -1/2), (-8, 4), (1, -1/2))` lies inside `NS_F(A_b)` (`E_integrality_err = 5.684e-14`, Frobenius divisors `[2, 2, 2, 2]`, `chi = 16`), and all `16` global theta sections obey `16`-period quasi-periodicity to `6.105e-13` (planted fault `2.000`).

#### Quiver-endomorphism duality, `C_1` splitting, and Koszul-coupled `O(1, 1, 2, 2)` Schur brick `[T1][T2]`

For any global holomorphic bicomplex `(E^{k, a}, d^B(z_b) = sum_beta B_beta theta_beta(z_b), d^A(z_a) = sum_alpha A_alpha s_alpha(z_a))` on `X_0 = A_a x E_omega^4`, the `L^2`-harmonic projection of `[d(z), eta(z)] + F^{0,2}_t = 0` onto `H^{0,2}(X_0, O)` couples `B_beta` and `A_alpha` linearly to the adjoint theta-mode projections `eta^B_beta` and `eta^A_alpha`. A block-diagonal matrix `Z = (Z_{a, k})` lies in the cokernel of this linear operator if and only if `phi_{a, k} = (-1)^k Z_{a, k}` commutes with every `B_beta` and every `A_alpha`. Hence:

`codim([d, eta]) = dim End_{quiver}(E; {B_beta}, {A_alpha})`,

and consistency holds if and only if `sum_{a, k} (-1)^k tr(phi_{a, k})(alpha_a + beta_b) = 0` for every `phi in End_{quiver}(E)`.

On Wave 2s's original `15`-vertex rank profile `{0: [2,3,2,2,1], 1: [1,2,2,2,1], 2: [1,2,2,3,2]}` (`b = k - a + 2`), if `d^A_{01}(z_a)` and `d^A_{12}(z_a)` are both nonzero on all three active `L = 2` slices `b in {2, 3, 4}` at a point `z_a`, then `K = ker(d^A_{12}(z_a))` is a constant-basis `B`-subcomplex of `C_1 = [1, 2, 2, 2, 1]` with `dim K_2 = dim K_3 = dim K_4 = 1`. Because `H^0(E_omega^4, L_B)` sits inside an integral domain, every `1`-dimensional subcomplex and quotient differential must alternate zeros, forcing `C_1` to split into length `L <= 2` (for `K = [0, 1, 1, 1, 1]`) or degenerate to `L <= 3` (for `K = [1, 1, 1, 1, 1]`). On our explicit `O(1, 1, 2, 2)` realization of the original ranks, the `58`-equation theta-mode solve drops from Wave 2s's `57 / 58` to `51 / 58` (`codim = 7`, `incons = 1.000`).

To build a true global holomorphic `O(1, 1, 2, 2)` Schur brick without splitting `C_1`, we use the exact Segre quadric `s_{00} s_{11} - s_{01} s_{10} = 0` (`theta_err = 1.072e-16`) to construct a non-splitting `[1, 2, 2, 2, 1]` Schur brick `C_1` (`dim End = 1`), non-split `[2, 3, 2, 2, 1]` (`C_0`) and `[1, 2, 2, 3, 2]` (`C_2`) extensions (`dim End = 1`), and unique nonzero `B`-chain maps `m_{01}: C_0 -> C_1` and `m_{12}: C_1 -> C_2` (after swapping `u <-> v` on `a = 0, 2`). Doubling only the `a = 1` slice (`{0: [2,3,2,2,1], 1: [2,4,4,4,2], 2: [1,2,2,3,2]}`) keeps `rk = 0, c_1 = 0, c_W = 2` unchanged and couples `C_0 -> C_1 + C_1 -> C_2` via two global `Ma1` theta sections `f_1(z_a), f_2(z_a)` (`d^A_{01} = (f_1 m_{01}, f_2 m_{01})^T`, `d^A_{12} = (-f_2 m_{12}, f_1 m_{12})`). Evaluated on actual Riemann theta series across `X_0`, this bicomplex achieves `dim End = 1`, `dB^2 <= 5.551e-17`, `dA^2 <= 1.388e-17`, `{dA, dB} <= 5.551e-17`, and solves `99 / 100` `E_1` equations (`codim = 1`, `incons = 8.882e-16`).

#### Scalar-factorization `d_4 = 0` collapse on `O(1, 1, 2, 2)` and upgrade to `2 Theta_b = O(2, 2, 2, 2)` `[T1][T2][T4]`

Auditing the full multi-slot Dolbeault spectral sequence `E_1 -> E_2 -> E_3 -> E_4` exposes an exact obstruction on `L_B = b_min / 2 = O(1, 1, 2, 2)` (`chi = 4`, `1,024` Heisenberg slots). Even though `C_1` has `1,024`-slot `E_1 -> E_2` multiplication rank `3 * 3 * 8 * 8 = 576 / 1,024` (`dim E_2^{-4, 4} = 448 > 0`), the two degree-`1` factors `d_1 = d_2 = 1` force every global section to factor as `phi(w_1, w_2) = theta_1(w_1) theta_1(w_2)` times a section on `E_omega^2_{3, 4}`. Writing `d^B = phi \otimes tilde{d}^B`, the `E_1` kernel splits into `(ker(mult_phi) \otimes H^2_{34}) + (H^2_{12} \otimes ker([tilde{d}^B, .]))`. On Summand `1`, `alpha_{(-3, 4)} = -beta_{12} \otimes [tilde{d}^B, omega_{34}]`, and `[tilde{d}^B, [tilde{d}^B, .]] = 0` kills `[d^B, alpha_{(-3, 4)}]` identically. On Summand `2`, two `dbar_{34}^{-1}` steps exhaust the `(0, 2)`-form degree on the surface `E_omega^2_{3, 4}` (using `H^1(E_omega^2, O(-4, -4)) = 0`), leaving `[tilde{d}^B, gamma_{34}]` as a holomorphic section in `H^0(E_omega^2, O(-2, -2)) = 0`. Therefore `d_4 === 0` identically on every holomorphic `L = 4` complex over `O(1, 1, 2, 2)`.

Upgrading `L_B` to `2 Theta_b = O(2, 2, 2, 2) in NS_F(A_b)` (`chi = 16`, `4,096` slots, zero `d_i = 1` factors) removes this collapse. Using `4` generic theta sections `s_0..s_3` for the `4`-variable Koszul complex `K_4 = [1, 4, 6, 4, 1]` on `a = 1`, `2` extra sections `s_4, s_5` for non-split extensions `C_0 = [2, 5, 6, 4, 1]` (`0 -> K_1 -> C_0 -> K_4 -> 0`) and `C_2 = [1, 4, 6, 5, 2]` (`0 -> K_4 -> C_2 -> K_1' -> 0`), and exterior multiplication `(e_0 wedge .)` for `m_{01}, m_{12}` (`m_{12} m_{01} = 0` automatically on one copy of `K_4`), we obtain a `15`-vertex global holomorphic `L = 4` Schur brick with `rk = 0, c_1 = 0, c_W = 2`:

| Coupled `L = 4` global theta bicomplex | Ranks `(a = 0; 1; 2)` | Pointwise theta `d^2` / `{dA, dB}` | `dim End` (`b in {2,3,4}`) | `E_1` eqs / rank / codim | `max_incons` | Faults (`c_1 != 0` / `d^A = 0`) | `d_4` on Heisenberg slots |
| --- | --- | :---: | :---: | :---: | :---: | --- | --- |
| Original ranks on `O(1, 1, 2, 2)` | `[2,3,2,2,1]; [1,2,2,2,1]; [1,2,2,3,2]` | `<= 9.93e-16` | `7` (splits) | `58 / 51 / 7` | `1.000` | `n/a` | `d_4 = 0` (`1,024` slots) |
| Koszul-coupled `O(1, 1, 2, 2)` | `[2,3,2,2,1]; [2,4,4,4,2]; [1,2,2,3,2]` | `<= 5.55e-17` | **`1`** | `100 / 99 / 1` | **`8.88e-16`** | `2.000` / `94/100` (`1.000`) | `d_4 = 0` (`576 / 1,024`) |
| Upgraded `2 Theta_b = O(2, 2, 2, 2)` Koszul | `[2,5,6,4,1]; [1,4,6,4,1]; [1,4,6,5,2]` | `<= 8.88e-16` | **`1`** | `234 / 233 / 1` | **`4.44e-16`** | `2.000` / `231/234` (`1.000`) | **`d_4 != 0`** (`3,709 / 4,096`) |

Because every section of `O(2, 2, 2, 2)` is invariant under `(w_1..w_4) -> (+-w_1..+-w_4)`, the `4,096`-slot `E_1 -> E_2` multiplication map `H^0(O(6, 6, 6, 6))^n -> H^0(O(8, 8, 8, 8))` block-diagonalizes into `16` independent Kummer parity blocks (`even/odd` cross error `1.045e-14`), audited in C++20 from actual `1D` Riemann theta multiplication tensors `T(2, 6 -> 8)` (pivot gap `9.145e-03` vs `2.132e-08`, ratio `4.3e5x`):

| Kummer parity block (`k_odd` odd coords) | Multiplicity | Rows x Cols (`n = 4`) | `n = 4` rank / coker | `n = 5` rank / coker | `n = 6` rank / coker | Exact cohomological interpretation (`n = 4`) |
| :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `k_odd = 0` (`+ + + +`) | `1` | `625 x 1,024` | `601 / 24` | `625 / 0` | `625 / 0` | `H^0(O_Z)_{++++}` (`24` points on `(P^1)^4`) |
| `k_odd = 1` (`+ + + -`) | `4` | `375 x 512` | `351 / 24` | `375 / 0` | `375 / 0` | `H^0(O_Z)_{+++-}` |
| `k_odd = 2` (`+ + - -`) | `6` | `225 x 256` | `201 / 24` | `225 / 0` | `225 / 0` | `H^0(O_Z)_{++--}` |
| `k_odd = 3` (`+ - - -`) | `4` | `135 x 128` | `110 / 25` | `130 / 5` | `135 / 0` | `24 + 1` (`H^3(O) = C^4` lifts `1` per block) |
| `k_odd = 4` (`- - - -`) | `1` | `81 x 64` | `58 / 23` | `70 / 11` | `81 / 0` | **`24 - 1`** (`H^0(O_Z) ->> H^4(O) = C`, nonzero `d_4`) |
| Total (`4,096` slots) | `16` | `4,096 x 5,184` | **`3,709 / 387`** | `4,065 / 31` | `4,096 / 0` | `387 = (384 - 1) + 4`; `n = 6` Koizumi saturated |

At `n = 5`, the exact cokernel `31 = 4 * 5 + 11` comes from `comb(5, 2) = 10` Koszul syzygies tensored with `H^0(O(4, 4, 4, 4))` (`3` dims in `k_odd = 3`, `1` dim in `k_odd = 4`).

### Section 2B. Concrete global theta-matrix `L = 3` complexes and Buchweitz-Flenner audit

#### Concrete `6`-vertex `L = 3` complexes on `O(1, 0, 0, 0)` and `O(1, 1, 0, 0)` `[T1][T2]`

To test Wave 2s's mixed `L = 3` channels `(2, 1, 2, 2)` and `(2, 2, 2, 2)` directly, we formed the `6`-vertex `4`-term (`[2, 5, 4, 1]`) global holomorphic theta complex `E_3 = A^\bullet([2, 3, 1]) x B^\bullet([1, 1])` using `3` global theta sections `f_1, f_2, f_3 in H^0(A_a, Ma1)` (`d^A_1 = [f_1, f_2, f_3]`, `d^A_0 = [[f_2, f_3], [-f_1, 0], [0, -f_1]]`) and `g_1 in H^0(E_omega^4, L_b)` for `L_b = O(1, 0, 0, 0)` (`c_W = -6`) and `L_b = O(1, 1, 0, 0)` (`c_W = -8`). Evaluated on actual Riemann theta series across `X_0`, `E_3` satisfies `d^2 <= 5.551e-17`, `rk = 0`, `c_1 = 0`, `ch_2^{(2, 0)} = 0`, `ch_2^{(0, 2)} = 0`, `ch_2 = Ma1 wedge L_b`, and `dim End_{quiver} = 1`. In the `28`-equation theta-mode `E_1` system, `E_3` achieves `rk = 27 / 28` (`codim = 1`, `incons = 0.0`) simultaneously under `O(t)` and `O(s_b)`. Disabling `d^A` (the Wave 2s `L = 2` `O(s_b)` limit) drops rank to `14 / 28` (`codim = 14`, `incons = 1.0`), and disabling `d^B` drops `O(t)` rank to `26 / 28` (`codim = 2`, `incons = 1.0`).

#### Exact `448`-dimensional `(1, 3)` Buchweitz-Flenner Hodge filter and `O(s_b)`-balanced `L = 3` complex `[T1][T2][T4]`

Solving the `E_1` harmonic matrix equation does not ensure smooth `dbar`-closure because `A^\bullet = [2, 3, 1]` drops rank along `{f_1 = 0}`, creating a `delta`-current residue equal to the Buchweitz-Flenner obstruction `kappa(v) _| ch_2 in H^{1, 3}(X_0)` (`448` complex entries). Computing `kappa(v) _| ch_2` across individual bundles, the `96D` cross space `NS_F(A_a) x NS(E_omega^4)`, and the full `143D` independent `(2, 2)` span of `Sym^2(NS_F(A_a) + NS(E_omega^4))` yields:

| Space or global `L = 3` complex audited in `H^{1, 3}(X_0)` | Ambient dim / `c_W` | Under `2`-param `s_b` | Under `4`-param `t` | Under `6`-param `(t, s_b)` | Under all `8` moduli |
| --- | :---: | :---: | :---: | :---: | :---: |
| `E_3(O(1, 0, 0, 0))` (`Ma1 wedge O(1, 0, 0, 0)`) | `c_W = -6` | `norm = 0.993110` | `norm = 5.157945` | nonzero | nonzero (`sa = 0.0`) |
| `E_3(O(1, 1, 0, 0))` (`Ma1 wedge O(1, 1, 0, 0)`) | `c_W = -8` | `norm = 0.036022` | `norm = 5.955882` | nonzero | nonzero (`sa = 0.0`) |
| `E_3^{bal}` (`Ma1 wedge 2 Theta_b`) | `c_W = -16` | **`norm = 0.000000`** | `norm = 11.955801` | nonzero (`t` only) | `sa = 0.0, sb = 0.0` |
| `96D` cross space `NS_F(A_a) x NS(E_omega^4)` | `96` | `rk = 60` -> **`36`** (`NS_F x NS_F`) | `rk = 92` -> **`4`** (`W_F`) | `rk = 92` -> **`4`** (`W_F`) | `rk = 92` -> **`4`** (`W_F`) |
| `143D` full `Sym^2(NS_F(A_a) + NS(E_omega^4))` | `143` | `rk = 85` -> **`58`** (`Sym^2 NS_F`) | `rk = 136` -> **`7`** | `rk = 136` -> **`7`** | `rk = 136` -> **`7`** (`3` polar + `4` Weil) |

This proves `[T1]` that no complex whose `ch_2` projects onto the `10` extra directions `NS(E_omega^4) \ NS_F(A_b)` can lift across `O(s_b)` or `O(t)`. Both `O(s_b)` and `O(t)` force `ch_2` back into `Sym^2(NS_F(A_a) + NS_F(A_b))`, where the surviving Hodge `(2, 2)` space has dimension `7` (`3` polar classes plus the `4`-dimensional `F`-Weil space `W_F`).

Individual `L = 3` pieces outside `NS_F(A_b)` can still cancel each other inside one indecomposable complex. On `O(1, 1, 0, 0) + O(0, 0, 1, 1) = Theta_b`, `dim H^0 = 1` forces `[3, (2, 2), 1]` to split (`dim End = 5`). Raising the degree to `2 L_1 = O(2, 2, 0, 0)` and `2 L_2 = O(0, 0, 2, 2)` (`2 L_1 + 2 L_2 = 2 Theta_b in NS_F(A_b)`, `dim H^0 = 4`) gives a `2`-mode varying Schur brick `B_2 = [3, (2, 2), 1]` (`dim End = 1`), and tensoring with `[1, 1]_a` yields an `8`-vertex `L = 3` (`4`-term, `[3, 7, 5, 1]`) global holomorphic Schur brick `E_3^{bal}` (`dim End = 1`, pointwise `d^2 = 5.551e-17`, `rk = 0`, `c_1 = 0`, `ch_2 = Ma1 wedge 2 Theta_b`, `c_W = -16`). Because `rk(A^\bullet) = rk(B_2) = 0`, both `ch_2^{(2, 0)}` and `ch_2^{(0, 2)}` vanish identically, giving exact `||kappa(s_b) _| ch_2|| = 0.0` and `||kappa(s_a) _| ch_2|| = 0.0` across all `448` `(1, 3)` components alongside `35 / 36` `E_1` consistency for both `O(s_b)` (`0.0`) and `O(t)` (`4.441e-16`; planted `c_1 != 0` fault `3.000`).

## Remaining open frontiers and verification receipts

Exact remaining `[T4]` boundaries after Wave 2t Thread 4t:

On Frontier 1 (`H1` on `E_i^{16}` and `X_4 subset B`):

- For `DESCENT.md` and `JETS.md`, proving that `g_4: O_X^4 -> W` extends from `Spec(R)` to a smooth `7D` germ over `Spec(A)` requires first showing that the `7` branch lifts can be chosen to match on pairwise overlaps `H_i cap H_j` at degree `7` (killing the `3,829` extra tangent generators to descend to `Spec(U_7)`) and second computing the isolated `t_0 t_1 t_2 t_3 t_4 t_5 t_6` Kuranishi obstruction in `H^2(sl(W_0))` modulo lower-order tangent corrections.
- For the `86`-orbit `K_{2,4}` witness, our dual shared-hub Schur brick `V_M^*` solves Mumford slope stability locally at the `M = 2, 3, 4` active `dim = 2` hubs; lifting the global `B_8` anchor (`max_p1_clique = 14` on `B8_d3_012`) to a global `b^2 = 0` Mumford-stable orthogonal-kernel bundle remains open.

On Frontier 2 (`H4.2` on compact `X_0 = A_a x E_omega^4`):

- Both our upgraded `2 Theta_b = O(2, 2, 2, 2)` Koszul `L = 4` Schur brick (`rk = 233 / 234`, `3,709 / 4,096` Kummer parity rank with nonzero `d_4`) and our `O(s_b)`-balanced `L = 3` Schur brick `E_3^{bal}` (`kappa(s_b) _| ch_2 = 0`) use a single `A_a` isotropic factor `Ma1` and therefore still have `kappa(t) _| ch_2 != 0`. Constructing a single global holomorphic `L = 4` complex over `2 Theta_b = O(2, 2, 2, 2)` whose `ch_2` lies inside the exact `4`-dimensional `F`-Weil kernel `W_F` (`kappa(t) _| ch_2 = kappa(s_b) _| ch_2 = kappa(s_a) _| ch_2 = 0`) and solving the full multi-slot `dbar`-closed `E_1 -> E_4` Dolbeault lifting equations remains open.

Deliverables and cross-platform verification status:

- Verifier script: `challenges/track2_nonsplit_eightfold_complex/verify_wave2t_deg7_kuranishi_dual_schur_and_theta_l4.py` (Python 3 standard library plus portable `.build_cache/` `c++/g++/clang++ -std=c++20 -O3 -pthread`).
- Verified JSON receipt: `challenges/track2_nonsplit_eightfold_complex/receipts/wave2t_t4t_receipt.json` (`all_checks_passed: true`).
- Cross-platform runs: passed with `exit 0` locally on macOS `arm64` `clang++` (`21.14s`) and on Linux `x86_64` `g++` (`3.28s` on a 48-thread Linux x86_64 validation host).
