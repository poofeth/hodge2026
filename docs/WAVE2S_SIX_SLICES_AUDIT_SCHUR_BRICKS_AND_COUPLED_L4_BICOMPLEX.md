# Wave 2s Thread 4s report

This report records the mathematical proofs and programmatic audits for Wave 2s Thread 4s of `poofeth/hodge2026`. All numerical checks run in the standalone verifier `challenges/track2_nonsplit_eightfold_complex/verify_wave2s_six_slices_schur_bricks_and_coupled_l4.py` using Python 3 standard library code and a portable C++20 (`-std=c++20 -O3 -pthread`) shared library with zero external packages and zero macOS-only headers.

## Epistemic tags

We tag every claim with one of four levels:

- `[T1]` Exact algebraic, geometric, or arithmetic proof.
- `[T2]` Direct programmatic check in `challenges/track2_nonsplit_eightfold_complex/verify_wave2s_six_slices_schur_bricks_and_coupled_l4.py` with positive controls and planted-fault controls, recorded in `challenges/track2_nonsplit_eightfold_complex/receipts/wave2s_t4s_receipt.json`.
- `[T3]` Quantitative scaling or rank estimate.
- `[T4]` Exact open boundary where constructive routes remain untested or unclosed.

## Executive summary

On Frontier 1 (`H1` on `E_i^{16}` and `X_4 subset B`), we audited the cross-slice compatibility obstruction preventing `SIX_SLICES.md`'s seven coordinate `6`-plane lifts from gluing over a joint `7`-parameter neighborhood, and we tested `Pic^0` `N`-torsion periodic grids, involutive reflection closure `s <-> A + B - s`, and orthogonal matrix kernels (`B_{w,v} B_{v,u} = 0`) on glued `K_{2,4}` fans, `BRANCHES.md`, and Wave 2r's `86`-orbit witness.

- `[T1][T2]` Four exact obstructions prevent `SIX_SLICES.md`'s seven `6`-plane lifts from gluing over a joint `7`-parameter neighborhood. First, a three-stage exact rational proof over all `2,304` `D_4 x D_4` corners proves that zero symmetric `16 x 16` constant-curvature transform kernels `(R, T)` work on all `7` period directions simultaneously (`stage1 = 20`, `stage2 = 2` non-scalar `IIJ` solutions, `stage3` `E B E` constancy nullity `0`, while single `6`-planes `H_5` and `H_6` pass all three stages). Second, rotating the `370` distinct invertible and neutral slopes of `H_6` across the five spatial coordinate `6`-planes yields only `4` or `8` shared slopes out of `370` (`97.8%` to `98.9%` disjoint, `20 / 370` for pencil member `F_5`). Third, on `LISTS.md` eq. (6) (verified on `verify_95_lists.py`, common mass `504,496`, `98` atoms), block-diagonal slice lifts produce an uncanceled cross-slice anticommutator `{beta_i, beta_j}_{C <- A} = (beta_j)_{C <- B} (beta_i)_{B <- A}` (norm `1.0` versus `0.0` on a graded-tensor control). Fourth, on an explicit `4 x 4` nodal determinant Kuranishi model, all `1,716` degree `<= 6` monomials vanish in the projected union ideal `I(union H_j) = (t_0 ... t_6)`, yet any joint `(t_5, t_6)` deformation meets a strict degree-`2` node-smoothing obstruction (`min |tau| = 0.255705` versus `0.0` on each single slice).
- `[T1][T2]` Both `Pic^0` `N`-torsion grids and single-frame involutive `4`-cycle cubes close `b^2 = 0` with `dim End = 1`, while failing separate global requirements of `BRANCHES.md`. A `2D` `Pic^0[11]` periodic grid (`16` vertices, steps `(+1, +2, +3, -6) mod 11`) achieves `max_b2_err = 0.0`, `dim Alg = 256`, and `dim End = 1` (planted uniform-shift fault raises `dim End` to `4`), yet leaves `NS(B)` slopes unchanged (`c_1(L tensor chi) = c_1(L)`) and cannot bridge `A - B = (3/2) I`. Reflecting `BRANCHES.md` directly (`b_+ + b_-`) leaves `16` (same-frame) and `24` (distinct-frame) uncanceled squares. A single-frame involutive `4`-cycle tensor cube (`2 -> s_i -> 1/2 -> 5/2 - s_i -> 2`) achieves `max_b2_err = 0.0`, `dim Alg = 256`, and `dim End = 1` for `d = 2` (`64` vertices, `192` squares for `d = 3`; planted `s = 5/4` fault creates `2` zero-shift returns and uniform cyclic aggregation raises `dim End` to `16`), yet spans only an `8`-dimensional diagonal subspace of `36`-dimensional `Sym^2(R^8)`. Gluing `M = 2` distinct involutive frames at `A` via orthogonal kernels satisfies `max_b2_err = 0.0`, yet a commuting proper-image theorem forces `dim End = 5 >= 2` in both nilpotent and Jordan modes.
- `[T1][T2][T4]` Non-commuting orthogonal-kernel returns escape the commuting obstruction on glued `45`-degree `K_{2,4}` fans. Using a shared `(M + 1)`-dimensional hub `V_0 = span(e_0, ..., e_{M-1}, e_*)` with `C_1 B_1 = e_f (1, 0)` and `C_3 B_3 = e_f (0, 1)`, we construct global `b^2 = 0` Schur bricks (`dim End = 1`, `256`-point `E_i[4]^2` `max_b2_err = 0.0`, cross-fan `B^{(a)} C^{(b)} = 0.0`) for `M = 2, 3, 4` fans (`total_rank = 21, 31, 41`). Dropping `e_*` raises `dim End` to `2`, and making `C_3 B_3 = C_1 B_1` raises `dim End` to `3`. An explicit `6`-dimensional proper invariant subobject `W(0)` inside rank `21` proves these Schur bricks are never simple. On Wave 2r's `86`-orbit witness (`668,036` vertices, `962,304` edges), a full C++20 conflict-clique audit shows `max_p1_clique = 1` on all `8` `F45_top` and `F45_glue` orbits, `3` to `4` on the `4` active `dim = 2` orbits, and `14` on `B8_d3_012` (forcing vertex rank `>= 14`). Extending `B_8` with `dim 1/7` and `dim 0/8` (`P_stab(Q_8)`) raises total `p1` pairs from `59,520` to `68,928` and `98,304` because `P_stab` shares `dim 0` and `dim 1` hubs across rotated cubes.

On Frontier 2 (`H4.2` on compact `X_0 = A_a x A_b ~= A_a x E_omega^4`), we tested the `10` extra directions in `NS(E_omega^4) \ NS_F(A_b)` across `X_0`, `X_t`, and the full `8`-parameter `F`-family, and we audited coupled `(M_b = 0) + (M_a = 0)` strict `L = 4` complexes.

- `[T1][T2]` Inside `NS(E_omega^4)` (rank `16`), `Theta_b` splits as `O(1,0,0,0) + O(0,1,0,0) + O(0,0,1,0) + O(0,0,0,1)` (`max_diff < 1e-14`), with `O(1,0,0,0)` satisfying `16`-period Appell-Humbert quasi-periodicity to `2.153e-13` (planted semicharacter flip fault `2.000`). Paired with `M_a = ((1,0), (1,0), (0,0))` on `A_a`, explicit `L = 2` Koszul monads on `X_0` (`|beta alpha| = 0.0`) give nonzero Weil pairings `c_W = -6` for `O(1,0,0,0)`, `-2` for `O(0,1,0,0)`, and `-8` for `O(1,1,0,0)`.
- `[T1][T2]` Exact first-order curvature rank audits measure every Picard-rank drop: `16 -> 6` on `NS(E_omega^4)` under the `2` internal `F`-moduli `s_b` (`Theta_b` control has `||F^{0,2}(s_b)|| = 0.0`, while `O(1,0,0,0)` has `0.496555` and `O(1,1,0,0)` has `0.018011`); `32 -> 4` on `NS(A_a) + NS(A_b)` under `4`-parameter `X_t`; `32 -> 2` under all `8` `F`-moduli `(s_a, s_b, t)`; and `64 -> 12` (on `X_t`) and `64 -> 2` (on `(s_a, s_b, t)`) on full `NS(X_0)` after confirming integral cross-isogenies in `Hom(A_a, A_b)` (`< 1e-15`). On `4`-parameter `X_t` (`s_b = 0`), a single isotropic `A_a` monad `S_2` covers only `2/4` of `{F^{0,2}(O(1,0,0,0); t)}`, while a dual pair `S_2 + S_2'` covers `4/4` (though a single Koszul monad still fails Buchweitz-Flenner `kappa(t) _| ch_2 = 0` with norm `4.0`). Under the `2` internal `F`-moduli `s_b`, every Kunneth channel hitting `(0, 2)_b` at `r <= 2` satisfies `M_a = 0`, so the `a_0`-slice supertrace kills all `10` extra directions in `NS(E_omega^4) \ NS_F(A_b)` at `L = 2`, while `L = 3` opens mixed channels `(2, 1, 2, 2)` and `(2, 2, 2, 2)`.
- `[T1][T2][T4]` Coupled `(M_b = 0) + (M_a = 0)` strict `L = 4` complexes escape the bi-slice `(a_0, b_0)` supertrace law. On any `p x q` slope grid, the sum `U + V` of column-sum-zero and row-sum-zero matrices has codimension `1`, so `Phi_A + Phi_B + m(a, b)(alpha_a + beta_b) = 0` requires only `F^{0,2}_{c_1, t} = 0` and leaves `c_W` free. A single cross (`1` `a`-slice plus `1` `b`-slice) still forces `c_W = 0` (`max |c_W| = 8.529e-14` across `100` trials), so escape requires a closed loop in `(a, b)` space. Using the degree invariant `b = k - a + 2` (`k = 0..4`, `a = 0..2`), we build an explicit `15`-vertex strict `L = 4` coupled bicomplex with positive ranks `{0: [2,3,2,2,1], 1: [1,2,2,2,1], 2: [1,2,2,3,2]}`, `tot_rk = 0`, `c_1 = 0`, `c_W = 2 != 0`, and exact `d^2 = 0` (`<= 2.665e-15`). Evaluating at `1` constant point reproduces the constant-matrix splitting trap (`rk = 39 / 58`, `incons = 1.0`), whereas a `3`-mode varying-section integral achieves `rk = 57 / 58` (`codim = 1`) and `max_inconsistency = 3.553e-15` (planted `c_1 != 0` fault gives `2.000`; disabling `d^A` drops rank to `55 / 58` with `codim = 3` and `incons = 1.000`). Realizing this `15`-vertex strict `L = 4` bicomplex with global holomorphic theta sections on `b_min / 2 = O(1, 1, 2, 2)` remains open `[T4]`.

## Frontier 1 (H1 on E_i^16 and X_4 subset B)

### Section 1A. Exact cross-slice compatibility audit of SIX_SLICES.md

`SIX_SLICES.md` starts from the `6`-plane lift of `SIX.md` and `PAIRED_TWISTS.md` on `H_6 = {t_6 = 0}`, rotates it by rational spin rotations `F_j` (`verify_98_hyperplanes.py`) to obtain split central lists `mu_0, ..., mu_6`, merges those lists into one central bundle `D_0` via `LISTS.md` eq. (6), and forms a `4 x 4` nodal determinant on `X_4 subset B`. Four separate audits in `challenges/track2_nonsplit_eightfold_complex/verify_wave2s_six_slices_schur_bricks_and_coupled_l4.py` pinpoint why those seven `6`-plane lifts do not glue into a joint `7`-parameter deformation.

#### Three-stage universal-kernel impossibility on `SIX.md`'s `2,304` corners `[T1][T2]`

In `TRANSFORM.md` eq. (1) to (3), a constant-curvature kernel with symmetric `16 x 16` blocks `R, T` and off-diagonal scalar `d != 0` transfers a period direction `a` into the source obstruction `a(E + R) - (E + R)a^t + (E + R) B(a) (E + R)` with `B(a) = (a^t T - T a) / d^2`. The `2,304` `D_4 x D_4` slopes `E = 2 H tensor S` are block-diagonal in the last bit (`(i ^ j) & 1 == 0`). Keeping the transferred obstruction block-diagonal across all `2,304` corners for all `7` period generators `G_0..G_6` fails in three exact rational stages:

| Stage of universal-kernel check (`136`-dim symmetric `T`) | Exact surviving dim | Algebraic mechanism | Control |
| --- | :---: | --- | --- |
| Stage 1: degree-`2` off-diagonal `B(G_k)_{01} = 0` (`k = 0..6`) | `20` | Eliminates `116` cross-block entries of `T` | `H_6` and `H_5` kernels lie inside `Tw` |
| Stage 2: degree-`1` off-diagonal `B(a_6)_{00} = (a_6)_{01}(a_5)_{01}^{-1} B(a_5)_{00}` | `2` nonzero `B_5` (`18` total) | Eliminates `H tensor P` and `H tensor Q`; leaves `2D` non-scalar `IIJ` commutant | Both `B_5` matrices are invertible (`det != 0`) |
| Stage 3: degree-`2` diagonal `E B E + H_0 = 0` across `D_4` reflections | **`0`** (`rank 2 / 2`) | `E B E` fails constancy on `I_4` vs `diag(1, 1, 1, -1)` for every nonzero combination | Single `6`-planes `H_6` (`ZJXJ`) and `H_5` (`ZJZJ`) pass with `0` error |

Stages 1 and 2 show that the degree-`1` off-diagonal compatibility equation actually admits a `2`-dimensional solution family over all `7` directions. Stage 3 closes that `2`-dimensional family because `E_{00} B(a_5)_{00} E_{00}` must be constant across all `48` `D_4` reflections, which forces `B(a_5)_{00}` into the scalar commutant `R (J tensor I_4)` and contradicts Stage 2.

#### Rotated slope-multiset disjointness across the coordinate `6`-planes `[T1][T2]`

Using exact `4 x 4` Schur-complement inversion (`q^2 = 144 I_4`) on `A = S / 12 + P`, we computed all `368` distinct invertible transformed slopes `M = P - 2(S/12 + P)^{-1}` of `SIX.md` plus the `2` neutral line slopes `+- 2^{15} Q`, giving `370` distinct slopes on `H_6`. Applying the exact rational spin rotations sending `Q` to `C_1..C_4` (coordinates `2..5`) and the first pencil rotation `F_5 = (24 I + 10 C_5 C_0) / 26` gives:

| Pair of `6`-planes | Shared slopes out of `370` | Disjoint fraction | Neutral pair `+- 2^{15} h_Q` overlap |
| --- | :---: | :---: | :---: |
| `H_i cap H_j` (`i, j in {2, 3, 4, 5, 6}`, `{i, j} != {5, 6}`) | `4 / 370` | `98.92%` | `0 / 2` |
| `H_5 cap H_6` (`P` and `Q` axes swapped) | `8 / 370` | `97.84%` | `0 / 2` |
| `H_6 cap F_5(H_6)` (first `SIX_SLICES.md` pencil slice) | `20 / 370` | `94.59%` | `0 / 2` |

Because `97.8%` to `98.9%` of the moving slopes on `H_i` do not lie in `mu_j`, `LISTS.md` eq. (6) must absorb `362` to `366` out of `370` moving slopes of `mu_i` into the decoupled polar complement `Q_j + sum_{k != j} P_k` of slice `H_j`.

#### `LISTS.md` eq. (6) cross-slice anticommutator bridge and `4 x 4` Kuranishi audit `[T1][T2]`

We reproduced `verify_95_lists.py`'s exact `3D` matched central bundle (`pos8 + neg == neg8 + pos`, common mass `504,496`, `98` atoms, `pos8 cap neg8 = empty`). When slice `H_i` couples `A = mu_i \ mu_j` to `B = mu_i cap mu_j` via `beta_i` (leaving `C = mu_j \ mu_i` in a decoupled polar block) and slice `H_j` couples `B` to `C` via `beta_j` (leaving `A` polar), the cross-slice anticommutator `{beta_i, beta_j}` at `O(sqrt(t_i t_j))` has an uncanceled `C <- A` block equal to `(beta_j)_{C <- B} (beta_i)_{B <- A}` (`norm = 1.0`). In the planted compatible control where `beta_i = X tensor I` and `beta_j = Z tensor X` act on a shared graded-tensor block, `{beta_i, beta_j} = 0.0`.

On the `4 x 4` nodal determinant side, all `1,716 = sum_{d=0}^6 comb(d + 6, 6)` monomials of degree `<= 6` miss at least one coordinate `t_j` and therefore cannot generate any nonzero equation on `union_{j=0}^6 H_j`. On the explicit `7`-node upstairs Kuranishi model `tau_k(w, t) = w_k t_k` (`sum_{k=0}^6 w_k = 1`, where `Phi_k = diag(1, 1, [[0, 1], [tau_k, 0]])`), each single slice `H_j = {t_j = 0}` preserves all `7` nodes (`max |tau_k| = 0.0` at `w = e_j`), while any joint `(t_5, t_6)` deformation with `t_5, t_6 != 0` forces `min_lambda max_k |tau_k| = 0.255705 > 0` (versus `0.0` on the planted uniform `7D` compatible control). Eliminating `w_0..w_6` produces the single degree-`7` equation `t_0 t_1 t_2 t_3 t_4 t_5 t_6 = 0` after projection while leaving an exact degree-`2` obstruction `t_i t_j = 0` on every coordinate `2`-plane.

### Section 1B. `Pic^0` `N`-torsion grids and involutive reflection closure `s <-> A + B - s`

#### `Pic^0[11]` periodic grid versus `NS(B)` slope invariance `[T1][T2]`

To test periodic closure without boundary failures, we built a `2D` periodic `Pic^0[11]` grid of cycle length `L = 4` (`16` vertices) whose slope alternates `L_0 <-> L_1` on every step while advancing the flat factor by distinct steps `(+1, +2, +3, -6) == (1, 2, 3, 5) mod 11`. Because every consecutive `2`-step sum `{3, 5, 8, 6}` is nonzero mod `11`, `H^2(B, O(tau)) = 0` kills every same-coordinate `2`-step product with zero returns, and the odd tensor sign cancels all `16` distinct-coordinate squares (`max_b2_err = 0.0`). Because all `4` step shifts per axis are distinct, the aggregated coefficient algebra equals all of `End(C^{16})` (`dim Alg = 256`, `dim End = 1`). In the planted uniform-shift fault (collapsing even and odd shifts per axis), `dim End` jumps from `1` to `4`.

The exact scope of `Pic^0` periodicity is bounded `[T1]`: for every `chi in Pic^0(B)`, `c_1(L tensor chi) = c_1(L)`. Because `NS(B)` is torsion-free, `Pic^0` shifts cannot bridge `BRANCHES.md`'s nonzero `NS(B)` offset gap `A - B = (3/2) I`.

#### Involutive reflection closure `s <-> A + B - s` (`[T1][T2]`)

We tested three forms of the involution `sigma(S) = A + B - S = (5/2) I - S` swapping `A = 2 I` and `B = (1/2) I`:

| Involutive construction | Vertices | Edges | `b^2` error or uncanceled squares | `dim Alg` / `dim End` | Exact obstruction or planted control |
| --- | :---: | :---: | :---: | :---: | --- |
| Direct double `b_+ + b_-` (same-frame `2`-branch `2D`) | `16` | `48` | `16` uncanceled squares | `n/a` | Cross paths `w_- -> A -> v_+` and `w_+ -> B -> v_-` |
| Direct double `b_+ + b_-` (distinct-frame `2`-branch `2D`) | `16` | `48` | `24` uncanceled squares | `n/a` | More independent cross-frame rank-`4` paths |
| Single-frame `4`-cycle cube (`d = 2`, `s = 1`) | `16` | `32` | `max_b2_err = 0.0` (`16` sq) | `256` / **`1`** | Planted `s = 5/4` creates `2` zero-shift returns; cyclic fault gives `dim End = 16` |
| Single-frame `4`-cycle cube (`d = 3`, `s = 1`) | `64` | `192` | `max_b2_err = 0.0` (`192` sq) | irreducible | Diagonal slopes span only `8` of `36` dims in `Sym^2(R^8)` |
| Multi-frame `M = 2` cubes glued at `A` (nilpotent / Jordan) | `47` | `224` | `max_b2_err = 0.0` | `n/a` / **`5`** | Commuting proper-image theorem forces `dim End >= 2` |

**Proof of the commuting proper-image theorem `[T1]`:** Suppose `M >= 2` distinct `d`-dimensional involutive product cubes (`d >= 2`) meet at a shared hub `A` with orthogonal cross-frame kernels (`E^{(g)} D^{(f)} = 0` for `g != f`), so every closing map of Frame `f` into `A` lands inside a proper subspace `W_f = im(in_A^{(f)}) subsetneq V_f`. On every corner square entering `A`, the closing maps `R, Q_1, ..., Q_s` along distinct coordinates of Frame `f` must commute pairwise. Because `im(X) subset W_f subsetneq V_f`, every generator has `det(X) = 0`. Over `C`, simultaneous triangularization of the commutative algebra `C[R, Q_1, ..., Q_s]` either splits `V_f` into `>= 2` simultaneous generalized eigenspaces or makes every generator nilpotent; in the nilpotent case, any nonzero generator `R` maps `V_f` into `W_f subset ker(E^{(g)})` (`g != f`) and gives a nonzero nilpotent endomorphism of the entire quiver. Therefore `dim End >= 2` holds unconditionally whenever `d >= 2` commuting coordinates enter the shared hub `A`.

### Section 1C. Orthogonal-kernel Schur bricks on glued `K_{2,4}` fans and `86`-orbit conflict audit

#### Constructive shared-hub `(M + 1)`-D orthogonal-kernel Schur bricks (`M = 2, 3, 4`) `[T1][T2]`

Unlike multi-frame product cubes, a `45`-degree `K_{2,4}` fan has two independent return operators `C_1 B_1` and `C_3 B_3` at the hub vertex `0` that do not need to commute. Assign hub space `V_0 = C^{M + 1} = span(e_0, ..., e_{M-1}, e_*)`, middle vertex spaces `V_j^{(f)} = C^2` (`j = 1..4`), and top cap `V_5^{(f)} = C^1` for each fan `f = 0..M-1`. Set `B_j^{(f)}` to annihilate `{e_g : g != f}` and act as an invertible `2 x 2` matrix `B_til_j` on `span(e_f, e_*)`. Set `C_j^{(f)}` to map `C^2` into `C e_f` via row vectors `c_til_j` obeying `c_til_1 B_til_1 = c_til_2 B_til_2 = (1, 0)` and `c_til_3 B_til_3 = c_til_4 B_til_4 = (0, 1)`, with `D_j^{(f)} = c_til_j` and `E_j^{(f)} = B_til_j (1, 0)^T`.

Because `C_1 B_1 = e_f (1, 0)` and `C_3 B_3 = e_f (0, 1)` do not commute, any endomorphism `phi` at `V_0` must satisfy `phi_0(e_f) = lambda_f e_f`, zero off-diagonal drift on `e_*` (from `C_1 B_1`), and `lambda_* = lambda_f` for every `f` (from `C_3 B_3`), forcing `phi = lambda_* I` everywhere:

| Glued `K_{2,4}` system | Vertices | Hub dim | Total rank | `256`-pt `E_i[4]^2` `b^2` err | Cross-fan `B^{(a)} C^{(b)}` err | `dim End` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `M = 2` glued `K_{2,4}` fans (Schur brick) | `11` | `3` | `21` | `0.0` | `0.0` | **`1`** |
| `M = 3` glued `K_{2,4}` fans (Schur brick) | `16` | `4` | `31` | `0.0` | `0.0` | **`1`** |
| `M = 4` glued `K_{2,4}` fans (Schur brick) | `21` | `5` | `41` | `0.0` | `0.0` | **`1`** |
| Planted fault 1: drop `e_*` (`M = 2`, `V_0 = C^2`) | `11` | `2` | `12` | `0.0` | `0.0` | `2` (splits) |
| Planted fault 2: set `C_3 B_3 = C_1 B_1` (`M = 2`) | `11` | `3` | `21` | `0.0` | `0.0` | `3` (commuting) |

One exact scope boundary applies `[T1][T2]`. Orthogonal-kernel representations on `path_count == 1` bridges are never simple (irreducible): on `M = 2`, the `6`-dimensional subspace `W(0)` supported on `C e_0` at vertex `0`, `span(E_j^{(0)})` at vertices `1..4`, `V_5^{(0)}`, and `0` on fan `1` is invariant under every arrow with `max_invariance_err = 0.0`. They achieve Schur-brick indecomposability (`dim End = 1`), leaving slope stability (`mu(W) < mu(V)`) as a separate check `[T4]`.

#### Full C++20 `B_8` `dim 1/7` extension audit and `86`-orbit `p1`-conflict clique bounds `[T1][T2][T4]`

We audited `path_count == 1` (`p1`) pairs and incident conflict-graph cliques `omega(G_conf(u))` (where two incident edges `(u, v_a)` and `(u, v_b)` conflict iff `|N(v_a) cap N(v_b)| == 1`, forcing `B_{v_b, u} B_{u, v_a} = 0` and therefore `dim V_u >= omega` by Sylvester's rank inequality) across `B_8` extensions and Wave 2r's `86`-orbit `45`-degree `K_{2,4}` witness:

| Graph audited in C++20 | Orbits | Vertices | Rank-`1` edges | `p1` same-dim | `p1` diff-dim | Total `p1` pairs | Global max `p1` clique | Worst orbit |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `B_8` (`dim 2..6`) | `12` | `4,868` | `21,504` | `37,248` | `22,272` | `59,520` | `6` | `B8_d4_0123` |
| `B_8 + dim 1/7` (`dim 1..7`) | `13` | `5,252` | `24,192` | `32,832` | `36,096` | `68,928` | `6` | `B8_d4_0123` |
| `P_stab(Q_8)` (`dim 0..8`) | `14` | `5,254` | `24,576` | `62,208` | `36,096` | `98,304` | `24` | `B8_d0` |
| Wave 2r `86`-orb `45`-deg `K_{2,4}` | `86` | `668,036` | `962,304` | `1,021,824` | `213,504` | `1,235,328` | **`14`** | `B8_d3_012` |

Adding `dim 1/7` to `B_8` cuts `same-dim` `p1` pairs from `37,248` to `32,832`, yet raises `diff-dim` `p1` pairs from `22,272` to `36,096` (`total = 68,928`). Adding `dim 0/8` (`P_stab(Q_8)`) raises total `p1` pairs to `98,304` with clique size `24` at `B8_d0`, because `P_stab` glues multiple rotated Boolean cubes onto the same `dim 0` and `dim 1` hubs.

Key orbit conflict breakdown on Wave 2r's `86`-orbit witness (`49 / 86` orbits have `max_p1_clique >= 2`, `18 / 86` have `>= 3`):

| Orbit family in `86`-orbit witness | `dim` | Orbit size | Degree | Conflict edges | Max `p1` clique `omega` | Min split / Schur-brick rank |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `DG_d2_36`, `DG_d2_78` (active `K_{2,4}` hubs) | `2` | `9,216` | `6` | `8` | `3` | `3` / `4` |
| `DG_d2_46` (active `K_{2,4}` hub) | `2` | `9,216` | `7` | `13` | `3` | `3` / `4` |
| `DG_d2_79` (active `K_{2,4}` hub) | `2` | `9,216` | `7` | `14` | `4` | `4` / `5` |
| `F45_top_{36, 46, 78, 79}` (all `4` `K_{2,4}` caps) | `4` | `9,216` | `4` | `0` | `1` | `1` / `1` |
| `F45_glue_{36, 46, 78, 79}` (all `4` glue bridges) | `4` | `9,216` | `2` | `0` | `1` | `1` / `1` |
| `B8_d3_012` (global worst anchor hub) | `3` | `384` | `22` | `191` | `14` | `14` / `15` |

All `8` `F45_top` and `F45_glue` orbits are locally conflict-free (`omega = 1`), and the `4` active `dim = 2` hubs need only `omega = 3` to `4` (directly matched by our `M = 3, 4` Schur bricks above). The remaining global rank bottleneck sits on the `B_8` anchor (`omega = 14` on `B8_d3_012`), which sets an exact quantitative lower bound on any orthogonal-kernel lift of the `86`-orbit graph `[T4]`.

## Frontier 2 (H4.2 on compact X_0 = A_a x A_b ~= A_a x E_omega^4)

### Section 2A. The `10` non-`F`-invariant directions of `NS(E_omega^4)` across `X_0`, `X_t`, and the `8`-parameter `F`-family

#### Rank-`16` decomposition of `NS(E_omega^4)` and `c_W != 0` on `X_0` `[T1][T2]`

Using Wave 2r's symplectic Frobenius basis `B_4` for `Theta_b` on `A_b ~= E_omega^4`, the four rank-`1` elliptic factor pullbacks `O(e_0), ..., O(e_3)` have exact integral alternating forms (`E_integrality_err <= 6.318e-14`), single Frobenius divisor `[1]`, and sum exactly to `Theta_b` (`max_diff < 1e-14`). Evaluating `O(1, 0, 0, 0)` on all `16` lattice periods of `Lambda = O_F^4` verifies Appell-Humbert quasi-periodicity to `2.153e-13` (planted semicharacter flip fault on `Lam[8]` gives `2.000`).

Pairing each factor with the `(2, 0, 2)` isotropic bundle `M_a = ((1, 0), (1, 0), (0, 0))` on `A_a` yields exact Weil class pairings on `X_0`:

| Bundle in `NS(E_omega^4)` | Frobenius type | `c_W(M_a, M_b)` | `||F^{0,2}(s_b)||` (`2`-param) | `||F^{0,2}(t)||` (`4`-param `X_t`) | All `4` entries of `v_k` nonzero |
| --- | :---: | :---: | :---: | :---: | :---: |
| `O(1, 0, 0, 0)` (`p_b = 1`) | `[1]` | **`-6.0`** | `0.496555` | `2.105722` | `true` (`[0.136, 0.135, 0.794, 0.788]`) |
| `O(0, 1, 0, 0)` (`p_b = 1`) | `[1]` | **`-2.0`** | `0.496337` | `0.701907` | `true` (`[0.329, 0.327, 0.329, 0.327]`) |
| `O(0, 0, 1, 0)` (`p_b = 1`) | `[1]` | `0.0` | `0.015598` | `0.015598` | `false` (`[0, 0.017, 0, 0.096]`) |
| `O(0, 0, 0, 1)` (`p_b = 1`) | `[1]` | `0.0` | `0.005199` | `0.005199` | `false` (`[0, 0.040, 0, 0.040]`) |
| `O(1, 1, 0, 0)` (`p_b = 2`) | `[1, 1]` | **`-8.0`** | `0.018011` | `2.431479` | rank `2` |
| `Theta_b = O(1, 1, 1, 1)` (control) | `[1, 1, 1, 1]` | `-8.0` | **`0.000000`** | `2.440468` | `F`-invariant control |

On the central fiber `X_0`, the `L = 2` Koszul monad `0 -> O -> O(M_a, 0) + O(0, M_b) -> O(M_a, M_b) -> 0` satisfies `beta(z) alpha(z) = 0.0` and yields `c_W = -6` for `M_b = O(1, 0, 0, 0)` and `c_W = -8` for `M_b = O(1, 1, 0, 0)`.

#### Exact Picard-rank drops across the Weil moduli families `[T1][T2]`

We verified that `Hom(A_a, A_b)` also contains full-rank integral cross-forms (`max_int_err = 8.882e-16`), so full `NS(X_0)` has rank `64`. Computing the exact rank of the first-order curvature map `H -> H mu - mu H^T` gives every Picard-rank drop:

| Ambient Neron-Severi space on `X_0` | Moduli family | Obstruction rank | Surviving Picard rank |
| --- | --- | :---: | :---: |
| `16D` `NS(A_b) = NS(E_omega^4)` | `2`-param internal `F`-moduli `s_b` | `10` | **`6`** (`NS_F(A_b)`) |
| `32D` `NS(A_a) + NS(A_b)` | `4`-param cross-Weil `X_t` (`t` only) | `28` | **`4`** (diagonal `H_a, H_b` pairs) |
| `32D` `NS(A_a) + NS(A_b)` | `8`-param full `F`-family `(s_a, s_b, t)` | `30` | **`2`** (`F`-invariant polarizations) |
| `64D` full `NS(X_0)` | `4`-param cross-Weil `X_t` (`t` only) | `52` | **`12`** |
| `64D` full `NS(X_0)` | `8`-param full `F`-family `(s_a, s_b, t)` | `62` | **`2`** |

#### Exact `L = 2` versus `L = 3` horizontal deformation dichotomy `[T1][T2][T4]`

Exact Kunneth Dolbeault selection for `p_a in {0, 2, 4}` (`NS_F(A_a)`) and `p_b in {0, 1, 2, 3, 4}` (`NS(E_omega^4)`) separates `4`-parameter `X_t` (`target = (1, 1)_{a, b}`) from the internal `F`-moduli `s_b` (`target = (0, 2)_b`, Picard drop `16 -> 6`):

| Order `r` | `X_t` target `(1, 1)_{a, b}` channels `(p_a, p_b, q_a, q_b)` | Internal `s_b` target `(0, 2)_b` channels `(p_a, p_b, q_a, q_b)` |
| :---: | --- | --- |
| `r = 1` | `[(0, 1, 1, 1, M_a=0)]` | `[(0, 1, 0, 2, M_a=0), (0, 2, 0, 2, M_a=0)]` |
| `r = 2` (`L = 2`) | `[(0, 1, 1, 2, M_a=0), (0, 2, 1, 2, M_a=0), (2, 0, 2, 1, M_b=0), (2, 1, 2, 1, MIXED)]` | `[(0, 1, 0, 3, M_a=0), (0, 2, 0, 3, M_a=0), (0, 3, 0, 3, M_a=0)]` (**`0` mixed**) |
| `r = 3` (`L = 3`) | Adds `(0, 3, 1, 3)`, `(2, 0, 3, 1)`, `(2, 1, 2, 2)`, `(2, 1, 3, 1)`, `(2, 2, 2, 2)` | Opens `(2, 0, 2, 2, M_b=0)`, **`(2, 1, 2, 2, MIXED)`**, **`(2, 2, 2, 2, MIXED)`** |

This yields a sharp `L = 2` versus `L = 3` horizontal deformation dichotomy:

1. **On the `4`-parameter cross-Weil family `X_t` (`s_b = 0`):** At `L = 2`, the mixed channel `(2, 1, 2, 1)` opens. Because all `4` coordinates of `v_0` for `O(1, 0, 0, 0)` are nonzero, `{M(t) conj(v_0) : t in C^4}` spans all `4` dimensions of `H^{0,1}(A_a, O)`. A single isotropic `A_a` monad `S_2` (`M_{a,1} = ((1,0),(1,0),(0,0))`) covers only `2 / 4` dimensions (min squared projection into `ker(H_{M_{a,1}})` equals `0.0183 > 0`), whereas coupling two transverse isotropic monads `S_2 + S_2'` (`M_{a,1}` and `M_{a,2} = ((1,0),(-1,0),(0,0))`) spans `4 / 4`. A single Koszul monad `M_1 * M_2` also fails Buchweitz-Flenner `kappa(t) _| ch_2 = 0` (`norm = 4.0 > 0`), requiring balanced multi-monad sums.
2. **Under the `2` internal `F`-moduli `s_b` (Picard-rank drop `16 -> 6`):** At `r = 1, 2`, every channel hitting `(0, 2)_b` has `M_a = 0` (`0` mixed channels, `0` `M_b = 0` channels). Taking the `a_0`-slice pointwise supertrace `str_{a_0}` kills `d_1, d_2` identically on `(0, 2)_b` and forces `F^{0,2}_{c_1(E^bullet_{a_0}), s_b} = 0` for every `a_0 in NS_F(A_a)`. Consequently `c_1(E^bullet_{a_0})|_b in NS_F(A_b)` on every `a_0`-slice, killing all `10` extra directions of `NS(E_omega^4) \ NS_F(A_b)` at `O(s_b)` for every `L = 2` monad with `A_a` classes in `NS_F(A_a)`.
3. **Escape at `L = 3` (`4`-term complex) `[T4]`:** At `r = 3`, `(0, 2)_b` opens mixed channels `(2, 1, 2, 2)` and `(2, 2, 2, 2)` (using `O(1, 0, 0, 0)` and `O(1, 1, 0, 0)`), breaking the pure-`M_a = 0` `a_0`-slice supertrace law under `O(s_b)`. Using `p_a = 1` classes from `NS(A_a) \ NS_F(A_a)` also opens `(1, 1, 1, 2)` at `L = 2` while simultaneously triggering `(2, 0)_a` `O(s_a)` obstructions.

### Section 2B. Coupled `(M_b = 0) + (M_a = 0)` strict `L = 4` complexes and bi-slice supertrace escape

#### Codimension-`1` bi-slice decomposition theorem and single-cross lemma `[T1][T2]`

Inside `NS_F(X_0)_Q`, every active `r <= 4` channel hitting `(1, 1)_{a, b}` is either pure `M_b = 0` (`r = 2, 3, 4`) or pure `M_a = 0` (`r = 4`). Projecting the `p = 0, q = 2` obstruction equation onto each slope point `(a, b)` and taking the local supertrace gives:

`Phi_A(a, b) + Phi_B(a, b) + m(a, b)(alpha(a; t) + beta(b; t)) = 0`,

where `sum_a Phi_A(a, b) = 0` for every `b` (column-sum-zero subspace `U`) and `sum_b Phi_B(a, b) = 0` for every `a` (row-sum-zero subspace `V`). Because `U^perp` consists of matrices constant in `a` and `V^perp` consists of matrices constant in `b`, `(U + V)^perp = U^perp cap V^perp` is the `1`-dimensional space of constant matrices (verified directly as `rk(U + V) = p q - 1` on `2 x 2` and `3 x 5` grids). Therefore a matrix `R(a, b) = -m(a, b)(alpha_a + beta_b)` decomposes as `Phi_A + Phi_B` if and only if its grand sum vanishes (`F^{0,2}_{c_1(E^bullet), t} = 0`). No bi-slice `(a_0, b_0)` supertrace law constrains `c_W(E^bullet)` once both `M_b = 0` and `M_a = 0` differentials are active.

A single topological condition is necessary `[T1][T2]`. If the support of `E^bullet` forms a single cross (`a = a_0` or `b = b_0`), then `c_1(E^bullet) = 0` still forces `c_W(E^bullet) = 0` identically (`max |c_W| = 8.529e-14` over `100` random `c_1 = 0` cross configurations). Escaping `c_W = 0` requires at least a closed `2 x 2` loop in `(a, b)` slope space.

#### Constructive `15`-vertex strict `L = 4` coupled bicomplex (`b = k - a + 2`) `[T1][T2][T4]`

Imposing the invariant `b = k - a + 2` for degree `k in {0, 1, 2, 3, 4}` and `a in {0, 1, 2}` produces a `15`-vertex strict `L = 4` (`5`-term) commuting bicomplex in which every `A`-step (`k -> k + 1, a -> a + 1`) preserves `b` and every `B`-step (`k -> k + 1, b -> b + 1`) preserves `a`. All three `a`-slices (`a = 0, 1, 2`) carry length-`4` `B`-chains (`b = 2..6`, `1..5`, `0..4`), and the three central `b`-slices (`b = 2, 3, 4`) carry length-`2` `A`-monads connecting `a = 0 -> 1 -> 2`.

Assigning positive integer ranks `r(k, a)`:
- `a = 0`: `[2, 3, 2, 2, 1]` (`sum (-1)^k r = 0`, `sum (-1)^k b r = -1`),
- `a = 1`: `[1, 2, 2, 2, 1]` (`sum (-1)^k r = 0`, `sum (-1)^k b r = 0`),
- `a = 2`: `[1, 2, 2, 3, 2]` (`sum (-1)^k r = 0`, `sum (-1)^k b r = +1`),

gives exact `tot_rk = 0`, `c_1|_a = 0`, `c_1|_b = 0`, and **`c_W = 2 != 0`**, with explicit nonzero matrices `d^A, d^B` obeying exact `(d^B)^2 = 0`, `(d^A)^2 = 0`, and `d^A d^B + d^B d^A = 0`. Solving the full `58`-equation matrix obstruction system `[d^A, eta^A] + [d^B, eta^B] + (alpha_a + beta_b) I = 0` (restricting `eta^A` strictly to the three active `L = 2` slices `b in {2, 3, 4}`) yields:

| Strict `L = 4` coupled bicomplex test (`58` matrix eqs, `c_W = 2`) | Modes | Variables | Matrix rank | Codim | `max d^2` err | `max_inconsistency` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| Constant `1`-point evaluation (splitting trap) | `1` | `76` | `39 / 58` | `19` | `0.0` | `1.0000` |
| Varying `3`-mode integral (`int_{X_0} [d(z), eta(z)] dvol`) | `3` | `228` | **`57 / 58`** | **`1`** | `2.665e-15` | **`3.553e-15`** |
| Planted fault 1: `c_1 != 0` (`+1` on `a = 0, k = 0`) | `3` | `228` | `57 / 58` | `1` | `4.580e-16` | `2.0000` |
| Planted fault 2: disable `d^A` (pure `M_a = 0` Wave 2r limit) | `3` | `144` | `55 / 58` | `3` | `6.661e-16` | `1.0000` |

At `1` constant point, exact `d^B` splits into `L <= 1` blocks (`rk = 39 / 58`), reproducing the algebraic mechanism behind Wave 2r's `Theta_b` (`dim H^0 = 1`) collapse. Summing over `3` varying `d^2 = 0` modes (representing global varying theta-matrix sections) drops the codimension from `19` to `1` (the single grand `c_1` supertrace) and solves all `58` matrix equations to `3.553e-15` with `c_W = 2 != 0`, while disabling `d^A` restores the `3` `a_0`-slice supertrace obstructions (`codim = 3`, `incons = 1.0000`).

## Remaining open frontiers and verification receipts

Exact remaining `[T4]` boundaries after Wave 2s Thread 4s:

On Frontier 1 (`H1` on `E_i^{16}` and `X_4 subset B`):

- Gluing `SIX_SLICES.md`'s seven `6`-plane lifts requires a single central bundle `D_0` whose moving slopes agree across all `7` slices (removing the `97.8%` to `98.9%` `LISTS.md` disjointness) and whose cross-slice `Ext^1` lifts satisfy `{beta_i, beta_j} = 0` and vanishing `t_i t_j` node-smoothing obstructions.
- Global `b^2 = 0` on Wave 2r's `86`-orbit witness via orthogonal matrix kernels requires vertex ranks `>= 14` on `B8_d3_012` (and `>= 3` to `4` on the `4` active `dim = 2` hubs) while verifying slope stability `mu(W) < mu(V)` for the proper subobjects `W(f)` that every orthogonal-kernel Schur brick carries.

On Frontier 2 (`H4.2` on compact `X_0 = A_a x A_b ~= A_a x E_omega^4`):

- Inside `NS_F(A_a) + NS(E_omega^4)`, `L = 3` (`4`-term) complexes using `O(1, 0, 0, 0)` and `O(1, 1, 0, 0)` escape the `L = 2` `O(s_b)` supertrace obstruction via mixed `(2, 1, 2, 2)` and `(2, 2, 2, 2)` channels, and remain to be tested with concrete global theta matrices for simultaneous `O(t)` and `O(s_b)` vanishing.
- Inside `NS_F(X_0)`, the `15`-vertex strict `L = 4` coupled bicomplex (`b = k - a + 2`, `c_W = 2`) escapes every bi-slice supertrace obstruction; realizing its `d^A(z_a)` and `d^B(z_b)` differentials with actual global holomorphic theta-matrix sections on `b_min / 2 = O(1, 1, 2, 2)` (`chi = 4`, `1,024` Heisenberg slots per `B`-chain) and solving the `E_1`-lift equations across all `1,024` slots remains open.

Deliverables and cross-platform verification status:

- Verifier script: `challenges/track2_nonsplit_eightfold_complex/verify_wave2s_six_slices_schur_bricks_and_coupled_l4.py` (Python 3 standard library plus portable `c++/g++/clang++ -std=c++20 -O3 -pthread`).
- Verified JSON receipt: `challenges/track2_nonsplit_eightfold_complex/receipts/wave2s_t4s_receipt.json` (`all_checks_passed: true`).
- Cross-platform runs: passed with `exit 0` locally on macOS `arm64` `clang++` (`97.55s` on a multi-process arm64 build) and on Linux `x86_64` `g++` (`7.84s` on a 48-thread Linux x86_64 validation host).
