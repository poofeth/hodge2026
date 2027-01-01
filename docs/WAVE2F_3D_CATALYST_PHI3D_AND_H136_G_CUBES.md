# Wave 2f thread 4f report on 3D off-plane catalyst twisted complexes and higher-rank b^2 = 0 cycles in H_{136}

This report documents the constructive results, exact obstruction theorems, and verified numerical receipts for Wave 2f thread 4f of `poofeth/hodge2026`. All results are verified by the standalone pure Python stdlib script `verify_wave2f_catalyst_and_h136_cubes.py` (`exit 0`) and recorded in `receipts/wave2f_t4f_receipt.json`.

## Executive summary

We attacked two constructive frontiers.

1. On the non-split quartic-CM eightfold `A_a x A_b` (`K = Q(sqrt(2))`, `d_a = 1`, `d_b = 68`), we tested whether a strictly lower-triangular `m = 5` or `m = 6` twisted complex with `delta^2 = 0` can realize `ch(K) = c(W_1 + W_2)` (`c != 0`) while solving both the diagonal and strictly lower-triangular deformation equations `omega_diag(kappa) + L_kappa(delta) + [dbar_0 + delta, Theta] = 0` across 5 to 8 parameters. We proved that every 2D intersecting null-cone grid on `A_a` fails to span the 2D `{D_a, D'_a}` block required by `W_1` and `W_2` for all `m >= 2` (`rk_v1 = rk_v2 = 1`, while a 3D 3-ray null-cone web unlocks `rk_v1 = rk_v2 = 2`). We proved single-cycle 6-leaf `(2, 4)` rigidity at `d = 68` (`rk = 12/12`, `null = 0`, while the split control `d = 4` drops to `rk = 10/12`, `null = 2`) and established the exact single-ray 40-row `(1, t_2) (x) B_mat` support threshold `N_b = 21` (`rk = 40/40` at `N_b = 20`, `rk = 40/42` at `N_b = 21`). Extending `R_int` to the 20-point catalyst set `pts20 = pts16 U {+-5 e_0, +-10 e_0}` admits explicit nonnegative `m = 5` layer decompositions and solves the diagonal equation `A_mat X B_mat^T = 0` on both `k_{23}` and `k_{14}` (`0` nonzero entries versus `72` on a single-entry catalyst fault). On the strictly lower-triangular equation, we derived the exact Bargmann-Fock Hodge decomposition of `L_{k_{23}}` and `L_{k_{14}}` and isolated the exact non-coplanar 3D cohomological pairing invariant `Phi_{3D}` on `delta^2 = 0` diamonds. `Phi_{3D}` vanishes on commuting external-product diamonds and midpoint-bisected diamonds, and is strictly nonzero on coupled diagonal-plus-catalyst diamonds (`|Phi_{3D}| = 0.03846546` on `k_{23}` and `0.01951557` on `k_{14}` in our explicit quadrature benchmark).

2. On `E_i^{16}` in full `H_{136}`, we derived the exact zero-cross-term 4-irrep `Spin(7) x SO(3)` master formula and proved the sharp quaternionic rank bound `k_7 / N <= q / 8` for `q = 1 to 8`. Because `tau(Z) = 24 * (2, -7, 21, 0)` requires `k_7 / N = 5/16 + s_1 / N >= 5/16`, every `q = 2` bundle and every tensor product of `q = 2` bundles is globally capped at `cos^2_Z <= 217/220 = 0.98636364` (`63/64 = 0.984375` on the `tau_3 = tau_0` slice), identifying `q = 3` (`k_7 / N <= 3/8`) as the exact sharp rank threshold. We proved an exhaustive non-square obstruction excluding unimodular coupled `g`-cubes for all `g >= 3` (`384/4096` unimodular `K_4` matrices, `0/4096` Menelaus-compatible). We then broke the unimodular wall via odd-norm multiplicity lifting and constructed an infinite all-`g` exact Gaussian coupled `g`-cube family (`g >= 2`), two new verified `b^2 = 0` 4-cycles (`(1, 5, 1, 1)` on `E[10]^2` and positive-definite `(25, 9, 1, 9)` on `(Z/15Z)^2`), and the first explicit irreducible `q = 3` (`g = 3`) `b^2 = 0` coupled Mukai-Poincare 3-cube (`p = 1 + i`, multiplicities `(125, 5, 5, 5, 1, 1, 1, 1)`, rank `144`, verified with `0` errors across all `15,625` points of `E[5]^3` and all `12` opposite vertex pairs). Testing all constructed `b^2 = 0` bundles and their exact `Sp(2g, Z[i])` Fourier-Mukai semi-homogeneous transforms revealed a sharp dichotomy. Dropping the `b^2 = 0` multiplicity law immediately lets our coupled `g`-cubes beat `1029/1168` (`525/568 = 0.924296` at `g = 3, p = 2`) and crush `tau_3 / tau_0` down to `0.7000` (`g = 3`), `0.453789` (`g = 4`), and `0.277921` (`g = 6`). Restoring the exact `b^2 = 0` multiplicities locks every tested `g = 2` and `g = 3` quiver back to `tau_3 / tau_0 >= 1`. We proved the exact algebraic reason in the Universal Plucker-Bogomolov Negativity Theorem, showing `m_0 m_2 det(S_2 - S_0) + m_1 m_3 det(S_3 - S_1) = -X^2 Y^2 Z^2 < 0` on every `b^2 = 0` 4-cycle.

---

## Frontier 1: Non-split quartic-CM eightfold 3D off-plane catalyst twisted complexes

### 1.1 Exact 8-parameter action, rank-1 closure, and all-m 2D null-cone closure

At each of the two real places `v_1` (`+sqrt(2)`) and `v_2` (`-sqrt(2)`), the 4-dimensional period space `M_4` decomposes into two split directions and two normal directions (`k_{14}` and `k_{23}`), giving 8 real parameters total. Over exact `Q(sqrt(-3))` (`verify_1a`), the normal operators `N_{k_{14}}` and `N_{k_{23}}` annihilate `L_1 = L_a + L_b`, `W_1 = 3 D_a ^ D_b - D'_a ^ D'_b`, and `W'_1 = D_a ^ D'_b + D'_a ^ D_b`, while acting nontrivially on all 6 individual `(1, 1)` classes `L_a, D_a, D'_a, L_b, D_b, D'_b`.

On the `{D, D'}` subblock, the coupling matrix of `c W_1 + c' W'_1` has real determinant `-(3 c^2 + c'^2) < 0` for every nonzero `(c, c')`. Consequently no rank-1 tensor in `(A_1 (x) A_2)_R` and no decoupled-`a` sum `bigoplus_a E_a (x) K_a` can realize a nonzero component along `W_1` or `W_2`.

We then tested 2D intersecting null-cone grids on `A_a`. Because horizontal planes `a_0 = const` contain no null-cone rays (`c_0^2 = c_1^2 + 3 c_2^2`), every 2D intersecting null-cone grid `a_0 + K u_1 + K u_2` lies in a non-horizontal `K`-plane `c_0 a_0 + c_1 a_1 + c_2 a_2 = c` with `(c_1, c_2) != (0, 0)`. Once `ch_0 = 0` and `L_a = 0`, the linear relation `c_1 D_a + c_2 D'_a = 0` caps the `(D_a, D'_a)` span at rank `1` at each real place. Over `F_{P_2}` (`P_2 = 1000000009`), we confirmed this bound explicitly on two 36-point 2D null-cone grids and a 64-point 3D positive control.

| `A_a` support geometry | Points | `rk21` | `null21` | `rk_v1` | `rk_v2` | `rk_D_Dp_v1v2` | Can realize `W_1, W_2` |
|---|---:|---:|---:|---:|---:|---:|---|
| 2D grid `(1,1,0), (1,-1,0)` | 36 | 14 | 22 | 1 | 1 | 2 | False |
| 2D grid `(1,1,0), (2,1,1)` | 36 | 14 | 22 | 1 | 1 | 2 | False |
| 3D 3-ray web `(1,1,0), (1,-1,0), (2,1,1)` (control) | 64 | 21 | 43 | 2 | 2 | 4 | True |

Therefore no `(2, 4)` complex supported on a 2D intersecting null-cone grid on `A_a` can realize `ch(K) = c(W_1 + W_2)` for any `m >= 2`. A 3D multi-ray null-cone web of at least 3 rays on `A_a` is mandatory.

We also verified universal 3D null-cone Hermitian duality over exact `Q(sqrt(-3))` across five `K`-rational null-cone rays `(1, 1, 0)`, `(1, -1, 0)`, `(2, 1, 1)`, `(2, -1, 1)`, and `(7, 1, 4)`. On every null-cone ray, `N_{k_{14}}(F_a(u))` and `N_{k_{23}}(F_a(u))` are proportional (`v_{14} ^ v_{23} = 0`) and strictly Hermitian-orthogonal to the exact null kernel `k_null = (c_1 - sqrt(-3) c_2, -c_0)`. On the planted-fault non-null vector `(2, 1, 0)`, the wedge determinant rises from `0` to `3`.

### 1.2 Single-cycle 6-leaf (2, 4) rigidity and 40-row single-ray support threshold

Along a single null-cone ray `a(t) = a_0 + t u` on `A_a`, the place-`v_2` coordinate `t_2` couples linearly to the 20-row operator `B_mat` on `A_b`, yielding the 40-row linear operator `(1, t_2) (x) B_mat` (`verify_1b`).

1. For a single 6-leaf `(2, 4)` cycle on 5 collinear `A_b` slopes `b_j = (j, 2j, 0)` (`j = 0 to 4`) with one repeated slope `b_0` separated by `t_2`, the anisotropic model `d = 68` has full rank `12/12` (`null = 0`). On the exact same 6 leaves, the planted split positive control `d = 4` (where `(j, 2j, 0)` lies on the split null cone `4 d_0^2 - d_1^2 = 0`) drops to rank `10/12` (`null = 2`).
2. For generic 3D `K`-points on `A_b` (`d = 68`), the 40-row operator `(1, t_2) (x) B_mat` stays full rank `2 N_b` (`null = 0`) for every `N_b <= 20` (`rk = 40/40` at `N_b = 20`) and first unlocks at `N_b = 21` (`rk = 40/42`, `null = 2`; `rk = 40/44`, `null = 4` at `N_b = 22`).

### 1.3 3D catalyst ranks, cohomological degree parity, and 20 x 20 coupled witness

Extending Wave 2e's horizontal `pts16` (`d_0 = 0`) by the four off-plane catalyst slopes `cats4 = {(-10,0,0), (-5,0,0), (5,0,0), (10,0,0)}` produces the 20-slope set `pts20` (`verify_1c`). The 20-row `B_mat` rank counts at `d = 68` show where genuine 3D catalyst kernel directions appear.

| `A_b` slope set (`d = 68`) | Rows | Cols | Rank | Nullity |
|---|---:|---:|---:|---:|
| `pts16` (`d_0 = 0`) | 16 | 32 | 16 | 16 |
| `pts16 + {(10,0,0)}` | 20 | 34 | 18 | 16 |
| `pts20 = pts16 U cats4` | 20 | 40 | 20 | 20 |
| Single 5-slope catalyst chain `{c_0, c_1, p_0, c_3, c_4}` | 16 | 10 | 10 | 0 |
| Generic 3D `K`-points (`N_b = 10`) | 20 | 20 | 20 | 0 |
| Generic 3D `K`-points (`N_b = 11`) | 20 | 22 | 20 | 2 |

Adding a single catalyst `(10, 0, 0)` adds 2 columns and 2 independent rows, giving zero new `B_mat` kernel. Adding all four off-plane catalysts (`pts20`) adds 4 genuine 3D kernel dimensions (`null = 20`), while every isolated 5-slope catalyst chain remains rigid (`rk = 10/10`, `null = 0`).

Computing the exact cohomology index `q_b` (and `q_a`) on `pts20` reveals a strict parity rule.
- Every arrow `pts16 -> pts16` has `q_b = 2` on `A_b` and `q_a = 2` on `A_a`.
- Every arrow `pts16 -> (+10, 0, 0)` has `q_b = 0` (`Ext^0`, ample), while the reverse `(+10, 0, 0) -> pts16` has `q_b = 4` (`Ext^4`).
- Every arrow `cat -> cat` has `q_b in {0, 4}`.
- Therefore every arrow between distinct vertices of `pts20 x pts20` has even Dolbeault form degree `q = q_a + q_b in {0, 2, 4, 6}`, forcing an odd cohomological degree shift `r_j - r_i = 1 - q in {+1, -1, -3, -5}`.
- Introducing an indefinite mixed-place 3D slope `b_odd = (1 + sqrt(2), 10, 0)` (positive `det_b` at `v_1`, negative `det_b` at `v_2`) unlocks `q_b = 1` on `pts16 -> b_odd`, restoring even cohomological shift `0` (`Ext^1` extensions).

On `pts20 x pts20`, we extended Wave 2e's `R_int` (`ch = 96(W_1 + W_2)`) to a `20 x 20` coupled catalyst matrix `R20` with virtual rank `0` on the four catalyst rows and columns. We constructed an explicit nonnegative `m = 5` layer decomposition `L_0, ..., L_4 >= 0` with `sum_{r=0}^4 (-1)^r L_r = R20` carrying rank `10` on each `(i, cat_j)` in layers `1` and `2`, and verified `A20 * X_{k_{23}} * B20^T = 0` and `A20 * X_{k_{14}} * B20^T = 0` (`0` nonzero entries on both). Planting a single `+1` fault on the catalyst entry `(0, 19)` raises both matrices from `0` to `72` nonzero entries.

### 1.4 Exact Bargmann-Fock Hodge decomposition and the 3D pairing invariant Phi_{3D}

Solving the diagonal equation `A_mat X B_mat^T = 0` cancels `omega_diag(kappa)`. To lift `(K, dbar_0 + delta)` to first order along `kappa in {k_{23}, k_{14}}` at `v_1` and `v_2`, one must also solve the strictly lower-triangular equation `L_kappa(delta) + dbar_0(Theta) + [delta, Theta] = 0`.

On `A_a x A_b` with flat `(2, 0)` curvature (`[nabla_{z_a}, nabla_{z_b}] = 0`), the exact Kodaira-Spencer operator is `L_kappa = c_b dbar{z}_a ^ nabla_{z_b} + c_a dbar{z}_b ^ nabla_{z_a}`, where `(c_a, c_b) = (1, 1)` for `k_{23}` and `(c_a, c_b) = (1/68, 1)` for `k_{14}`. Because `{dbar_0^*, L_kappa} = -(c_a + c_b) nabla_{z_a} nabla_{z_b}`, the two terms add rather than cancel. In an exact rational Fock-space calculation (`verify_1d`), every harmonic ground-state arrow `psi_0` on a bundle with positive diagonal curvatures `(l_a, l_b)` satisfies the exact Hodge decomposition

`L_kappa(psi_0) = -dbar_0(Theta_ex) + dbar_0^*(Phi_coex)`

with

- `Theta_ex = ((c_a + c_b) l_a l_b / (l_a + l_b)) |1, 1, 0, 0>` (`im(dbar_0)` potential),
- `Phi_coex = ((c_b l_b - c_a l_a) / (l_a + l_b)) |0, 0, 1, 1>` (`im(dbar_0^*)` remainder satisfying `dbar_0(L_kappa(psi_0)) = (c_b l_b - c_a l_a) dbar{z}_a ^ dbar{z}_b`).

Verified rational checkpoints include `c_ex = 15/4, phi_coex = 1/4` for `k_{23}` at `(3, 5)`, `c_ex = 1035/544, phi_coex = 337/544` for `k_{14}` at `(3, 5)`, `c_ex = 0, phi_coex = 1` on a pure non-diagonal leaf `(0, 5)`, and `c_ex = 5/68 != 0, phi_coex = 0` on the omega-matched diagonal leaf `(5, 5/68)` where `dbar_0(L_{k_{14}}(psi_0)) = 0` yet `Theta_ex` remains nonzero.

When two harmonic theta sections `delta_{10}` (curvatures `a_1, b_1`, centers `c_{1,a}, c_{1,b}`) and `delta_{21}` (curvatures `a_2, b_2`, centers `c_{2,a}, c_{2,b}`) compose in a twisted complex, the commutator `[delta, Theta_ex]_{20} = delta_{21} Theta_{ex, 10} - Theta_{ex, 21} delta_{10}` has exact harmonic projection `Phi_{3D}(a_1, b_1; a_2, b_2) * Pi_{harm}(delta_{21} delta_{10})`, where

`Phi_{3D}(a_1, b_1; a_2, b_2) = (c_a + c_b) * (a_1 a_2 / (a_1 + a_2)) * (b_1 b_2 / (b_1 + b_2)) * (1 / (a_1 + b_1) - 1 / (a_2 + b_2)) * (bar{c}_{1,a} - bar{c}_{2,a}) * (bar{c}_{1,b} - bar{c}_{2,b})`.

Independent 2D Gaussian quadrature confirms both 1D derivative projection factors to `1.96e-9` and `6.23e-12`. On a `delta^2 = 0` diamond (`delta_{21} delta_{10} + delta_{21'} delta_{1'0} = 0`), the total harmonic obstruction on block `(2, 0)` equals `(Phi_{3D}(path 1) - Phi_{3D}(path 2)) * Pi_{harm}(delta_{21} delta_{10})`.

- On positive control 1, the commuting external-product diamond `(7, 0) + (0, 4)` versus `(0, 4) + (7, 0)` gives `Phi_{3D} = 0` on both paths (`|obs| = 0.0`).
- On positive control 2, the midpoint-bisected diagonal diamond `a_1 = a_2 = 3.5, b_1 = b_2 = 2.0` gives `1 / (a_1 + b_1) - 1 / (a_2 + b_2) = 0` (`|obs| = 0.0`).
- On the coupled diagonal-plus-catalyst diamond, path 1 `(2, 3) + (5, 1)` versus path 2 `(7, 0) + (0, 4)` gives a strictly nonzero `Phi_{3D}` on both normal operators (`|obs_{k_{23}}| = 0.03846546` and `|obs_{k_{14}}| = 0.01951557`).

This isolates the exact 3D non-coplanar cohomological pairing obstruction. Any strictly lower-triangular `m = 5` or `m = 6` twisted complex realizing `ch(K) = c(W_1 + W_2)` must contain non-commuting diagonal leaves coupled to catalyst paths, and unless every diamond balances `Phi_{3D}` across all four normal eigenlines (`k_{23}, k_{14}` at `v_1, v_2`), `L_kappa(delta)` generates a nonzero harmonic `H^{0, q+1}` obstruction even when `delta^2 = 0` and `A_mat X B_mat^T = 0` both hold.

---

## Frontier 2: Full H_{136} higher-rank b^2 = 0 cycles and the Plucker-Bogomolov wall

### 2.1 Zero-cross-term 4-irrep master formula and sharp rank-q threshold

In Chart 2 (`eps = J_2 (x) I_8` on `C^2 (x) C^8`, `C_1..C_5 = XII, HII, JJI, JXJ, JHJ`, commutants `Q_1..Q_3 = IIJ, IJX, IJH`), the 136-dimensional hyperholomorphic curvature space `H_{136}` splits into four orthogonal `Spin(7) x SO(3)` irreps (`verify_2a`).

- `V_7` (dim 7) is spanned by `H_2 (x) {C_1..C_5}`, `X_2 (x) I_8`, and `i J_2 (x) I_8`.
- `V_{21}` (dim 21) is spanned by `H_2 (x) I_8`, `X_2 (x) {C_1..C_5}`, `i J_2 (x) {C_1..C_5}`, and `i I_2 (x) {[C_a, C_b]/2}`.
- `V_1 (x) 3` (dim 3) is spanned by `i I_2 (x) {Q_1, Q_2, Q_3}`.
- `V_{35} (x) 3` (dim 105) is the orthogonal complement.

Because the Casimir operator `Phi(X) = sum_{a=0}^6 gamma_a X gamma_a` acts with distinct eigenvalues `(+5, -3, -7, +1)` on `(V_7, V_{21}, V_1, V_{35})`, the trace vector `tau(-Lambda^2 M)` on `(1, 21, 63, 35)` has zero cross-terms and obeys the exact master formula

`8 tau(-Lambda^2 M) = k_7 (1, -15, 27, -5) + k_{21} (1, 9, 3, -5) + s_1 (1, -7, -21, 35) + s_{35} (1, 1, 3, 3)`,

where `N = k_7 + k_{21} + s_1 + s_{35} = (1/2) ||M||_F^2 = 8 tau_0`. On `SYMMETRIC.md`'s 36 weighted words (`3` on `{I, C_1..C_5}`, `1` on the other 30), the norms equal `(120, 24, 0, 240)` and give `tau = (48, -168, 504, 0)` (`cos^2_Z = 1`).

Solving `tau = c * (2, -7, 21, 0)` shows that hitting `tau(Z)` is equivalent to `k_7 / N = 5/16 + s_1 / N >= 5/16 = 0.3125` and `(k_7 + k_{21}) / N = 3/8 + 4 s_1 / N >= 3/8`. For any `M in H_{136}` of complex rank at most `2q` (quaternionic rank `q in {1..8}`), Cauchy-Schwarz against the orthogonal `V_7` generators proves the sharp bound `k_7 / N <= q / 8`, attained identically for each `q = 1 to 8` by `H_2 (x) A_q` aligned with `C_2 = HII`.

- Because slope-normalized `ch_2 / rk` is additive under tensor products of zero-`c_1` bundles, every `q = 2` bundle and every tensor product of `q = 2` bundles satisfies `k_7 / N <= 2/8 = 1/4 < 5/16`.
- Solving the exact KKT problem over `{k_7 / N <= 1/4, k_{21}, s_1, s_{35} >= 0}` gives the universal global `q = 2` ceiling `cos^2_Z <= 217/220 = 0.98636364` at `(k_7, k_{21}, s_1, s_{35}) / N = (1/4, 1/28, 0, 5/7)` (`tau / tau_0 = (1, -19/7, 9, 5/7)`), and `cos^2_Z <= 63/64 = 0.984375` on the `tau_3 = tau_0` slice `(1, -3, 9, 1)`.
- Quaternionic rank `q = 3` (`k_7 / N <= 3/8 > 5/16`) is therefore the exact sharp rank threshold where `cos^2_Z = 1` first becomes algebraically possible.

### 2.2 Unimodular coupled g-cube impossibility (g >= 3)

On `E_i^g x E_i^g`, a unimodular rank-1-step coupled `g`-cube with `0 / delta` torsion labels requires every coupled pair `(i, j)` to satisfy `A_{ij} A_{ji} = 2` with `A_{ij} in {1+i, 1-i, -1+i, -1-i}`. Any 2-edge 3-vertex induced subgraph has determinant `-3` (not a Gaussian unit), forcing connected components to be cliques `K_r`. On any clique `K_r` with `r >= 3`, face-closing Menelaus compatibility requires `A_{01} A_{12} A_{20} = A_{02} A_{21} A_{10}`, hence `(A_{01} A_{12} A_{20})^2 = 2^3 = 8 = i(1 + i)^6`. Because `8` is not a square in `Z[i]`, zero unimodular coupled `g`-cubes exist for `g >= 3`. An exhaustive check over all `4^6 = 4096` `K_4` assignments (`verify_2b`) confirms `384` unimodular matrices and `0` Menelaus-compatible solutions, while the `g = 2` positive control (`37_cycle.json`) reproduces `cos^2_Z = 1029/1168 = 0.880993` (`tau / tau_0 = [1, -1, 7, 1]`, `norms / N = [1/6, 1/12, 0, 3/4]`).

### 2.3 Odd-norm multiplicity lifting and the Universal Plucker-Bogomolov Negativity Theorem

To bypass the unimodular wall, we use odd-norm determinants (`det` coprime to `1 + i`) and lift vertex spaces to `V_u = C^{m_u}` indexed by torsion subgroups `E[d]` whose components separate the parallel hyperplanes of `a_e (v_e \cdot x) = 0` (`verify_2c`).

1. The new irreducible `b^2 = 0` `(1, 5, 1, 1)` 4-cycle on `E_i^2 x E_i^2` uses `v_0 = (1, 0), v_1 = (0, 1), v_2 = (1, 1 + i), v_3 = (1 + i, 1)`, weights `a = [-(1 - 2i), 1 - 2i, 1, -1]`, and `V_1 = C^{E[1-2i]}` (rank 8 total). Checking all `10,000` points of `E[10]^2` gives `hits = (5, 5)` and `errors = 0`, while shifting edge `3 -> 0` by `delta = (5, 5)` plants `10` errors.
2. The new positive-definite `b^2 = 0` `(25, 9, 1, 9)` 4-cycle on `E_i^2 x E_i^2` uses `v_0 = (1, 0), v_1 = (2, 3), v_2 = (3, 2), v_3 = (0, 1)` (`(a, b) = (3, 2)`), scaled by `3` so `S_2 - S_0 = 3 * [[9, 6], [6, 9]]` is strictly positive definite (`det([[9, 6], [6, 9]]) = +45 > 0`). Checking all `225` points of `(Z/15Z)^2` gives `hits_02 = 45`, `hits_13 = 45`, and `errors = 0`, while dropping `m_1` to `1` plants `30` errors.

Despite `det(S_2 - S_0) = +45 > 0` on `(25, 9, 1, 9)`, the weighted `Lambda^2` discriminant evaluates to `25 * 1 * (+45) + 9 * 9 * (-25) = -900 < 0`. We proved that this sign flip is universal (`Universal Plucker-Bogomolov Negativity Theorem`). For any 4-cycle `(u_0, u_1, u_2, u_3)` with pairwise determinants `D_{ij} = det(u_i, u_j)`, set `X = D_{01} D_{23}`, `Y = D_{03} D_{12}`, and `Z = D_{02} D_{13}`. Plucker's identity gives `X + Y = Z`, Vandermonde elimination gives `det(S_2 - S_0) = -X^2 Y Z` and `det(S_3 - S_1) = -X Y^2 Z`, and the exact `b^2 = 0` intersection-multiplicity balance `m_0 m_2 / (m_1 m_3) = |Y|^2 / |X|^2` forces the real weighted `Lambda^2` discriminant to equal

`m_0 m_2 det(S_2 - S_0) + m_1 m_3 det(S_3 - S_1) = -X^2 Y^2 Z (X + Y) = -X^2 Y^2 Z^2 < 0`.

We verified these exact identities across 50 random real and 50 random complex Gaussian 4-cycles.

### 2.4 All-g exact Gaussian coupled g-cubes and the first irreducible q = 3 b^2 = 0 3-cube

For every dimension `g >= 2` and every Gaussian parameter `p in (1 + i) Z[i]`, the recursive slopes `c_0 = 0`, `c_w = p / (1 - (w - 1) p)` (`w = 1 to g - 1`), edge vectors `v_{b, k} = e_k + c_{|b|} sum_{j in b} e_j`, and weights `a_{g-1} = 1`, `a_w = a_{w+1} (1 - c_{w+1}^2)` close all `g(g - 1) 2^{g-3}` 2-faces identically over `Q(i)` with every corner determinant odd (`verify_2d`, checked for `g = 2 to 5` at `p = 1 + i` with `1, 6, 24, 80` faces and `g = 2 to 4` at `p = 2, -2`).

At `g = 3, p = 1 + i`, the weights are integral Gaussian integers `a = (5, 1 + 2i, 1)` with `a_0 = d_1 d_2 = (1 - 2i)(1 + 2i)` and `a_1 = d_2 = 1 + 2i`. Lifting vertex spaces to `V_{000} = C^{125}`, `V_{100} = V_{010} = V_{001} = C^5` (indexed by `E[1 + 2i]`), and `V_{110} = V_{101} = V_{011} = V_{111} = C^1` yields an explicit irreducible `q = 3` (`g = 3`), rank-144 `b^2 = 0` coupled Mukai-Poincare 3-cube on `E_i^3 x E_i^3`. Testing all `25^3 = 15,625` points of `E[5]^3` across all 12 opposite vertex pairs returns `total_errors = 0` (`hits = 3125` on the 3 pairs `100-010, 100-001, 010-001` and `125` on the other 9 pairs). Flipping the torsion sign on edge `y10` plants `200` errors on pair `110-101`.

We also solved the `g = 3, p = -2` coupled 3-cube over `(Z/15Z)^3` (`675` consistent triples, exact `b^2 = 0` multiplicities `(675^2, 25, 25, 25, 9, 9, 9, 1)`) and exhaustively classified all closed 3-cubes in `{+-1 +- i}^6` with `p = 1 + i`, finding `256` exact solutions including `24` minimal-norm `(1, 1, 1, 1, 5, 5)` 3-cubes with 6-face multiplicity profile `(125, 125, 5, 5, 5, 5, 1, 1)`.

### 2.5 Exact H_{136} dichotomy and diagnostic conclusion

Evaluating all verified `b^2 = 0` bundles, their exact `Sp(2g, Z[i])` Fourier-Mukai semi-homogeneous transforms (`S'_k = -(S_k + D)^{-1}`, exact rank `r_k = m_k |det_C(S_k + D)|^2`), and planted-fault non-`b^2 = 0` weightings in `H_{136}` (`verify_2e`) exposes a sharp dichotomy.

| Family and weighting | Valid `b^2 = 0` | `max cos^2_Z` | `min tau_3 / tau_0` | Status |
|---|---|---:|---:|---|
| `CYCLE.md` `(1, 1, 1, 1)` (`g = 2`) | Yes | `0.880993` (`1029/1168`) | `1.000000` | Locked at `tau_3 >= tau_0` |
| `CYCLE.md` FM `D = I`, true ranks `[37, 5, 13, 29]` | Yes | `0.798350` | `1.000592` | Locked at `tau_3 >= tau_0` |
| New `(1, 5, 1, 1)` 4-cycle (`g = 2`) | Yes | `0.835855` (`2541/3040`) | `1.000000` | Locked at `tau_3 >= tau_0` |
| New `q = 3` 3-cube `p = 1 + i`, true `(125, 5, 5, 5, 1, 1, 1, 1)` | Yes | `0.798411` | `1.000467` | Locked at `tau_3 >= tau_0` |
| New `q = 3` 3-cube FM `lam = 1`, true ranks (sum `1845`) | Yes | `0.759450` | `1.001496` | Locked at `tau_3 >= tau_0` |
| New `q = 3` 3-cube `p = -2`, true `(675^2, 25, 25, 25, 9, 9, 9, 1)` | Yes | `0.776393` | `1.000000` | Locked at `tau_3 >= tau_0` |
| `g = 3, p = +2` uniform `[1]*8` (planted fault) | No | `0.924296` (`525/568`) | `1.000000` | Beats `1029/1168` |
| `g = 3, p = -2` uniform `[1]*8` (planted fault) | No | `0.789649` | `0.700000` | Breaks `tau_3 < tau_0` |
| `g = 4, p = -2` uniform `[1]*16` (planted fault) | No | `0.817376` | `0.453789` | Breaks `tau_3 < tau_0` |
| `g = 6, p = -4` uniform `[1]*64` (planted fault) | No | `0.834572` | `0.277921` | Breaks `tau_3 < tau_0` |
| Wrong-rank FM of 3-cube `p = 1 + i`, `lam = 1` (planted fault) | No | `0.334992` | `0.257632` | Breaks `tau_3 < tau_0` |
| Single unconstrained `q = 2` matrix `S = I_2` (control) | N/A | `0.350000` | `-5.000000` | Proves `H_{136}` has no wall |

The ambient curvature space `H_{136}` permits `tau_3 / tau_0 = -5.0` even at `q = 2`. The `tau_3 >= tau_0` (`(k_7 + k_{21}) / N <= 1/4`) barrier is enforced specifically by the `b^2 = 0` intersection-multiplicity law on rank-1-step Mukai-Poincare graph quivers. Reaching `tau(Z) = 24 * (2, -7, 21, 0)` on `E_i^{16}` requires moving beyond rank-1-step semi-homogeneous graph quivers (for example, to non-abelian monad, ADHM, or non-semi-homogeneous instanton deformations at `q >= 3` whose curvature covariance is not governed by multiplicity-balanced rank-1 faces).

## Verification and reproducibility

Run the standalone verifier from the repository root.

```bash
python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2f_catalyst_and_h136_cubes.py
```

The command exits with code `0` and writes `challenges/track2_nonsplit_eightfold_complex/receipts/wave2f_t4f_receipt.json`.
