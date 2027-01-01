# Wave 2d Thread 4d: 8D subtorus-annihilator systems for the single ray M_* and m = 5 non-split eightfold Massey complexes

Thread: Wave 2d Thread 4d (`poofeth/hodge2026`)
Verifier: `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py` (`exit 0`, pure Python stdlib, `5 / 5` suites passed in `7.41s`)
Receipt: `challenges/track2_nonsplit_eightfold_complex/receipts/wave2d_t4d_receipt.json`

## Executive summary

This report resolves two frontier questions for `poofeth/hodge2026` using exact arithmetic over `Q`, `Q(sqrt(-3))`, `K = Q(zeta_7)^+(sqrt(-7))`, and dual large-prime modular elimination (`p_1 = 10^9 + 7`, `p_2 = 10^9 + 9`), backed by positive and planted-fault controls in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`.

For Problem 1, we tested whether an 8D rational subtorus-annihilator flag system `U subset R^8` (on `B_8`, `D_8`, or `E_8`) admits a single complex arrow matrix `B_*` solving `B_*^2 = 0` on distinct endpoints and returning diagonal curvature `M_* T_U + T_U M_*` for the rank-4 nilpotent single ray `M_* = sum_{j=1}^5 a_j C_j` of `RAY.md`. Three exact theorems close every standard single-shell and Weyl-screen 8D rational system for all multiplicities `m_U >= 1` and all complex matrices `B_*`:

1. Theorem 1.1 proves that `Q`-independence of `a_1, ..., a_5` (`det = -448`) collapses the single-ray curvature equation on any rational flag system in `R^8` back to the full five-direction linear problem for `C_1, ..., C_5`. Combining `Q`-independence with the quaternionic Hopf identity `sum_{j=1}^5 (v^t C_j v)^2 = ||v||^4` proves that `v^t M_* v != 0` for every nonzero `v in Q^8`, so `rank(M_*) = 4` produces zero rational isotropic lines. Every nonempty rational system must contain `{0}` and `R^8`, span all dimensions `0` through `8`, obey exact level-0 rank conservation `sum_{dim W = 1} R_W = 40 R_0`, and force every `dim = 1` returning product `X_W = B_{0,W} B_{W,0}` to be a scaled rank-`m_W` idempotent.
2. Theorem 1.2 proves that all three 8D Weyl reflection screens collapse completely to the empty poset: `W(B_8)` drops as `[32400, 264, 2, 0]`, `W(D_8)` drops as `[17040, 104, 0]`, and `W(E_8)` drops from `3,780` `A_1^2` involutions to `180` quaternionic planes at step 1 and then to `0 / 120` `A_1` root lines at step 2.
3. Theorem 1.3 (Associative Sandwich Annihilation) proves that multiplying the `{0}` returning curvature equation on the left and right by `dim = 1` idempotents `X_{W_0}` and `X_{W_2}` annihilates `X_{W_0} X_{W_2}` whenever `M_*` lies outside the span of the common valid neighbor projectors `P_{W'}`. This closes `D_8_56`, `D_8_64`, `D_8_192`, `E_8_120` (all `3,540` unordered valid distinct pairs killed in one round), `E_8_240` (all `9,540` valid pairs killed in one round), `E_8_n4_mixed` (`960` mixed norm-4 lines), and `E_8_1080` (all `1,080` norm-4 lines) for every choice of multiplicities `m_U >= 1` and every complex matrix `B_*`. The positive control on `D_4` from `FIVEPLANE.md` has `0 / 9` pairs killed. On `E_8_120`, the exact closure threshold jumps from `271 / 295` pairs killed at `k = 3` active axes (`5 / 7` directions) to `295 / 295` at `k = 4` (`6 / 7`) and `k = 5` (`7 / 7`, including `M_*`). Only the mixed-shell system `E_8_1200` (`120` norm-2 plus `1,080` norm-4 lines, `91,300` valid 2-planes) survives two-step sandwiching, subject to `3,780` index-2 unsaturated diamonds at `dim = 1`, an index-2 diamond from `dim = 3` to `dim = 4` (`A_1^3 + A_1^3 -> D_4`), and a uniform-multiplicity floor `m_0 >= 444`.

For Problem 2, we tested whether `m = 5` strictly triangular semi-homogeneous twisted complexes on the non-split `Q(sqrt(2), sqrt(-3))` Weil eightfold (`8 * w42_d68`) solve the normal Maurer-Cartan obstruction off `M_4` or hit a general all-`m` Sylvester-Weyl and Kunneth obstruction. Four exact theorems resolve both halves of the question:

1. Theorem 2.1 proves exact Sylvester-Weyl separation at `m = 5`. Any closed cycle of length `r <= 5` hitting Kunneth bidegree `(1, 1)` varies either `mu_a` or `mu_b` alone, because varying both requires `2 + 4 = 6 > 5` edges. Simultaneous cross-`mu_a` and cross-`mu_b` cycles first unlock at `m = 6` in bidegree `(2, 4)`.
2. Theorem 2.2 proves that pure Sylvester-Weyl, Kunneth, and diagonal Atiyah-moment invariants produce no general all-`m` obstruction. Over exact `Q(sqrt(-3))`, the operator `N_kappa` on the `25`-dimensional one-place ring `R_a^{(1)} (x) R_b^{(1)}` has exact rank `18` and a `7`-dimensional Weil kernel `A_1`. On the full `625`-dimensional two-place ring `R_a (x) R_b`, the eliminated moment system `(A_mat (x) B_mat)(H(r)) = 0` has exact rank `576 = 625 - 49`, matching the full `49`-dimensional Weil Hodge ring `A_1 (x) A_2`. However, complexes supported solely on Galois-invariant (`Q`-rational) slopes satisfy `ch_2(K)|_{W_1, W_2} = 0` identically, so any non-vanishing complex requires irrational `sqrt(2)` splitting.
3. Theorem 2.3 proves that exact `(f_1 ^ f_2)` decoupling at `(k_{14} = 0, k_{23} = 1)` combines with the anisotropy of `det_b = 68 d_0^2 - (d_1^2 + 3 d_2^2)` to enforce `sum_k b_1^{(k)} v_k = 0` componentwise for every `v in Ker(B_mat)` on every configuration of at most `5` `K`-rational `U_b`-slopes. This kills all four mixed moments `D_a D_b`, `D'_a D_b`, `D_a D'_b`, and `D'_a D'_b`, forcing `ch_2(K)|_{W_1, W_2} = 0` and closing all single-cycle, at-most-5-slope-per-`a`, and Koszul-type `m = 5` complexes off `M_4`. As a planted-fault positive control, switching to the split norm `d = 4 = 2^2` breaks scalar-moment rigidity at just `N_b = 3` points (`rank = 5 / 6`, `null = 1`, `max ||sum b_1 v|| = 3.176418`), whereas `d = 68` on the exact same `3` points has `rank = 6 / 6` and `null = 0`. For `d = 68`, non-scalar `Ker(B_mat)` moments unlock at `N_b = 7` on a `sqrt(2)`-twisted `K`-conic (`rank = 12 / 14`, `null = 2`), `N_b = 9` generic coplanar (`rank = 16 / 18`, `null = 2`), and `N_b = 11` generic 3D (`rank = 20 / 22`, `null = 2`).
4. Theorem 2.4 proves that product Koszul complexes `M_a (x) K_b` cancel the diagonal `(1, 1)` obstruction but fail in the lower-triangular `L_kappa(delta)` slot because `ch_4(K_b) = L^4 != 0` satisfies `N_kappa(L^4) != 0`.

---

## 1. Problem 1: 8D subtorus-annihilator flag systems for the single ray M_*

### 1.1 Setup and exact arithmetic from RAY.md and FIVEPLANE.md

In `docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md` and `challenges/track6_nl_divisor_and_sparse_s9_sp8/fiveplane_receipts/28_singleray.json`, the hyperbolic Ax-Lindemann reduction reduces all `7 / 7` `Spin(2, 7)` directions to solving `b_*^2 = -o_{A_*}` over `C` on one fixed Gaussian algebraic bundle `E` with `c_1 = 0` and `ch_2 = c Z + c_0 theta^2` (`c != 0`) along the single `Q(i)`-independent null-quadric ray `A_* = delta g_0 + sqrt(2) g_1 + sum_{j=1}^5 a_j g_{j+1}` over the degree-6 number field `K = Q(alpha, delta)`, where `alpha^3 + alpha^2 - 2 alpha - 1 = 0` (`alpha = 2 cos(2 pi / 7)`) and `delta^2 = -7`.

The `8 x 8` symmetric matrix `M_* = sum_{j=1}^5 a_j C_j` is built from the five anticommuting involutions `C_1, ..., C_5 = XII, ZII, JJI, JXJ, JZJ` in `M_8(Z)`. Its coefficients `a_1, a_2, a_3` are real in `Q(alpha)` and `a_4, a_5` are purely imaginary in `delta Q(alpha)`. Writing `M_* = R_* + i I_*` with real symmetric matrices `R_* = a_1 C_1 + a_2 C_2 + a_3 C_3` and `I_* = (a_4 / i) C_4 + (a_5 / i) C_5`, exact integer arithmetic in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py` confirms:

- The six-element integral basis `(delta, a_1, ..., a_5)` has exact Bareiss determinant `-448`, matching `challenges/track6_nl_divisor_and_sparse_s9_sp8/fiveplane_receipts/28_singleray.json` bit for bit.
- The squares satisfy `a_1^2 + a_2^2 + a_3^2 = 91` and `a_4^2 + a_5^2 = -91`, so `R_*^2 = 91 I_8`, `I_*^2 = 91 I_8`, `{R_*, I_*} = 0`, `M_*^2 = 0`, and `rank(M_*) = 4`.
- In the planted-fault negative control replacing `a_5` with `a_1`, the determinant drops from `-448` to `0`.

In `docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md`, a subtorus-annihilator flag system on an integral lattice `Lambda subset R^n` assigns to each primitive rational subspace `U subset R^n` a Poincare-transformed semi-homogeneous bundle `E_U = O_{A_U} (x) O_{hat{A}_{U^perp}}` of multiplicity `m_U >= 1`, with symmetric reflection `T_U = 2 P_U - I_n` (`P_U` is the orthogonal projector onto `U`). Adjacent vertices `e = (U subset W)` with `dim W - dim U = 1` support an `Ext^1` space with exact edge projector `P_e = P_W - P_U = u_e u_e^t`, where `u_e` is the unit normal to `U` inside `W`. For a single complex arrow matrix `B_*` with blocks `B_{W, U} in Hom(C^{m_U}, C^{m_W})` and `B_{U, W} in Hom(C^{m_W}, C^{m_U})`, the Maurer-Cartan equations at level `U` decompose into:

1. Off-diagonal `B_*^2 = 0` on distinct endpoints `(U, U')`. For a diamond `(U subset W_1, W_2 subset H)` where `W_1 + W_2 = H` and `W_1 cap W_2 = U`, the two paths contribute to `Ext^2(E_U, E_H)` if and only if the diamond is saturated (`[Lambda_H : Lambda_{W_1} + Lambda_{W_2}] = 1`). Whenever `W_1 + W_2` is missing from the poset or has lattice index `> 1`, the returning two-step product through `U` has no compensating top path and must vanish identically (`B_{W_2, U} B_{U, W_1} = 0`).
2. Diagonal returning curvature at every vertex `U` with twist parameters `a_1, a_2` (from tensoring by `a_1 I` on `A` and `a_2 I` on `hat{A}`):
   `sum_{W > U} (B_{U, W} B_{W, U}) (x) (r_{U, W} P_{U, W} / a_2) = (u / 2) I_{m_U} (x) (I - P_U) M_* (I - P_U)`
   and
   `sum_{V < U} (B_{U, V} B_{V, U}) (x) (P_{V, U} / (a_1 r_{V, U})) = (u / 2) I_{m_U} (x) P_U M_* P_U`,
   where `u != 0` is a common nonzero scale and `r_{U, W} = d_W / d_U` is the rational edge weight determined by the sublattice Gram determinants `d_U = det(Lambda_U)`.

### 1.2 Theorem 1.1 (Q-independence collapse, zero rational isotropic lines, 40:1 conservation, and idempotent rigidity)

Theorem 1.1 (`[T2]`, verified in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`). Let `Lambda subset R^8` be an integral lattice and let `S` be any nonempty finite collection of primitive rational subspaces `U subset R^8` admitting a complex arrow matrix `B_*` that solves the returning curvature equations for `M_*`. Then:

1. Zero rational isotropic points hold everywhere because `ker(M_*) cap R^8 = {0}` and `v^t M_* v != 0` for every nonzero `v in Q^8`. Specifically, `v^t M_* v = 0` splits by `Q`-independence of `a_1, ..., a_5` into `v^t C_j v = 0` for all `j = 1, ..., 5`, which contradicts the exact quaternionic Hopf identity `sum_{j=1}^5 (v^t C_j v)^2 = ||v||^4 > 0`. Across all `1,200` `E_8` norm-2 and norm-4 lines, `min |v^t M_* v| / ||v||^2 = 0.621135`. Consequently `P_U M_* P_U != 0` for every `dim U >= 1` and `(I - P_U) M_* (I - P_U) != 0` for every `dim U <= 7`.
2. Universal endpoint necessity forces `S` to contain both `{0}` (`dim = 0`) and `R^8` (`dim = 8`) and at least one subspace in every dimension `0, 1, ..., 8`.
3. Exact five-direction linear equivalence follows because `P_U Sym_8 P_U` and `(I - P_U) Sym_8 (I - P_U)` are orthogonal, every edge projector `P_e` is rational, and `a_1, ..., a_5` are `Q`-linearly independent. Therefore `P_U M_* P_U in span_C{P_e : e down from U}` holds if and only if `P_U C_j P_U in span_Q{P_e : e down from U}` holds simultaneously for all five matrices `C_1, ..., C_5`. The same equivalence holds for the upward curvature `(I - P_U) M_* (I - P_U)`.
4. Exact level-by-level conservation establishes the `40:1` rank ratio. Define the per-copy bundle rank `tilde{r}_U = a_1^{dim U} a_2^{8 - dim U} d_U^2 / det(Lambda)` (with `d_U = det(Lambda_U)`) and total vertex rank `R_U = m_U tilde{r}_U`. On every edge `e = (U subset W)` with `r_e = d_W / d_U`, the identity `tilde{r}_W / (a_1 r_e) = tilde{r}_U r_e / a_2` holds identically. Taking traces of the upward equation at level `d` (multiplied by `2 tilde{r}_U`) and the downward equation at level `d + 1` (multiplied by `2 tilde{r}_W`) gives `sum_{dim W = d+1} R_W P_W C_j P_W = sum_{dim U = d} R_U (I - P_U) C_j (I - P_U)` for all `d = 0, ..., 7` and `j = 1, ..., 5`. Taking the inner product of the `d = 0` identity with `C_j` and summing over `j = 1, ..., 5` via `sum_{j=1}^5 (u_W^t C_j u_W)^2 = 1` and `sum_{j=1}^5 tr(C_j^2) = 5 * 8 = 40` proves `sum_{dim W = 1} R_W = 40 R_0` and symmetrically `sum_{dim U = 7} R_U = 40 R_8`.
5. Universal `dim = 1` idempotent rigidity follows because every `dim = 1` line `W in S` has `{0}` as its unique downward neighbor. Its downward returning equation simplifies to `B_{W, 0} B_{0, W} = lambda_W I_{m_W}` with nonzero complex scalar `lambda_W = (u / 2) a_1 r_{0, W} (u_W^t M_* u_W) != 0`. Setting `X_W = B_{0, W} B_{W, 0} in M_{m_0}(C)`, the rescaled operator `Pi_W = X_W / lambda_W` satisfies `Pi_W^2 = Pi_W` and `rank(Pi_W) = m_W`. For any clique of `q` lines `W_1, ..., W_q` whose pairwise products satisfy `X_{W_a} X_{W_b} = 0` (`a != b`), the sum of orthogonal idempotents bounds `sum_{a=1}^q m_{W_a} <= m_0`.

On `D_4` in `FIVEPLANE.md`, the same conservation identity gives `sum_{dim W = 1} R_W = (3 * 4) R_0 = 12 R_0`. Checking `challenges/track6_nl_divisor_and_sparse_s9_sp8/fiveplane_receipts/25_lattice.json` confirms `R_0 = 8`, `sum_{dim 1} R_W = 96 = 12 * 8`, `R_4 = 8`, and `sum_{dim 3} R_U = 96 = 12 * 8`.

In `R^8`, the five matrices `C_1, ..., C_5` and the three quaternionic commutant matrices `Q_1, Q_2, Q_3 = IIJ, IJX, IJZ` all preserve the `E_8` lattice. The `D_8` root system alone is anisotropic under `C_1, ..., C_5`, while adding the `64` half-integer `E_8` lines restores exact isotropy and partitions the `120` `E_8` root lines disjointly into `10` `D_4` root systems (the `+1` and `-1` eigenspaces of `C_1, ..., C_5`, `12` lines each), with `0 / 7,140` unsaturated pairs:

| Line set in `R^8` | Count | Exact `S_j = sum_W (u^t C_j u) P_W = rho_j C_j` ratios `[rho_1, ..., rho_5]` | Isotropic across `C_1, ..., C_5` |
| --- | ---: | --- | --- |
| `D_8` long roots (`D_8_56`) | `56` | `[1, 3, 1, 1, 1]` | No |
| `E_8` half-integer roots (`E_8_half_64`) | `64` | `[2, 0, 2, 2, 2]` | No |
| `E_8` full norm-2 roots (`E_8_120`) | `120` | `[3, 3, 3, 3, 3]` | Yes |

### 1.3 Theorem 1.2 (Complete collapse of W(B_8), W(D_8), and W(E_8) reflection screens)

In `FIVEPLANE.md`, the `48`-vertex `D_4` flag system sits inside the poset of symmetric involutions of `W(D_4)` and survives the linear returning-curvature screen `T_U C_j + C_j T_U in span{P_e}` for `j = 1, 2, 3`. By Theorem 1.1 part 3, the single-ray `M_*` screen on any 8D Weyl reflection poset is identical to the simultaneous `C_1, ..., C_5` screen.

Theorem 1.2 (`[T2]`, verified over `F_{p_1}` and `F_{p_2}` in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`). All three natural 8D Weyl reflection screens under `M_*` (equivalently under `C_1, ..., C_5`) collapse to the empty set:

| Weyl group | Symmetric involutions | Covering edges | Iterative screen survivor counts | Outcome |
| --- | ---: | ---: | --- | --- |
| `W(B_8)` | `32,400` | `207,104` | `[32400, 264, 2, 0]` | Complete collapse to `0` |
| `W(D_8)` | `17,040` | subset of `W(B_8)` | `[17040, 104, 0]` | Complete collapse to `0` |
| `W(E_8)` | `120` `A_1`, `3,780` `A_1^2`, ... | root reflections | `A_1^2`: `3,780 -> 180` `Q`-planes; `A_1`: `120 -> 0` | Complete collapse to `0` |

The `W(E_8)` collapse has a clean geometric proof. Every `dim = 2` involution in `W(E_8)` is a product of reflections along two orthogonal `E_8` roots `v_i perp v_j` (`3,780` pairs total). Its downward screen contains only the two rank-1 projectors `P_{v_i}` and `P_{v_j}`, so `P_H C_k P_H in span{P_{v_i}, P_{v_j}}` holds if and only if `v_i^t C_k v_j = 0` for all `k = 1, ..., 5`. Exact enumeration confirms that `3,600 / 3,780` orthogonal pairs fail this test at step 1, leaving only the `180` quaternionic `Q`-planes lying inside the `10` `D_4` eigenspace blocks. At step 2, every `A_1` root line `v_i` (`120` total) has exactly `3` surviving `Q`-plane upward neighbors, all supported inside the same 4D eigenspace `E_s(C_k)` as `v_i`. Those `3` edge projectors vanish identically on the complementary 4D eigenspace `E_{-s}(C_k)`, so they cannot span `(I - P_{v_i}) C_k (I - P_{v_i})`. Every `A_1` vertex dies at step 2 (`0 / 120` survive), disconnecting `{0}` from the rest of `W(E_8)` and collapsing the entire reflection poset to `0`.

### 1.4 Theorem 1.3 (Associative sandwich annihilation across D_8 and E_8 rational-plane systems)

Weyl reflection screens only include orthogonal `A_1^2` 2-planes and omit `A_2` and higher-angle 2-planes that can have `3` or more downward lines. To test arbitrary rational flag systems in `D_8` and `E_8` including all `A_2` planes, all `Q`-planes, arbitrary multiplicities `m_U >= 1`, and arbitrary complex arrow matrices `B_*`, we introduce the associative sandwich method.

Let `L` be a candidate set of primitive `dim = 1` lines in `Lambda subset R^8`. Call a pair of distinct lines `(W_1, W_2)` valid if two necessary conditions hold:

1. Saturation: the sublattice `Lambda_{W_1} + Lambda_{W_2}` is saturated in `Lambda_{W_1 + W_2}` (lattice index `1`), so a top diamond path can exist in `Ext^2(E_0, E_{W_1 + W_2})`.
2. Downward screen solvability on `H = W_1 + W_2`: either `H` contains at least a third line from `L`, or `H` contains only `W_1` and `W_2` and passes the exact two-line downward screen test `P_H C_k P_H in span_Q{P_{W_1}, P_{W_2}}` for all `k = 1, ..., 5`, which in exact integer arithmetic reads `(||v||^2 ||w||^2 + (v^t w)^2) (v^t C_k w) = (v^t w) (||w||^2 v^t C_k v + ||v||^2 w^t C_k w)`.

Whenever `(W_1, W_2)` is invalid, the off-diagonal condition `(B_*^2)_{W_2, W_1} = 0` forces `B_{W_2, 0} B_{0, W_1} = 0`, which implies `X_{W_2} X_{W_1} = 0` inside `M_{m_0}(C)`. Write `valid(W)` for the set of lines `W' in L` (including `W` itself) that are valid with `W`.

Now start from the `{0}` returning curvature equation in `M_{m_0}(C) (x) Sym_8(C)` (absorbing the common factor `u / 2` into `a_2`):

`sum_{W' in L} X_{W'} (x) (r_{0, W'} P_{W'}) = a_2 I_{m_0} (x) M_*`.

1. Single-sided multiplication on the left by `X_{W_0}` cancels every term `W' not in valid(W_0)`, leaving:
   `sum_{W' in valid(W_0)} (X_{W_0} X_{W'}) (x) (r_{0, W'} P_{W'}) = a_2 X_{W_0} (x) M_*`.
   If `M_* not in span_C{P_{W'} : W' in valid(W_0)}`, choosing a linear functional `phi` on `Sym_8(C)` that vanishes on `{P_{W'} : W' in valid(W_0)}` with `phi(M_*) = 1` gives `0 = a_2 X_{W_0}`, forcing `X_{W_0} = 0`, which contradicts `rank(X_{W_0}) = m_{W_0} >= 1`.
2. Double-sided sandwich multiplication on the left by `X_{W_0}` and on the right by `X_{W_2}` cancels every term `W'` outside the common valid neighborhood `S(W_0, W_2) = valid(W_0) cap valid(W_2)`, leaving:
   `sum_{W' in S(W_0, W_2)} (X_{W_0} X_{W'} X_{W_2}) (x) (r_{0, W'} P_{W'}) = a_2 (X_{W_0} X_{W_2}) (x) M_*`.
   If `M_* not in span_C{P_{W'} : W' in S(W_0, W_2)}`, applying a separating functional `phi` immediately proves `X_{W_0} X_{W_2} = 0`.
3. Iterative closure: every killed pair `(W_0, W_2)` is removed from the live adjacency graph `alive_e` and the single-sided and double-sided tests repeat. If every distinct neighbor `W_2 != W_0` satisfies `X_{W_0} X_{W_2} = 0`, then left multiplication of the `{0}` equation by `X_{W_0}` leaves only the diagonal term `X_{W_0}^2 (x) (r_{0, W_0} P_{W_0}) = a_2 X_{W_0} (x) M_*`. Since `rank(P_{W_0}) = 1` and `rank(M_*) = 4`, this forces `X_{W_0} = 0`, contradicting `m_{W_0} >= 1` and `a_2 I_{m_0} (x) M_* != 0`.

Theorem 1.3 (`[T2]`, verified in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`). By `Q`-independence of `a_1, ..., a_5`, `M_* in span_C{P_{W'} : W' in S}` holds if and only if all five matrices `C_1, ..., C_5` lie in `span_Q{P_{W'} : W' in S}`. Applying associative sandwich annihilation over `F_{p_1}` and `F_{p_2}` establishes the following exact classification across all natural 8D rational line systems, for every choice of vertex multiplicities `m_U >= 1` and every complex arrow matrix `B_*`:

| Candidate system | `dim = 1` lines | Sandwich stage | Kills / valid pairs (or vertices) | Conclusion for `M_*` |
| --- | ---: | --- | --- | --- |
| `D_4` positive control (`FIVEPLANE.md`, `c_1..c_3`) | `12` | Double-sided | `0 / 9` pairs killed | Survives (positive control) |
| `D_8_56` (long roots) | `56` | Single-sided | `56 / 56` vertices killed | Impossible for all `m_U >= 1` |
| `D_8_64` (`56` long + `8` coordinate short) | `64` | Single-sided | `64 / 64` vertices killed | Impossible for all `m_U >= 1` |
| `D_8_192` (`56` long + `8` short + `128` spinor) | `192` | 2-round iterative | `[192, 112] -> [0, 0]` | Impossible for all `m_U >= 1` |
| `E_8_120` (all norm-2 roots, `A_2` + `Q`-planes) | `120` | Double-sided (1 round) | `3,540 / 3,540` unordered pairs killed | Impossible for all `m_U >= 1` |
| `E_8_240` (`120` norm-2 + `120` `D_4`-axis norm-4) | `240` | Double-sided (1 round) | `9,540 / 9,540` unordered pairs killed | Impossible for all `m_U >= 1` |
| `E_8_n4_mixed` (`960` mixed norm-4 lines) | `960` | Double-sided (1 round) | `227 / 227` rep neighbors killed | Impossible for all `m_U >= 1` |
| `E_8_1080` (all `1,080` norm-4 lines) | `1,080` | Double-sided (1 round) | `280 / 280` (axis), `283 / 283` (mixed) | Impossible for all `m_U >= 1` |
| `E_8_1200` (`120` norm-2 + `1,080` norm-4 combined) | `1,200` | Double-sided | Survives (`rk = 36 / 36`) | Exact surviving boundary |

The `E_8_120` system also pinpoints the exact threshold where `Spin(2, 7)` directions break single-shell rational flags. Testing `M = sum_{j=1}^k z_j C_j` with `k` `Q`-independent nonzero coefficients across `5` axis representatives (`295` valid pairs total) gives:

| Active axes `k` | `Spin(2, 7)` directions | `E_8_120` double-sided kills / `295` | Surviving pairs |
| ---: | --- | ---: | ---: |
| `k = 1` | `3 / 7` | `140 / 295` | `155` |
| `k = 2` | `4 / 7` | `223 / 295` | `72` |
| `k = 3` | `5 / 7` (matching `FIVEPLANE.md`) | `271 / 295` | `24` |
| `k = 4` | `6 / 7` | `295 / 295` | `0` |
| `k = 5` | `7 / 7` (including `M_*`) | `295 / 295` | `0` |

This threshold is independent of the nilpotency `M_*^2 = 0`. Any complex matrix `M = sum_{j=1}^5 z_j C_j` with at least `4` `Q`-independent coefficients collapses `E_8_120` in one sandwich round.

### 1.5 Exact surviving boundary: mixed-shell E_8_1200 and non-rational alternatives

Only combining the norm-2 and norm-4 shells simultaneously into `E_8_1200` (`1,200` lines, `91,300` valid 2-planes) avoids two-step sandwich annihilation because the common valid neighborhood of two lines spans all `36` dimensions of `Sym_8`. Even on `E_8_1200`, four exact algebraic walls constrain any candidate solution:

1. At `dim = 1`, `3,780` orthogonal `(4, 4)` pairs are index-2 unsaturated in `E_8`, including the `8`-clique of coordinate norm-4 lines `2 e_0, ..., 2 e_7` where every pair satisfies `(2 e_i + 2 e_j) / 2 in E_8`.
2. From `dim = 3` to `dim = 4`, the standard `D_4` join of two `A_1^3` sublattices has Gram determinants `8` and `8`, intersection determinant `4`, and join determinant `4`, giving squared lattice index `(8 * 8) / (4 * 4) = 4` (index `2`, unsaturated).
3. Level-0 rank conservation on unimodular `E_8` (`det(E_8) = 1`, unit twists `a_1 = a_2 = 1`) assigns `tilde{r}_0 = 1`, `tilde{r}_W = d_W^2 = 2^2 = 4` for every norm-2 line, and `tilde{r}_L = d_L^2 = 4^2 = 16` for every norm-4 line. Therefore `sum_{dim 1} R_W = 40 R_0` reads `4 sum_{W in n2} m_W + 16 sum_{L in n4} m_L = 40 m_0`. Evaluating this at uniform multiplicities `m_W = m_L = 1` gives `4 * 120 + 16 * 1080 = 17,760 = 40 * 444`. Thus any uniform `m_W = 1` solution on `E_8_1200` forces `m_0 >= 444` and `sum_{dim 1} R_W >= 17,760`.
4. More fundamentally, Theorem 1.1 shows why rational subtorus-annihilator flags cannot exploit `rank(M_*) = 4`. Because `M_*` has no rational isotropic subspace (`ker(M_*) cap R^8 = {0}`), every rational projector `P_U` sees the full five-dimensional real and imaginary span `C_1, ..., C_5`. Exploiting `M_*^2 = 0` directly requires objects whose endomorphism and `Ext^1` curvature break out of `Q`-rational projectors, such as `K`-defined complexes or non-abelian rank-`r` Fourier-Mukai bundles on `E_i^{16}` that align with the complex rank-4 kernel `ker(M_*) subset C^8`.

---

## 2. Problem 2: m = 5 non-split eightfold Massey twisted complexes off M_4

### 2.1 Setup on the non-split Q(sqrt(2), sqrt(-3)) Weil eightfold

Following `docs/WAVE2B_MASSEY4_AND_ROW2_MEATAXE_CLOSURE.md` and `docs/WAVE2_NONSPLIT_EIGHTFOLD_AND_MULTIBRANCH_SPIN27.md`, the non-split Weil eightfold `A_0 ~ A_a x A_b` over `F = Q(sqrt(2), sqrt(-3))` (with real subfield `K = Q(sqrt(2))` and places `v_1, v_2`) has CM Hermitian forms `h_a = diag(1, -1)` on `A_a` (dimension `4`) and `h_b = diag(1, -68)` on `A_b` (dimension `4`), where `68` is not in the norm group `N_{F/K}(F^*)`.

At place `v_1`, the holomorphic and antiholomorphic cotangent basis is `(e_1, e_3; f_1, f_3)` on `A_a` and `(e_2, e_4; f_2, f_4)` on `A_b`. The three-dimensional Neron-Severi space on `A_a` at place `v_1` is spanned by `L_a = e_1^f_1 + e_3^f_3`, `D_a = e_1^f_3 + e_3^f_1`, and `D'_a = sqrt(-3)(e_1^f_3 - e_3^f_1)`. On `A_b` at place `v_1`, it is spanned by `L_b = e_2^f_2 + 68 e_4^f_4`, `D_b = e_2^f_4 + e_4^f_2`, and `D'_b = sqrt(-3)(e_2^f_4 - e_4^f_2)`. The squared wedge of a slope `b_1 = d_0 L_b + d_1 D_b + d_2 D'_b` satisfies `b_1^2 = -2 det_b(b_1) vol_b` with `det_b(b_1) = 68 d_0^2 - (d_1^2 + 3 d_2^2)`. Because `68 not in N_{F/K}(F^*)`, the quadratic form `det_b` is strictly anisotropic on `NS(A_b)_K \ {0}`.

Off the split locus `M_4`, the normal Kodaira-Spencer derivation `N_kappa` at place `v_1` is parameterized by `(k_{14}, k_{23})`:

`N_kappa(e_1) = k_{14} f_4`, `N_kappa(e_2) = k_{23} f_3`, `N_kappa(e_3) = k_{23} f_2`, `N_kappa(e_4) = (k_{14} / 68) f_1`.

Exact exterior algebra over `Q(sqrt(-3))` in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py` verifies `N_kappa(L_a + L_b) = 0`, `N_kappa(W_1) = 0`, and `N_kappa(W'_1) = 0` for the two primitive Weil classes `W_1 = 3 D_a D_b - D'_a D'_b` and `W'_1 = D_a D'_b + D'_a D_b`.

### 2.2 Theorem 2.1 (Exact m = 5 Sylvester-Weyl separation)

A strictly triangular semi-homogeneous twisted complex `K` on `A_a x A_b` has components `E_i` indexed by slopes `(a_i, b_i) in NS(A_a)_K x NS(A_b)_K` with signed ranks `r(a, b) in Z`. Because `U_a` is split (`h_a = (1, -1)`), any non-trivial `Ext` cycle changing `mu_a` uses cohomological degree sum `sum q_a >= 2` (since every nonzero `delta_a` has `q_a >= 1` and a closed loop has at least `2` edges). Because `U_b` is anisotropic (`h_b = (1, -68)`), every nonzero slope difference `delta_b in NS(A_b)_K \ {0}` has non-degenerate signature `(2, 2)` across the two real places (equivalently `det_b != 0` at both places), so every cross-`mu_b` arrow sits in cohomological degree `q_b = 2` (or `0, 4` for definite jumps), and any closed cycle changing `mu_b` that hits total `A_b`-degree `k_b` requires `k_b >= 4` (achieved at `(1, 4)` by a 5-ary cycle with zero slack `k_{p, b} = q_b(delta_{p, b})`).

Theorem 2.1 (`[T2]`, verified in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`). For every `m <= 5`, the Kunneth bidegrees `(k_a, k_b)` of `m`-ary cycles hitting the diagonal `(1, 1)` Maurer-Cartan obstruction obey `k_a + k_b = m`:

| Length `m` | Kunneth pairs `(k_a, k_b)` hitting `(1, 1)` | Cross-`U_b` cycles allowed (`k_b >= 4`) | Simultaneous cross-`U_a` and cross-`U_b` (`k_a >= 2, k_b >= 4`) |
| ---: | --- | --- | --- |
| `m = 2` | `(1, 1)` | No | No |
| `m = 3` | `(1, 2), (2, 1)` | No | No |
| `m = 4` | `(1, 3), (2, 2), (3, 1)` | No | No |
| `m = 5` | `(1, 4), (2, 3), (3, 2), (4, 1)` | Yes | No |
| `m = 6` | `(1, 5), (2, 4), (3, 3), (4, 2), (5, 1)` | Yes | Yes |

Because `2 + 4 = 6 > 5`, no cycle of length `r <= 5` hitting `(1, 1)` can vary both `mu_a` and `mu_b`. Therefore, at `m = 5`, the diagonal `(1, 1)` Maurer-Cartan equation on each slope `(a, b)` separates strictly into:

`r(a, b) N_kappa(a + b) + f(a, b) + g(a, b) = 0`,

where `f(a, b)` is produced solely by fixed-`a`, cross-`b` `5`-ary cycles in bidegree `(1, 4)`, and `g(a, b)` is produced solely by fixed-`b`, cross-`a` `3`-ary to `5`-ary cycles.

### 2.3 Theorem 2.2 (Exact rank 576 = 625 - 49 moment-ring equivalence and mandatory sqrt(2) splitting)

Each fixed-`a` cycle `f(a, b)` satisfies the four Atiyah-trace moment identities `sum_b b^q ^ f(a, b) = 0` for `q = 0, 1, 2, 3` (encoded by the linear operator `B_mat`), and each fixed-`b` cycle `g(a, b)` satisfies `sum_a a^p ^ g(a, b) = 0` for `p = 0, 1, 2, 3` (encoded by `A_mat`). Eliminating `f` and `g` from `r(a, b) N_kappa(a + b) + f(a, b) + g(a, b) = 0` yields the exact bivariate moment system `(A_mat (x) B_mat)(H(r)) = 0`, where `H(r) = sum_{a, b} r(a, b) exp(a + b)` is the Chern character vector in the `625`-dimensional polynomial ring `R_a (x) R_b` (`dim R_a = dim R_b = 5 * 5 = 25` across places `v_1` and `v_2`).

Theorem 2.2 (`[T2]`, verified over exact `Q(sqrt(-3))` in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`).

1. On the `25`-dimensional one-place ring `R_a^{(1)} (x) R_b^{(1)}`, the derivation `N_kappa` (evaluating both `(k_{14} = 1, k_{23} = 0)` and `(k_{14} = 0, k_{23} = 1)`) has exact rank `18` and exact `7`-dimensional kernel `A_1 = span{1, L_1, L_1^2, W_1, W'_1, L_1^3, L_1^4}`, where `L_1 = L_a + L_b`.
2. Tensoring the two independent places `v_1` and `v_2`, the eliminated moment system `(A_mat (x) B_mat)(H(r)) = 0` on `R_a (x) R_b` (`dim = 625`) has exact rank `576 = 625 - 49` and exact `49`-dimensional kernel equal to the Weil Hodge ring `A_1 (x) A_2`. Hence pure Sylvester-Weyl separation, Kunneth bidegree, and diagonal Atiyah-moment identities do not generate a general all-`m` obstruction to the Weil classes `W_1, W'_1, W_2, W'_2`.
3. Mandatory `sqrt(2)` splitting follows from cross-place vanishing. Because the `49`-dimensional Weil ring `A_1 (x) A_2` vanishes on all cross-place mixed `(v_1, v_2)` products `D_a^{(v_1)} D_b^{(v_2)}`, any complex supported exclusively on Galois-invariant (`Q`-rational) slopes (`a_1 = a_2`, `b_1 = b_2`) satisfies `sum_{a, b} r(a, b) D_a^{(v_1)} D_b^{(v_1)} = sum_{a, b} r(a, b) D_a^{(v_1)} D_b^{(v_2)} = 0` (and identically for the other three `D, D'` pairs), forcing `ch_2(K)|_{W_1, W_2} = 0`. Every non-vanishing complex must use `sqrt(2)`-split slopes with `a_1 != a_2` or `b_1 != b_2`.

### 2.4 Theorem 2.3 (Exact (f_1 ^ f_2) decoupling and 5-point anisotropic B_mat rigidity)

Even though the abstract moment ring admits the full `49`-dimensional Weil kernel, fixing the support size to a single `m = 5` cross-`U_b` cycle (at most `5` `K`-rational `U_b`-slopes per `a`-fiber) triggers a sharp rigidity wall driven directly by the anisotropy of `d = 68`.

First, exact `Q(sqrt(-3))` computation in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py` establishes exact `(f_1 ^ f_2)` decoupling at place `v_1`:

- At `(k_{14} = 0, k_{23} = 1)`, the `f_1`-row of `N_{k_{23}}(a_1 + b_1)` in the basis `[f_1 ^ f_2, f_1 ^ f_4]` is `[-D_a(a_1) + sqrt(-3) D'_a(a_1), 0]`. It depends purely on `a_1` and has zero `f_1 ^ f_4` entry.
- At `(k_{14} = 1, k_{23} = 0)`, the `(f_1 ^ f_2)` entry of `N_{k_{14}}(a_1 + b_1)` is `(D_b(b_1) - sqrt(-3) D'_b(b_1)) / 68`, depending purely on `b_1`.

Take the `(k_{14} = 0, k_{23} = 1)` equation `r(a, b) N_{k_{23}}(a + b) + f(a, b) + g(a, b) = 0`, extract its `f_1`-row in `f_1 ^ H^{0,1}(A_b^{(1)})`, and sum over all `a`. Because `sum_a g(a, b) = 0` by the `p = 0` Atiyah-trace identity on `g`, the sum `F(b) = sum_a f^{(f_1)}(a, b)` satisfies `F(b) in Ker(B_mat)` and takes the pure `f_2`-vector form:

`F(b) = -S(b) f_2`, where `S(b) = sum_a r(a, b) (-D_a(a_1) + sqrt(-3) D'_a(a_1))`.

For a given finite set of `N_b` `K`-rational slopes `b^{(1)}, ..., b^{(N_b)} in NS(A_b)_K`, the linear operator `B_mat` enforces `sum_k w_k v_k = 0` and `sum_k w_k (b_1^{(k)} ^ v_k) = 0` for all five place-`v_2` weights `w in {1, d_0(b_2), d_1(b_2), d_2(b_2), det_b(b_2)}` acting on `v_k in H^{0,1}(A_b^{(1)}) = C f_2 + C f_4`.

Theorem 2.3 (`[T2]`, verified in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`). For `d = 68`, on every configuration of `N_b <= 5` `K`-rational `U_b`-slopes tested across all geometric classes (and all `15` random 5-point `K`-conics), every vector `v in Ker(B_mat)` satisfies the componentwise scalar-moment identity `sum_{k=1}^{N_b} b_1^{(k)} v_k = 0` (meaning `sum_k d_c(b_1^{(k)}) v_k = 0` for each coordinate `c = 0, 1, 2`). Substituting `v_k = F(b^{(k)}) = -S(b^{(k)}) f_2` forces `sum_b S(b) d_1(b_1) = 0` and `sum_b S(b) d_2(b_1) = 0`. Because `r(a, b) in Z` is real while `S(b)` separates `D_a` (real part) and `sqrt(-3) D'_a` (imaginary part), taking real and imaginary parts kills all four mixed moments:

`sum_{a, b} r(a, b) D_a D_b = sum_{a, b} r(a, b) D'_a D_b = sum_{a, b} r(a, b) D_a D'_b = sum_{a, b} r(a, b) D'_a D'_b = 0`.

Therefore `ch_2(K)|_{W_1, W_2} = 0` identically. This closes every single-cycle, at-most-5-slope-per-`a`, and Koszul-type `m = 5` complex off `M_4`.

| Configuration (`d = 68` unless noted) | `N_b` | `rank(B_mat)` / `2 N_b` | `null(B_mat)` | `max ||sum b_1 v||` | Outcome |
| --- | ---: | --- | ---: | ---: | --- |
| `1a_Q_collinear` (`d = 68`) | `5` | `8 / 10` | `2` | `0.0` | Scalar moment forced `0` |
| `1b_sqrt2_collinear` (`d = 68`) | `5` | `8 / 10` | `2` | `0.0` | Scalar moment forced `0` |
| `1c_K_step_collinear` (`d = 68`) | `5` | `10 / 10` | `0` | `0.0` | Scalar moment forced `0` |
| `2a_Q_conic` (`d = 68`) | `5` | `8 / 10` | `2` | `0.0` | Scalar moment forced `0` |
| `2b_Q_quadric` (`d = 68`) | `5` | `10 / 10` | `0` | `0.0` | Scalar moment forced `0` |
| `15` random 5-point `K`-conics (`d = 68`) | `5` | `10 / 10` (all `15`) | `0` | `0.0` | Scalar moment forced `0` |
| Planted-fault split control (`d = 4 = 2^2`) | `3` | `5 / 6` | `1` | `3.176418` | Rigidity broken at `N_b = 3` |
| Anisotropic `d = 68` on exact same `3` points | `3` | `6 / 6` | `0` | `0.0` | Rigid |
| `sqrt(2)`-twisted `K`-conic (`d = 68`) | `6` vs `7` | `12 / 12` vs `12 / 14` | `0` vs `2` | `0.0` vs `2.6794` | Unlocks at `N_b = 7` |
| Generic coplanar `K`-points (`d = 68`) | `8` vs `9` | `16 / 16` vs `16 / 18` | `0` vs `2` | `0.0` vs `0.5468` | Unlocks at `N_b = 9` |
| Generic 3D `K`-points (`d = 68`) | `10` vs `11` | `20 / 20` vs `20 / 22` | `0` vs `2` | `0.0` vs `8.4053` | Unlocks at `N_b = 11` |

The planted-fault split control explains the arithmetic mechanism. For `d = 4 = 2^2`, the isotropic slope `b = (1, 2, 0)` satisfies `det_{b, 4}(1, 2, 0) = 4 (1)^2 - 2^2 = 0`, dropping the rank of the `2 x 2` wedge block `wedge_b_mat(b)` from `2` to `1` and creating a `1`-dimensional non-scalar kernel at just `N_b = 3` points (`(0, 0, 0)`, `(1, 2, 0)`, `(1 + sqrt(2), 2 + 2 sqrt(2), 0)`). For anisotropic `d = 68`, every nonzero `K`-rational slope has full rank `2` in `wedge_b_mat(b)`, so non-scalar kernel vectors require overlapping multi-slope sets starting at `N_b = 7` on a `sqrt(2)`-twisted `K`-conic.

### 2.5 Theorem 2.4 (Lower-triangular L_kappa(delta) obstruction on product Koszul complexes)

A natural attempt to build an `m = 5` complex with `ch_0 = ch_1 = ch_2 = ch_3 = 0` on `A_b` is to tensor a semi-homogeneous bundle `M_a` on `A_a` with a `5`-term Koszul complex `K_b` on `A_b` resolving a `0`-dimensional complete intersection `Z_b subset A_b` cut out by an ample line bundle `L` (`det_b(L) > 0`).

Theorem 2.4 (`[T2]`, verified in `challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py`). Although `K_b` cancels the diagonal `(1, 1)` Maurer-Cartan obstruction through its surjective differential `d_4`, the full first-order deformation obstruction `obs_{kappa_perp}(M_a (x) O_{Z_b})` in `Ext^2(M_a (x) O_{Z_b}, M_a (x) O_{Z_b})` is nonzero in the lower-triangular `L_kappa(delta)` slot. Specifically, `kappa_{ab} cup (1 (x) At(O_{Z_b})) = kappa_{ab}` in `H^1(A_a, O_{A_a}) (x) T_{A_b}|_{Z_b}` is nonzero, matching the fact that `ch_4(K_b) = L^4 != 0` satisfies `N_kappa(L^4) != 0` in `H^{0, 1}(A_a) (x) H^{3, 4}(A_b)` (verified explicitly on `L_amp = L_b + D_b`, where `det_b = 67 > 0`, `L_amp^2 != 0`, and `N_kappa(L_amp^2) != 0` under both `(k_{14} = 1, k_{23} = 0)` and `(k_{14} = 0, k_{23} = 1)`). In addition, on `U_a`, the singular slope `L_a + D_a` has `rank(wedge_a_mat(L_a + D_a)) = 1` with `1`-dimensional kernel `span(f_1 + f_3)`, so a 3-term Koszul complex along `L_a + D_a` cancels only half of `H^{0, 1}(A_a^{(1)})`.

---

## 3. Exact surviving adjacent frontiers for Wave 3

Both investigations closed their primary candidate classes and isolated exact boundaries for Wave 3:

1. Problem 1 surviving routes for `Spin(2, 7)` single ray `M_*`:
   - Route 1A covers mixed-shell rational `E_8_1200`. Test whether a non-uniform multiplicity vector on `E_8_1200` (`120` norm-2 plus `1,080` norm-4 lines, respecting `m_0 >= 444` at uniform multiplicities and the `dim = 3` to `4` index-2 constraint) survives level-2 and level-3 sandwiching.
   - Route 1B covers non-rational `K`-defined complexes. Leave rational subtorus-annihilator flags and construct `Ext^1` complexes or non-abelian rank-`r` Fourier-Mukai bundles on `E_i^{16}` that align directly with the complex rank-4 kernel `ker(M_*) subset C^8`, where `Q`-independence no longer collapses `M_*` back to `C_1, ..., C_5`.
2. Problem 2 surviving routes for non-split eightfold Massey complexes off `M_4`:
   - Route 2A covers `m = 5` overlapping multi-slope webs. Build coupled `m = 5` twisted complexes with at least `N_b >= 7` `U_b`-slopes on a `sqrt(2)`-twisted `K`-conic (`N_b >= 9` coplanar, `N_b >= 11` generic 3D) that couple multiple `a`-fibers and cancel the `ch_4` lower-triangular `L_kappa(delta)` obstruction.
   - Route 2B covers `m = 6` in bidegree `(2, 4)`. Step to `m = 6`, where simultaneous cross-`mu_a` and cross-`mu_b` cycles unlock (`k_a = 2, k_b = 4`), breaking the exact `f(a, b) + g(a, b)` separation of Theorem 2.1.

---

## 4. Verification receipts and controls

Running `python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2d_singleray_and_massey5.py` uses only the Python standard library, exits `0` in `7.41s`, and writes `challenges/track2_nonsplit_eightfold_complex/receipts/wave2d_t4d_receipt.json`.

| Suite | Function in `verify_wave2d_singleray_and_massey5.py` | Primary checks | Positive / planted-fault controls |
| --- | --- | --- | --- |
| `1a` | `verify_1a_singleray_q_independence_and_conservation` | `det = -448`, `M_*^2 = 0`, `R_*^2 = I_*^2 = 91 I_8`, Hopf non-isotropy (`min = 0.621135`), `40:1` conservation, `E_8` vs `D_8` isotropy | `FIVEPLANE.md` `D_4` `12:1` conservation (`96 = 12 * 8`); planted-fault duplicate `a_5 = a_1` (`det = 0`) |
| `1b` | `verify_1b_8d_weyl_reflection_screens` | `W(B_8)` `[32400, 264, 2, 0]`, `W(D_8)` `[17040, 104, 0]`, `W(E_8)` `3780 -> 180 -> 0` | Dual-prime verification (`10^9 + 7` and `10^9 + 9`) on every screen step |
| `1c` | `verify_1c_sandwich_annihilation_d8_e8_and_d4_control` | Exact kills on `D_8_56`, `D_8_64`, `D_8_192`, `E_8_120`, `E_8_240`, `E_8_n4_mixed`, `E_8_1080`; `E_8_120` `k = 1..5` threshold; `E_8_1200` boundary walls | `D_4` `FIVEPLANE.md` positive control (`0 / 9` kills); `E_8_120` `k = 3` (`5 / 7`) survives with `24` pairs |
| `2a` | `verify_2a_m5_separation_and_exact_moment_ring` | `m = 2..6` separation table; exact `Q(sqrt(-3))` ranks `18 / 25` (`dim ker = 7`) and `576 / 625` (`dim ker = 49`); `(f_1 ^ f_2)` decoupling; `L_kappa(delta)` obstruction | Exact check `N_kappa(L_a + L_b) = N_kappa(W_1) = N_kappa(W'_1) = 0` |
| `2b` | `verify_2b_fivepoint_bmat_rigidity_and_split_control` | Zero scalar moment on all `5` structured 5-point `d = 68` classes plus `15` random 5-point `K`-conics; exact `N_b = 7, 9, 11` thresholds | Planted-fault split `d = 4 = 2^2` control breaks rigidity at `N_b = 3` (`rk = 5 / 6`, `err = 3.176418`) vs `d = 68` (`rk = 6 / 6`, `err = 0`) |
