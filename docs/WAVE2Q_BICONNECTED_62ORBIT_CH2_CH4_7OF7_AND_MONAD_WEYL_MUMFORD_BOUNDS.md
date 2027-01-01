# Wave 2q / T4q report on biconnected joint `(ch_2, ch_4)` `7/7` realization on `E_i^{16}` and compact monad plus Weyl-Mumford obstructions on `X_0`

Workspace: `challenges/track2_nonsplit_eightfold_complex`
Verifier: [verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py](../challenges/track2_nonsplit_eightfold_complex/verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py) (Python 3 standard library plus portable C++20 `c++/g++/clang++` with `-pthread`, exit code `0` in `75.19s`)
Receipt: [wave2q_t4q_receipt.json](file://../challenges/track2_nonsplit_eightfold_complex/receipts/wave2q_t4q_receipt.json) (`all_checks_passed: true`)
Predecessor: Wave 2p [REPORT.md](WAVE2P_COMPACT_FLAG_8SHELL_CLOSURE_AND_JOINT_CH2_CH4_7OF7_WITNESS.md) and [verify_wave2p_t4p.py](../challenges/track2_nonsplit_eightfold_complex/verify_wave2p_flag_8shell_and_joint_ch2_ch4_7of7.py)

## Epistemic tag legend

- `[T1]` Exact algebraic, graph-theoretic, arithmetic, or derived-category theorem proved in closed form.
- `[T2]` Machine-precision or exact integer/rational computation directly verified by `verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py` with positive and planted-fault controls.
- `[T3]` Finite-sample LP infeasibility or cone separation verified by `verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py`.
- `[T4]` Remaining open frontier isolated for the next wave.

## Executive summary

Wave 2q resolves both exact frontiers isolated by Wave 2p:

1. **Frontier 1 (Hypothesis H1 on `E_i^{16}`: constructive `1`-component biconnected rank-1 witness achieving simultaneous `7/7` vanishing on both `ch_2` and `ch_4`, paired with restricted-family obstructions and a local `b^2 = 0` `Sym^2` audit) `[T1][T2][T3][T4]`:**
   - **Theorem 1.1 (Restricted-family obstructions and the `D_4 x D_4` split):** Full-graph Tarjan auditing shows that `P_stab(ROTATION.md D_4 x D_4)` (`32` paired orbits, `48,548` vertices, `314,880` rank-1 edges, `1` component, `0` articulation points, `min_deg = 10`) solves `N_{C_0}(ch_4) = 0` alone (`PhaseI = 0`, proving its `dim = 2` planes reach the negative Farkas half-space), yet fails joint `(ch_2, ch_4)` at `PhaseI = 0.1875`. Finite-sample LP tests also show strict joint `(ch_2, ch_4)` infeasibility across `440`-orbit samples of pure `B_8 + D_8` (`0.052734`), `B_8 + D_8 + E_8` (`0.005859`), `{-1, 0, 1}^8` (`0.029615`), pure dyadic reflections with denominator `2^k` (`0.028050`), and flag-closed `B_8` plus `2` shears (`0.1875`).
   - **Theorem 1.2 (Constructive `62`-orbit `1`-component biconnected bridge-free rank-1 witness with strictly positive weights):** Starting from a `12`-generator dense `Z^8` flag complex `DENSE_GEN_12` (`4` vectors of `4p_e8h2` plus `8` vectors in `{-2, -1, 0, 1, 2}^8`), the LP selects `21` active subsets (`4` pairs, `5` triples, `12` quadruples). Augmenting these `21` subsets inside the flag graph `J(12)` produces a minimal `2`-vertex-connected Steiner flag complex `H_51` (`51` subsets) that directly contains `4p_e8h2`. Because `4p_e8h2` already lies inside the `12`-orbit `1`-component biconnected anchor `P_stab(B_8 coord)` (`4,868` vertices, `comps = 1`, `artic = 0`, `min_deg = 6`), the bridge-free union `P_stab(B_8 coord) union P_stab(H_51)` has `62` paired orbits (`dims in {2, 3, 4, 5, 6}` only, zero `dim 0/1/7/8` vertices), `446,852` vertices, and `593,664` pure rank-1 `Ext^1` edges (`rk(S_u - S_v) = 1`). Solving with a uniform positive floor yields strictly positive weight `w_j >= 5.0e-4` on all `62/62` orbits, so the exact active support `{v : w_v > 0}` is a single biconnected component (`FULL_COMPS = 1`, `FULL_ARTIC_PTS = 0`, `FULL_MIN_DEG = 2`).
   - **Theorem 1.3 (Direct full-`4,608` verification across all `5` Clifford axes, `FOURTH.md` `rho`, and `TRIANGLE.md` `t -> 1^+`):** Using a factored `(D0M4, M1M3, M2M2)` full-`4,608` kernel cross-checked against the naive full-`4,608` kernel to `6.25e-13`, we verify all `446,852` vertices directly across all `5 x 382,592 = 1,912,960` lowering slots. The witness achieves `max |ch_2 / u - Z| = 1.066e-12`, all five Clifford axes `||N_{C_k}(ch_4)||_2 <= 1.457e-11` (`max |slot| <= 1.598e-12` across `XII, ZII, JJI, JXJ, JZJ`), `FOURTH.md` `rho = 0.626112` inside `(11/21 = 0.523810, 1.0)`, and `TRIANGLE.md` positivity (`ell > 0, tau_3 > 0, e_2 > 0, tr(A) < 6`) across `t = 1.0001` to `2.00` plus `INPUT_COV`.
   - **Theorem 1.4 (Local `b^2 = 0` `Sym^2` return nullity audit and `K_{2, 4}` coplanar `P^1` diamond enrichment):** On the minimal `62`-orbit graph, generic `deg <= 3` flag vertices have zero `Sym^2` return nullity because any `<= 3` distinct rays in `R^d` have linearly independent rank-1 outer products (`null_out > 0` on `6/62` orbits, `null_in > 0` on `3/62`, `FLAGS.md` `5`-Clifford span on `3/62` `B_8` anchor orbits). Enriching all `4` active `dim = 2` orbits with `K_{2, 4}` coplanar `P^1` diamonds (`+12` orbits to `74` orbits, `557,444` vertices, `824,064` rank-1 edges) preserves `comps = 1`, `artic = 0`, `min_deg = 2`, and `w_j >= 5.0e-4` on all `74/74` orbits while opening `Sym^2` outgoing return nullity `>= 1` on `4/4` active `dim = 2` orbits and incoming nullity `>= 1` on `4/4` `P^1` top `dim = 4` caps. Constructing global `b^2 = 0` arrow matrices across all `74` orbits with full `5`-Clifford span remains the next open frontier `[T4]`.

2. **Frontier 2 (Hypothesis H4.2 on compact `X_0 = C^8 / Lambda = A_a x A_b`: universal obstructions against all `L <= 3` multi-bundle holomorphic monads and all `K <= 7` twisted-complex cycles across full `NS(X_0) = Z^{12}`) `[T1][T2][T4]`:**
   - **Theorem 2.1 (`17`-adic nondegeneracy on `A_b` and Galois-parity effective cone):** In `Z[sqrt(2)]`, `17 = (5 + 2 sqrt(2))(5 - 2 sqrt(2)) = p_1 p_2` splits with `sqrt(2) == 6 mod p_1`, `v_{p_1}(68) = 1` odd, and Legendre symbol `(-3 / 17) = -1`. Consequently `68 b_0^2 - b_1^2 - 3 b_2^2 != 0` on all `NS(A_b) \ {0}`, so every nonzero effective line bundle on `A_b` is strictly ample `(4, 0, 0)` (`0` degenerate classes in `[-2, 2]^6`, versus `1,888` ample classes; `A_a` has `12` `(2, 0, 2)` and `14` `(4, 0, 0)` classes). Replacing `68` with `64` (planted fault) immediately spawns `(2, 0, 2)` isotropic rays on `A_b` at `(1, 8, 0)` and `(1, 4, 4)`.
   - **Theorem 2.2 (Universal `L <= 3` multi-bundle holomorphic monad `A -> B -> C` and `4`-term complex obstruction):** Exact Kunneth Dolbeault bidegree selection for spectral-sequence differentials `d_r : E_r^{-r, r+1} -> E_r^{0, 2}` hitting the `(1, 1)_{a, b}` cross-block yields zero channels at `r = 1`, only `(2, 0, 2, 1, M_b = 0)` at `r = 2`, and only `(2, 0, 3, 1, M_b = 0)` at `r = 3`. Because every active `r <= 3` channel has `M_b = 0`, taking the `b_0`-slice pointwise supertrace `str_{b_0}` of the obstruction equation annihilates `d_1, d_2, d_3` identically by trace cyclicity for arbitrary ranks `(r_0, ..., r_L)` and arbitrary line-bundle summands. This forces `c_1(E^bullet_{b_0}) in NS(X_0)^H` for every `b_0 in NS(A_b)` and therefore `c_W(E^bullet) === 0` identically for every holomorphic monad `A -> B -> C` and every `4`-term line-bundle complex on `X_0`. We test this directly on a concrete `16`-period `(2, 0, 6)` isotropic theta-matrix monad on `Lambda = O_F^4` (`E_{S_2} = [2, 4]`, `QP err = 6.135e-15`, `|beta alpha| = 0.0`, `|str_{b_0}(d_2)| = 5.551e-16`). Under the `68 -> 64` planted fault, `(0, 2, 1, 2, M_a = 0)` enters at `r = 2` and `(2, 2, 2, 2, MIXED)` enters at `r = 3`, proving `17`-adic nondegeneracy is load-bearing.
   - **Theorem 2.3 (Universal Weyl-Mumford `K >= 8` cycle theorem and `m <= 7` vector-bundle filtration wall across all `NS(X_0) = Z^{12}`):** For any closed `Ext^1` cycle of line bundles in full `NS(X_0) = Z^{12}` (allowing all mixed-place signatures `(8 - q, q, 0)` and degenerate `A_a` bundles), combining the nonpositive-index subspaces `U_i = V_+(H_i) oplus ker(H_i)` with `17`-adic nondegeneracy on `A_b` forces `sum q_-(M_{b, i}) >= 4` whenever any `A_b` step is nonzero, and `sum q_-(M_{a, i}) >= 4` whenever `A_a` steps span a nondegenerate direction. Hence `K = sum q_i >= 8` unconditionally (`21,000/21,000` random `Z^{12}` cycles obey `min sum q_b = 4`, `min sum q_a = 4`, `min sum q_tot = 8`, `0` violations). Every `2`-step or `3`-step vector-bundle extension has `K <= 3 < 4` and therefore `c_W === 0`, and every filtrable vector bundle of rank `<= 7` has `K <= 7 < 8`.
   - **Theorem 2.4 (Sharp escape thresholds at `L = 4, 5` and `K = 8`, plus Weil-lattice Heisenberg spreading):** On `Lambda = O_F^4`, `chi(M_b) = 64 |N_{Q(sqrt(2))/Q}(68 b_0^2 - b_1^2 - 3 b_2^2)| >= 64` (attained at `b = ((1, 0), (8, 0), (1, 0))` with `d_b = [2, 2, 4, 4]`, while `H`-invariant steps satisfy `chi >= 295,936`). Any minimal `L = 4` (`5`-term) complex hitting `(0, 4, 1, 4, M_a = 0)` must consist of `4` strictly ample `A_b` steps, forcing `dim H^4(-M) >= 4^4 * 64 = 16,384` unconditionally (`75,759,616` for `H`-invariant steps) by Minkowski's determinant inequality. At `K = 8`, we construct an explicit `(7, 1, 0)` cycle in `NS(X_0) = Z^{12}` whose `Ext` table is pure distance-`k` for `k = 1` to `7` (`Ext^0 = Ext^8 = []`), and find `dim H^1(M_0) = 1,212,153,856`, `dim H^1(M_1) = 1,616,998,400`, and `dim H^2(M_0 + M_1) = 1,013,782,745,088` (`> 10^{12}` Heisenberg channels). We also verify an explicit `8`-point positive-weight `Z[sqrt(2)]` control solving `deg <= 2` `A X B^T = 0` with `c_W = 24.0` (`max err = 3.553e-15`), establishing that degree-`0` extension obstructions must come from Theorems 2.1 to 2.3 and higher degrees rather than `ch_2` positivity alone.

## Part 1: Frontier 1 (Hypothesis H1 on `E_i^{16}`)

### 1.1 Exact rank-1 edge criterion and restricted-family obstructions `[T1][T2][T3]`

Let `S_U = 2 P_U - I_8` and `S_V = 2 P_V - I_8` be orthogonal reflections associated with linear subspaces `U, V subset R^8` satisfying `dim(V) = dim(U) + 1 = d + 1`. Because `tr(S_U S_V) = 4 tr(P_U P_V) - 4 d + 6` and `tr(P_U P_V) <= d` with equality if and only if `U subset V`, the rank-1 `Ext^1` condition `rk(S_U - S_V) = 1` holds if and only if `|dim(U) - dim(V)| = 1` and `tr(S_U S_V) = 6`. This gives an exact `O(M N)` orbit-representative neighbor discovery algorithm followed by `O(N + E)` iterative Tarjan biconnectivity on the full `N`-vertex graph.

Before testing dense `Z^8` flag complexes, `verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py` audits the `P_stab` basis, self-tests the factored full-`4,608` evaluator, and tests six restricted reflection families for joint `(ch_2, ch_4)` feasibility:

| Section 1A audit check | Verified result | Control or implication | Tag |
| :--- | :--- | :--- | :---: |
| Projective `P_stab` order and right cosets | `4,608` and `16` | Exact Wave 2p match (`rk_30 = 9, rk_21 = 15, K = 15`) | `[T1][T2]` |
| Factored vs naive full-`4,608` kernel self-test (`3` mixed-dim orbits) | `max_diff = 6.253e-13` | Bit-for-bit agreement across `F, D2, s2, n30, n21, max_slot` | `[T2]` |
| Positive control: single generic `dim = 4` orbit `||N_{C_k}(ch_4)||_2` | `[936.94, 936.94, 936.94, 0.0, 936.94]` | Confirms all `4` transverse axes `XII, ZII, JJI, JZJ` are active | `[T2]` |
| `P_stab(B_8 coord)` anchor full-graph audit | `12` orbs, `4,868` verts, `21,504` rk-1 edges | `comps = 1`, `artic = 0`, `min_deg = 6` | `[T2]` |
| `P_stab(ROTATION.md D_4 x D_4)` full-graph audit | `32` orbs, `48,548` verts, `314,880` rk-1 edges | `comps = 1`, `artic = 0`, `min_deg = 10` | `[T2]` |
| `P_stab(D_4 x D_4)` `N_{C_0}(ch_4) = 0` alone | `PhaseI = 0.0`, `max_eq = 0.0` | `D_4 x D_4` `dim = 2` planes reach `<W_fark, v> < 0` | `[T2]` |
| `P_stab(D_4 x D_4)` Joint `(ch_2, ch_4)` (`32` orbs) | `PhaseI = 0.187500` | Strictly infeasible | `[T2]` |
| Pure `B_8 + D_8` (`440` orbs) Joint `(ch_2, ch_4)` | `PhaseI = 0.052734` | Strictly infeasible | `[T3]` |
| Pure `B_8 + D_8 + E_8` (`440` orbs) Joint `(ch_2, ch_4)` | `PhaseI = 0.005859` | Strictly infeasible | `[T3]` |
| All `{-1, 0, 1}^8` (`440` orbs) Joint `(ch_2, ch_4)` | `PhaseI = 0.029615` | Strictly infeasible | `[T3]` |
| Pure dyadic `denom = 2^k` (`440` orbs) Joint `(ch_2, ch_4)` | `PhaseI = 0.028050` | Strictly infeasible | `[T3]` |
| Shared-generator `B_8` plus `2` shears (`54` orbs) Joint `(ch_2, ch_4)` | `PhaseI = 0.187500` | Strictly infeasible | `[T2]` |

These six negative checks show why naive root-lattice or dyadic extensions of `D_4 x D_4` cannot solve joint `(ch_2, ch_4)`: even though `D_4 x D_4` enters the `rk = 6` negative Farkas half-space for `ch_4` alone, simultaneous `ch_2 = a Z` balance requires dense `{-2, -1, 0, 1, 2}^8` `dim = 4` planes alongside `dim = 2` planes.

### 1.2 Theorem 1.2: Constructive `62`-orbit bridge-free `1`-component biconnected witness `[T1][T2]`

To obtain both dense `{-2, -1, 0, 1, 2}^8` subspaces and rank-1 biconnectivity in a single `P_stab`-invariant component, we form a shared-generator flag complex `DENSE_GEN_12` from `12` vectors `V_gen_12`:

- `v_0..v_3` are the four orthogonal basis vectors of `4p_e8h2`: `(1, 1, 1, 1, 0, 0, 0, 0)`, `(1, -1, 0, 0, 1, -1, 0, 0)`, `(0, 0, 1, -1, 0, 0, 1, -1)`, and `(1, 1, -1, -1, 1, 1, -1, -1)`.
- `v_4..v_{11}` are eight integer vectors in `{-2, -1, 0, 1, 2}^8` (seeded deterministically with `Random(2027)` and stored verbatim in `receipts/wave2q_t4q_receipt.json`).

The `dim in {2, 3, 4}` subspaces spanned by subsets of `V_gen_12` collapse to `778` paired `P_stab`-orbits. Solving the joint `(ch_2, ch_4)` plus `TRIANGLE.md` LP over `DENSE_GEN_12` yields `21` active subsets (`4` `dim = 2`, `5` `dim = 3`, `12` `dim = 4`). Running a greedy `2`-vertex-connected Steiner augmentation inside the flag graph `J(12)` on those `21` subsets plus `{0, 1, 2, 3}` (`4p_e8h2`) produces a `51`-subset biconnected flag complex `H_51`.

Because `P_stab` contains Hadamard rotations `(I + C_i C_j)/sqrt(2)`, `4p_e8h2` already belongs to the `12`-orbit `1`-component biconnected coordinate anchor `P_stab(B_8 coord)`. Taking the union `P_stab(B_8 coord) union P_stab(H_51)` merges the shared `4p_e8h2` orbit (`12 + 51 - 1 = 62` paired orbits) with zero extra bridge orbits, gluing all `48` `P_stab`-coset copies of `H_51` into one single biconnected component. Solving the joint LP with uniform weight floor `w_j >= 5.0e-4` activates every single orbit (`62/62`, `lp_phase1 = -5.184e-17`, `lp_max_eq = 4.818e-14`, `lp_min_ge = -4.163e-16`).

| Section 1B witness and planted topology controls | Orbits | Full vertices | Full comps | Articulation pts | `min_deg` | Tag |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`62`-orbit anchored witness `P_stab(B_8) union P_stab(H_51)` (`593,664` rk-1 edges, `w_j >= 5e-4`)** | **`62`** | **`446,852`** | **`1`** | **`0`** | **`2`** | `[T2]` |
| Planted Fault 1B-1: `21` active subsets alone (no Steiner, no `B_8`) | `21` | `178,560` | `120,192` | `37,248` | `0` | `[T2]` |
| Planted Fault 1B-2: `H_51` alone (drop the `11` other `B_8` anchor orbits) | `51` | `442,368` | `48` | `0` | `2` | `[T2]` |
| Planted Fault 1B-3: delete `1` Steiner orbit `DG_d3_368` from the `62`-orbit witness | `61` | `437,636` | `1` | `36,864` | `1` | `[T2]` |

All `446,852` vertices have subspace dimension in `{2, 3, 4, 5, 6}` (paired reps: `15` `dim = 2/6`, `27` `dim = 3/5`, `20` `dim = 4`), with zero `dim 0, 1, 7, 8` shortcut vertices.

### 1.3 Theorem 1.3: Direct full-`4,608` verification across all `5` Clifford axes and `TRIANGLE.md` flow `[T2]`

We evaluate the `62`-orbit strictly-positive witness directly over all `446,852` vertices (all `4,608` elements of `P_stab` with `S <-> -S` pairing) and all `5 x 382,592 = 1,912,960` lowering slots of `N_{C_k}(ch_4)` across all five Clifford generators `C_0..C_4`:

| Direct full-`4,608` verification metric (`62`-orbit witness, `446,852` verts) | Verified value | Requirement or control | Tag |
| :--- | :--- | :--- | :---: |
| Exact total mass `F_tot` and `u_lo` | `13.537596` and `1.00000000` | Normalized positive measure | `[T2]` |
| `ch_2` `7/7` error `max_{a in 0..35} |ch_2(a)/u_lo - Z(a)|` | `1.066e-12` | `< 1e-11` (`7/7` exact) | `[T2]` |
| Axis `C_0 (XII)`: `||N(ch_4)||_2` (`30`, `21`, total) and `max |slot|` | `4.197e-12`, `1.395e-11`, `1.456e-11`, `1.577e-12` | `< 1e-9` norm, `< 1e-10` slot | `[T2]` |
| Axis `C_1 (ZII)`: `||N(ch_4)||_2` (`30`, `21`, total) and `max |slot|` | `3.720e-12`, `1.053e-11`, `1.117e-11`, `1.041e-12` | `< 1e-9` norm, `< 1e-10` slot | `[T2]` |
| Axis `C_2 (JJI)`: `||N(ch_4)||_2` (`30`, `21`, total) and `max |slot|` | `4.206e-12`, `1.395e-11`, `1.457e-11`, `1.598e-12` | `< 1e-9` norm, `< 1e-10` slot | `[T2]` |
| Axis `C_3 (JXJ = P)`: `||N(ch_4)||_2` (`30`, `21`, total) and `max |slot|` | `4.194e-12`, `1.253e-11`, `1.321e-11`, `1.467e-12` | Identically `0` by symmetry | `[T1][T2]` |
| Axis `C_4 (JZJ)`: `||N(ch_4)||_2` (`30`, `21`, total) and `max |slot|` | `4.183e-12`, `1.395e-11`, `1.456e-11`, `1.558e-12` | `< 1e-9` norm, `< 1e-10` slot | `[T2]` |
| `FOURTH.md` `E[D_res^2]` and `rho` | `172.124012` and **`0.626112`** | Inside `(11/21 = 0.523810, 1.0)` | `[T2]` |
| `INPUT_COV` (`ell/u`, `tau_3/u`, `e_2/u`, `tr(A)`) | `19.286339`, `9.643170`, `0.000000`, `5.311202` | `TRIANGLE.md` boundary valid | `[T2]` |
| Planted Fault 1C-1: `+10%` weight perturbation on `DG_d2_79` | `||N_{C_0}(ch_4)||_2 = 4.081037` | `2.80e11x` explosion (detected) | `[T2]` |

Full `t > 1` `P`-centered `TRIANGLE.md` regularizability flow of the `62`-orbit biconnected witness `[T2]`:

| Parameter `t` | Mean `m_P(t)` | `tr(A)` | `ell / u` | `tau_3 / u` | `e_2 / u` | `TRIANGLE.md` valid |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.0001` | `0.50006` | `6.000000` | `0.000004` | `0.000001` | `0.000003` | `true` |
| `1.0010` | `0.50064` | `5.999984` | `0.000445` | `0.000079` | `0.000286` | `true` |
| `1.0100` | `0.50624` | `5.998426` | `0.044079` | `0.007871` | `0.028336` | `true` |
| `1.0500` | `0.52865` | `5.962595` | `1.047345` | `0.187150` | `0.673045` | `true` |
| `1.1000` | `0.55061` | `5.862033` | `3.863075` | `0.691603` | `2.479868` | `true` |
| `1.5000` | `0.55550` | `4.619644` | `38.649978` | `7.269472` | `24.111033` | `true` |
| `2.0000` | `0.45696` | `4.025847` | `55.276287` | `11.451442` | `32.373402` | `true` |

### 1.4 Theorem 1.4: Local `b^2 = 0` `Sym^2` return nullity audit and `K_{2, 4}` `P^1` diamond enrichment `[T1][T2][T4]`

At any vertex `U` in a rank-1 flag quiver, a nontrivial local `b^2 = 0` return relation requires a linear dependence among the rank-1 symmetric outer products `v_i v_i^T in Sym^2(U^perp)` (outgoing) or `Sym^2(U)` (incoming). Because `dim Sym^2(R^2) = 3`, any `<= 3` distinct rays in `R^d` have linearly independent outer products `v_i v_i^T`. Consequently, every generic `deg <= 3` orbit in the minimal `62`-orbit Steiner graph has `Sym^2` return nullity `0`, and only `6/62` outgoing orbits (`3/62` incoming, `3/62` `5`-Clifford span) have positive return nullity (all coming from the `B_8` anchor).

Adding four coplanar rays `{u_1, u_2, (u_1 + u_2)/sqrt(2), (u_1 - u_2)/sqrt(2)}` inside a `2`-plane `W_4 cap U^perp` obeys the exact identity `p(u_1 + u_2) + p(u_1 - u_2) - p(u_1) - p(u_2) = 0` (verified to `2.220e-16`), opening `Sym^2` nullity `>= 1` at both `U` (outgoing) and `W_4` (incoming). Attaching one `K_{2, 4}` coplanar `P^1` diamond to each of the `4` active `dim = 2` orbits (`+12` orbits to `74` orbits total) preserves `comps = 1`, `artic = 0`, `min_deg = 2`, and strictly positive weights `w_j >= 5.0e-4` on all `74/74` orbits (`557,444` vertices, `824,064` rank-1 edges, `lp_phase1 = 8.815e-18`, `lp_max_eq = 7.294e-14`), while opening outgoing `Sym^2` return nullity on all `4/4` active `dim = 2` orbits and incoming nullity on all `4/4` `P^1` top `dim = 4` caps:

| Active `dim = 2` orbit | Before `deg_out` (`62`-orb) | Before `Sym^2` nullity | After `deg_out` (`74`-orb) | After `Sym^2` rank | After `Sym^2` nullity | Tag |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `DG_d2_36` | `2` | `0` | `4` | `3` | `1` | `[T2]` |
| `DG_d2_46` | `3` | `0` | `5` | `4` | `1` | `[T2]` |
| `DG_d2_78` | `2` | `0` | `4` | `3` | `1` | `[T2]` |
| `DG_d2_79` | `3` | `0` | `5` | `4` | `1` | `[T2]` |

Global `b^2 = 0` arrow matrices realizing the `62`-orbit or `74`-orbit positive corner weights with `FLAGS.md` `5`-Clifford span across all active orbits remain open `[T4]`.

## Part 2: Frontier 2 (Hypothesis H4.2 on compact `X_0 = C^8 / Lambda = A_a x A_b`)

### 2.1 Theorem 2.1: `17`-adic nondegeneracy on `A_b` and Galois-parity effective cone `[T1][T2]`

On `X_0 = A_a x A_b`, the Neron-Severi lattice `NS(X_0) = Z^{12}` decomposes as `NS(A_a) oplus NS(A_b)` with Hermitian blocks `H_a^{(v)} = [[a_0^{(v)}, a_1^{(v)} + i sqrt(3) a_2^{(v)}], [a_1^{(v)} - i sqrt(3) a_2^{(v)}, a_0^{(v)}]]` and `H_b^{(v)} = [[b_0^{(v)}, (b_1^{(v)} + i sqrt(3) b_2^{(v)}) / sqrt(68)], [(b_1^{(v)} - i sqrt(3) b_2^{(v)}) / sqrt(68), b_0^{(v)}]]` at the two real embeddings `v in {1, 2}` of `Q(sqrt(2))`.

**Proof of `17`-adic nondegeneracy on `A_b`:** In `Z[sqrt(2)]`, the prime `17` splits as `17 = (5 + 2 sqrt(2))(5 - 2 sqrt(2)) = p_1 p_2` with `sqrt(2) == 6 mod p_1` (`6^2 = 36 == 2 mod 17`, `5 + 2 * 6 = 17 == 0 mod 17`). Because `(-3 / 17) = -1`, `b_1^2 + 3 b_2^2 == 0 mod p_1` implies `p_1 | b_1` and `p_1 | b_2`, so `v_{p_1}(b_1^2 + 3 b_2^2)` is always even when nonzero. Since `68 = 4 * p_1 * p_2` has odd valuation `v_{p_1}(68) = 1`, `v_{p_1}(68 b_0^2)` is always odd whenever `b_0 != 0`. Hence `68 b_0^2 - b_1^2 - 3 b_2^2 != 0` for every nonzero `(b_0, b_1, b_2) in Z[sqrt(2)]^3`.

Therefore `det(H_b^{(1)}) != 0` and `det(H_b^{(2)}) != 0` for every nonzero `M_b in NS(A_b)`. On `A_a`, Galois conjugation forces `det(H_a^{(1)}) = 0` if and only if `det(H_a^{(2)}) = 0`, so every nonzero effective `M_a` has rank `p_a in {2, 4}`. Every nonzero effective line bundle `M` on `X_0` therefore has rank pair `(p_a, p_b) in {(2, 0), (4, 0), (0, 4), (2, 4), (4, 4)}`, with zero `(0, 2)` or `(2, 2)` classes.

| Section 2A arithmetic and signature census check | Verified result | Control or implication | Tag |
| :--- | :--- | :--- | :---: |
| `Z[sqrt(2)]` split prime `p_1 = (5 + 2 sqrt(2))` | `sqrt(2) == 6 mod p_1`, `(-3/17) = -1`, `v_{p_1}(68) = 1` | Exact `det(H_b) != 0` on all `NS(A_b) \ {0}` | `[T1][T2]` |
| Exhaustive `[-2, 2]^6` effective signatures on `A_a` | `(2, 0, 2): 12`, `(4, 0, 0): 14` | Isotropic `(2, 0, 2)` rays exist on `A_a` | `[T2]` |
| Exhaustive `[-2, 2]^6` effective signatures on `A_b` | `(4, 0, 0): 1,888`, `(2, 0, 2): 0` | Zero degenerate effective classes on `A_b` | `[T2]` |
| Planted Fault 2A-1 (`68 -> 64`) on `b = (1, 8, 0)` and `(1, 4, 4)` | `(4, 0, 0)` under `68`, `(2, 0, 2)` under `64` | Confirms `17`-adic obstruction is sharp | `[T2]` |

### 2.2 Theorem 2.2: Universal `L <= 3` multi-bundle holomorphic monad and `4`-term complex obstruction `[T1][T2]`

Consider any finite holomorphic line-bundle complex `E^bullet = [E^0 -> E^1 -> ... -> E^L]` on `X_0 = A_a x A_b` of arbitrary finite ranks `(r_0, ..., r_L)` and arbitrary line-bundle summands `E^k = oplus_i L_{k, i}`. This includes every multi-bundle `3`-term theta-matrix monad `A --alpha(z)--> B --beta(z)--> C` (`L = 2`) and every `4`-term holomorphic complex (`L = 3`).

In the Hodge-to-de Rham / hypercohomology spectral sequence for `Ext^2_{D^b(X_0)}(E^bullet, E^bullet)`, a length-`r` differential `d_r : E_r^{-r, r+1} -> E_r^{0, 2}` built from holomorphic morphisms of total line-bundle shift `M = L_{k+r, j} - L_{k, i}` (effective, so `M` has nonnegative Hermitian form on `A_a` and `A_b`) maps out of `H^{r+1}(X_0, O(-M))`. By Kunneth and Mumford vanishing, `H^{r+1}(X_0, O(-M))` decomposes as `oplus_{q_a + q_b = r + 1} H^{q_a}(A_a, O(-M_a)) tensor H^{q_b}(A_b, O(-M_b))` with `p_a <= q_a <= 4` and `p_b <= q_b <= 4`. Applying `r` holomorphic contractions (`h = dbar^* G` lowering Dolbeault degree by `1` per step without creating positive `A_a` degree when `M_a = 0` or positive `A_b` degree when `M_b = 0`) can land in the `(1, 1)_{a, b}` cross-block of `H^{0, 2}(X_0, O)` only for the channels tabulated below:

| Order `r` (min length `L >= r`) | True `X_0` (`68`, `p_b in {0, 4}`) `(p_a, p_b, q_a, q_b, class)` | Planted Fault (`68 -> 64`, `p_b in {0, 2, 4}`) | Tag |
| :---: | :--- | :--- | :---: |
| `r = 1` (`L >= 1`) | `[]` (empty) | `[]` (empty) | `[T1][T2]` |
| `r = 2` (`L >= 2`, monads) | `[(2, 0, 2, 1, M_b = 0)]` | `[(0, 2, 1, 2, M_a = 0), (2, 0, 2, 1, M_b = 0)]` | `[T1][T2]` |
| `r = 3` (`L >= 3`, `4`-term) | `[(2, 0, 3, 1, M_b = 0)]` | `[(0, 2, 1, 3, M_a = 0), (2, 0, 3, 1, M_b = 0), (2, 2, 2, 2, MIXED)]` | `[T1][T2]` |
| `r = 4` (`L >= 4`, `5`-term) | `[(0, 4, 1, 4, M_a = 0), (2, 0, 4, 1, M_b = 0), (4, 0, 4, 1, M_b = 0)]` | Adds `(0, 2, 1, 4)` and `2` `MIXED` `(2, 2)` channels | `[T1][T2]` |
| `r = 5` (`L >= 5`, `6`-term) | `[(2, 4, 2, 4, MIXED)]` (first `MIXED` channel) | `5` `MIXED` channels | `[T1][T2]` |

**Proof of `c_W(E^bullet) === 0` for all `L <= 3`:** For every `r <= 3` on true `X_0`, every channel hitting `(1, 1)_{a, b}` satisfies `M_b = 0`. Since every intermediate effective step `M_{b, s}` is positive semidefinite and sums to `M_b = 0`, every summand in any chain contributing to `d_1, d_2, d_3` carries the exact same `b_0 in NS(A_b)`. Restricting the `p = 0, q = 2` obstruction equation to each `b_0`-slice `E^bullet_{b_0}` and taking the pointwise supertrace `str_{b_0}` kills `d_1, d_2, d_3` identically by pointwise cyclic invariance of the matrix trace (`tr_B(alpha(z) H_1(z)) = tr_A(H_1(z) alpha(z))` and `tr_C(beta(z) H_2(z)) = tr_B(H_2(z) beta(z))`). Consequently `F^{0,2}_{c_1(E^bullet_{b_0}), t} === 0` for all `t in C^4` and all `b_0 in NS(A_b)`. Therefore `c_1(E^bullet_{b_0}) in NS(X_0)^H` (meaning `a_1 = a_2 = 0`) for every `b_0 in NS(A_b)`, which forces `c_W(E^bullet) = sum_{b_0} (a_1(b_0) b_1 - 3 a_2(b_0) b_2) === 0` identically.

We verify this mechanism concretely on `Lambda = O_F^4` using the `(2, 0, 6)` isotropic line bundle `M_0 = ((1, 0), (1, 0), (0, 0); 0)`. Its quotient abelian surface `S_2 = A_a / ker(H_{M_0})` has exact Frobenius invariant factors `[2, 4]` (`dim H^0 = 8`), `16`-period Appell-Humbert quasi-periodicity error `6.135e-15` (planted semicharacter flip fault `2.0000`), exact `beta(z) alpha(z) = 0.0` on a rank `(2, 4, 2)` theta-matrix monad, and exact pointwise `|str_{b_0}(d_2)| = 5.551e-16`.

### 2.3 Theorem 2.3: Universal Weyl-Mumford `K >= 8` cycle theorem and `m <= 7` filtration wall `[T1][T2]`

Now drop the holomorphic complex restriction and allow arbitrary twisted complexes built from line bundles in full `NS(X_0) = Z^{12}` (including all mixed-place signatures `(8 - q, q, 0)` for `q = 0` to `8`, arbitrary shifts, and degenerate `A_a` bundles).

**Proof of `K >= 8`:** Suppose `M_1, ..., M_K in NS(X_0)` form a closed `Ext^1` cycle (`sum_{i=1}^K M_i = 0`) with cohomology indices `q_i = q_-(M_{a, i}) + q_-(M_{b, i}) >= 1` (plus optional zero-index shifts). On `A_b`, let `U_i = V_+(H_{b, i}) oplus ker(H_{b, i}) subset C^4` have dimension `4 - q_-(M_{b, i})`. If `sum_{i=1}^K q_-(M_{b, i}) <= 3`, then `dim(cap_{i=1}^K U_i) >= 4 - 3 = 1`, so there exists a nonzero vector `v in C^4` satisfying `v^* H_{b, i} v >= 0` for all `i`. Since `sum_i H_{b, i} = 0`, this forces `v^* H_{b, i} v = 0` for every `i`, and hence `H_{b, i} v = 0` for every `i`. By Theorem 2.1 (`17`-adic nondegeneracy on `A_b`), `ker(H_{b, i}) != 0` forces `M_{b, i} = 0` for every `i`. Therefore any closed cycle with at least one nonzero `A_b` step obeys `sum_{i=1}^K q_-(M_{b, i}) >= 4`. Applying the same subspace intersection to `A_a` shows that any closed cycle containing at least one nondegenerate `A_a` step obeys `sum_{i=1}^K q_-(M_{a, i}) >= 4`. Combining both bounds forces `sum_{i=1}^K (q_-(M_{a, i}) + q_-(M_{b, i})) >= 8`, and hence cycle length `K >= 8` for `q_- = 1` cycles (or total negative index `>= 8` in general).

**Vector-bundle extension and filtration corollaries `[T1]`:**
- Any `2`-step or `3`-step vector-bundle extension (`0 -> L_1^{r_1} -> E -> L_2^{r_2} -> 0` or `F_1 subset F_2 subset F_3 = E`) can only support closed cycles of length `K <= 3 < 4`, forcing `Delta b = 0` on every cycle and therefore `c_W(E) === 0` unconditionally.
- Any filtrable vector bundle of rank `<= 7` has `K <= 7 < 8`, preventing any single cycle from simultaneously coupling `A_b` with nondegenerate `A_a` polarizations.

In `verify_wave2q_biconnected_ch2_ch4_7of7_and_monad_bounds.py`, testing `21,000` random closed cycles in `NS(X_0) = Z^{12}` (`K = 2` to `8`) confirms `min sum q_b = 4`, `min sum q_a = 4`, and `min sum q_tot = 8` with `0` violations. Sharpness at `K = 8` is proved constructively by an explicit `8`-cycle of `(7, 1, 0)` (`q_- = 1`, `Delta k = 0`) line bundles whose `8 x 8` `Ext` table has `Ext^0 = []`, `Ext^8 = []`, and `Ext^k` equal to pure distance-`k` edges `(i, (i + k) mod 8)` for every `k = 1` to `7`.

### 2.4 Theorem 2.4: Compact Weil-lattice Heisenberg spreading wall and `deg <= 2` guardrail `[T1][T2][T4]`

On the real `16`-period Weil lattice `Lambda = O_F^4`, exact Frobenius normal form reduction proves the Pfaffian identity `chi(M_b) = 64 |N_{Q(sqrt(2))/Q}(68 b_0^2 - b_1^2 - 3 b_2^2)| >= 64` for every nonzero `M_b in NS(A_b)` (sharp at the non-`H`-invariant ample bundle `((1, 0), (8, 0), (1, 0))`, where `68 - 64 - 3 = 1` and `d_b = [2, 2, 4, 4]`; while every `H`-invariant step with `b_1 = b_2 = 0` satisfies `chi >= 64 * 68^2 = 295,936`).

For any minimal (acyclic-free) `L = 4` (`5`-term) holomorphic complex hitting the unique `r = 4` non-`M_b = 0` channel `(0, 4, 1, 4, M_a = 0)`, the condition `sum_{k=1}^4 M_{a, k} = 0` with PSD `M_{a, k}` forces `M_{a, k} = 0` for all `k = 1` to `4`, so all `4` steps must be strictly ample on `A_b`. By Minkowski's determinant inequality, `dim H^4(-M) >= (sum_{k=1}^4 chi(M_{b, k})^{1/4})^4 >= 4^4 * 64 = 16,384` unconditionally (`75,759,616` for `H`-invariant steps).

| Compact Weil-lattice `Lambda = O_F^4` channel | `d_a` invariant factors | `d_b` invariant factors | Exact `chi` (Heisenberg channels) | Tag |
| :--- | :--- | :--- | :---: | :---: |
| `(2, 0, 6)` isotropic `A_a` ray `((1, 0), (1, 0), (0, 0); 0)` | `[2, 4]` | `[]` | `8` | `[T2]` |
| Minimal non-`H`-inv ample `A_b` `(0; (1, 0), (8, 0), (1, 0))` | `[]` | `[2, 2, 4, 4]` | `64` | `[T2]` |
| Minimal `H`-inv ample `A_b` `(0; (1, 0), (0, 0), (0, 0))` | `[]` | `[2, 4, 136, 272]` | `295,936` | `[T2]` |
| Minimal `L = 4` (`5`-term) `M_a = 0` Minkowski floor (all / `H`-inv) | `[]` | Minkowski `4^4 * chi_min` | `>= 16,384` / `>= 75,759,616` | `[T1][T2]` |
| Minimal `L = 5` (`6`-term) `MIXED` `(2, 4)` (non-`H`-inv / `H`-inv) | `[2, 4]` | `[2, 2, 4, 4]` / `[2, 4, 136, 272]` | `512` / `2,367,488` | `[T2]` |
| `K = 8` `(7, 1, 0)` cycle step `M_0 = (v_{1a}, pos_b)` | `[2, 4, 16, 32]` | `[2, 4, 136, 272]` | `1,212,153,856` | `[T2]` |
| `K = 8` `(7, 1, 0)` cycle step `M_1 = (pos_a, v_{1b})` | `[2, 2, 4, 4]` | `[2, 2, 20, 315820]` | `1,616,998,400` | `[T2]` |
| `K = 8` `(7, 1, 0)` cup target `M_0 + M_1 = (6, 2, 0)` | `[2, 2, 12, 276]` | `[2, 2, 4, 4782716]` | `1,013,782,745,088` | `[T2]` |

**Negative-claim guardrail (`deg <= 2` positive-weight control) `[T1][T2]`:** Using an explicit `8`-point positive-weight `Z[sqrt(2)]` measure (pairing `(1, 0)` with half weight on `(0, 1)` to zero all cross-place products between `v = 1` and `v = 2`), we confirm `deg <= 2` `A X B^T = 0` is satisfied to `3.553e-15` with `c_W = 24.0 > 0`. Therefore positive-weight degree-`0` extension obstructions cannot be claimed at `ch_2` alone; the genuine walls are Theorems 2.1 to 2.3 and the multi-channel Heisenberg spreading above.

## Exact open frontiers for Wave 2r `[T4]`

1. **Frontier 1 (Hypothesis H1 on `E_i^{16}`):** Wave 2q completely closes the quiver-connectivity bottleneck by building a bridge-free `62`-orbit `1`-component biconnected strictly-positive-weight rank-1 graph (`446,852` vertices, `593,664` edges, `comps = 1`, `artic = 0`, `min_deg = 2`) solving simultaneous `7/7` on both `ch_2` and all five Clifford axes of `ch_4` (`1,912,960` slots `< 1.60e-12`), `FOURTH.md` `rho = 0.626112`, and `TRIANGLE.md` `t -> 1^+`, plus a `74`-orbit `K_{2, 4}` `P^1`-diamond enrichment opening local `Sym^2` return nullity on all `4/4` active `dim = 2` orbits. The exact remaining task is constructing explicit global `b^2 = 0` arrow matrices (with `FLAGS.md` `5`-Clifford span and exact corner mass ratios) on a `P^1`-enriched biconnected dense `Z^8` flag graph.
2. **Frontier 2 (Hypothesis H4.2 on compact `X_0 = C^8 / Lambda`):** Wave 2q rules out every `L <= 3` multi-bundle holomorphic monad `A -> B -> C`, every `4`-term holomorphic line-bundle complex, every `2`-step or `3`-step vector-bundle extension, and every `K <= 7` twisted-complex cycle or rank-`<= 7` filtrable vector bundle on `X_0`. The only remaining compact escapes inside finite line-bundle twisted complexes are `L >= 4` (`5`-term+) holomorphic complexes (facing `>= 16,384` to `75,759,616` Heisenberg channels) and `K >= 8` indefinite `(7, 1, 0)` cycles (facing `> 10^{12}` Heisenberg channels in `H^2(M_0 + M_1)`), alongside genuinely non-filtrable higher-rank semi-homogeneous or Fourier-Mukai bundles.
