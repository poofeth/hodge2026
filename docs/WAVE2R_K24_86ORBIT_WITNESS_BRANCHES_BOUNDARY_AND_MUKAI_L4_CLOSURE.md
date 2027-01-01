# Wave 2r Thread 4r report

This report documents the mathematical proofs and programmatic audits for Wave 2r Thread 4r of `poofeth/hodge2026`. All numerical checks run in the standalone verifier `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py` using Python 3 standard library code and a portable C++20 (`-std=c++20 -O3 -pthread`) shared library with zero external packages and zero macOS-only headers.

## Epistemic tags

We tag every claim with one of four levels:

- `[T1]` Exact algebraic, geometric, or arithmetic proof.
- `[T2]` Direct programmatic check in `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py` with positive controls and planted-fault controls, recorded in `receipts/wave2r_t4r_receipt.json`.
- `[T3]` Quantitative scaling or degree-of-freedom estimate.
- `[T4]` Exact open boundary where constructive routes remain untested or unclosed.

## Executive summary

On Frontier 1 (`H1` on `E_i^{16}`), we tested whether two-torsion `K_{2,4}` fan labels from `FAN.md` realize `b^2 = 0` globally across Wave 2q's `74`-orbit `P^1`-diamond graph, and whether a local `K_{2,4}` diamond or intermediate compensator cancels the single complex-rank-4 endpoint square of `BRANCHES.md`.

- `[T1][T2]` Three independent obstructions block global scalar two-torsion `K_{2,4}` `b^2 = 0` on Wave 2q's `74`-orbit graph. All 4 of 4 Wave 2q `P^1` diamonds have non-square rational `2 x 2` Gram determinants, `68` of `74` orbits participate in `940,416` isolated `path_count == 1` length-2 squares, and pairing standard and Pythagorean frames inside a single plane spawns `28` of `32` intersection points outside `E_i[2]`.
- `[T1][T2]` We built two constructive repairs. First, an unequal-multiplicity matrix ansatz (`E_k = B_k P`, `D_j = P^{-1} C_j`, `C_1 B_1 = C_2 B_2`, `C_3 B_3 = C_4 B_4`) gives exact `256`-point `E_i[4]^2` `b^2 = 0` and generates the full endomorphism algebra `End(V)` without slope projectors after equal-ratio aggregation across `m = (1,1,1,1,1,1)`, `(2,2,2,1,1,2)`, `(3,3,3,2,2,3)`, and `(3,3,3,1,1,3)`. Second, we found explicit `45`-degree square-determinant orthogonal pairs `(e_1, e_2)` inside `U^perp cap Z^8` on all 4 of 4 active `dim = 2` orbits and glued them with `4` `dim = 4` orbits `F45_glue` into an `86`-orbit (`668,036` vertices, `962,304` edges) `1`-component biconnected strictly positive `7/7` witness (`rho = 0.640142`, all 5 Clifford axes `||N_{C_k}(ch_4)||_2 <= 3.246e-11`, `max |slot| <= 2.736e-12`).
- `[T1][T2][T4]` On `BRANCHES.md`, cancelling the single rank-4 endpoint square against frozen forward branches fails by three exact obstructions. A finite-box translation boundary theorem forces at least `2(|T| - 1)` unmatched pairs per translated coordinate in `b_F c + c b_F`. All `8` of `8` vectors in the Householder frame `W_hh` are independent of `e_1` and give `0` of `8` square-determinant `2`-planes. Replacing the single rank-4 square by a local `K_{2,4}` diamond injects `3` directions in `span(e_1, e_2)` into `m_2` and creates `3` fresh uncanceled rank-4 squares along `e_3`, while iterative rectangle closure grows from `4` to `32` uncanceled squares (same-frame) and from `6` to `678` (distinct-frame) in `5` steps.

On Frontier 2 (`H4.2` on compact `X_0 = C^8 / Lambda = A_a x A_b`), we tested non-filtrable Mukai simple semi-homogeneous bundles `E = pi_* L` and quantified finite-rank bilinear overdetermination on the minimal `L = 4` (`5`-term) complex on `Lambda = O_F^4`.

- `[T1][T2]` Exact `6 x 6` Hermite Normal Form proves `[NS_full(A_a) : Z[sqrt(2)]^3] = 2,048` and `[NS_full(A_b) : Z[sqrt(2)]^3] = 2,048`. Inside `NS_full(A_b)`, the principal polarization `Theta_b = ((1/2, -1/4), (-4, 2), (1/2, -1/4))` (`d_b = [1, 1, 1, 1]`, `chi = 1`) has exact diagonal `4 x 4` Siegel period matrix `diag(omega^2, omega^2, omega, omega)` (`tau_offdiag_max = 8.88e-15`), which proves `A_b ~= E_omega^4` as a principally polarized abelian fourfold. Because `dim H^0(Theta_b) = 1` forces every `L = 4` complex on `Theta_b` to collapse into `L <= 1` constant matrices (`d_4 = 0`), the smallest nontrivial ample step in `NS_full(A_b)` is `b_min / 2 = O_{E_omega^4}(1, 1, 2, 2)` (`chi = 4`, `L = 4` floor `1,024`).
- `[T1][T2]` The `17`-adic nondegeneracy theorem extends to all rational slopes `NS_F(A_b)_Q \ {0}` (`1,000` of `1,000` random slopes nondegenerate). We constructed an explicit degree-`4` Lagrangian isogeny `pi: Y -> A_b` giving a simple rank-`4` non-filtrable bundle `E_4 = pi_* L` (`delta_b = b_min / 4`, `chi = 1`, `End(E_4) = C`, `delta_b notin NS_full(A_b)`). Pullback along `[N]^*` preserves Kunneth vanishing (`p_b in {0, 4}`), so Wave 2q Theorem 2.2 (`L <= 3` `c_W = 0`) and Theorem 2.3 (Weyl-Mumford `K >= 8`) hold for all semi-homogeneous complexes of arbitrary ranks and rational slopes.
- `[T1][T2][T4]` Exact `1D` and `4D` Riemann theta multiplication on `A_b ~= E_omega^4` proves exact Koizumi surjectivity (`16,384 / 16,384`) for `1M x 3M -> 4M` on `b_min` (`chi = 64`), and shows that uniform finite-rank `L = 4` complexes `(R, R, R, R, R)` have `net_DoF / H^4_slots < 1/64 = 1.5625%` independent of `R` and `chi_1`. We also proved the pure `M_a = 0` `L = 4` `a_0`-slice supertrace theorem (`str_{a_0}([d^{(B)}, eta_{-1}^{(B)}]) = 0`, verified to `1.99e-15`), which forces `c_W(E^bullet) = 0` on every `5`-term complex with `d^{(A)} = 0`. Coupled `(M_b = 0) + (M_a = 0)` `L = 4` complexes and `L >= 5` (`MIXED` `(2, 4)`) remain open `[T4]`.

## Frontier 1 (H1 on E_i^16)

### Section 1A. Three obstructions on the 74-orbit graph

We reconstructed Wave 2q's exact `12`-orbit `B_8` graph, `62`-orbit biconnected witness, and `74`-orbit `P^1`-diamond enrichment from `DENSE_GEN_12` (`51` `H_set` subsets plus `12` `B_8` orbits, deduplicated under `P_stab` of order `4,608`, plus `12` `P^1` diamond orbits). The full-graph audit in `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py` establishes three separate obstructions against assigning `FAN.md` scalar two-torsion `K_{2,4}` labels globally across the `74`-orbit graph.

#### Non-square Gram determinants on all 4 Wave 2q P^1 diamonds `[T1][T2]`

A `FAN.md` two-torsion `K_{2,4}` fan on a `2`-plane `P_2 = W_4 cap U^perp` requires four lines `(1, 0)`, `(0, 1)`, `(1, 1)`, `(-1, 1)` in an orthonormal basis of `P_2` so that `(1, 0) perp (0, 1)` and `(1, 1) perp (-1, 1)` both hold in the Euclidean metric of `R^8`. A rational `2`-plane `P_2 subset Q^8` admits two equal-norm orthogonal rational vectors if and only if the `2 x 2` Gram determinant `det(G)` of any rational basis of `P_2` is a rational square.

We computed exact rational Gram matrices of `w_1 = proj_{U^perp}(v_c)` and `w_2 = proj_{U^perp}(v_d)` on all four Wave 2q `P^1` diamonds:

| Active `dim = 2` orbit | Exact `det(G)` | Rational square | Squarefree part | Angle `(w_1, w_2)` |
| --- | --- | --- | --- | --- |
| `DG_d2_36` | `2765/19` | `false` | `52535` | `106.29 deg` |
| `DG_d2_46` | `3188/39` | `false` | `31083` | `98.71 deg` |
| `DG_d2_78` | `483/20` | `false` | `2415` | `69.88 deg` |
| `DG_d2_79` | `1192/89` | `false` | `26522` | `86.14 deg` |

Because `0` of `4` diamonds have rational-square `det(G)`, none of the four Wave 2q `P^1` diamonds supports a `45`-degree `FAN.md` two-torsion `K_{2,4}` fan in its `2`-plane `W_4 cap U^perp`.

#### Isolated `path_count == 1` rank-4 squares across `68` of `74` orbits `[T1][T2]`

By `BRIDGE.md`, for two rank-1 transitions `u -> v -> w` along linearly independent lines `L_1 != L_2` in `C^8`, the composition map `Ext^1(v, w) tensor Ext^1(u, v) -> Ext^2(u, w)` is injective on the rank-4 (`dim(L_1 + L_2) = 2`) summand. Whenever a pair of vertices `(u, w)` at graph distance `2` has exactly one intermediate vertex `v` (`path_count == 1`), no second path `u -> v' -> w` exists to cancel the product, so `b^2 = 0` forces `b_{w, v} b_{v, u} = 0`. For scalar (rank-1) nonzero arrow weights on every edge, even a single `path_count == 1` length-2 pair is an exact obstruction.

We ran an exhaustive C++20 length-2 multiplicity audit across every vertex in all three graphs and compared against the complete Boolean cube `Q_8` (all `2^8 = 256` subsets, `dim 0` to `8`) as a positive control:

| Graph | Orbits | Vertices | Rank-1 edges | `p1` same-dim | `p1` diff-dim | Total `p1` pairs | Orbits with `p1` | Orbits where all edges hit `p1` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `B_8` `12`-orb (`dim 2..6`) | `12` | `4,868` | `21,504` | `37,248` | `22,272` | `59,520` | `6 / 12` | `3 / 12` |
| Wave 2q `62`-orb | `62` | `446,852` | `593,664` | `643,968` | `148,992` | `792,960` | `58 / 62` | `29 / 62` |
| Wave 2q `74`-orb (`P^1`) | `74` | `557,444` | `824,064` | `708,480` | `231,936` | `940,416` | `68 / 74` | `22 / 74` |
| Positive control `Q_8` (`dim 0..8`) | `1` cube | `256` | `1,024` | `0` | `0` | `0` | `0` | `0` |

The exact scope of this obstruction `[T1]` is narrow. In `Q_8`, every length-2 pair `(u, w)` has `path_count == 2` (`0` isolated squares) because all dimensions `0` to `8` are present. The `940,416` isolated pairs on the `74`-orbit graph occur because the graph omits `dim 1` and `dim 7` vertices and because non-aligned `Z^8` subspaces meet along single `dim 3` bridges. Omitting `dim 1` and `dim 7` cuts half of all `dim 2 -> 1 -> 2` and `dim 6 -> 7 -> 6` squares. This rules out scalar nonzero `b^2 = 0` arrows on the unextended `74`-orbit flag graph. It does not rule out higher-rank matrix blocks with orthogonal images (`B_{w,v} B_{v,u} = 0`) or graphs that add `dim 1`, `dim 7`, and external rectangle closures `[T4]`.

#### Pythagorean `K_{2,8}` dual-fan torsion obstruction on `E_i[8]^2` `[T1][T2]`

Even inside a single `det(G) = 1` plane, attempting to widen `K_{2,4}` to `K_{2,8}` by combining the standard axes `(1, 0), (0, 1)` with a Pythagorean rotated frame `(3, 4), (-4, 3)` breaks two-torsion closure. On `E_i[8]^2`, the cross-path `1 -> 0 -> 5` solves `x in K_8 = {(0, 0), (0, 4)}` and `3x + 4y = 0 mod 8`. This yields `32` intersection points, of which `28` have `y notin E_i[2]` (order `4` or `8` torsion). By contrast, `FAN.md`'s `45`-degree `K_{2,4}` pair `x in K_8` and `x + y = 0 mod 8` yields `2` points, with `0` points outside `E_i[2]`.

### Section 1B. Constructive repairs for K_{2,4} fans and the 86-orbit 7/7 witness

#### Base `FAN.md` engine and planted-fault controls `[T2]`

We re-implemented the `256`-point `E_i[4]^2` `b^2 = 0` scanner in `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py` for arbitrary block-matrix dimensions `(m_0, m_1, m_2, m_3, m_4, m_5)`. On the base `(1, 1, 1, 1, 1, 1)` `FAN.md` labels, the scanner confirms `0` return overlaps, `48` canceling pairs, `96` nonzero local products, and `max_err = 0.0`. Flipping the sign on edge pair `(0, 1)` and `(1, 0)` raises `max_err` to `2.0`, and colliding the cosets of `(1, 0)` with `(0, 1)` produces `4` return overlaps.

#### Unequal-multiplicity irreducible `b^2 = 0` `K_{2,4}` two-torsion fans `[T1][T2]`

In `FAN.md`, all six vertices of `K_{2,4}` carry rank `1`, which fixes equal weights on the `4` middle branches and the `2` endpoints. We lifted this rank constraint by assigning vector spaces `V_i = C^{m_i}` with `m_0 = m_1 = m_2 = m_5 = M` and arbitrary `m_3 = m_4 = m_3' >= 1`. Denote the arrow blocks by `B_j: V_0 -> V_j`, `C_j: V_j -> V_0`, `D_j: V_j -> V_5`, and `E_j: V_5 -> V_j` for `j = 1, 2, 3, 4`. Choose invertible `M x M` matrices `B_1`, `C_1`, `B_2`, and `P`, and set `C_2 = C_1 B_1 B_2^{-1}`. Next choose an `m_3' x M` matrix `B_3`, an `M x m_3'` matrix `C_3`, and an invertible `m_3' x m_3'` matrix `G_3`, and set `B_4 = G_3 B_3` and `C_4 = C_3 G_3^{-1}`. Finally, couple vertex `5` by `E_j = B_j P` and `D_j = P^{-1} C_j`.

Because `C_1 B_1 = C_2 B_2`, `C_3 B_3 = C_4 B_4`, `D_j B_j = P^{-1} C_j B_j`, `E_j D_j = B_j C_j`, and `C_j E_j = C_j B_j P`, every one of the `48` canceling pairs on `E_i[4]^2` cancels identically in matrix multiplication. Furthermore, after equal-ratio aggregation of parallel `(u, v)` arrows (`R_j = B_j + D_{pair(j)}` and `S_j = C_j + E_{pair(j)}`) with zero slope projectors supplied to the generator list, the associative algebra generated by `{I, R_1..R_4, S_1..S_4}` equals the full matrix algebra `End(V)` (`dim = N^2`):

| Multiplicity tuple `m` | Total rank `N` | `dim End(V)` | Aggregated algebra dim (no projectors) | `E_i[4]^2` `256`-pt `b^2` max err | Planted `C_2` fault `b^2` err |
| --- | --- | --- | --- | --- | --- |
| `[1, 1, 1, 1, 1, 1]` | `6` | `36` | `36` (`irreducible`) | `0.0` | `n/a` |
| `[2, 2, 2, 1, 1, 2]` | `10` | `100` | `100` (`irreducible`) | `0.0` | `2.0` |
| `[3, 3, 3, 2, 2, 3]` | `16` | `256` | `256` (`irreducible`) | `3.55e-15` | `n/a` |
| `[3, 3, 3, 1, 1, 3]` | `14` | `196` | `196` (`irreducible`) | `1.33e-15` | `n/a` |

This proves that `K_{2,4}` two-torsion fans do not force equal vertex multiplicities and remain irreducible without slope projectors.

#### Constructive `86`-orbit glued `45`-degree `K_{2,4}` biconnected `7/7` witness `[T1][T2]`

To replace Wave 2q's non-square-determinant `P^1` diamonds with exact `FAN.md` geometry inside `Z^8`, we solved for integer orthogonal equal-norm pairs `(e_1, e_2)` inside `U^perp cap Z^8` on all 4 of 4 active `dim = 2` orbits `U = span(v_a, v_b)` of `H_51`:

| Active `dim = 2` orbit | `e_1 in U^perp cap Z^8` | `e_2 in U^perp cap Z^8` | `|e_1|^2 = |e_2|^2` | `det(G)` | Glued `H_51` superset |
| --- | --- | --- | --- | --- | --- |
| `DG_d2_36` | `(0, 0, 0, 1, 1, 0, 0, 0)` | `(1, -1, 0, 0, 0, 0, 0, 0)` | `2` | `4` (`2^2`) | `(3, 4, 6)` |
| `DG_d2_46` | `(1, 2, 0, 0, 0, 0, 0, 0)` | `(0, 0, 1, 0, 0, 2, 0, 0)` | `5` | `25` (`5^2`) | `(3, 4, 6)` |
| `DG_d2_78` | `(0, 1, 0, 0, 0, 0, 0, 0)` | `(0, 0, 1, 0, 0, 0, 0, 0)` | `1` | `1` (`1^2`) | `(0, 7, 8)` |
| `DG_d2_79` | `(0, 1, 0, 0, 0, -1, 1, 0)` | `(0, 0, 1, 0, -1, 0, 0, -1)` | `3` | `9` (`3^2`) | `(3, 7, 9)` |

On every orbit, `e_+ = e_1 + e_2` and `e_- = -e_1 + e_2` satisfy `e_+ perp e_-` and `|e_+|^2 = |e_-|^2 = 2 |e_1|^2`, and the exact rational reflections satisfy `S(U + e_1) + S(U + e_2) = S(U) + S(U + e_1 + e_2) = S(U + e_+) + S(U + e_-)`. Attaching these `20` orbits (`4` fans x `5` new orbits each) to the `62`-orbit base without external gluing creates `36,864` articulation points (recorded as a planted connectivity fault). Adding `4` `dim = 4` gluing orbits `F45_glue = span(v_a, v_b, v_c, e_1)` connects each `F45_1` middle vertex directly to an existing `H_51` neighbor `span(v_a, v_b, v_c)` disjoint from `U` and removes every articulation point.

The resulting `86`-orbit witness passes all `7/7` tests directly over the full `4,608`-element stabilizer group `P_stab` (`668,036` distinct vertices, `962,304` rank-1 edges, `5 x 382,592 = 1,912,960` `ch_4` slots):

| Check on `86`-orbit `45`-deg `K_{2,4}` witness | Verified value | Pass threshold / control |
| --- | --- | --- |
| Graph topology (`comps`, `artic_pts`, `min_deg`) | `1`, `0`, `2` | Planted unglued `82`-orb has `36,864` `artic_pts` |
| Strict positive weights (`min w_j`, `max w_j`) | `0.000500`, `0.090649` | `86 / 86` orbits `>= 5e-4` |
| LP residual (`phase1`, `max_eq`, `min_ge`) | `-1.83e-17`, `1.42e-13`, `1.03e-15` | Exact basis polish |
| Direct full-`4,608` `ch_2` max relative error | `6.946e-13` | `F_tot = 13.747602`, `u_lo = 1.0` |
| Direct full-`4,608` `||N_{C_k}(ch_4)||_2` (5 axes) | `2.916e-11` to `3.246e-11` | `max |slot| <= 2.736e-12` across `1,912,960` slots |
| Planted `+10%` single-orbit weight fault | `||N(ch_4)||_2 = 12.920575` | `4.0e11x` above baseline |
| `FOURTH.md` invariant `rho` | `0.640142` | Strictly inside `(11/21, 1) = (0.5238, 1)` |
| `TRIANGLE.md` `t > 1` flow (`t = 1.0001` to `2.00`) | `5 / 5` `TRI_OK = true` | `m_P = 0.50006` to `0.45561`, `trA = 6.0` to `4.291816` |
| `Sym^2` nullity on `4` active `dim = 2` and `4` top caps | `1` on all `4` `d2` out and `4` top in | `deg_out` `6` or `7`, `top deg_in = 4`, `rk = 3` |

Axis-by-axis direct `4,608`-element `N_{C_k}(ch_4)` norms on all `1,912,960` slots:

| Clifford axis | `||N_{30}||_2` | `||N_{21}||_2` | Total `||N_{C_k}(ch_4)||_2` | Max single slot |
| --- | --- | --- | --- | --- |
| `XII` | `8.253e-12` | `3.139e-11` | `3.246e-11` | `2.665e-12` |
| `ZII` | `8.061e-12` | `2.802e-11` | `2.916e-11` | `1.393e-12` |
| `JJI` | `8.239e-12` | `3.137e-11` | `3.243e-11` | `2.714e-12` |
| `JXJ` (`P`) | `7.224e-12` | `2.909e-11` | `2.998e-11` | `2.736e-12` |
| `JZJ` | `8.308e-12` | `3.137e-11` | `3.246e-11` | `2.691e-12` |

One exact open boundary remains `[T4]`. Every local `45`-degree `K_{2,4}` diamond inside the `86`-orbit graph has exact square `det(G)` and supports local `FAN.md` two-torsion `b^2 = 0` arrows with unequal multiplicities. However, the full `86`-orbit graph still contains `1,235,328` `path_count == 1` length-2 pairs outside those local fans. Global `b^2 = 0` on the entire `86`-orbit graph requires either closing the external `dim 1` and `dim 7` bridges or using orthogonal matrix kernels on the external edges.

### Section 1C. Cancelling the single rank-4 endpoint square in BRANCHES.md

In `BRANCHES.md` and `verify_86_branches.py`, four independent forward branches join a simple socle `s^*` to a simple head `t^*` with `b_F^2 = 0`, and adding a single complex-rank-2 closing arrow `c: t^* -> s^*` makes the coefficient system irreducible while violating `b^2 = 0` on the single complex-rank-4 endpoint square. We proved three exact obstructions against cancelling that endpoint square while keeping the forward branches `b_F` frozen.

#### Finite-box translation-boundary theorem for `b_F c + c b_F` `[T1][T2]`

Suppose `b_F` acts on a finite coordinate set `T subset R` (`|T| >= 2`) by differences along a coordinate, and `c` translates that coordinate by a nonzero step `S != 0`. Because `T` is finite and non-periodic, the boundary points satisfy `max(T) + S notin T` and `min(T) - S notin T`. Therefore `b_F c` produces outgoing arrows from `min(T)` that `c b_F` cannot reach, and `c b_F` produces incoming arrows to `max(T)` that `b_F c` cannot reach. Those boundary points force at least `2(|T| - 1)` unmatched pairs per translated coordinate. On the finite box `K = 4` (`|T| = 9`, `S = 2`), `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py` counts `matched = 42`, `only_bc = 14`, and `only_cb = 14` (`28 >= 16`). On the planted periodic control (replacing `T` by `Z / 9Z`), the mismatch vanishes (`matched = 72`, `only_bc = 0`, `only_cb = 0`).

#### Householder frame `W_hh` metric audit `[T1][T2]`

In `verify_86_branches.py`, the second branch frame is the Householder reflection `W_hh = I_8 - 2 v v^T / |v|^2` for `v = (1, 2, 3, 4, 5, 6, 7, 8)`. All `8` of `8` columns `w_i` of `W_hh` are linearly independent of `e_1`, and `0` of `8` `2`-planes `span(e_1, w_i)` have a rational-square `det(G)`:

`det(G(e_1, w_i))` for `i = 0` to `7` equals `203/10404`, `2600/2601`, `1155/1156`, `2597/2601`, `10379/10404`, `288/289`, `10355/10404`, and `2585/2601`. None of these is a rational square, so no `45`-degree `K_{2,4}` two-torsion compensator can bridge `e_1` to any direction in `W_hh`.

#### Compensator cascade on the `61`-vertex model and local `K_{2,4}` diamonds `[T1][T2][T4]`

We tested the exact `61`-vertex branch offset model from `verify_86_branches.py` (`configs = [(1,2,2,3), (1,2,2,3), (2,1,3,1), (0,3,1,2)]`).

- The base forward model (`add_close = false`) has `0` uncanceled rank-4 squares.
- Adding `close: dst -> src` on a `1`-coordinate planted control leaves `0` uncanceled rank-4 squares.
- Adding `close: dst -> src` on the `2`-coordinate model produces `18` uncanceled rank-4 squares when branches share a frame and `30` uncanceled rank-4 squares when branches use distinct frames.
- Replacing a single rank-4 path `t^* -> s^* -> m_2` (directions `e_1`, `e_2`) by a local `K_{2,4}` diamond with `3` new intermediate vertices `z_2, z_3, z_4 -> m_2` injects `3` directions `(1, 0, 0)`, `(-1, 1, 0)`, `(1, 1, 0)` into `m_2`. Because `m_2` also emits a branch arrow `m_2 -> m_{2,3}` along the independent coordinate `e_3 = (0, 0, 1)`, all `3` cross products with `e_3` are nonzero, which spawns `3` fresh uncanceled rank-4 squares `z_j -> m_2 -> m_{2,3}`.
- Iteratively inserting rectangle compensators for every uncanceled rank-4 square on a minimal `2`-branch `2D` model does not terminate:

| Closure step | Same-frame edges | Same-frame uncanceled squares | Distinct-frame edges | Distinct-frame uncanceled squares |
| --- | --- | --- | --- | --- |
| `0` | `25` | `4` | `25` | `6` |
| `1` | `33` | `12` | `37` | `28` |
| `2` | `57` | `16` | `91` | `76` |
| `3` | `89` | `16` | `211` | `160` |
| `4` | `121` | `24` | `449` | `364` |
| `5` | `169` | `32` | `961` | `678` |

This result sets an exact scope and leaves a concrete open route `[T4]`. It rules out local `K_{2,4}` compensators and finite-step rectangle extensions attached to a frozen non-periodic `b_F`. Closing `BRANCHES.md` with `b^2 = 0` and full irreducibility requires either periodic closure on a finite torsion torus (matching the periodic control above) or a global coupled deformation of both `b_F` and `c` inside a closed cube or `K_{2,4}`-tileable polytope.

## Frontier 2 (H4.2 on compact X_0 = C^8 / Lambda = A_a x A_b)

### Section 2A. Full integral lattice NS_full(X_0) and the A_b ~= E_omega^4 isomorphism

In Wave 2q, line bundles on `X_0 = C^8 / O_F^4 = A_a x A_b` were parameterized over the integer sublattice `Z[sqrt(2)]^3` of the `F`-invariant Neron-Severi group, where the minimal ample class `b_min = ((1,0), (8,0), (1,0))` had `d_b = [2, 2, 4, 4]` and `chi(b_min) = 64`. We computed the exact integral lattice `NS_full(A_a)` and `NS_full(A_b)` of all `F`-invariant `(1, 1)` forms whose alternating pairing `E(x, y) = Im H(x, y)` is integer-valued on `Lambda_a` and `Lambda_b`.

#### Exact Hermite Normal Form index `[T1][T2]`

Evaluating `E` on all `28` pairs of basis vectors for each of the `6` generators of `Z[sqrt(2)]^3` and reducing the `28 x 6` integer matrix to Hermite Normal Form yields identical `6 x 6` upper-triangular matrices on both `A_a` and `A_b` with diagonal entries `(2, 4, 2, 4, 4, 8)`. Their product proves:

`[NS_full(A_a) : Z[sqrt(2)]^3] = 2 * 4 * 2 * 4 * 4 * 8 = 2,048`

`[NS_full(A_b) : Z[sqrt(2)]^3] = 2 * 4 * 2 * 4 * 4 * 8 = 2,048`.

#### Principal polarization `Theta_b` and exact isomorphism `A_b ~= E_omega^4` `[T1][T2]`

Using the inverse of the Hermite Normal Form, we found an explicit principal polarization inside `NS_full(A_b)`:

`Theta_b = ((1/2, -1/4), (-4, 2), (1/2, -1/4))`.

Computing a symplectic Frobenius basis `U in GL(8, Z)` and the `4 x 4` Siegel period matrix `tau` for four key classes in `NS_full(A_b)` gives:

| Class in `NS_full(A_b)` | Frobenius type `d_b` | `chi = Pf(E)` | Max off-diagonal `|tau_{ij}|` | Diagonal `tau` |
| --- | --- | --- | --- | --- |
| `Theta_b = ((1/2,-1/4), (-4,2), (1/2,-1/4))` | `[1, 1, 1, 1]` | `1` | `8.882e-15` | `diag(omega^2, omega^2, omega, omega)` |
| `b_min / 2 = ((1/2,0), (4,0), (1/2,0))` | `[1, 1, 2, 2]` | `4` | `1.986e-15` | `diag(omega^2, omega, 2 omega^2, 2 omega)` |
| `b_min = ((1,0), (8,0), (1,0))` | `[2, 2, 4, 4]` | `64` | `5.024e-15` | `diag(2 omega^2, 2 omega, 4 omega^2, 4 omega)` |
| Minimal `H`-invariant `((1/2,-1/4), 0, 0)` | `[1, 1, 68, 68]` | `4,624` | `2.079e-14` | `diag(omega^2, omega^2, 68 omega, 68 omega)` |

Because `Theta_b` has `d_b = [1, 1, 1, 1]` and diagonal Siegel period matrix with entries `omega = (1 + i sqrt(3))/2` and `omega^2 = (-1 + i sqrt(3))/2` (both defining the same elliptic curve `E_omega = C / (Z + Z omega)`), `A_b` is isomorphic to `E_omega^4` as a principally polarized abelian fourfold. Under this isomorphism, `b_min` corresponds to `O_{E_omega^4}(2, 2, 4, 4)` and `b_min / 2` corresponds to `O_{E_omega^4}(1, 1, 2, 2)`.

One scope distinction is exact `[T1]`. The `F`-invariant lattice `NS_full(A_b) = NS_F(A_b)` has rank `6`, whereas the full Neron-Severi group `NS(E_omega^4)` has rank `16`. Individual single-factor classes such as `O_{E_omega^4}(1, 0, 0, 0)` exist in `NS(E_omega^4)` but do not lie in `NS_F(A_b)`.

#### Exact `2`-adic residue law and the `Theta_b` (`chi = 1`) collapse theorem `[T1][T2]`

Enumerating all `4^6 = 4,096` residue classes of `NS_full(A_b) / 4 NS_full(A_b)` proves that every class in `NS_full(A_b)` satisfies `chi mod 16 in {0, 1, 4, 7, 9, 12, 15}`. In particular, no class in `NS_full(A_b)` has `chi in {2, 3, 5, 6}`.

For the principal polarization `Theta_b` (`chi = 1`), `dim H^0(A_b, Theta_b) = 1`, spanned by a single nonzero theta function `theta_0(z)`. Therefore every step differential `d_k: O(k Theta_b)^{r_k} -> O((k+1) Theta_b)^{r_{k+1}}` has the factored form `d_k(z) = C_k theta_0(z)` for a constant `r_{k+1} x r_k` complex matrix `C_k`. Because `theta_0(z)` is a non-zero-divisor, `d_{k+1} d_k = 0` holds if and only if `C_{k+1} C_k = 0`. A complex of constant matrices splits as a direct sum of `L <= 1` two-term complexes and isolated terms, which forces the `L = 4` differential `d_4` to vanish identically. Consequently, the smallest ample step in `NS_full(A_b)` with `dim H^0 >= 2` is `b_min / 2 = O_{E_omega^4}(1, 1, 2, 2)` (`chi = 4`), whose `L = 4` (`4^4 chi`) Heisenberg slot floor is `1,024` (reduced by `16x` from `16,384` on `Z[sqrt(2)]^3`).

### Section 2B. Non-filtrable Mukai simple semi-homogeneous bundles

#### Unconditional `17`-adic nondegeneracy on rational slopes `[T1][T2]`

For any rational slope `delta_b in NS_F(A_b)_Q \ {0}`, multiplying by a positive integer `N` clears denominators (`N delta_b in NS_F(A_b) \ {0}`) without changing the signature of the Hermitian form `H_b(delta_b)`. Therefore the `17`-adic nondegeneracy theorem from Wave 2q holds for every nonzero rational slope in `NS_F(A_b)_Q`, so every nonzero `F`-invariant rational slope has `0` zero eigenvalues. In `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py`, all `1,000` of `1,000` random rational slopes had `0` zero eigenvalues, while the planted fault changing the `68` scaling factor to `64` produced signature `(2, 0, 2)` on `((1,0), (8,0), (0,0)) / 4`.

#### Explicit degree-`4` Lagrangian isogeny construction of `E_4 = pi_* L` `[T1][T2]`

By Mukai's theorem on simple semi-homogeneous vector bundles on abelian varieties, a rational class `delta_b in NS(A_b)_Q` with rational Frobenius divisors `(a_1/b_1, ..., a_4/b_4)` (in lowest terms) is the slope `c_1(E) / rk(E)` of a simple semi-homogeneous bundle `E = pi_* L` of rank `r = prod b_i` and Euler characteristic `chi(E) = r Pf(delta_b) = prod a_i`, pushed forward along a Lagrangian isogeny `pi: Y -> A_b` of degree `r`.

We verified a six-bundle Mukai census on `A_b`:

| Mukai bundle | Rational slope `delta_b` | Rational Frobenius divisors | Mukai rank `r` | `chi(E)` |
| --- | --- | --- | --- | --- |
| `E_4` | `b_min / 4` | `(1/2, 1/2, 1, 1)` | `4` | `1` |
| `E_16` | `Theta_b / 2` | `(1/2, 1/2, 1/2, 1/2)` | `16` | `1` |
| `E_64` | `b_min / 8` | `(1/4, 1/4, 1/2, 1/2)` | `64` | `1` |
| `E_81a` | `b_min / 3` | `(2/3, 2/3, 4/3, 4/3)` | `81` | `64` |
| `E_81b` | `Theta_b / 3` | `(1/3, 1/3, 1/3, 1/3)` | `81` | `1` |
| `E_256` | `Theta_b / 4` | `(1/4, 1/4, 1/4, 1/4)` | `256` | `1` |

For `E_4` (`delta_b = b_min / 4`), we constructed the exact degree-`4` Lagrangian sublattice `Lambda_Y subset Lambda_b` scaled by `2` on the first two symplectic basis vectors (`ker(pi) ~= (Z/2Z)^2`). Pulling back `E_{b_min} / 4` to `Lambda_Y` gives an integral symplectic form with Frobenius divisors `[1, 1, 1, 1]`, so a principal line bundle `L` on `Y` exists. All `3` of `3` nonzero elements of `ker(pi)` pair non-integrally with `Lambda_Y` under `E_{b_min} / 4`, which proves the `4` translation twists of `L` are pairwise non-isomorphic and `End(E_4) = C` (`E_4` is simple). Because `E_{b_min} / 4` has half-integer entries on `Lambda_b`, `delta_b notin NS_full(A_b)`, so `E_4` cannot be filtered by line bundles in `NS_full(A_b)`.

#### Extension of `L <= 3` supertrace vanishing and Weyl-Mumford `K >= 8` to semi-homogeneous bundles `[T1][T2]`

Let `E^bullet` be any bounded complex of `F`-invariant semi-homogeneous bundles on `X_0 = A_a x A_b` of arbitrary ranks and rational slopes. Choose a common denominator `N` so `[N]^* E^k` is a direct sum of line bundles with slopes `N^2 delta_k in NS_full(X_0)` (tensored with unipotent flat bundles). Because `[N]: X_0 -> X_0` is finite etale and `17`-adic nondegeneracy applies to every nonzero rational difference `delta_j - delta_i` on `A_b`, every nonzero `b`-step pullback has `p_b in {0, 4}` (only `H^0` or `H^4` nonzero). Taking `[N]`-invariants preserves this vanishing, so both Wave 2q Theorem 2.2 (`L <= 3` forces `c_W(E^bullet) = 0`) and Wave 2q Theorem 2.3 (Weyl-Mumford `K >= 8`) extend verbatim to all semi-homogeneous complexes.

We tested this directly on a rank-`(8, 16, 8)` `L = 2` semi-homogeneous monad formed by tensoring `E_4` on `A_b` with a rank-`(2, 4, 2)` isotropic monad on `A_a`. The script measured `max |beta alpha| = 0.0` and `|str_{beta_0}(d_2)| = 1.943e-16`.

An exact trade-off governs `L = 4` fractional steps `[T1]`. Passing to fractional Mukai steps such as `delta = b_min / 4` (`r = 4`, `chi = 1`) or `delta = Theta_b / 4` (`r = 256`, `chi = 1`) lowers the target space `dim Ext^4(E^4, E^0)` from `16,384` to `64` or `1`, but simultaneously forces `dim Hom(E^k, E^{k+1}) = 1`. A `1`-dimensional Hom space reproduces the constant-matrix collapse of `Theta_b` unless the step satisfies `r_k r_{k+1} Pf(delta_{k+1} - delta_k) >= 2`.

### Section 2C. L = 4 finite-rank bilinear overdetermination and pure M_a = 0 supertrace

#### Exact `1D` and `4D` Riemann theta multiplication ranks and Koizumi surjectivity `[T1][T2]`

Because `A_b ~= E_omega^4` splits diagonally, the multiplication map `H^0(A_b, L) tensor H^0(A_b, L^{otimes k}) -> H^0(A_b, L^{otimes (k+1)})` is the four-fold Kronecker product of `1D` elliptic theta multiplication maps on `E_omega`. We verified the `1D` Riemann theta multiplication identity directly against Fourier series evaluation (`max_rel_err = 1.490e-15`) and computed exact `1D` ranks `rk(d, k)` for `d in {1, 2, 4}` and `k in {1, 2, 3}`:

- For `d = 1`, `rk(1, 1) = 1`, `rk(1, 2) = 2`, and `rk(1, 3) = 3`.
- For `d = 2`, `rk(2, 1) = 3`, `rk(2, 2) = 6`, and `rk(2, 3) = 8`.
- For `d = 4`, `rk(4, 1) = 8`, `rk(4, 2) = 12`, and `rk(4, 3) = 16`.

Taking Kronecker products across `(2, 2, 4, 4)` (`b_min`, `chi = 64`) and `(1, 1, 2, 2)` (`b_min / 2`, `chi = 4`) gives exact `4D` multiplication ranks:

| Line bundle on `A_b ~= E_omega^4` | Map | Rank | Target dimension | Cokernel |
| --- | --- | --- | --- | --- |
| `b_min = O(2, 2, 4, 4)` (`chi = 64`) | `1M x 1M -> 2M` | `576` | `1,024` | `448` |
| `b_min = O(2, 2, 4, 4)` (`chi = 64`) | `1M x 2M -> 3M` | `5,184` | `5,184` | `0` |
| `b_min = O(2, 2, 4, 4)` (`chi = 64`) | `1M x 3M -> 4M` | `16,384` | `16,384` | `0` (Koizumi surjective) |
| `b_min / 2 = O(1, 1, 2, 2)` (`chi = 4`) | `1M x 1M -> 2M` | `9` | `64` | `55` |
| `b_min / 2 = O(1, 1, 2, 2)` (`chi = 4`) | `1M x 3M -> 4M` | `576` | `1,024` | `448` |

We also tested the two-sided multiplication rank bound directly on the `2`-fold `E_omega^2` with `O(2, 2)` (`dim H^0(4M) = 64`) as the number of generic sections `k_sec` increases from `1` to `4`. The multiplication image rank rises as `k_sec = 1 -> 36/64 (coker 28)`, `k_sec = 2 -> 56/64 (coker 8)`, `k_sec = 3 -> 64/64 (coker 0)`, and `k_sec = 4 -> 64/64 (coker 0)`. Once `k_sec >= dim(X) + 1`, generic sections saturate `H^0(4M)` and force `ker(d_0^*) = 0`, which forces `E_2^{-4, 5} = 0` and kills `d_4`.

#### Finite-rank bilinear matrix DoF versus Heisenberg slots `[T1][T2][T3]`

Consider a `5`-term `L = 4` complex `0 -> E^0 -> E^1 -> E^2 -> E^3 -> E^4 -> 0` with step polarization of Euler characteristic `chi_1` and ranks `(r_0, r_1, r_2, r_3, r_4)`. Its parameter and equation counts are:

- Raw parameters in the four step differentials equal `chi_1 (r_0 r_1 + r_1 r_2 + r_2 r_3 + r_3 r_4)`.
- Gauge group dimension equals `(sum r_k^2) - 1`.
- Target Heisenberg slots in `H^4(Hom(E^4, E^0))` equal `256 chi_1 r_0 r_4`.
- Quadratic syzygy slots for `d_{k+1} d_k = 0` equal `16 chi_1 (r_0 r_2 + r_1 r_3 + r_2 r_4)`.
- `E_1` lift constraints equal `81 chi_1 (r_1 r_4 + r_0 r_3)`.

For every uniform rank profile `(R, R, R, R, R)`, the ratio satisfies:

`net_DoF / H^4_slots = (4 chi_1 R^2 - 5 R^2 + 1) / (256 chi_1 R^2) < 4 / 256 = 1/64 = 1.5625%`,

independent of both `R` and `chi_1`. Exact counts for `b_min` (`chi_1 = 64`) and `b_min / 2` (`chi_1 = 4`):

| Rank tuple `(r_0..r_4)` | `chi_1 = 64` net DoF | `chi_1 = 64` `H^4` slots | `chi_1 = 64` ratio | `chi_1 = 64` quad / `E_1` eqs | `chi_1 = 4` net DoF / slots (ratio) |
| --- | --- | --- | --- | --- | --- |
| `[1, 1, 1, 1, 1]` | `252` | `16,384` | `1.538%` | `3,072` / `10,368` | `12 / 1,024` (`1.172%`) |
| `[1, 2, 2, 2, 1]` | `755` | `16,384` | `4.608%` | `8,192` / `20,736` | `35 / 1,024` (`3.418%`) |
| `[1, 4, 6, 4, 1]` | `3,515` | `16,384` | `21.454%` | `28,672` / `41,472` | `155 / 1,024` (`15.137%`) |
| `[2, 4, 4, 4, 2]` | `3,017` | `65,536` | `4.604%` | `32,768` / `82,944` | `137 / 4,096` (`3.345%`) |
| `[4, 4, 4, 4, 4]` | `4,017` | `262,144` | `1.532%` | `49,152` / `165,888` | `177 / 16,384` (`1.080%`) |
| `[8, 8, 8, 8, 8]` | `16,065` | `1,048,576` | `1.532%` | `196,608` / `663,552` | `705 / 65,536` (`1.076%`) |
| `[16, 16, 16, 16, 16]` | `64,257` | `4,194,304` | `1.532%` | `786,432` / `2,654,208` | `2,817 / 262,144` (`1.075%`) |

For `Theta_b` (`chi_1 = 1`), `net_DoF <= 0` for all seven rank tuples (`0`, `-1`, `-13`, `-7`, `-15`, `-63`, `-255`), matching the constant-matrix collapse theorem. Raising the middle ranks asymmetrically (`r_1 >= 5 r_0` on `4`-fold `A_b`) increases `net_DoF / H^4_slots`, but with general base-point-free sections it triggers Koizumi surjectivity on `1M x 3M -> 4M` and forces `E_2^{-4, 5} = ker(d_0^*) = 0` (`d_4 = 0`).

#### Pure `M_a = 0` `L = 4` `a_0`-slice supertrace theorem `[T1][T2]`

Consider any `L = 4` (`5`-term) complex `E^bullet` on `X_0 = A_a x A_b` of arbitrary ranks (built from line bundles or Mukai semi-homogeneous bundles, with any `chi_b`) whose `A_a`-component differential vanishes (`d^{(A)} = 0`, so every step changes only `b` while fixing `a = a_0`). The obstruction to lifting the `4`-step differential `d_4` against an odd degree-`(-1)` homotopy `eta_{-1}^{(B)}` on the `a_0`-slice has supertrace:

`str_{a_0}([d^{(B)}, eta_{-1}^{(B)}]) = sum_{k=0}^4 (-1)^k (tr(d_{k-1} eta_{k-1}) + tr(eta_k d_k)) = sum_{k=0}^3 ((-1)^{k+1} + (-1)^k) tr(d_k eta_k) = 0`.

In `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py`, we tested this identity on random complex matrices of ranks `(2, 5, 7, 5, 3)`. The supertrace vanishes to `1.986e-15`, while the planted fault removing the alternating sign `(-1)^k` (ordinary trace) gives `34.926`. Because every `a_0`-slice sums to zero, `sum_b m(a_0, b) (b_1, b_2) = 0` holds for every `a_0`, which proves `c_W(E^bullet) = 0` unconditionally on every pure `M_a = 0` `L = 4` complex.

## Remaining open frontiers and verification receipts

Exact remaining `[T4]` boundaries after Wave 2r Thread 4r:

On Frontier 1 (`H1` on `E_i^{16}`), global `b^2 = 0` across the `86`-orbit `45`-degree `K_{2,4}` witness still has `1,235,328` external `path_count == 1` pairs, driven mostly by omitting `dim 1` and `dim 7`. Closing both the `86`-orbit witness and `BRANCHES.md` with full irreducibility and `b^2 = 0` requires one of these paths:

- Periodic torsion-torus closure rather than a finite box.
- Global coupled deformation of forward and closing arrows.
- Higher-rank matrix blocks whose kernels annihilate the isolated external pairs while keeping the full associative algebra irreducible.

On Frontier 2 (`H4.2` on `X_0 = A_a x A_b`), both pure `M_b = 0` (`L <= 3`) and pure `M_a = 0` (`L = 4`) complexes are now proved to have `c_W = 0` across all line bundles and Mukai semi-homogeneous bundles in `NS_F(X_0)_Q`. The surviving constructive targets are:

- Coupled `L = 4` complexes combining an `M_b = 0` (`A_a`) branch and an `M_a = 0` (`A_b`) branch that share degree-`2` vertices so neither single-factor supertrace identity applies alone.
- `L >= 5` complexes (`MIXED` `(2, 4)` differential).
- Bundles using the `10` non-`F`-invariant directions of `NS(E_omega^4)` outside `NS_F(A_b)`.

Deliverables and verification status:

- The verifier script `verify_wave2r_k24_86orbit_and_mukai_l4_bounds.py` uses Python 3 standard library code and portable `c++/g++/clang++ -std=c++20 -O3 -pthread`.
- The verified JSON receipt `receipts/wave2r_t4r_receipt.json` records `all_checks_passed: true` and passed with `exit 0` both locally on macOS `arm64` `clang++` (`835.14s` under host load average `222`) and on Linux `x86_64` `g++` (`127.25s`).
