# Wave 2w Thread 4w report

This report records the mathematical proofs and programmatic audits for Wave 2w Thread 4w of `poofeth/hodge2026`. All numerical checks run in the standalone verifier `verify_wave2w_t4w.py` using Python 3 standard library code and a portable C++20 (`-std=c++20 -O3 -pthread`) shared library cached in `.build_cache/` with zero external Python packages and zero platform-specific headers.

## Epistemic tags

We tag every claim with one of four levels:

- `[T1]` Exact algebraic, geometric, or arithmetic proof.
- `[T2]` Direct programmatic check in `verify_wave2w_t4w.py` with positive controls and planted-fault controls, recorded in `receipts/wave2w_t4w_receipt.json`.
- `[T3]` Quantitative scaling or rank estimate.
- `[T4]` Exact open boundary where constructive routes remain untested or unclosed.

## Executive summary

On Frontier 1 (`H4.2` on compact `X_0 = A_a x E_omega^4`), we extended Wave 2v's `m = 3` bottleneck analysis and `E_{W_F}^{all-Chern}` construction to full higher-trace cancellation, global holomorphic coupling, and cochain-level `O(t)` lifting across all `4` cross-Weil directions `t_0 to t_3`. We proved two exact obstructions that block Wave 2v's `m = 3` bottleneck and opposite-parity `G[0] / G[1]` layout, built a pure-`ch_2` same-parity repair `E_{W_F}^{pure-ch2}` with live Riemann theta couplings `Phi^{(m >= 7)}`, and isolated the exact surviving non-trace `E_4` boundary.

- `[T1][T2]` Over the full `28`-dimensional `H^{0, 2}(X_0)`, Wave 2v's `m = 3` split bottleneck (`0, A, B`) cancels `tr_0` and `tr_1` only and fails joint `(tr_0, tr_1, tr_2)` on `G(A_0, B_0)` with residual `212.974359` (`span_rk = 83 / 674`). We proved the Sign-Definite `A`-Slice Obstruction Theorem. Any untwisted holomorphic coupling between distinct centered `E^+_cent` blocks restricts `A`-exponents to `{0, +1}`, which enforces `a_j^2 = a_j` and locks the `A_0^2` slice of `tr_2` to the `A_0` slice of `tr_1`. Even `m = 8` on `{0, +1} x {-1, 0, 1, 2}` fails at `189.692947`. Both symmetric `m = 5` and one-sided `m = 5` (`0, A, 2 A, +-B`) clear `(tr_0, tr_1, tr_2)` (`2.01e-14`) yet fail `tr_3` (`1.362043` on `G`, `19.691560` on `H^+`). One-sided `m = 7` (`0, A, 2 A, +-B, +-2 B`), which lives natively inside Adams-doubled `G` and `H^{+-}` with zero unbalanced `M_r` twists, cancels `tr_0 to tr_3` over all `28` dimensions of `H^{0, 2}(X_0)` (`3.79e-14` on `G`) and cancels `tr_0 to tr_4` across all `4` cross-Weil directions `t_0 to t_3` (`1.73e-12 to 2.33e-12` on `H^+`).
- `[T1][T2]` We proved the Opposite-Parity `s_Phi >= +2` Kunneth Orthogonality Obstruction. Exhaustive Kunneth enumeration across all `4` inter-block pair geometries proves that any opposite-parity coupling `Phi: P[0] -> Q[m_Q]` (`m_Q in {+1, +3}`, homological offset `s_Phi in {+2, +4}`) leaves `0` `(1, 1)`-hitting reverse-filtration channels in `Ext^1(Q[m_Q], P[0])` for all `n_tot = 0 to -7`. On Wave 2v's `E_{W_F}^{all-Chern}` (`16` `+1` blocks at `[0]` and `16` `-1` blocks at `[1]`), this cross-parity cut traps `||tr_1(E_+)|| = ||tr_1(E_-)|| = 4,225.6040` across `t_0 to t_3` even while `||tr_1(E_+ + E_-)|| = 1.01e-13 to 1.06e-13`. Applying one extra `B`-Adams doubling produces `H^+(A, B) = 16 G^+(A, B) (+) G^+(A, 2 B)[1]` and `H^-(A, B) = 16 G^-(A, B) (+) G^-(A, 2 B)[1]` with exact rational `ch(H^{+-}(A, B)) = +-336 A wedge B` (`ch_k = 0` for all `k != 2`, including `B^4 = 0`). Because `+1` and `-1` blocks now share parity `[0]`, `E_{W_F}^{pure-ch2}` (`ch = 168 w in W_F \ {0}`, `30 / 30` `B_r - B_{r'}` pairs keeping signature `(2, 2, 0)`) admits direct same-parity `s_Phi = +1` couplings across `+1` and `-1` blocks with `3` to `9` active `(1, 1)` reverse-filtration channels.
- `[T1][T2]` On the global `64`-subblock dual-scale brick `E_{W_F}^{pure-ch2, m >= 7}` (`960` vertices, `rk = 3,584`, `31` tree edges split as `16` `sameB` and `15` `sameA`), internal `s_Phi = +2` Adams maps and inter-block same-parity `s_Phi = +1` couplings drop `dim End` from `64` to `1` and raise the exact `F_p` `E_1` rank from `18,496 / 18,560` to `18,559 / 18,560` (leaving only the global `c_1` trace). Direct floating-point `E_1` tree transfer solves `s_a` (`0.0`), cross-Weil `t` (`8.88e-16`), and asymmetric supertrace transfer (`0.0`) against planted uncoupled (`1.0`) and `c_1 != 0` (`2.0`) faults. Live pointwise Riemann theta evaluation with exact bundle-difference theta monomials satisfies `d^2 = 0` across all `64` sub-blocks and all inter-block `Phi^{(m >= 7)}` maps to `1.42e-14` (`min_section_mag = 0.444095`, planted sign-flip fault `18.236087`).
- `[T1][T2][T4]` Active `s_Phi = +1` channels (`k_Q = 4` plus `n_tot = -2`, `16` line bundles) cancel `tr_0 to tr_4` on `H^{+-}` across `t_0 to t_3` to `1.39e-9 to 2.55e-9` (`~1.1e-13` relative error), while transverse-only `k_Q = 4` subsets fail at `318.255896` (single `E^+`) and `168.061515` (`G`). With all trace, bottleneck, higher-Chern, and cross-parity obstructions cleared, the exact remaining finite-dimensional non-trace obstruction boundary `[T4]` is the `4,096`-slot `K_4` `E_4` kernel of dimension `387` (`k_odd = 4` coker `23`).

On Frontier 2 (`H1` on `E_i^{16}` and `X_4`), we audited Wave 2v's `1,376`-vertex regular-square core against `INCIDENCE.md` and `CLUSTERS.md`, tested reflection and isogeny augmentations, constructed fixed-weight Mumford-stable `b^2 = 0` Schur bricks anchored in the `1,376`-vertex core, and tested unseparated `O(1)`-twist monads from `OUTER.md` (`127`) against Wave 2v Theorem 4.

- `[T1][T2]` Wave 2v's `1,376`-vertex core (`2,496` links) contains four orbits (`B8_d4_0123` with `8` vertices and degree `168`, `B8_d4_0124` with `192` and degree `4`, `B8_d4_0145` with `24` and degree `24`, and `DG_d4_0123` with `1,152` and degree `2`). Among its `6,144` incident poles, `B8_d3_012` (`384`, `core_deg = 8`) achieves projected rank `5 / 5`, whereas `B8_d3_014` (`1,152`, `core_deg = 2`, rank `2`) and `DG_d3_023` (`4,608`, `core_deg = 1`, rank `1`) fall below `5`. The `1,376` matrices `A_R` (`V_R` block error `8.88e-16`) span exact minor rank `67 / 70` (`min_nz_piv = 1.0`, `max_z_piv = 5.20e-15`). We proved the `Lambda^2_+` Self-Dual Minor Obstruction Theorem. For all `C in Clifford_4` and all `4 x 4` matrices `E`, `Sym_0((C wedge E)|_{Lambda^2_+}) = 0` identically (`8.88e-16` over `50` random pairs). Because `1,352` core vertices sit at Clifford rank-distance `<= 1` and the `24` `B8_d4_0145` vertices act diagonally on `Lambda^2_+`, all `3` off-diagonal symmetric quadratic relations on `Lambda^2_+` vanish across all `1,376` vertices (`1.33e-15`). On covariance, `DG_d4_0123` (`5:1`) and `B8_d4_0124` (`1:1`) achieve exact `3:1` (`INCIDENCE.md`) at weights `(0.5, 0.5)`.
- `[T1][T2]` Adjoining one rational Clifford-distance-`2` regular orbit `AUG_R_rk2` and one dim-`5` upper flag `AUG_U_rk2` under `G_orth` expands the regular-square core to `10,592` vertices (`11,712` links) and lifts the `4 x 4` minor span to exact `70 / 70` (`min_nz_piv = 1.0`). Separately, adjoining `4` rational upper flags `AUG_U1239_j` and `4` regular flags `AUG_R1239_j` around the `8` `DG_d4_1239` rays lifts all `9` clusters at `B8_d3_012` from ranks `[5, 1, 1, 1, 1, 1, 1, 1, 1]` to `[5, 5, 5, 5, 5, 5, 5, 5, 5]` (clearing `CLUSTERS.md` at `B8_d3_012`). That extension also creates two new outer dim-`5` rank-`7` boundary pole orbits `AUG_U1239_0` and `AUG_U1239_1` with cluster rank `2 < 5`.
- `[T1][T2]` Restricting `B8_d3_012` to its `1,376`-core cluster `comp 0` removes all `8` out-of-core `DG_d4_1239` universal leaves and escapes Wave 2v Theorem 3's Mumford instability. Balancing `dim = 2` ranks `(5, 4, 4)` against `dim = 4` ranks `(2, 2, 1, ..., 1)` with hub rank `17` sets the core rank-degree deficit `rk_c - deg_c = 43 - 43 = 0`. Splitting the hub coupling column into `V_M^*` builds non-split `b^2 = 0` Schur bricks `W_{core}(M = 4)` (`35` verts, `rk = 84`, `deg = 83`, `mu = 83/84`, `dim End = 1`, Burnside `1,849 / 1,849`, `Hom = 0`, `0 / 2,097,151` destabilizing subobjects under fixed Mumford weights, margin `1 / 6,972`) and `W_{core}(M = 14)` (`85` verts, `rk = 184`, `deg = 183`, `mu = 183/184`, `dim End = 1`, `0 / 2,361,183,241,434,822,606,847` destabilizing subobjects, margin `1 / 33,672`). Planted faults catch rank-`1` gauge splitting (`dim End = 2`, `Hom = 1`), fan sign flips (`2.0`), and rank imbalance (`1,048,575` destabilizing subobjects).
- `[T1][T2]` `OUTER.md` (`127`) forces separated outer twists above `a >= 4,066,468,607,309,362,974,720,239` (at `M = 0, t = 3, l = 1`) to split off over `S_h`. This isolates unseparated `O(1)`-twist monads `A_0 -> B_0 -> C_0`. Bidirectional `Ext^1` genuinely breaks Wave 2v Theorem 4's decoupling. An explicit `r_L = 1` positive control gives `Omega_L = 0.0` while `Omega_J` cancels a rank-`2` nilpotent class in `H^2(sl_8)`. However, we proved two exact structural limits on unobstructed auxiliary blocks `L`. First, graded cyclicity forces `tr(Omega_J^k) + tr(Omega_L^k) = 0` in `H^{2k}(O_X)` for all `k >= 1` (`0.0` error for `k = 1, 2, 3` against norms `19.8099`, `599.2570`, `7,913.8962`), so `O_L = 0` can never cancel any `O_J` with `tr(O_J^2) != 0` in `H^4(O_X)`. Second, exact `F_p` DGLA tangent audits at `h^1 = 16, h^2 = 120` give `rk_J_with_L_unobstr = 135` (`r_J = 8, r_L = 1`) and `54` (`r_J = 5, r_L = 1`), and collapse rigidly to the pure `SL(r_J)` gauge orbit `63 = dim sl_8` (`r_J = 8, r_L = 2, 3`, gap `7,497`) and `24 = dim sl_5` (`r_J = 5, r_L = 2, 3`, gap `2,856`).

## Frontier 1 (H4.2: global holomorphic m >= 7 coupling on E_{W_F}^{pure-ch2} and cochain O(t) lifting)

### Section 1A. Higher-trace bottleneck hierarchy and the sign-definite `A`-slice obstruction `[T1][T2]`

Wave 2v's Theorem 1 proved that a rank-`m` split bottleneck `K = (+) _{j = 1}^m L_j[m_j]` controls every higher trace through `tr_k(Phi o eta_{rev}) = (1 / k!) sum_j alpha_j wedge c_1(L_j)^k` with `alpha_j in H^{0, 2}(X_0)`, and showed that `m = 3` (`0, A_0, B_0`) clears `(tr_0, tr_1)` to `3.20e-15`. Because global `O(t)` lifting of `G(A_0, B_0)` (`ch(G) = 24 A_0 wedge B_0 - 72 B_0^4`) or `H^+(A_0, B_0)` (`ch(H^+) = 336 A_0 wedge B_0`) requires clearing `tr_0, tr_1, tr_2, tr_3, tr_4` simultaneously, we solved the coupled linear system over the full `28`-dimensional `H^{0, 2}(X_0)` across escalating bottleneck ranks `m = 3 to 8`.

**Theorem 1 (Sign-Definite `A`-Slice Obstruction).** Let `K = (+) _{j = 1}^m O(a_j A_0 + b_j B_0)[m_j]` be a split bottleneck whose `A_0`-exponents satisfy `a_j in {0, +1}` (as forced on any untwisted holomorphic chain map between distinct centered `E^+_cent` blocks, where `a'_s <= 0 <= a'_d` allows only `a'_d in {0, +1}` on the target block). Then `a_j^2 = a_j` for every `j = 1 to m`. Extracting the `A_0^2` coefficient of `tr_2(Phi o eta_{rev})` gives `(1 / 2) sum_j a_j^2 alpha_j wedge A_0^2 = (1 / 2) (sum_j a_j alpha_j) wedge A_0^2`, which is fixed by the `A_0` coefficient of `tr_1(Phi o eta_{rev}) = -kappa(t) _| (c A_0 wedge B_0)`. Because `F_B(t) wedge A_0^2 != 0` in `H^{2, 4}(X_0)` while `tr_2(o_1(G; t)) = 0`, no bottleneck with `a_j in {0, +1}` can cancel `(tr_0, tr_1, tr_2)` simultaneously for any `m`.

Programmatic verification over all `28` basis forms of `H^{0, 2}(X_0)` at `t_0` confirms Theorem 1 and pins down the exact sharp threshold `m = 7` for one-sided Adams-doubled bundles:

| Bottleneck twists `(a_j, b_j)` and target | Rank `m` | Traces checked | Span rank / rows | Total residual | Per-trace residuals `[tr_0 .. tr_k]` |
| --- | :---: | :---: | :---: | :---: | --- |
| Wave 2v `(0, A, B)` on `G` | `3` | `tr_0 to tr_2` | `83 / 674` | `212.974359` | `[0.0, 191.578289, 93.036749]` |
| `(0, A, +-B)` on `G` | `4` | `tr_0 to tr_2` | `111 / 674` | `189.692947` | `[0.0, 185.397456, 40.139727]` |
| `{0, +1} x {-1, 0, 1, 2}` on `G` | `8` | `tr_0 to tr_2` | `138 / 1,330` | `189.692947` | `[0.0, 185.397456, 40.139727]` |
| Symmetric `(0, +-A, +-B)` on `G` | `5` | `tr_0 to tr_2` | `126 / 674` | `2.01e-14` | `[0.0, 0.0, 0.0]` |
| Symmetric `(0, +-A, +-B)` on `G` | `5` | `tr_0 to tr_3` | `126 / 738` | `1.362043` | `[0.0, 0.00986, 0.0, 1.362007]` |
| One-sided `(0, A, 2 A, +-B)` on `G` | `5` | `tr_0 to tr_2` | `126 / 674` | `2.01e-14` | `[0.0, 0.0, 0.0]` |
| One-sided `(0, A, 2 A, +-B)` on `H^+` | `5` | `tr_0 to tr_4` | `9 / 74` | `19.691560` | `[0.0, 0.117004, 0.0, 19.691212, 0.0]` |
| Symmetric `(+-A, +-B, +-2 B)` on `G` | `6` | `tr_0 to tr_3` | `148 / 738` | `2.51e-13` | `[0.0, 0.0, 0.0, 0.0]` |
| One-sided `(0, A, 2 A, +-B, +-2 B)` on `G` | `7` | `tr_0 to tr_3` | `148 / 738` | `3.79e-14` | `[0.0, 0.0, 0.0, 0.0]` |

Adding the Adams-doubled twists `2 A` and `+-2 B` breaks both `a_j^2 = a_j` and the `b_j^3 = b_j` relation that obstructs `tr_3` (`F_A wedge B^3 != 0`). On `H^+(A_0, B_0)`, the one-sided `m = 7` bottleneck `(0, A, 2 A, +-B, +-2 B)` clears all five traces `tr_0 to tr_4` across all `4` cross-Weil directions (`span_rk = 11 / 74` in the `{F_A, F_B}` basis). The residuals are `1.85e-12` (`t_0`), `1.73e-12` (`t_1`), `1.78e-12` (`t_2`), and `2.33e-12` (`t_3`).

### Section 1B. Opposite-parity Kunneth orthogonality obstruction and pure-`ch_2` repair `H^{+-}(A, B)` `[T1][T2]`

Wave 2v's `E_{W_F}^{all-Chern}` placed `16` `+1` blocks `G(A_r, B_r)` at parity `[0]` and `16` `-1` blocks `G(A_r, B_r)[1]` at parity `[1]` to cancel `-72 B_r^4` across the `+1` and `-1` sets. Because every centered `E^+_cent` block sits in degrees `k = 0 to 4`, an opposite-parity holomorphic chain map `Phi: P[0] -> Q[m_Q]` (`m_Q in {+1, +3}`) corresponds to a raw homological offset `s_Phi = m_Q + 1 in {+2, +4}`.

**Theorem 2 (Opposite-Parity `s_Phi >= +2` Kunneth Orthogonality Obstruction).** Let `P` and `Q` be centered quotient-Koszul blocks (`E^+_cent` or `E^-_cent`) on distinct `iso32` pairs `(A_1, B_1)` and `(A_2, B_2)`. For any homological offset `s_Phi >= +2`, every reverse-filtration cell in `E_1^{n, q}(Q[s_Phi - 1], P[0])` contributing to `Ext^1(Q[s_Phi - 1], P[0])` (`n + q = 1`, `n_tot in {0, -1, ..., -7}`) has Kunneth bidegree `(q_a, q_b)` outside the `(1, 1)`-hitting cone. Specifically, all surviving Kunneth cells lie in `(2, 0)` or `(0, 4)` and have `0` overlap with the cross-Weil curvature `F^{0, 2}(t)` in `(1, 1)`.

Exhaustive enumeration across all `4` inter-block pair geometries confirms Theorem 2 and shows that same-parity `s_Phi = +1` maps retain active `(1, 1)`-hitting channels:

| Inter-block geometry | `s_Phi = 0` `(1, 1)` hits (no untwisted `Hom`) | `s_Phi = +1` `(1, 1)` hits (same parity) | `s_Phi = +1` active pages `(n, q): (q_a, q_b)` | `s_Phi = +2` hits | `s_Phi = +4` hits |
| --- | :---: | :---: | --- | :---: | :---: |
| `sameB_diffA_transv` | `26` | `3` | `(-4, 5): (1, 4)` | `0` | `0` |
| `sameB_diffA_samepl` | `50` | `9` | `(-2, 3): (2, 1)`, `(-4, 5): (1, 4)` | `0` | `0` |
| `sameA_diffB` | `42` | `9` | `(-2, 3): (1, 2), (2, 1)`, `(-4, 5): (1, 4)` | `0` | `0` |
| `diffA_diffB` | `24` | `3` | `(-4, 5): (1, 4)` | `0` | `0` |

Consequently, on Wave 2v's `E_{W_F}^{all-Chern}`, any holomorphic coupling crossing the parity cut between `E_+` (parity `[0]`) and `E_-` (parity `[1]`) has `s_Phi >= +2` and admits `0` `(1, 1)`-hitting reverse-filtration channels. Direct evaluation confirms that the trapped `tr_1` obstruction norm `||tr_1(E_+)|| = ||tr_1(E_-)||` equals `4,225.6040` across all `4` cross-Weil directions `t_0 to t_3`, whereas total `||tr_1(E_+ + E_-)||` equals `1.01e-13` (`t_0, t_1`) and `1.06e-13` (`t_2, t_3`).

**Theorem 3 (Pure-`ch_2` Same-Parity Composite Repair `H^{+-}(A, B)`).** Define the `B`-Adams-doubled composite blocks:

- `H^+(A, B) = 16 G^+(A, B) (+) G^+(A, 2 B)[1]`
- `H^-(A, B) = 16 G^-(A, B) (+) G^-(A, 2 B)[1]`

Expanding `G^{+-}` yields the explicit `6`-term Adams decomposition with `(multiplicity, s_A, s_B)` weights `[(512, 1, 1), (-128, 2, 1), (-96, 1, 2), (24, 2, 2), (4, 1, 4), (-1, 2, 4)]` in `E^+_cent` (for `H^+`) and `E^-_cent` (for `H^-`). Exact rational summation of `ch_0 to ch_8` proves that the `B^4` term (`16 * (-72) - 16 * (-72) = 0`) cancels inside every single block, yielding:

- `ch(H^+(A, B)) = +336 A wedge B` (exact `0` for `ch_k`, `k != 2`)
- `ch(H^-(A, B)) = -336 A wedge B` (exact `0` for `ch_k`, `k != 2`)

Placing all `16` `+1` blocks `H^+(A_r, B_r)` and all `16` `-1` blocks `H^-(A_r, B_r)` at identical parity `[0]` produces `E_{W_F}^{pure-ch2}` with total Chern character `ch(E_{W_F}^{pure-ch2}) = 168 w in W_F \ {0}` and `ch_k = 0` for all `k != 2`. Every `B_r - B_{r'}` pair (`30 / 30`) keeps zero unbalanced `M_r` twists and signature `(2, 2, 0)`, while `+1` and `-1` blocks now couple directly at same-parity `s_Phi = +1` with active `(1, 1)` reverse-filtration channels. Distinct flat torsion twists `chi_i in Pic^0(X_0)` split the multiplicity copies without changing `ch_k`.

### Section 1C. Global holomorphic `m >= 7` theta couplings, `dim End = 1`, and full `E_1` lifting `[T1][T2]`

We constructed explicit global holomorphic chain maps (`d_dst o Phi = (-1)^{s_Phi} Phi o d_src`) across all `6` Adams scales of `H^+` and across a spanning tree covering all `32` `iso32` pairs. On `sameB` edges (`B_u = B_v`, `A_u != A_v`), exact `F_p` nullspace solves find `s_Phi = +1` chain maps for every sign combination `(+, +)`, `(+, -)`, `(-, +)`, and `(-, -)`. On `sameA` edges (`A_u = A_v`, `B_u != B_v`), `s_Phi = +1` chain maps exist for `(+, +)`, `(+, -)`, and `(-, +)` (and vanish for `(-, -)`). Excluding `(-, -)` on `sameA` leaves a connected spanning tree of `31` edges (`16` `sameB` edges and `15` `sameA` edges) across all `32` `iso32` pairs.

We built two full quiver models and tested their endomorphism algebras, exact `F_p` `E_1` surjectivity, and live pointwise Riemann theta differentials:

1. The single-pair `6`-subblock `H^+` prototype (`90` vertices, `rk = 336`) combines all `6` `(s_A, s_B)` scales via internal `s_Phi = +2` Adams maps. Coupling drops `dim End` from `6` to `1` and lifts exact `F_p` `E_1` rank from `1,674 / 1,680` to `1,679 / 1,680`.
2. The global `64`-subblock dual-scale brick `E_{W_F}^{pure-ch2, m >= 7}` (`32` `iso32` pairs times `2` Adams scales `(1 A, 1 B)[0]` and `(2 A, 1 B)[1]`, `960` vertices, `rk = 3,584`) couples internal Adams pairs at `s_Phi = +2` and all `31` tree edges at same-parity `s_Phi = +1` on both `1 A` and `2 A` scales.

| Global complex or planted control | Verts / rank | `dim End` (uncoupled -> coupled) | Exact `F_p` `E_1` rank / eqs | Direct `E_1` or theta residual |
| --- | :---: | :---: | :---: | :---: |
| `H^+` `6`-subblock prototype | `90 / 336` | `6 -> 1` | `1,674 -> 1,679 / 1,680` | Full `E_1` minus `1` trace |
| `E_{W_F}^{pure-ch2, m >= 7}` (`64` sub-blocks) | `960 / 3,584` | `64 -> 1` | `18,496 -> 18,559 / 18,560` | `s_a: 0.0`, `t: 8.88e-16`, `asym: 0.0` |
| Planted uncoupled `asym` supertrace fault | `960 / 3,584` | `64` | `18,496 / 18,560` | Inconsistency `1.0` |
| Planted `c_1 != 0` global trace fault | `960 / 3,584` | `1` | `18,559 / 18,560` | Inconsistency `2.0` |
| Live Riemann theta `d^2 = 0` (`3` points, `64` sub-blocks) | `960 / 3,584` | `1` | Exact bundle-matched `h_Delta(z)` | Max `1.42e-14` (`min |s| = 0.444095`) |
| Planted live theta sign-flip fault | `960 / 3,584` | n/a | Single entry sign flip on `dB` | Error `18.236087` |

In the pointwise Riemann theta test, every `B_r` evaluator (`4`-dimensional `tau_B = 2 omega I_4`) and every isotropic `(2, 0, 2)` `A_r` evaluator (`2`-dimensional non-degenerate projection `tau_A = diag(d_1, d_2) omega` with `ds in {[2, 4], [4, 4], [8, 16], [16, 16]}`) evaluates convergent theta series at `3` generic points `z in [-0.06, 0.06]^8 + i [-0.06, 0.06]^8`, and every inter-block `Delta`-family multiplies by the exact matching bundle-difference theta monomial `h_Delta(z) = sA_d^{tA_0} sA_s^{tA_1} sB_d^{tB_0} sB_s^{tB_1}`.

### Section 1D. Active-channel `E_2 / E_4` cochain audit and the `4,096`-slot non-trace boundary `[T1][T2][T4]`

Having established global `E_1` surjectivity (`18,559 / 18,560`) and pointwise `d^2 = 0` (`1.42e-14`), we checked whether the exact line-bundle subsets populated by active `s_Phi = +1` reverse-filtration channels (`k_Q = 4` `E_4` and `n_tot = -2` `E_2`) still clear all higher traces `tr_0 to tr_4`, and verified the surviving non-trace `E_4` kernel on `B_{++}(u)`.

| Active-channel line-bundle subset | `m` | Target and moduli | Span rank / rows | Residual `tr_0 to tr_k` | Outcome |
| --- | :---: | :---: | :---: | :---: | --- |
| Single `E^+`, transverse `k_Q = 4` | `2` | `G`, `t_0` (`tr_0 to tr_3`) | `4 / 316` | `318.255896` | Fails (`per_tr` nonzero on all `4`) |
| `G`, transverse `k_Q = 4` only | `6` | `G`, `t_0` (`tr_0 to tr_3`) | `12 / 326` | `168.061515` | Fails (`per_tr` nonzero on all `4`) |
| `G`, same-plane `k_Q = 4` | `10` | `G`, `t_0` (`tr_0 to tr_3`) | `16 / 326` | `2.64e-11` | Clears `tr_0 to tr_3` |
| `H^{+-}`, `k_Q = 4` plus `n_tot = -2` | `16` | `H^+`, `t_0, t_1` (`tr_0 to tr_4`) | `19 / 410` | `1.39e-9`, `1.61e-9` | Clears `tr_0 to tr_4` (`~1.1e-13` rel) |
| `H^{+-}`, `k_Q = 4` plus `n_tot = -2` | `16` | `H^+`, `t_2, t_3` (`tr_0 to tr_4`) | `19 / 426` | `2.23e-9`, `2.55e-9` | Clears `tr_0 to tr_4` (`~1.1e-13` rel) |

In the `16`-block Kummer-parity `(Z / 2 Z)^4` C++20 `4,096`-slot multiplication audit on `B_{++}(u)`, the `E_2^{-4, 5}` kernel dimension equals `387` at `K_4` (`n = 4`, rank `3,709 / 4,096`, `k_odd = 4` coker `[23]`), `31` at `C_1` (`n = 5`, rank `4,065 / 4,096`, coker `[11]`), and `0` at saturated `n = 6` (`4,096 / 4,096`). Thus all trace obstructions (`tr_0 to tr_4`), bottleneck obstructions (`m < 7`), higher-Chern obstructions (`ch_3 to ch_8`), and cross-parity Kunneth obstructions (`s_Phi >= +2`) are resolved on `E_{W_F}^{pure-ch2, m >= 7}`. The exact remaining Frontier 1 obstruction boundary `[T4]` is the non-trace `387`-dimensional `E_4` kernel (`k_odd = 4` coker `23`) per slice.

## Frontier 2 (H1: 1,376-vertex core, augmentation, fixed-weight Mumford-stable W_{core}(M), and unseparated monads)

### Section 2A. Audit of the `1,376`-vertex core and the `Lambda^2_+` self-dual minor theorem `[T1][T2]`

Rebuilding the `4,608`-element symmetry group `G_orth` and Wave 2r's canonical `86`-orbit witness (`668,036` vertices, `142,688` regular `rk(S + P) = 8` vertices) in C++20 recovers Wave 2v's `1,376`-vertex regular-square core (`2,496` links) and determines its exact orbit composition, incident poles, minor span, and covariance:

| Core regular orbit | Core vertices | Core link degree | Clifford rank-dist | Avg `Clifford_4` | Avg `Perp_12` | Covariance ratio |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `B8_d4_0123` | `8` | `168` | `0` | `1.000000` | `0.000000` | `inf` |
| `B8_d4_0124` | `192` | `4` | `1` | `0.250000` | `0.250000` | `1.0` |
| `B8_d4_0145` | `24` | `24` | `2` (diag on `Lambda^2_+`) | `0.000000` | `0.333333` | `0.0` |
| `DG_d4_0123` | `1,152` | `2` | `1` | `1.250000` | `0.250000` | `5.0` |

Note that `DG_d4_1239` does not appear anywhere inside the `1,376`-vertex core. An equal `0.5 / 0.5` convex combination of `DG_d4_0123` (`5:1`) and `B8_d4_0124` (`1:1`) hits the exact `3:1` (`3.000000000000`) `Clifford_4` to `Perp_12` covariance ratio required by `INCIDENCE.md`. Across the `6,144` rank-`7` poles incident to the `1,376`-vertex core, `B8_d3_012` (`384` poles, `core_deg = 8`) passes `CLUSTERS.md` with projected rank `5 / 5`, whereas `B8_d3_014` (`1,152` poles, `core_deg = 2`, projected rank `2`) and `DG_d3_023` (`4,608` poles, `core_deg = 1`, projected rank `1`) fail rank `5`.

Extracting the `4 x 4` off-diagonal matrix `A_R` from `V_R = (Q (S_R + P) Q^T)^{-1}` across all `1,376` core vertices (`max_VR_block_err = 8.88e-16`) yields exact `4 x 4` minor span rank `67 / 70` (`17 / 17` for degree `<= 1`, `50 / 53` for degree `<= 2`, `66 / 69` for degree `<= 3`, `67 / 70` for degree `<= 4`, with sharp singular-value gap `min_nz_piv = 1.0` against `max_z_piv = 5.20e-15`).

**Theorem 4 (`Lambda^2_+` Self-Dual Minor Obstruction).** Decompose `Lambda^2(R^4) = Lambda^2_+ (+) Lambda^2_-` into self-dual and anti-self-dual `3`-planes. Because every element `C in Clifford_4` acts as a scalar times an orthogonal transformation on `Lambda^2_+` while every rank-`1` matrix `E` has `Lambda^2 E = 0`, the cross-wedge `C wedge E` satisfies `Sym_0((C wedge E)|_{Lambda^2_+}) = 0` identically for every `C in Clifford_4` and every `4 x 4` matrix `E` (verified to `8.88e-16` across `50` random `(C, E)` pairs). Consequently, every matrix `A_R = C + E` at Clifford rank-distance `<= 1` (`1,352` of the `1,376` core vertices, from `B8_d4_0123`, `B8_d4_0124`, and `DG_d4_0123`) satisfies `Sym_0((Lambda^2 A_R)|_{Lambda^2_+}) = 0`. The remaining `24` vertices (`B8_d4_0145`, rank-distance `2`) act diagonally as `diag(-1, +1, -1)` on `Lambda^2_+`. They break the `2` diagonal trace-free relations and preserve all `3` off-diagonal symmetric relations `Sym_{off-diag}((Lambda^2 A_R)|_{Lambda^2_+}) = 0`. All `3` relations vanish across all `1,376` core vertices (`max_err = 1.33e-15`), which fixes the core minor span at `67 / 70`.

### Section 2B. Reflection and isogeny augmentation tests `[T1][T2]`

We ran two targeted rational orbit augmentations under `G_orth` to test both the `67 / 70` minor deficit and the `8` `DG_d4_1239` rank-`1` singleton clusters at `B8_d3_012`:

1. **Augmentation 1 (`67 / 70` to `70 / 70` minor repair).** Adjoining a single rational Clifford-distance-`2` regular orbit `AUG_R_rk2 = DG_d3_023 + <(1, 0, 1, 0, 0, 1, 0, 0)>` (`9,216` vertices) together with its connecting dim-`5` upper flag `AUG_U_rk2 = DG_d4_0123 + <(1, 0, 1, 0, 0, 1, 0, 0)>` (`9` orbits total with the `7` core orbits) connects directly into the `1,376`-vertex core via regular squares. The augmented core grows to `10,592` vertices (`11,712` links) across all `5` regular orbits (`8 + 192 + 24 + 1,152 + 9,216`), and the `4 x 4` minor span reaches full rank `70 / 70` (`17 / 17`, `53 / 53`, `69 / 69`, `70 / 70`, `min_nz_piv = 1.0` on a `1,224`-vertex stratified sample covering all `5` orbits).
2. **Augmentation 2 (`DG_d4_1239` `CLUSTERS.md` repair and outer boundary poles).** The `8` `DG_d4_1239` neighbors of `B8_d3_012` carry rays `x_0 = (0, 0, 0, -5, 7, -3, -3, -3)` (up to `G_orth` signs). Adjoining `4` rational upper flags `AUG_U1239_j = Z_b8 + <x_0, w_j>` and `4` regular flags `AUG_R1239_j = Z_b8 + <x_0 + 3 w_j>` (`12` deduplicated orbits, `35,168` vertices) grows all `8` singleton clusters at `B8_d3_012` from size `1` (projected rank `1`) to size `5` (projected rank `5`). At `B8_d3_012`, the `9` clusters change from sizes `[8, 1, 1, 1, 1, 1, 1, 1, 1]` and ranks `[5, 1, 1, 1, 1, 1, 1, 1, 1]` to sizes `[8, 5, 5, 5, 5, 5, 5, 5, 5]` and ranks `[5, 5, 5, 5, 5, 5, 5, 5, 5]`, so `B8_d3_012` passes `CLUSTERS.md`. However, the two deduplicated outer dim-`5` orbits `AUG_U1239_0` and `AUG_U1239_1` both become new rank-`7` boundary poles with `1` cluster of projected rank `2 < 5`. Thus rational augmentation repairs any targeted pole locally yet pushes rank-`7` boundary deficits outward to the newly added dim-`5` poles.

### Section 2C. Fixed-weight Mumford-stable `b^2 = 0` core-patched Schur bricks `W_{core}(M)` `[T1][T2]`

Wave 2v Theorem 3 proved that every `b^2 = 0` patch joining Wave 2u's full `V^*(B8_d3_012)` to `V_M^*` fails fixed-weight Mumford stability (`219,798,198` destabilizing subobjects at `M = 4`) because the `8` out-of-core `DG_d4_1239` leaves conflict with all three `dim = 2` rays, leaving an invariant `dim = 3` subobject `S_*` of slope `1` while `mu(W_patch) > 1`. Anchoring the patch purely inside the `1,376`-vertex core eliminates this obstruction completely.

**Theorem 5 (Zero-Deficit Core-Patch Fixed-Weight Mumford Stability).** Restrict `B8_d3_012` to its `1,376`-core cluster `comp 0` (`14` neighbors consisting of `3` vertices of `dim = 2` and `11` vertices of `dim = 4`, removing all `8` out-of-core `DG_d4_1239` leaves). Assign neighbor ranks `r_{d2} = (5, 4, 4)` (sum `13`, Mumford degree `0`) and `r_{d4} = (2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1)` (sum `13`, Mumford degree `26`) with hub rank `H = 17` (Mumford degree `17`). The core quotient has exact rank `rk_c = 43` and exact fixed-weight Mumford degree `deg_c = 43`, which sets the rank-degree deficit `delta_c = rk_c - deg_c` to `0`. Patching `V_M^*` (`rk = 10 M + 1`, `deg = 10 M`) at shared `dim = 2` vertex `v_0` via a split hub column produces a non-split `b^2 = 0` Schur brick `W_{core}(M)` with `rk(W_{core}) = 10 M + 44`, `deg(W_{core}) = 10 M + 43`, and `mu(W_{core}) = (10 M + 43) / (10 M + 44) < 1`. Because `S_0^*` is the unique essential socle and `comp 0 / S_0^*` is simple (`Burnside = 43^2 = 1,849`, `Hom = 0`), every proper nonzero subobject `U` of `W_{core}(M)` has either `(rk, deg) = (r_u, r_u - 1)` (inside `V_M^*`) or `(r_u + 43, r_u + 42)` (`U + comp 0`) with `r_u <= 10 M`, so `mu(U) <= (10 M + 42) / (10 M + 43) < mu(W_{core}(M))` for every `M >= 1`.

Exact C++20 verification plus integer DP over all `2 * 32^M - 1` proper nonzero subobjects verifies Theorem 5 at `M = 4` and `M = 14` alongside three planted faults:

| Core-patched brick or planted fault | Verts | Rank / deg (`mu`) | `b^2` / `c` / cross err | `dim End` | Burnside / `Hom` | Proper subobjects | Fixed-weight Mumford destab | Max sub `mu` (margin) |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `W_{core}(M = 4)` (nonsplit) | `35` | `84 / 83` (`83/84`) | `0.0 / 0.0 / 0.0` | `1` | `1,849 / 0` | `2,097,151` | `0` | `82/83` (`+1/6,972`) |
| Planted rank-`1` gauge fault (`M = 4`) | `35` | `83 / 82` (`82/83`) | `0.0 / 0.0 / 0.0` | `2` | `1,764 / 1` | `2,097,151` | `0` | `81/82` (`+1/6,806`) |
| Planted fan sign-flip fault (`M = 4`) | `35` | `84 / 83` (`83/84`) | `2.0 / 0.0 / 0.0` | n/a | n/a | n/a | n/a | n/a |
| Planted rank-imbalance fault (`r_d2 = 1,1,1`) | `35` | `64 / 73` (`73/64`) | `0.0 / 0.0 / 0.0` | `1` | `529 / 0` | `2,097,151` | `1,048,575` | `11/8` (`-15/64`) |
| `W_{core}(M = 14)` (nonsplit) | `85` | `184 / 183` (`183/184`) | `0.0 / 0.0 / 0.0` | `1` | `1,849 / 0` | `2^{71} - 1` | `0` | `182/183` (`+1/33,672`) |

### Section 2D. Unseparated `O(1)`-twist monads (`OUTER.md` `127`) vs Wave 2v Theorem 4 `[T1][T2]`

`OUTER.md` (`127`, extending `MONAD.md` `125` and `VANISHING.md` `126`) proved that separated outer twists above `a >= N(M) + 3 l` split off as exact subcomplexes over `S_h`. Evaluating the exact formula at `M = 0, t = 3, l = 1` confirms the `25`-digit separation threshold `a >= 4,066,468,607,309,362,974,720,239`. This reduces bounded-slope `5 + y_h|_X` lifts to unseparated `O(1)`-twist monads `A_0 -> B_0 -> C_0`.

For an overlapping `O(1)`-twist extension between `0 -> O(-1)^a -> O(0)^b -> J_1 -> 0` and `L = O(0)` on `X_4 subset E_i^{16}`, Kodaira and Lefschetz cohomology give bidirectionally nonzero `Ext^1(L, J_1)` and `Ext^1(J_1, L)`. This genuinely breaks Wave 2v Theorem 4's `H^2(sl)` decoupling. In our positive `r_L = 1` control (`r_J = 8`), explicit `(eta_{LJ}, eta_{JL})` achieves `Omega_L = eta_{JL} wedge eta_{LJ} = 0.0` identically while `Omega_J = eta_{LJ} wedge eta_{JL}` (`|Omega_J| = 1.0`, `tr(Omega_J^2) = 0.0`) cancels a nonzero rank-`2` nilpotent trace-zero class in `H^2(sl_8)`. Two exact theorems restrict how far an unobstructed auxiliary block `L` (`O_L = 0`) can reach.

**Theorem 6 (`H^{2k}(O_X)` Trace-Power Conservation Law).** Let `eta_{LJ} in H^1(Hom(L, J))` and `eta_{JL} in H^1(Hom(J, L))` be matrix-valued `(0, 1)`-forms, with cross-curvatures `Omega_J = eta_{LJ} wedge eta_{JL}` in `H^2(End(J))` and `Omega_L = eta_{JL} wedge eta_{LJ}` in `H^2(End(L))`. Because `1`-forms anticommute under wedge product, moving the rightmost factor `eta_{JL}` across `2 k - 1` odd `1`-forms introduces a minus sign and yields exact conservation:

`tr(Omega_J^k) + tr(Omega_L^k) = 0` in `H^{2k}(O_X)` for every integer `k >= 1`.

Direct exterior-algebra evaluation (`r_J = 5, r_L = 3, h^1 = 6`) confirms exact `0.0` conservation error for `k = 1, 2, 3` against nontrivial `tr(Omega_J^k)` maxima `19.8099` (`k = 1`), `599.2570` (`k = 2`), and `7,913.8962` (`k = 3`), and planted wrong-sign faults `39.6198`, `1,198.5139`, and `15,827.7924`. Consequently, coupling `J` to an unobstructed auxiliary block `L` (`O_L = 0`) of any rank `r_L` can never cancel an intrinsic obstruction `O_J` with `tr(O_J^2) != 0` in `H^4(O_X)`. Canceling `tr(O_J^2) != 0` requires direct unseparated coupling between two obstructed summands `D_+` and `D_-` with `tr(O_-^2) = -tr(O_+^2)`.

**Theorem 7 (`SL(r_J)` Gauge-Orbit Rigidity on Unobstructed `L`).** In the exact `F_p` DGLA tangent space (`h^1 = 16`, `h^2 = 120`) around generic `(eta_{LJ}, eta_{JL})`, let `rk_J`, `rk_L`, and `rk_JL` denote the linearized ranks of `d(Omega_J)`, `d(Omega_L)`, and `(d(Omega_J), d(Omega_L))`. Then `rk_J_with_L_unobstr = rk_JL - rk_L` measures the first-order deformations of `Omega_J` that preserve `Omega_L = 0`:

| `(r_J, r_L)` | Params `32 r_J r_L` | `H^2(sl_J)` dim | `H^2(gl_L)` dim | `rk_J` | `rk_L` | `rk_JL` | `rk_J` with `L` unobstr | Uncanceled gap |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(8, 1)` | `256` | `7,560` | `120` | `255` | `120` | `255` | `135` | `7,425` |
| `(8, 2)` | `512` | `7,560` | `480` | `508` | `448` | `511` | `63` (`= dim sl_8`) | `7,497` |
| `(8, 3)` | `768` | `7,560` | `1,080` | `759` | `704` | `767` | `63` (`= dim sl_8`) | `7,497` |
| `(5, 1)` | `160` | `2,880` | `120` | `159` | `105` | `159` | `54` | `2,826` |
| `(5, 2)` | `320` | `2,880` | `480` | `316` | `295` | `319` | `24` (`= dim sl_5`) | `2,856` |
| `(5, 3)` | `480` | `2,880` | `1,080` | `471` | `455` | `479` | `24` (`= dim sl_5`) | `2,856` |

For `r_L = 1`, `Omega_L = 0` leaves `135` (`r_J = 8`) or `54` (`r_J = 5`) trace-zero nilpotent directions (with `rk_L = 105 = 120 - C(6, 2)` at `r_J = 5` reflecting rank-`5` exterior `2`-forms in `Lambda^2 C^{16}`). For every `r_L >= 2`, imposing `Omega_L = 0` collapses the entire first-order tangent image in `H^2(sl_J)` strictly onto the `SL(r_J)` gauge orbit `dim sl(r_J) = r_J^2 - 1` (`63` for `r_J = 8`, `24` for `r_J = 5`).

## Remaining open frontiers and verification receipts

### Exact open boundaries `[T4]`

- On Frontier 1 (`H4.2`), Theorems 1 to 3 and the global `64`-subblock `E_{W_F}^{pure-ch2, m >= 7}` construction clear every trace obstruction (`tr_0 to tr_4`), bottleneck threshold (`m = 7`), higher-Chern obstruction (`ch_3 to ch_8`), and opposite-parity Kunneth cut (`s_Phi >= +2`), while verifying pointwise `d^2 = 0` (`1.42e-14`), `dim End = 1`, and `E_1` rank `18,559 / 18,560`. The exact remaining open step `[T4]` is to construct an explicit global `dbar`-closed `(0, 4)`-harmonic Kunneth theta representative of `eta_{rev}` across the `31` same-parity tree edges and test whether it kills the surviving finite-dimensional non-trace `E_4` kernel (`387` at `K_4`, `k_odd = 4` coker `23`) per slice.
- On Frontier 2 (`H1`), Theorem 5 resolves fixed-weight Mumford stability for local `b^2 = 0` Schur bricks `W_{core}(M = 4, 14)` anchored in the `1,376`-vertex core, and Augmentation 1 repairs the core minor span from `67 / 70` to `70 / 70` (`10,592` vertices). Two exact boundaries remain open `[T4]`. First, closing every rank-`7` boundary pole simultaneously (`CLUSTERS.md` rank `>= 5` on all poles without spawning lower-rank outer dim-`5` boundary poles) requires a closed finite or periodic flag complex. Second, on unseparated `O(1)`-twist monads (`OUTER.md` `127`), Theorems 6 and 7 prove that canceling a nonzero `tr(O_J^2)` in `H^4(O_X)` cannot use an unobstructed auxiliary `L`. Constructive lifting must couple two oppositely obstructed summands `D_+` and `D_-` directly with `tr(O_-^2) = -tr(O_+^2)` inside an unseparated monad `A_0 -> B_0 -> C_0`.

### Verification receipts `[T2]`

- The standalone verifier `verify_wave2w_t4w.py` uses Python 3 standard library code and a portable `.build_cache/` C++20 (`-std=c++20 -O3 -pthread`) shared library with zero external Python packages and zero platform-specific headers.
- Running `python3 verify_wave2w_t4w.py` with arm64 clang++ completed with exit code `0` (`70.54s` standalone, `153.22s` inside `gate_wave2_hodge_frontier.py`, yielding `GATE_PASS verifiers=1 receipts=1 lean_modules=0 PRIMARY_METRIC=150`) and wrote `receipts/wave2w_t4w_receipt.json` with `all_checks_passed` set to `true`.
- This thread builds directly on Wave 2u (`w2u_t4u`), Wave 2v (`w2v_t4v`), `MONAD.md` (`125`), `VANISHING.md` (`126`), `OUTER.md` (`127`), `INCIDENCE.md`, `CLUSTERS.md`, `REGULAR_SQUARES.md`, `SEPARATED.md`, `SOURCE.md`, and `ONE_BUNDLE.md`.
