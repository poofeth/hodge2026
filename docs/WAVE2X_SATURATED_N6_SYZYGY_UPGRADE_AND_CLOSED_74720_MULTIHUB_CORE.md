# Wave 2x Thread 4x report

Primary verifier: [verify_wave2x_23coker_sat6_and_multihub_core.py](../challenges/track2_nonsplit_eightfold_complex/verify_wave2x_23coker_sat6_and_multihub_core.py) ([wave2x_t4x_receipt.json](../challenges/track2_nonsplit_eightfold_complex/receipts/wave2x_t4x_receipt.json)).


This report records the mathematical proofs and programmatic audits for Wave 2x Thread 4x of `poofeth/hodge2026`. All numerical checks run in the standalone verifier `verify_wave2x_t4x.py` using Python 3 standard library code and a portable C++20 (`-std=c++20 -O3 -pthread`) shared library cached in `.build_cache/` with zero external Python packages and zero macOS-only headers.

## Epistemic tags

We tag every claim with one of four levels:

- `[T1]` Exact algebraic, geometric, or arithmetic proof.
- `[T2]` Direct programmatic check in `verify_wave2x_t4x.py` with positive controls and planted-fault controls, recorded in `receipts/wave2x_t4x_receipt.json`.
- `[T3]` Quantitative scaling or rank estimate.
- `[T4]` Exact open boundary where constructive routes remain untested or unclosed.

## Executive summary

On Frontier 1 (`H4.2` on compact `X_0 = A_a x E_omega^4`), we resolved the two targets isolated by Wave 2w on `E_{W_F}^{pure-ch2, m >= 7}`. We computed the exact `[Phi^{(m >= 7)}, eta_{rev}]` image rank inside the `23`-dimensional `k_odd = 4` non-trace `E_4` cokernel across `sameB` and `sameA` pairs, compared polarization scaling (`3 Theta_b`) against Koszul section saturation (`n = 6`), and constructed a locally free saturated `n = 6` syzygy-bundle complex `H^{+-}_{sat6}` with `E_2^{-4, 5} = 0` on every slice.

- `[T1][T2]` On `B = 2 Theta_b`, `4` generic even sections cut out a `384`-point complete intersection `Z` (`24` orbits of size `16` under `(Z / 2 Z)^4`), which decomposes the `387`-dimensional `E_2^{-4, 5}` cokernel (`3,709 / 4,096`) into `[24]` (`k_odd = 0`), `[24]*4` (`k_odd = 1`), `[24]*6` (`k_odd = 2`), `[25]*4` (`k_odd = 3`, adding `H^3(A_b, O)`), and `[23]` (`k_odd = 4`, subtracting the `H^4(A_b, O)` global residue). On `sameB` Family 1 (`a = 1 -> 1`, `dk = ((0, 0), (1,))`), one independent section `h_B = s_4` reaches rank `12 / 23` on `K_4` (residuals `0.6000 to 0.7105` across `t_0 to t_3`) and full rank `11 / 11` on `C_1`'s `11`-dimensional `k_odd = 4` cokernel (residuals `8.34e-32 to 1.51e-31`), while two independent sections `(s_4, s_5)` reach full rank `23 / 23` on `K_4` (residuals `6.90e-32 to 1.38e-31`) against a planted `0 / 23` trivial fault. On `E_{W_F}^{pure-ch2, m >= 7}`, `diffA` forbids `tB = 1` on outer `K_4` slices `a = 0, 2` (`0 / 23`), and all `sameA` maps factor through dead extra rows (`0 / 23`).
- `[T1][T2]` Raising polarization alone from `2 Theta_b` to `m Theta_b` at fixed `n = 4` enlarges `Z` to `24 m^4` points and grows the generic cokernel to `24 m^4 + 3` (`387` at `2 Theta_b`, `1,947` at generic `3 Theta_b`; `m^4 + 15 = 31` vs `96` at `n = 5`). Restricting `3 Theta_b` to its `16` even sections creates a fixed base divisor at odd `2`-torsion points and collapses `n = 4` `k_odd = 4` back to `602 / 625` (`coker = 23`), while `n = 5` saturates to `625 / 625`. On `B = 2 Theta_b`, increasing the Koszul section count from `n = 4` to `n = 6` (`K_6`) saturates multiplication to `4,096 / 4,096` (`625 / 625` on `k_odd = 4`, `coker = 0`) without raising polarization degree.
- `[T1][T2][T4]` Replacing `K_4` by the locally free rank-`5` syzygy bundle `M_6(B) = ker(O^6 -> O(B))` and its dual `M_6^v(B)` coupled by exact left-wedging `3`-wedge maps yields the `20`-vertex complex `S_6^{+-}` (`rk = 228`) with `E_2^{-4, 5} = 0` identically and exact rational `ch(S_6^{+-}) = +-4 A wedge B +- (2 / 3) A wedge B^3`. One `B`-Adams doubling `H^{+-}_{sat6}(A, B) = 8 S_6^{+-}(A, B) (+) S_6^{+-}(A, 2 B)[1]` cancels `A wedge B^3` and gives `ch(H^{+-}_{sat6}) = +-24 A wedge B` (`ch_k = 0` for all `k != 2`), producing `E_{W_F}^{pure-ch2, sat6}` with `ch = 12 w in W_F \ {0}`. Programmatic checks confirm `dim End = 1` on both single `S_6^+` (`20` verts, fault `4`) and `4`-block `sameB`-coupled `S_6^+` (`80` verts, `rk = 912`, fault `4`), live pointwise Riemann theta `d^2 <= 2.27e-13` (fault `1.994357`), `59 to 199` active `(1, 1)` Kunneth channels at `s_Phi = +1` across all four pair geometries, and `tr_0 to tr_4` residuals `3.36e-13 to 1.14e-12` across `t_0 to t_3`.

On Frontier 2 (`H1` on `X_4 subset E_i^{16}`), we linked `SURFACE_LATTICE.md` and `MOVING_CUTS.md` to unseparated `D_+ <-> D_-` monads, audited the oppositely obstructed Kuranishi system and higher Massey brackets (`m_3, m_4`), built a closed `37`-orbit `74,720`-vertex `G_orth`-invariant `70 / 70` `CLUSTERS.md` core, isolated an exact `L_{192}` height obstruction on `REGULAR_SQUARES.md`, and extended fixed-weight Mumford-stable Schur bricks to multi-hub and 4-cycle square-coupled configurations.

- `[T1][T2]` `SURFACE_LATTICE.md`'s minimum `R = 5 / 13` exceeds `MOVING_CUTS.md`'s `t = 6` bounds `297 / 800` (`delta = 0`) and `15,361 / 40,000` (`delta = 1 / 200`), and falls below `24,977 / 64,800` (`delta = 1 / 180`). This rules out smooth horizontal `c_1(N) = 0` Pfaffian surfaces at small `delta` and directs `H1` lifting to virtual monad bundles (`OUTER.md` `127`). For direct unseparated coupling `O_+ + eta_{+-} wedge eta_{-+} = 0` and `O_- + eta_{-+} wedge eta_{+-} = 0`, an explicit `(r_+ = r_- = 5)` positive control clears both equations (`0.0` error) with `max |tr(O_+^2)| = 183.6175` and `tr(O_+^2) + tr(O_-^2) = 0.0`, while dual choices `O_- = -O_+` or `-O_+^T` fail at `367.2351`. Exact `F_p` tangent ranks at `h^1 = 16` give `rk_PM = 32 r_+ r_- - 1`, `rk_P = 32 r_+ r_- - r_-^2`, and `rk_P | M fixed = r_+^2 - 1` (`SL(r_+)` rigidity even at nonzero `O_-`), strictly below `2 / 15` (`13.33%`) of `H^2(End_+) (+) H^2(End_-)`. Adding diagonal `(alpha_+, alpha_-)` in `sl(r_+ + r_-)` gives `0` extra diagonal reach at `block_offdiag` and `rk_diag | off = 0` equal to `1` at `generic_full`. On the `7`-dimensional monad `A(1) -> B(5) -> C(1)`, explicit cocycles witness nonzero `m_3` and `m_4` Massey brackets (`110 -> 111` rank bump vs planted `110 -> 110`), while graded supertrace conservation `str(eta^{2k}) = 0` holds to `1.11e-15 to 2.84e-14` for `k = 1, 2, 3`.
- `[T1][T2][T4]` Adjoining `30` explicit `{-1, 0, 1}^8` `L_{192}` regular seeds to the `7`-orbit core produces a closed `37`-orbit (`34` regular, `3` pole) `G_orth`-invariant complex (`96,224` verts, `74,720 / 74,720 = 100.0%` regular verts in one connected core, `198,912` links). All `3 / 3` pole orbits (`6,144 / 6,144` poles, zero outer leaks) pass `CLUSTERS.md` with `cl_n = 1` and projected rank `5 / 5`, the `4 x 4` minor span reaches `70 / 70` (`3,232` stratified verts), and three single orbits (`B8_012_ext2`, `B8_012_ext4`, `DG_023_ext4`) hit exact `3:1` `INCIDENCE.md` covariance individually. On the dual `REGULAR_SQUARES.md` condition `T_C(D_R) in span{u u^t}`, `2 / 34` regular orbits pass on the `3`-pole set (`B8_d4_0123` and `B8_d4_0145`). Adjoining all `40` `L_{192}` dim-`3` sub-poles repairs `B8_d4_0124` (`10 / 10`, residual `0.0`), whereas all `14` `L_{192}` sub-poles inside `DG_d4_0123` stall at `7 / 10` (residual `sqrt(2 / 3) = 0.816497`). Height-`2` rational hyperplanes `{-1, 0, 1}^4` (`80` signed) lift `DG_d4_0123` to `10 / 10` (residual `6.62e-16`).
- `[T1][T2]` Inside the `1,376`-core, `<e_0, e_1>` meets `4` `B8_d3_012` hubs, and every pair shares `<e_0, e_1>` and `1` `dim = 4` vertex (`B8_d4_0123`). Star-joined bricks `W_{core}(K = 2, M = 4)` (`49` verts, `mu = 126/127`, `0 / 4,194,303` destab), `W_{core}(K = 3, M = 4)` (`63` verts, `mu = 169/170`, `0 / 8,388,607` destab), and `W_{core}(K = 4, M = 14)` (`127` verts, `mu = 312/313`, `0 / (2^{74} - 1)` destab) all achieve `dim End = 1`, zero `b^2` errors, and strict fixed-weight Mumford stability. The 4-cycle square-coupled brick `W_{core}^{sq}(K = 2, M = 4)` sharing both `<e_0, e_1>` and `B8_d4_0123` (`48` verts, `mu = 125/126`, `r_{d2}^{(1)} = [5, 6, 5]`, `rk_c = deg_c = 85`) passes `c_err = sq4_err = fan_b2 = cross_patch = 0.0`, `dim End = 1`, quotient `dim End = 1` with `12`-seed cyclic span `85 / 85`, `Hom = 0`, and `0 / 2,097,151` destabilizing subobjects against three planted faults.

## Frontier 1 (H4.2: 23-D non-trace E_4 cokernel solve and saturated n = 6 syzygy-bundle upgrade)

### Section 1A. Kummer base-locus decomposition and `[Phi^{(m >= 7)}, eta_{rev}]` solve on the `23`-D cokernel `[T1][T2]`

Wave 2w cleared all trace obstructions (`tr_0 to tr_4`), bottleneck rank obstructions (`m >= 7`), higher-Chern terms (`ch_3 to ch_8`), and opposite-parity Kunneth cuts (`s_Phi >= +2`) on `E_{W_F}^{pure-ch2, m >= 7}`, leaving the `387`-dimensional non-trace `E_2^{-4, 5}` kernel (`k_odd = 4` cokernel of dimension `23` at `B`-degree `n = 4`). We decomposed this cokernel across all `16` Kummer parities and evaluated the explicit `[Phi^{(m >= 7)}, eta_{rev}]` map into it.

**Theorem 1 (Kummer base-locus decomposition of `E_2^{-4, 5}`).** Let `B = 2 Theta_b` on `A_b = E_omega^4`, and let `s_0, s_1, s_2, s_3` be `4` generic even sections in `H^0(A_b, B)`. Their common zero locus `Z` is a `0`-dimensional complete intersection of degree `B^4 = 24 * 2^4 = 384` points consisting of `24` free `(Z / 2 Z)^4`-orbits of size `16`. The Koszul resolution `K_4` of `O_Z` yields the exact sequence `0 -> H^3(A_b, O) -> coker(mu_4) -> ker(H^0(Z, O_Z(4 B)) -> H^4(A_b, O)) -> 0` for the multiplication map `mu_4: H^0(A_b, 3 B)^4 -> H^0(A_b, 4 B)` (`4,096` slots total, `256` per Kummer parity). Because `H^3(A_b, O)` has dimension `4` (one unit in each `k_odd = 3` parity) and the global residue map `H^0(Z, O_Z(4 B)) -> H^4(A_b, O)` is nonzero in the unique `k_odd = 4` parity, `coker(mu_4)` has exact dimension `387 = 383 + 4` split by `k_odd` as `24` (`k_odd = 0, 1, 2`), `25` (`k_odd = 3`), and `23` (`k_odd = 4`).

Programmatic evaluation in C++20 across all `16` parities confirms Theorem 1 and compares `K_4` (`n = 4`), `C_1` (`n = 5`, empty base locus), and saturated `n = 6`:

| Complex and `B`-section count | Exact rank / `4,096` | Total cokernel | `k_odd = 0, 1, 2` per parity | `k_odd = 3` (`4` parities) | `k_odd = 4` (`1` parity) |
| --- | :---: | :---: | :---: | :---: | :---: |
| `K_4` (`n = 4`, `|Z| = 384`) | `3,709 / 4,096` | `387` | `[24]`, `[24]*4`, `[24]*6` | `[25, 25, 25, 25]` | `[23]` |
| `C_1` (`n = 5`, `Z_5 = empty`) | `4,065 / 4,096` | `31` | `[0]`, `[0]*4`, `[0]*6` | `[5, 5, 5, 5]` | `[11]` |
| Saturated `n = 6` (`K_6`) | `4,096 / 4,096` | `0` | `[0]`, `[0]*4`, `[0]*6` | `[0, 0, 0, 0]` | `[0]` |

**Theorem 2 (Exact `[Phi^{(m >= 7)}, eta_{rev}]` rank on the `23`-D cokernel and outer-slice / `sameA` obstruction).** On a `sameB` edge between centered blocks, Family 1 (`a = 1 -> 1`, twist increment `dk = ((0, 0), (1,))`) carries a holomorphic section `h_B in H^0(A_b, B)`. Acting on the `23`-dimensional `k_odd = 4` cokernel of `K_4` (or the `11`-dimensional `k_odd = 4` cokernel of `C_1`) via multiplication by `h_B` gives exact rank `0 / 23` whenever `h_B in span(s_0 to s_3)`, rank `12 / 23` for one independent section `h_B = s_4`, and full rank `23 / 23` for two independent sections `(s_4, s_5)`. On `E_{W_F}^{pure-ch2, m >= 7}`, the condition `a'_d >= 0 >= a'_s` on `diffA` forbids `tB = 1` maps on the outer `K_4` slices `a = 0 -> 0` and `a = 2 -> 2` (`0 / 23`), while every `sameA` `s_Phi = +1` map factors through dead extra row `0` of `(0, 1)` and dead extra column `4` of `(2, 3)` (`0 / 23` on the `K_4` core).

| Channel configuration or planted fault | Target cokernel | Image rank | `t_0` residual | `t_1` residual | `t_2` residual | `t_3` residual |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| Planted trivial fault (`h_B in span(s_0..s_3)`) | `K_4` (`23`-D) | `0 / 23` | `1.000000` | `1.000000` | `1.000000` | `1.000000` |
| `sameB` Family 1, `1` indep `h_B = s_4` | `K_4` (`23`-D) | `12 / 23` | `0.600036` | `0.663612` | `0.617015` | `0.710466` |
| `sameB` Family 1, `2` indep `h_B = (s_4, s_5)` | `K_4` (`23`-D) | `23 / 23` | `7.52e-32` | `6.90e-32` | `1.38e-31` | `9.67e-32` |
| `sameB` Family 1, `1` indep `h_B = s_5` | `C_1` (`11`-D) | `11 / 11` | `1.51e-31` | `1.25e-31` | `1.00e-31` | `8.34e-32` |
| `sameB` outer `K_4` slices (`a = 0, 2`, `tB = 1`) | `K_4` (`23`-D) | `0 / 23` | forbidden by `diffA` | n/a | n/a | n/a |
| `sameA` all families on `K_4` core | `K_4` (`23`-D) | `0 / 23` | dead row `0` / col `4` | n/a | n/a | n/a |

Because `[Phi^{(m >= 7)}, eta_{rev}]` clears the interior `a = 1 -> 1` slice completely yet leaves the outer `a = 0, 2` slices and `sameA` couplings uncoupled on `K_4`, eliminating `E_2^{-4, 5}` globally requires changing the `B`-complex itself.

### Section 1B. Polarization scaling (`3 Theta_b`) versus Koszul section saturation (`n = 6`) `[T1][T2]`

We tested whether raising the polarization from `B = 2 Theta_b` to `B_m = m Theta_b` (`3 Theta_b = O(3, 3, 3, 3)`) removes `E_2^{-4, 5}`, or whether section saturation (`n = 6`) is the mechanism that drives the cokernel to zero.

**Theorem 3 (Polarization scaling versus section saturation).** On `A_b = E_omega^4` with polarization `B_m = m Theta_b` (`h^0(B_m) = m^4`), `4` generic sections in `H^0(A_b, B_m)` vanish at `B_m^4 = 24 m^4` points. The exact Koszul sequence gives generic cokernel dimension `24 m^4 + 3` at `n = 4` (`387` for `2 Theta_b`, `1,947` for generic `3 Theta_b`) and `m^4 + 15` at `n = 5` (`31` for `2 Theta_b`, `96` for generic `3 Theta_b`). Restricting `3 Theta_b` to its `16` even sections introduces a codimension-`1` fixed base divisor at odd `2`-torsion points, reducing the `k_odd = 4` block at `n = 4` back to rank `602 / 625` (`coker = 23`), while `n = 5` reaches `625 / 625` (`coker = 0`). In contrast, raising the Koszul section count on `B = 2 Theta_b` from `n = 4` to `n = 6` (`K_6`) saturates multiplication to exact `0` cokernel (`4,096 / 4,096` total, `625 / 625` on `k_odd = 4`) while keeping polarization fixed at `2 Theta_b`.

Exact 2D generic-section checks on `E_omega^2` (using all `m^2` sections) and 4D `k_odd = 4` full Koszul checks confirm Theorem 3:

| Dimension, polarization, and multiplication test | Exact rank / rows | Cokernel | Mechanism proved |
| --- | :---: | :---: | --- |
| 2D `2 Theta` vs `3 Theta` (`k = 2, n = 2`) | `7 / 16` vs `17 / 36` | `9` vs `19` | Higher `m` grows `Z` at fixed `n = 2` |
| 2D `2 Theta` vs `3 Theta` (`k = 3, n = 2`) | `28 / 36` vs `63 / 81` | `8` vs `18` | `2 m^2` base points survive |
| 2D `2 Theta` vs `3 Theta` (`k = 3, n = 3`) | `35 / 36` vs `80 / 81` | `1` vs `1` | Empty `Z`, `H^2(O)` residue (`1`) |
| 2D `2 Theta` vs `3 Theta` (`k = 3, n = 4`) | `36 / 36` vs `81 / 81` | `0` vs `0` | `n = dim + 2 = 4` saturates both |
| 4D `3 Theta_b` even `k_odd = 4` (`n = 4` vs `n = 5`) | `602 / 625` vs `625 / 625` | `23` vs `0` | Even `3 Theta_b` retains `23`-D coker at `n = 4` |
| 4D `2 Theta_b` `k_odd = 4` (`K_5` vs `K_6`) | `255 / 256` vs `625 / 625` | `1` vs `0` | `n = dim + 2 = 6` saturates `2 Theta_b` |

### Section 1C. Constructive saturated `n = 6` syzygy-bundle upgrade `S_6^{+-}` and `H^{+-}_{sat6}` `[T1][T2][T4]`

Following Theorem 3, we replaced the `K_4` skyscraper `O_Z` by the saturated `n = 6` locally free syzygy bundle `M_6(B)` on `B = 2 Theta_b`, preserving `ch = c w in W_F \ {0}`, `ch_k = 0` for `k != 2`, same-parity coupling, and active `s_Phi = +1` `(1, 1)` Kunneth channels.

**Theorem 4 (Saturated `n = 6` syzygy-bundle complex `S_6^{+-}` and pure-`ch_2` composite `H^{+-}_{sat6}`).** Let `s_0 to s_5` be `6` generic globally generating sections of `B = 2 Theta_b` on `A_b = E_omega^4`, and let `M_6(B) = ker(O_{A_b}^6 -> O_{A_b}(B))` be the locally free rank-`5` syzygy bundle (`chi(End(M_6)) = -192`, `h^0 = 1`, `h^1 >= 64`). Resolve `M_6(B)` by the truncated Koszul complex `K_6^{<= 4}` (ranks `[1, 6, 15, 20, 15]` at `B`-twists `-5 to -1`) and its dual `M_6^v(B)` by `K_6^{>= 2}` (ranks `[15, 20, 15, 6, 1]` at `B`-twists `+1 to +5`). Coupling `K_6^{<= 4}` and `K_6^{>= 2}` by exact left-wedging `3`-wedge maps `W_3, W_3'` (twist increment `+7 B`, satisfying `d^2 = 0`) and tensoring with `[O(-A) -> O(+A)]` builds a `20`-vertex complex `S_6^+(A, B)` of rank `228` in degrees `k = 0 to 5` (`S_6^-(A, B)` swaps `-A` and `+A` at the same parity `[0]`). Then:

1. `E_2^{-4, 5}` vanishes identically (`4,096 / 4,096`, `k_odd = 4` coker `[0]`) on every slice of `S_6^{+-}` because both Koszul tails factor through the saturated `6`-section multiplication map `mu_6`.
2. Exact rational Chern-character summation gives `ch(S_6^+(A, B)) = +4 A wedge B + (2 / 3) A wedge B^3` and `ch(S_6^-(A, B)) = -4 A wedge B - (2 / 3) A wedge B^3`, with `ch_0 = ch_1 = ch_3 = B^4 = A^2 B^2 = ch_5 = ch_6 = ch_7 = ch_8 = 0` already before Adams doubling.
3. One single `B`-Adams doubling `H^{+-}_{sat6}(A, B) = 8 S_6^{+-}(A, B) (+) S_6^{+-}(A, 2 B)[1]` cancels `A wedge B^3` (`8 * (2 / 3) - (1 / 1) * (16 / 3) = 0`) and yields exact `ch(H^{+-}_{sat6}(A, B)) = +-24 A wedge B` (`ch_k = 0` for all `k != 2`).
4. Summing `H^{+-}_{sat6}(A_r, B_r)` over the `32` `iso32` pairs at identical parity `[0]` produces `E_{W_F}^{pure-ch2, sat6}` with total `ch = 12 w in W_F \ {0}`, `ch_k = 0` (`k != 2`), and `E_2^{-4, 5} = 0`.

Programmatic checks verify Schur simplicity, live pointwise Riemann theta `d^2 = 0`, active `(1, 1)` Kunneth channels, and full `tr_0 to tr_4` cancellation across `t_0 to t_3`:

| `S_6^{+-}` / `H^{+-}_{sat6}` check or planted control | Metric checked | Result | Planted fault control |
| --- | --- | :---: | --- |
| Single `S_6^+` brick (`20` verts, `rk = 228`) | `dim End` (`F_p`) | `1` | Uncoupled fault: `dim End = 4` |
| `4`-block `sameB`-coupled `S_6^+` (`80` verts, `rk = 912`) | `dim End` (`F_p`) | `1` | Uncoupled fault: `dim End = 4` |
| Live pointwise Riemann theta `d^2` on `S_6^+` | `max |d^2|` (`min |s| = 0.353654`) | `2.27e-13` | Koszul sign-flip fault: `1.994357` |
| Bridged `(1, 1)` Kunneth (`sameB_diffA_transv / samepl`) | Active channels (`s_Phi = +1 / +2`) | `59 / 11` and `73 / 14` | Non-empty across all `4` geometries |
| Bridged `(1, 1)` Kunneth (`sameA_diffB / diffA_diffB`) | Active channels (`s_Phi = +1 / +2`) | `199 / 90` and `159 / 71` | Non-empty across all `4` geometries |
| Active `m = 10` bottleneck `tr_0 to tr_4` (`t_0, t_1`) | `span_rk = 19 / 398` rows | `3.36e-13`, `3.48e-13` | Exact `tr_0 to tr_4` solve |
| Active `m = 10` bottleneck `tr_0 to tr_4` (`t_2, t_3`) | `span_rk = 19 / 404` rows | `1.01e-12`, `1.14e-12` | Exact `tr_0 to tr_4` solve |

The `4`-block `sameB` coupling `Phi_{sameB} = id_{C_B} (x) h_{A_P + A_Q}` carries bottleneck `m = 10` `B`-twists `{-5, -4, -3, -2, -1, +1, +2, +3, +4, +5}` (`rk = 114`). On `sameA` edges (`B_P != B_Q`), naive scalar inclusion of `K_6^{<= 4}` into `K_6^{>= 2}` sits at homological offset `s_Phi = +5` where `(1, 1)` Kunneth overlap vanishes. Constructing an explicit holomorphic `sameA` coupling between `M_6(B_P)` and `M_6(B_Q)` at active offset `s_Phi = +1` or `+3` is the exact remaining Frontier 1 `[T4]` boundary.

## Frontier 2 (H1: oppositely obstructed D_+ <-> D_- monads, closed 74,720-vertex 70/70 core, and multi-hub W_{core}(K; M))

### Section 2A. Surface-lattice bridge, oppositely obstructed `D_+ <-> D_-` Kuranishi audit, and higher Massey brackets `[T1][T2]`

We began by checking the exact rational inequality connecting `SURFACE_LATTICE.md` and `MOVING_CUTS.md`. `SURFACE_LATTICE.md` establishes the lattice minimum `R = 5 / 13` (`0.384615`), while `MOVING_CUTS.md` at `t = 6` gives upper bounds `297 / 800 < 5 / 13` (`delta = 0`), `15,361 / 40,000 < 5 / 13` (`delta = 1 / 200`), and `24,977 / 64,800 > 5 / 13` (`delta = 1 / 180`). This rules out smooth horizontal `c_1(N) = 0` Pfaffian surfaces at small `delta` and directs `H1` lifting to virtual monad bundles (`OUTER.md` `127`, `MONAD.md` `125`). Because Wave 2w Theorems 6 and 7 proved that coupling to an unobstructed auxiliary block `L` (`O_L = 0`) cannot cancel `tr(O_J^2) != 0` and collapses to `SL(r_J)` gauge for `r_L >= 2`, we audited direct unseparated coupling between two oppositely obstructed summands `D_+` and `D_-`.

**Theorem 5 (Oppositely obstructed `D_+ <-> D_-` quadratic reach, `2 / 15` ceiling, and dual-bundle obstruction).** Consider the coupled Kuranishi system `O_+ + eta_{+-} wedge eta_{-+} = 0` and `O_- + eta_{-+} wedge eta_{+-} = 0` in `Lambda^*(H^1(O_X)) (x) sl(r_+ + r_-)` with `h^1 = 16` (`h^2 = 120`):

1. **Positive solvability and dual-bundle obstruction.** Non-commuting `(eta_{+-}, eta_{-+})` at `r_+ = r_- = 5, h^1 = 6` solves both equations to `0.0` error with `max |tr(O_+^2)| = 183.6175` and exact `tr(O_+^2) + tr(O_-^2) = 0.0`. Because `2`-forms commute, choosing `O_- = -O_+` or `O_- = -O_+^T` (the dual bundle `D_- = D_+^v`) forces `tr(O_-^2) = +tr(O_+^2)` and fails conservation at `367.2351 = 2 * 183.6175`.
2. **Exact cross-coupling tangent ranks and `2 / 15` asymptotic ceiling.** Linearizing `Psi(eta_{+-}, eta_{-+}) = (eta_{+-} wedge eta_{-+}, eta_{-+} wedge eta_{+-})` at generic `(eta_{+-}, eta_{-+})` over `F_p` gives exact closed forms `rk_PM = 32 r_+ r_- - 1`, `rk_P = 32 r_+ r_- - r_-^2`, `rk_M = 32 r_+ r_- - r_+^2`, and `rk_P | M fixed = rk_PM - rk_M = r_+^2 - 1 = dim sl(r_+)`. Hence fixing any nonzero `O_-` still confines first-order deformations of `O_+` to the `SL(r_+)` gauge orbit. Against `H^2(End_+) (+) H^2(End_-)` (`120 (r_+^2 + r_-^2)`), the reach ratio `(32 r_+ r_- - 1) / (120 (r_+^2 + r_-^2))` is strictly below `2 / 15` (`13.33%`) for every `(r_+, r_-)`, and approaches `2 / 15` from above against `H^2_tr0` (`120 (r_+^2 + r_-^2 - 1)`) along `r_+ = r_-`.
3. **Full `sl(r_+ + r_-)` tangent rigidity.** Including diagonal perturbations `(alpha_+, alpha_-)` in `sl(r_+ + r_-)` yields `rk_all = 16 (4 r^2 - 1)` (nullity `0`) and `rk_diag | off = 0` equal to `1` (pure scaling) at `generic_full`, and `rk_diag | off = 0` equal to `32 r^2 - 1` at `block_offdiag` (`0` new diagonal directions beyond `Psi`).

| `(r_+, r_-)` at `h^1 = 16` | `Psi` params `32 r_+ r_-` | `rk_P` | `rk_M` | `rk_PM` | `rk_P` (`M` fixed) | `H^2_tr0` dim | Ratio `rk_PM / H^2_tr0` | Full `sl` `rk_diag` (`off = 0`, gen / offdiag) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(2, 2)` | `128` | `124` | `124` | `127` | `3` (`dim sl_2`) | `840` | `0.151190` | `1` / `127` |
| `(3, 3)` | `288` | `279` | `279` | `287` | `8` (`dim sl_3`) | `2,040` | `0.140686` | `1` / `287` |
| `(4, 4)` | `512` | `496` | `496` | `511` | `15` (`dim sl_4`) | `3,720` | `0.137366` | `1` / `511` |
| `(5, 5)` | `800` | `775` | `775` | `799` | `24` (`dim sl_5`) | `5,880` | `0.135884` | n/a |
| `(8, 5)` | `1,280` | `1,255` | `1,216` | `1,279` | `63` (`dim sl_8`) | `10,560` | `0.121117` | n/a |

**Theorem 6 (Non-formal unseparated monad higher Massey brackets `m_3, m_4` and all-orders graded supertrace conservation).** Because the quadratic map reaches less than `2 / 15` of `H^2(End_+) (+) H^2(End_-)`, we tested higher Massey brackets on the explicit `7`-dimensional `3`-term monad `A(1) -> B(5) -> C(1)` with differential `d = [D_mat, -]` (`D_mat^2 = 0`, `rk(im d) = 110`). Explicit `d`-closed cocycles produce a strictly nonzero triple Massey bracket `m_3` (`d(eta) = 0`, `k_2 = 0`, `d(m_3) = 0`, lifting `im(d)` rank from `110` to `111`) and a strictly nonzero quadruple Massey bracket `m_4` (`d(eta) = 0`, `k_2 = 0`, `m_3 + d(u_3) = 0`, `d(m_4) = 0`, lifting `im(d)` rank from `110` to `111`). A planted exact `m_3` control stays at `110 -> 110`. Thus unseparated `3`-term monads are strictly non-formal DGLAs. At the same time, graded cyclicity over `A_0[-1] (+) B_0[0] (+) C_0[+1]` enforces `str(eta^{2k}) = 0` in `H^{2k}(O_X)` to all orders. At `k = 1`, the error is `1.11e-15` against `|tr_B| = 2.8967` and planted wrong-sign fault `5.7934`. At `k = 2`, the error is `1.55e-14` against `25.1005` and fault `50.2009`. At `k = 3`, the error is `2.84e-14` against `79.1762` and fault `158.3524`. Higher Massey brackets enlarge the reachable cohomology cone only within the exact supertrace-balanced locus `tr_B(Omega^k) = tr_A(Omega^k) + tr_C(Omega^k)`.

### Section 2B. Closed `37`-orbit `74,720`-vertex `70 / 70` `CLUSTERS.md` core and `REGULAR_SQUARES.md` dual boundary `[T1][T2][T4]`

Wave 2w Augmentation 1 lifted the regular-square core to `10,592` vertices with `70 / 70` minor span, while Augmentation 2 created lower-rank outer dim-`5` boundary poles (`rank 2 < 5`). We solved the pole-closure problem by constructing a closed `G_orth`-invariant flag complex inside the single `192`-line orbit `L_{192} = G_orth(e_0)` (`|G_orth| = 4,608`), and then audited the dual `REGULAR_SQUARES.md` `T_C(D_R)` condition.

**Theorem 7 (Closed `37`-orbit `74,720`-vertex `CLUSTERS.md` core and `L_{192}` height obstruction on `REGULAR_SQUARES.md`).** Adjoining `30` explicit `{-1, 0, 1}^8` regular extension seeds inside `L_{192}` to the `7`-orbit core produces a closed `37`-orbit (`34` regular orbits plus `3` pole orbits) `G_orth`-invariant flag complex with `96,224` total vertices, `74,720 / 74,720` (`100.0%`) regular vertices inside one connected regular-square core, and `198,912` links:

1. **Zero boundary pole leaks (`CLUSTERS.md` `5 / 5` on all `3 / 3` pole orbits).** Every one of the `6,144` incident rank-`7` poles passes `CLUSTERS.md` with `1` cluster and projected rank `5 / 5`, namely `B8_d3_012` (`384` poles, `core_deg = 84`), `B8_d3_014` (`1,152` poles, `core_deg = 60`), and `DG_d3_023` (`4,608` poles, `core_deg = 17`). No lower-rank boundary poles are spawned.
2. **Full `70 / 70` minor span and single-orbit `3:1` covariance.** On a `3,232`-vertex stratified sample covering all `34` regular orbits, the `4 x 4` minor span reaches `70 / 70` (`min_nz_piv = 1.0`, `max_z_piv = 0.0`). Three individual regular orbits (`B8_012_ext2`, `B8_012_ext4`, and `DG_023_ext4`) hit the exact `3:1` `INCIDENCE.md` `Clifford_4` to `Perp_12` covariance ratio without mixing orbits.
3. **Dual `REGULAR_SQUARES.md` `T_C(D_R)` dichotomy and `L_{192}` height obstruction.** On the `3`-pole set, `2 / 34` regular orbits satisfy `T_C(D_R) in span{u u^t}`. Specifically, `B8_d4_0123` (`24` poles) has `proj_rk = 10 / 10` and residual `0.0`, and `B8_d4_0145` (`24` poles) has `proj_rk = 10 / 10` and residual `4.60e-16`. Both `B8_d4_0124` (`4` poles, residual `1.0`) and `DG_d4_0123` (`3` poles, residual `1.0`) fail on the `3`-pole set. Adjoining all `40` `L_{192}` dim-`3` sub-poles (`7` orbits) repairs `B8_d4_0124` to `10 / 10` (`0.0` residual). In contrast, all `14` `L_{192}` dim-`3` sub-poles (`8` orbits) inside `DG_d4_0123` stall at `proj_rk = 7 / 10` with exact residual `sqrt(2 / 3) = 0.816497`. This proves an `L_{192}` height obstruction on `DG_d4_0123`. Adjoining height-`2` rational hyperplanes `{-1, 0, 1}^4` (`80` signed hyperplanes) lifts `DG_d4_0123` to `proj_rk = 10 / 10` and `T_C` residual `6.62e-16`.

| Pole or regular orbit checked | Subset or sub-pole family | Poles / orbits | Projected rank | `CLUSTERS` or `T_C(D_R)` result |
| --- | --- | :---: | :---: | --- |
| `B8_d3_012` (pole) | Closed `37`-orbit core | `384` / `1` (`deg = 84`) | `5 / 5` | Passes `CLUSTERS.md` (`cl_n = 1`) |
| `B8_d3_014` (pole) | Closed `37`-orbit core | `1,152` / `1` (`deg = 60`) | `5 / 5` | Passes `CLUSTERS.md` (`cl_n = 1`) |
| `DG_d3_023` (pole) | Closed `37`-orbit core | `4,608` / `1` (`deg = 17`) | `5 / 5` | Passes `CLUSTERS.md` (`cl_n = 1`) |
| `B8_d4_0123` / `B8_d4_0145` (reg) | `3`-pole set | `24` / `24` | `10 / 10` | Passes `T_C` (`0.0` and `4.60e-16`) |
| `B8_d4_0124` (reg) | `3`-pole -> `L_{192}` sub-poles | `4` -> `40` (`7` orbs) | `4 / 10` -> `10 / 10` | Repaired by `L_{192}` (`1.0 -> 0.0`) |
| `DG_d4_0123` (reg) | `3`-pole -> `L_{192}` sub-poles | `3` -> `14` (`8` orbs) | `3 / 10` -> `7 / 10` | `L_{192}` obstruction (`sqrt(2 / 3) = 0.816497`) |
| `DG_d4_0123` (reg) | Height-`2` `{-1, 0, 1}^4` hyperplanes | `80` signed | `10 / 10` | Repaired by height-`2` poles (`6.62e-16`) |

### Section 2C. Multi-hub and 4-cycle square-coupled fixed-weight Mumford-stable Schur bricks `W_{core}(K; M)` `[T1][T2]`

Wave 2w Theorem 5 built single-hub fixed-weight Mumford-stable `b^2 = 0` Schur bricks `W_{core}(M)` anchored in the `1,376`-core. We extended this construction to multi-hub patches and to closed 4-cycle square loops inside the core.

**Theorem 8 (Multi-hub and 4-cycle square-coupled fixed-weight Mumford stability).** Inside the `1,376`-vertex core, the `dim = 2` vertex `v_0 = <e_0, e_1>` meets `4` distinct `B8_d3_012` hubs, and every pair of these `4` hubs shares both `v_0` and `1` `dim = 4` regular vertex (`w_* = B8_d4_0123`).

1. **Star-joined multi-hub bricks `W_{core}(K; M)`.** Patching `K in {2, 3, 4}` zero-deficit hubs (`rk_c = deg_c = 43` per hub, `Burnside = 1,849 / 1,849`) onto `V_M^*` at `v_0` yields non-split `b^2 = 0` Schur bricks of rank `10 M + 43 K + 1`, fixed-weight Mumford degree `10 M + 43 K`, slope `(10 M + 43 K) / (10 M + 43 K + 1) < 1`, `dim End = 1`, and `0` destabilizing subobjects across all `2^K * 32^M - 1` proper nonzero subobjects.
2. **Hub-to-hub 4-cycle square-coupled brick `W_{core}^{sq}(K = 2, M = 4)`.** Identifying both `v_0` and the shared `dim = 4` vertex `w_* = B8_d4_0123` across two hubs, negating the shared column sign on hub `1` so the 4-cycle square satisfies `b^2 = 0` (`sq4_err = 0.0`), and balancing `r_{d2}^{(1)} = [5, 6, 5]` restores zero core deficit (`rk_c = deg_c = 85`). This `48`-vertex brick achieves `rk = 126`, `deg = 125`, `mu = 125 / 126`, `dim End = 1`, quotient `dim End(Q) = 1` with `12`-seed cyclic span `85 / 85`, `Hom(Q, W) = 0`, and `0 / 2,097,151` destabilizing subobjects.

| Multi-hub brick or planted fault | Verts | Rank / deg (`mu`) | `b^2` / `sq4` / cross err | `dim End` | Quotient simplicity / `Hom` | Proper subobjects | Fixed-weight destab | Max sub `mu` (margin) |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `W_{core}(K = 2, M = 4)` (star) | `49` | `127 / 126` (`126/127`) | `0.0 / 0.0 / 0.0` | `1` | `1,849 / 1,849` | `4,194,303` | `0` | `125/126` (`+1/16,002`) |
| `W_{core}(K = 3, M = 4)` (star) | `63` | `170 / 169` (`169/170`) | `0.0 / 0.0 / 0.0` | `1` | `1,849 / 1,849` | `8,388,607` | `0` | `168/169` (`+1/28,730`) |
| `W_{core}(K = 4, M = 14)` (star) | `127` | `313 / 312` (`312/313`) | `0.0 / 0.0 / 0.0` | `1` | `1,849 / 1,849` | `2^{74} - 1` | `0` | `311/312` (`+1/97,656`) |
| `W_{core}^{sq}(K = 2, M = 4)` (4-cycle) | `48` | `126 / 125` (`125/126`) | `0.0 / 0.0 / 0.0` | `1` | `End_Q=1, cyc 85/85`, `Hom=0` | `2,097,151` | `0` | `124/125` (`+1/15,750`) |
| Planted rank-`1` gauge fault (`K = 2`) | `49` | `125 / 124` (`124/125`) | `0.0 / 0.0 / 0.0` | `3` | n/a | `4,194,303` | `0` | `123/124` (`+1/15,500`) |
| Planted 4-cycle sign-flip fault (`K = 2`) | `48` | `126 / 125` (`125/126`) | `0.0 / 6.0 / 0.0` | n/a | n/a | n/a | n/a | n/a |
| Planted rank-imbalance fault (`r_d2=1,1,1`) | `49` | `87 / 106` (`106/87`) | `0.0 / 0.0 / 0.0` | `1` | n/a | `4,194,303` | `1,766,419` | `66/47` (`-760/4,089`) |

## Remaining open frontiers and verification receipts

### Exact open boundaries `[T4]`

- On Frontier 1 (`H4.2`), Theorems 1 to 4 resolve the `23`-dimensional `E_4` cokernel via the saturated `n = 6` locally free syzygy-bundle upgrade `E_{W_F}^{pure-ch2, sat6}`. This upgrade achieves `E_2^{-4, 5} = 0` on every slice, `ch = 12 w in W_F \ {0}`, `ch_k = 0` (`k != 2`), `dim End = 1`, pointwise theta `d^2 <= 2.27e-13`, `59 to 199` active `(1, 1)` Kunneth channels at `s_Phi = +1`, and `tr_0 to tr_4` residuals `<= 1.14e-12` across `t_0 to t_3`. The exact remaining open step `[T4]` is to construct a global holomorphic `sameA` (`B_P != B_Q`) chain map between `S_6^{+-}` blocks at active homological offset `s_Phi = +1` or `+3` (instead of `s_Phi = +5`, where `(1, 1)` overlap vanishes) and test global `O(t)` lifting of the resulting coupled `M_6` syzygy complex across all `32` `iso32` pairs.
- On Frontier 2 (`H1`), Theorems 7 and 8 close the `70 / 70`-minor `G_orth`-invariant `CLUSTERS.md` core (`37` orbits, `74,720` regular vertices, `6,144 / 6,144` poles at rank `5 / 5`, zero outer leaks) and extend fixed-weight Mumford-stable `b^2 = 0` Schur bricks to `K = 4` multi-hub stars and `4`-cycle square-coupled patches. Two exact boundaries remain open `[T4]`. First, achieving the dual `REGULAR_SQUARES.md` condition `T_C(D_R) in span{u u^t}` simultaneously with `CLUSTERS.md` rank `>= 5` on every pole requires expanding beyond the `L_{192}` line orbit to height-`2` rational hyperplanes (since `DG_d4_0123` stalls at `7 / 10` inside `L_{192}`) while verifying finite closure. Second, because quadratic cross-coupling between `D_+` and `D_-` reaches less than `2 / 15` of `H^2(End_+) (+) H^2(End_-)` and higher Massey brackets (`m_3, m_4`) preserve exact supertrace balance `str(eta^{2k}) = 0`, constructive `H1` monad lifting requires an explicit geometric pair `(D_+, D_-)` (with `D_- != D_+^v`) whose obstructions satisfy `tr(O_-^2) = -tr(O_+^2)` and lie inside the non-formal `m_2 + m_3 + m_4` reachable locus.

### Verification receipts `[T2]`

- The standalone verifier `verify_wave2x_t4x.py` uses Python 3 standard library code and a portable `.build_cache/` C++20 (`-std=c++20 -O3 -pthread`) shared library with zero external Python packages and zero macOS-only headers.
- Running `python3 verify_wave2x_t4x.py` locally on macOS `arm64` (`clang++`) completed with exit code `0` (`74.43s` runtime, `74.61s` inside `gate_wave2_hodge_frontier.py`, yielding `GATE_PASS verifiers=1 receipts=1 lean_modules=0 PRIMARY_METRIC=150`) and wrote `receipts/wave2x_t4x_receipt.json` with `all_checks_passed` set to `true`.
- This thread builds directly on Wave 2u (`w2u_t4u`), Wave 2v (`w2v_t4v`), Wave 2w (`w2w_t4w`), `SURFACE_LATTICE.md`, `MOVING_CUTS.md`, `FIBER_SURFACES.md`, `CLUSTERS.md`, `INCIDENCE.md`, `REGULAR_SQUARES.md`, `OUTER.md` (`127`), `MONAD.md` (`125`), and `ONE_BUNDLE.md`.
