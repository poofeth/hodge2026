# Wave 2v Thread 4v report

This report records the mathematical proofs and programmatic audits for Wave 2v Thread 4v of `poofeth/hodge2026`. All numerical checks run in the standalone verifier `verify_wave2v_t4v.py` using Python 3 standard library code and a portable C++20 (`-std=c++20 -O3 -pthread`) shared library cached in `.build_cache/` with zero external Python packages and zero platform-specific headers.

## Epistemic tags

We tag every claim with one of four levels:

- `[T1]` Exact algebraic, geometric, or arithmetic proof.
- `[T2]` Direct programmatic check in `verify_wave2v_t4v.py` with positive controls and planted-fault controls, recorded in `receipts/wave2v_t4v_receipt.json`.
- `[T3]` Quantitative scaling or rank estimate.
- `[T4]` Exact open boundary where constructive routes remain untested or unclosed.

## Executive summary

On Frontier 1 (`H4.2` on compact `X_0 = A_a x E_omega^4`), we analyzed the reverse-filtration `O(t)` Yoneda equation `[Phi_{inter}, eta_{rev}] + o_1(E_r; t) = 0` on Wave 2u's `W_F`-balanced global holomorphic `L = 4` Schur brick `E_{W_F}^{(32, iso)}`. We proved two exact cohomological conservation laws that obstruct Wave 2u's rank-`1` coupling and inductive twists, constructed an explicit all-Chern global repair `E_{W_F}^{all-Chern}` that clears every Buchweitz-Flenner contraction `kappa(s_a, s_b, t) _| ch_k = 0` for `k = 0 to 8`, and constructed explicit `dbar`-closed `(0, 2)`-harmonic Gaussian-theta representatives of `eta_{rev}` across inter-block pairs.

- `[T1][T2]` Both quotient-Koszul blocks `E^+` and `E^-` share the `b`-slice supertrace vector `[1, -3, 3, -2, 3, -3, 1]` (giving `rk = c_1 = ch_2^{(0, 2)} = ch_3^{(0, 3)} = 0` and `ch_4^{(0, 4)} = +3 B^4`) while their `a`-weighted supertraces give `ch_2 = +-2 A wedge B`. In the hypercohomology spectral sequence `E_1^{n, q}(E_r, E_r)`, `E_1^{-1, 2}` lies purely in Kunneth bidegree `(2, 0)` and is orthogonal to `F^{0, 2}(t)` in `(1, 1)`. Only `d_2: E_2^{-2, 3} -> E_2^{0, 2}` (`L_A = 2` channel `(-2, 0, 2, 1)`) and `d_4: E_4^{-4, 5} -> E_4^{0, 2}` (`L_B = 4` channels `(0, -4, 1, 4)`, `(1, -5, 1, 4)`, `(2, -6, 1, 4)`) hit `(1, 1)`. A `16`-block Kummer-parity `4,096`-slot C++20 audit on `B_{++}(u)` yields exact `E_2^{-4, 5}` kernel dimensions `387` at `K_4` (`n = 4`, `k_odd = 4` coker `23`), `31` at `C_1` (`n = 5`, coker `11`), and `0` at `n = 6`. On every single block `E_r`, the `tr_1` obstruction norm `||kappa(t_m) _| (2 A_0 wedge B_0)||` equals `32.115909` (`t_0, t_1`) and `135.209133` (`t_2, t_3`), so `o_1(E_r; t) != 0` survives to `E_infty`.
- `[T1][T2]` We proved the Derived Bottleneck Conservation Law. Dolbeault Atiyah naturality `D(nabla^{1, 0} Phi) = At(E_0) * Phi + Phi * At(E_1)` (checked to `9.93e-16` vs planted wrong-sign fault `7.750787`) implies exact antipodal higher-trace conservation `tr_k(Phi o eta_rev) + tr_k(eta_rev o Phi) = 0` for `k = 0 to 4` (`0.0` error). If `Phi` factors through a split bottleneck `K = (+) L_j[m_j]` of rank `m`, then `tr_k(Phi o eta_rev) = (1 / k!) sum_j alpha_j wedge c_1(L_j)^k` with `alpha_j in H^{0, 2}(X_0)`. Every one of Wave 2u's `7` cuts in `E_{W_F}^{(8, amp)}` and `31` cuts in `E_{W_F}^{(32, iso)}` factors through a rank-`1` bottleneck (`m = 1`). Consequently `tr_0(o_1(F; t)) = 0` forces `alpha_1 = 0`, which forces `tr_k(Phi o eta_rev) = 0` for all `k >= 1` and prevents reverse-filtration cancellation across every cut with `kappa(t) _| ch_2(F) != 0`. In the `448`-slot `H^{1, 3}(X_0)` audit, `m = 1` leaves full residual `32.115909` (`t_0`) and `135.209133` (`t_2`), `m = 2` leaves at least `21.281957` (`t_0`) and `77.149411` (`t_2`), and `m = 3` (`K = L_0 (+) L_0(A_0) (+) L_0(B_0)`, rank `55`) cancels `tr_0` and `tr_1` to `3.20e-15` (`t_0`) and `2.59e-14` (`t_2`).
- `[T1][T2]` We proved that the higher traces `tr_k(o_1(E; t)) = kappa(t) _| ch_{k + 1}(E)` obstruct `O(t)` lifting whenever `ch_3` or `ch_4` fails to lie in `ker kappa(t)`. Wave 2u's inductive twists `M_r` induce `||kappa(t_0) _| ch_3|| = 10,705.113591` and `||kappa(t_0) _| ch_4|| = 2,056,708.329387`. Dropping `M_r` leaves `ch_3` norm `444.602042` and `ch_4` norm `3,960.349486`. Centering with `M_r = -A_r - 3 B_r` kills `ch_3` identically (`0.0`) but leaves `ch_4` norm `3,043.780097` (same parity) or `209.513478` (opposite parity `E^+[1]`). Using `(2, 0, 2)`-isotropy `A_r^3 = 0` and Adams scaling, we constructed the composite block `G(A, B) = 8(4 E^+_cent(A, B) (+) E^+_cent(2 A, B)[1]) (+) (4 E^+_cent(A, 2 B) (+) E^+_cent(2 A, 2 B)[1])[1]` with exact Chern character `ch(G(A, B)) = 24 A wedge B - 72 B^4`. Summing `G(A_r, B_r)` with alternating parity over the `32` `iso32` pairs produces `E_{W_F}^{all-Chern}` with `ch(E_{W_F}^{all-Chern}) = 12 w in W_F \ {0}` (`||ch_2|| = 1,290.498125`), `||kappa(t_0, t_2) _| ch_2|| = 1.546e-13`, and exact `0.0` for `ch_3` and `ch_4` (and all other `ch_k`, `k = 0 to 8`), while a planted same-parity fault triggers `||kappa(t_0, t_2) _| ch_4|| = 2.989619`.
- `[T1][T2][T4]` Passing to the mixed complex structure `w_tilde = (u_0, u_1, bar(v_0), bar(v_1))` converts the signature `(2, 2, 0)` Hermitian form `H_d` into a positive-definite Siegel period matrix `tau_4 in H_4`. We evaluated explicit `dbar`-closed `(0, 2)`-harmonic Gaussian-theta classes on `B_1 - B_2` (`frob = [4, 4, 12, 12]`, `Pf = 2,304`, `16`-period quasi-periodicity error `9.55e-14`, semicharacter fault `2.000`, Cauchy-Riemann error `2.40e-9` vs nontrivial `|d/dbar(v_0)| = 0.686`) and on `A_1 - A_2` (`frob = [32, 32, 32, 32]`, `Pf = 1,048,576`, quasi-periodicity error `2.61e-14`, semicharacter fault `2.000`, Cauchy-Riemann error `8.86e-10` vs `4.6251`). Minimal `2`-block controls confirm exact `0.0` cancellation for full-rank opposite-parity `(E^+_cent, E^+_cent[1])`, `32.115909` failure for a planted `m = 1` bottleneck, and `155.615741` `ch_3` failure for a planted divisor-cone pair. Constructing a global holomorphic `m >= 3` coupling on `E_{W_F}^{all-Chern}` without unbalanced base twists `M_r` remains open `[T4]`.

On Frontier 2 (`H1` on `E_i^{16}` and `X_4 subset B`), we audited the `86`-orbit witness against `CLUSTERS.md`, `INCIDENCE.md`, and `REGULAR_SQUARES.md`, tested patching Wave 2u's `V^*(B8_d3_012)` with Wave 2t's dual `K_{2, 4}` bricks `V_M^*`, and audited `H^2(B, sl(D_0))` on `SEPARATED.md`'s rank-`17` bundle `D = Q(-p) (+) H^{16 p}`.

- `[T1][T2]` In the canonical `86`-orbit witness (`668,036` vertices, `962,304` rank-`1` edges), `B8_d3_012` is not directly incident to `DG_d2_{36, 46, 78, 79}`. The shortest orbit-graph distance from `B8_d3_012` is `5` to `DG_d2_79` and `7` to `DG_d2_{36, 46, 78}`, and all four `DG_d2` hubs have `rk(S + P) = 6`. Across all `41` rank-`7` pole orbits, `0 / 41` pass `CLUSTERS.md` (`min_cluster_rk >= 5`). At `B8_d3_012`, the `9` clusters have sizes `[8, 1, 1, 1, 1, 1, 1, 1, 1]` and projected row ranks `[5, 1, 1, 1, 1, 1, 1, 1, 1]`, so Cluster `0` passes rank `5` while the `8` universal-conflict `DG_d4_1239` singletons fail rank `1 < 5`. Across the `142,688` regular (`rk(S + P) = 8`) vertices, `2,496` regular-square links produce `141,313` components consisting of `141,312` singletons (`size = 1 < 138`) and `1` core component of size `1,376 >= 138` (`120` distinct row and `120` distinct column pole directions).
- `[T1][T2]` Patching `V^*(B8_d3_012)` with `n_att in {1, 3}` copies of `V_4^*` across shared `dim = 2` vertices requires splitting the hub coupling column. Rank-`1` coupling into `S_0^*` gauge-splits (`dim End = 2` for `n_att = 1`, `4` for `n_att = 3`). Splitting the hub coupling column into `(11 + i, 15 + i)` yields non-split Schur bricks `W_patch(M = 4, n_att = 1)` (`83` vertices, `rk = 170`, `deg = 228`, `mu = 114/85`, `dim End = 1`) and `W_patch(M = 4, n_att = 3)` (`123` vertices, `rk = 254`, `deg = 310`, `mu = 155/127`, `dim End = 1`) with `0.0` error on all `191` conflicts, `16` wing squares, `256`-point `E_i[4]^2` fan squares, and cross-patch checks. Burnside simplicity (`576 / 576`) and `Hom = 0` checks fix the exact subobject lattice of `W_patch(M = 4, n_att = 1)` at `537,919,743` proper nonzero subobjects. Explicit integer King weights achieve `0 / 537,919,743` destabilizing (`max theta = -14 < 0`; planted wall-crossing fault gives `3,071` destabilizing with `max theta = +56`). Under fixed Mumford degree weights (`dim 2 -> 0`, `dim 3 -> 1`, `dim 4 -> 2`), we proved the Three-Piece Inclusion-Exclusion Mumford Instability Theorem. Because `S_*` stays an invariant subobject (`mu = 1`), `U_1 = S_* + 8 wings` and `U_2 = S_0^* + S_* + comp 0` satisfy `(deg(U_1) - mu rk(U_1)) + (deg(U_2) - mu rk(U_2)) = (10 M - 1)(mu - 1) > 0` for every `M >= 1`, forcing `219,798,198` Mumford-destabilizing subobjects (`max mu = 51/35 > 114/85`).
- `[T1][T2]` On `SEPARATED.md`'s rank-`17` single bundle `D = Q(-p) (+) H^{16 p}` (`ch_2 = b Z`), Riemann-Roch across all `6` Pell steps (`z^2 - 34 x^2 = -33`) gives leading coefficient `32 ((k - n) / k)^{16} - 16` in `[-12.437303, -3.177502] < 0`. Therefore `Ext^1_B(J, L) = H^1(B, R^v(k)) != 0` while `Ext^q_B(L, J) = 0` (`q = 0 to 14`) and `Ext^2_B(J, L) = 0`. Consequently `H^2(B, sl(D_0))` splits cleanly as `H^2(B, sl(J)) (+) H^2(B, O_B) h_{17}`, and `L = H^{16 p}` contributes `0` cancellation and `0` coupling to the intrinsic `7,560`-dimensional obstruction inside `J`. In the direct DGLA bracket audit on `Lambda^*(H^1(O_B)) (x) sl_{17}`, the auxiliary filtered directions (`5,760` abelian Cartan modes plus `eta_{JL}`) give `[0, 0, 0]`, intrinsic `O^8` inside `J` plus `h_{17}, eta_{JL}` gives `[7560, 7560, 0]`, a planted flat-line collision fault (`sl_2`) gives `[360, 360, 0]`, and a planted unseparated-twist fault (`eta_{LJ} != 0`) leaks `[120, 120, 120]` into both `H^2(O_B) h_{17}` and `H^2(sl(J))`.

## Frontier 1 (H4.2: reverse-filtration O(t) Yoneda lifting on W_F-balanced theta L = 4)

### Section 1A. Single-block `E_2 / E_4` obstruction classes on `E^+` and `E^-` `[T1][T2]`

Wave 2u constructed the quotient-Koszul blocks `E^+` (`{0: [2, 5, 6, 4, 1], 1: [1, 5, 8, 5, 1], 2: [1, 4, 6, 5, 2]}`) and `E^-` (`{0: [1, 5, 7, 4, 1], 1: [1, 5, 8, 5, 1], 2: [1, 4, 7, 5, 1]}`) on `X_0 = A_a x A_b`. Exact rational Chern character summation over all `15` quiver vertices of each block gives identical `b`-slice supertrace vectors `[1, -3, 3, -2, 3, -3, 1]` on both `E^+` and `E^-`, while the `a`-weighted `b`-slice supertraces are `[2, -7, 7, -2, -1, 1, 0]` on `E^+` and `[2, -7, 9, -2, -3, 1, 0]` on `E^-`. Expanding `exp(a A + b B)` yields:

- Unshifted `ch(E^+) = 2 A B + 6 A B^2 + 2 A^2 B + 3 B^4 + (28/3) A B^3 + (13/2) A^2 B^2 + (4/3) A^3 B + ...`
- Unshifted `ch(E^-) = -2 A B - 6 A B^2 - 2 A^2 B + 3 B^4 - (28/3) A B^3 - (11/2) A^2 B^2 - (4/3) A^3 B + ...`
- Centered (`M = -A - 3 B`) `ch(E^+_cent) = 2 A B + 3 B^4 + (1/3) A B^3 + (1/2) A^2 B^2 + (1/3) A^3 B`
- Centered (`M = -A - 3 B`) `ch(E^-_cent) = -2 A B + 3 B^4 - (1/3) A B^3 + (1/2) A^2 B^2 - (1/3) A^3 B`

Every vertex line bundle `O(a A + b B)` has `ch_0 = ch_1 = ch_2^{(2, 0)} = ch_2^{(0, 2)} = 0` on both blocks, and `ch_2(E^{+-}) = +-2 A wedge B`.

In the hypercohomology spectral sequence `E_1^{n, q}(E_r, E_r) => Ext^{n + q}(E_r, E_r)` for the cross-Weil curvature `F^{0, 2}(t) in E_1^{0, 2}` (which sits in Kunneth bidegree `(q_a, q_b) = (1, 1)`), every `(da, db)` shift contributing to `E_1^{-1, 2}` has `q_a = 2, q_b = 0`. Thus `d_1: E_1^{-1, 2} -> E_1^{0, 2}` cannot hit `(1, 1)`. Auditing all `(da, db)` shifts in total degree `n + q = 1` confirms that `n = -1, q = 2` and `n = -3, q = 4` have empty channel lists into `(1, 1)`, while only two pages can reach `(1, 1)`:

- `d_2: E_2^{-2, 3} -> E_2^{0, 2}` via the `L_A = 2` channel `(da, db, q_a, q_b) = (-2, 0, 2, 1)`.
- `d_4: E_4^{-4, 5} -> E_4^{0, 2}` via the `L_B = 4` channels `(0, -4, 1, 4)`, `(1, -5, 1, 4)`, and `(2, -6, 1, 4)`.

The `16`-block Kummer-parity `(Z / 2 Z)^4` C++20 `4,096`-slot multiplication audit on `B_{++}(u)` measures the exact `E_2^{-4, 5}` kernel dimension across the `b`-slices of `E^+`:

| `b`-slice | `B`-degree `n` | Multiplication rank `/ 4,096` | `E_2^{-4, 5}` kernel dim | `k_odd = 4` coker |
| --- | :---: | :---: | :---: | :---: |
| `K_4` | `4` | `3,709` | `387` | `[23]` |
| `C_1` | `5` | `4,065` | `31` | `[11]` |
| Saturated | `6` | `4,096` | `0` | `[0]` |

The `23 = 24 - 1` cokernel at `K_4` witnesses nonzero `d_4`, yet exact trace evaluation shows that `tr_1(o_1(E_0; t_m)) = kappa(t_m) _| (2 A_0 wedge B_0)` in `H^{1, 3}(X_0)` has norm `32.115909` (`t_0, t_1`) and `135.209133` (`t_2, t_3`). Since `tr_1` is invariant under all differentials `d_r`, the single-block obstruction `o_1(E_r; t)` survives to `E_infty` on every block.

### Section 1B. Derived Bottleneck Conservation Law and `m = 1, 2, 3` threshold `[T1][T2]`

Consider an extension `0 -> F -> E -> Q -> 0` defined by a closed degree-`1` morphism `Phi in Ext^1(Q, F)` with reverse-filtration deformation `eta_{rev} in Ext^1(F, Q)`.

**Theorem 1 (Derived Bottleneck Conservation Law).** Let `At(E_r) = F(E_r) - nabla^{1, 0} d_r` be the Dolbeault Atiyah cocycle of a holomorphic complex `(E_r, d_r)`.

1. Naturality of the Atiyah class gives `D(nabla^{1, 0} Phi) = At(F) * Phi + Phi * At(Q)` on cochains, so `At(F) o Phi = -Phi o At(Q)` in cohomology. Consequently, for every `k >= 0`, the higher Atiyah-weighted supertraces satisfy exact antipodal conservation:
   `tr_k(Phi o eta_{rev}) + tr_k(eta_{rev} o Phi) = 0`, where `tr_k(X) = (1 / k!) str(At^k o X)`.
2. Suppose `Phi` factors in `D^b(X_0)` as `Q -> K -> F[1]` through a split bottleneck `K = (+) _{j = 1}^m L_j[m_j]` of `m` line bundles. Then `eta_{rev} in Ext^1(F, Q)` produces `m` scalar `(0, 2)`-classes `alpha_j = (-1)^{m_j} (p_j o eta_{rev} o i_j) in H^{0, 2}(X_0)` and fixes every higher trace by:
   `tr_k(Phi o eta_{rev}) = (1 / k!) sum_{j = 1}^m alpha_j wedge c_1(L_j)^k` in `H^{k, k + 2}(X_0)`.
3. In particular, when `m = 1`, `tr_0(o_1(F; t)) = 0` (`c_1(F) = 0`) forces `tr_0(Phi o eta_{rev}) = alpha_1 = 0`, which forces `tr_k(Phi o eta_{rev}) = 0` for all `k >= 1`. Therefore no rank-`1` coupling can cancel a nonzero `tr_1(o_1(F; t)) = kappa(t) _| ch_2(F)` at any spectral-sequence page.

We checked every step of Theorem 1 numerically in `verify_wave2v_t4v.py`:

- Explicit Dolbeault cochain naturality `||D(nabla^{1, 0} Phi) - At(F) * Phi - Phi * At(Q)||` equals `9.93e-16` (`4.44e-16` on Linux `x86_64`), while a planted wrong-sign fault gives `7.750787`.
- Antipodal higher-trace errors `||tr_k(Phi o eta_{rev}) + tr_k(eta_{rev} o Phi)||` equal exact `0.0` for `k = 0 to 4`.
- Auditing every cut of Wave 2u's bricks confirms that column `0` of `C0[1]` and row `4` of `C2[2]` vanish identically across all `7` cuts of `E_{W_F}^{(8, amp)}` and all `31` cuts of `E_{W_F}^{(32, iso)}`. Every Wave 2u inter-block arrow has exact bottleneck rank `m = 1`.
- Solving `alpha_1 + ... + alpha_m = 0` and `sum_j alpha_j wedge c_1(L_j) = -kappa(t) _| (2 A_0 wedge B_0)` across all `448` slots of `H^{1, 3}(X_0)` pins down the exact rank threshold:

| Bottleneck rank `m` and twists | Span rank `/ 448` | `t_0` residual (`target = 32.115909`) | `t_2` residual (`target = 135.209133`) | Outcome |
| --- | :---: | :---: | :---: | --- |
| `m = 1` (Wave 2u `E_{W_F}` cuts) | `0` | `32.115909` | `135.209133` | Fails (`alpha_1 = 0` kills `tr_1`) |
| `m = 2`, `C = A_0` | `27` | `22.709377` | `95.607295` | Fails (`1` rank-`2` twist spans `27` slots) |
| `m = 2`, `C = B_0` | `28` | `22.709377` | `95.607295` | Fails (`28` slots) |
| `m = 2`, `C = A_0 + B_0` | `28` | `24.042740` | `78.021635` | Fails (`28` slots) |
| `m = 2`, `C = A_0 - B_0` | `28` | `21.281957` | `77.149411` | Fails (`28` slots) |
| `m = 3`, `K = L_0 (+) L_0(A_0) (+) L_0(B_0)` | `55` | `3.20e-15` | `2.59e-14` | Cancels `tr_0` and `tr_1` identically |

`t_1` matches `t_0` (`m = 3` residual `3.24e-15`) and `t_3` matches `t_2` (`m = 3` residual `2.54e-14`). Thus `m = 3` with independent twists `(0, A_0, B_0)` is the sharp minimum bottleneck rank that cancels `tr_0` and `tr_1` simultaneously.

### Section 1C. Higher-Chern `ch_3 / ch_4` conservation laws and constructive repair `E_{W_F}^{all-Chern}` `[T1][T2]`

Even when `m >= 3` cancels `tr_0` and `tr_1`, global `O(t)` lifting of `E` requires `tr_k(o_1(E; t)) = kappa(t) _| ch_{k + 1}(E) = 0` for all `k >= 0` (`ch_2, ch_3, ch_4, ...`). Checking all five Chern-twist regimes on the `32`-pair `iso32` decomposition exposes why Wave 2u's inductive base twists `M_r` and raw `E^{+-}` blocks fail at `ch_3` and `ch_4`, and verifies our constructive repair:

| `iso32` `W_F` regime | `||ch_2||` | `||kappa(t_0) _| ch_2||` | `||kappa(t_0) _| ch_3||` | `||kappa(t_0) _| ch_4||` | `||kappa(t_2) _| ch_4||` |
| --- | :---: | :---: | :---: | :---: | :---: |
| Wave 2u inductive `M_r` | `107.54151` | `6.23e-15` | `10,705.113591` | `2,056,708.329387` | `1,539,455.755178` |
| Unshifted `M_r = 0` | `107.54151` | `6.23e-15` | `444.602042` | `3,960.349486` | `3,960.349486` |
| Centered `M_r = -A_r - 3 B_r` (same parity) | `107.54151` | `6.23e-15` | `0.0` | `3,043.780097` | `3,043.780097` |
| Centered opposite parity (`E^+[1]`) | `107.54151` | `6.23e-15` | `0.0` | `209.513478` | `209.513478` |
| Constructive `E_{W_F}^{all-Chern}` (opp parity) | `1,290.498125` | `1.55e-13` | `0.0` | `0.0` | `0.0` |
| Planted same-parity fault on `E_{W_F}^{all-Chern}` | `1,290.498125` | `1.55e-13` | `0.0` | `2.989619` | `2.989619` |

In Wave 2u's inductive twist chain, the inter-block differences `M_r - M_{r + 1}` on `A_b` also have `(4, 0, 0)` signature on `10 / 31` cuts (`(2, 2, 0)` on `21 / 31`), killing `H^2(A_b, M_r - M_{r + 1})` on those `10` cuts.

**Theorem 2 (Constructive All-Chern Global Repair `E_{W_F}^{all-Chern}`).** Because every `A_r` in `iso32` has isotropic `(2, 0, 2)` signature (`A_r^3 = 0` in `H^6(A_a, Q)`), `ch(E^+_cent(A, B)) = 2 A B + 3 B^4 + (1/3) A B^3 + (1/2) A^2 B^2` has zero `A^3 B` term. Applying Adams doubling in `A` (`4 E^+_cent(A, B) (+) E^+_cent(2 A, B)[1]`) kills `A^2 B^2`, and applying Adams doubling in `B` (`8 (...) (+) (...)(A, 2 B)[1]`) kills `A B^3` and all odd degrees, leaving exact rational Chern character:

`ch(G(A, B)) = 24 A wedge B - 72 B^4` (exact `0` for `ch_0, ch_1, ch_3, ch_4^{(1, 3)}, ch_4^{(2, 2)}, ch_5, ch_6, ch_7, ch_8`).

Summing `G(A_r, B_r)` with parity `[0]` on the `16` `+1` pairs and parity `[1]` on the `16` `-1` pairs of `iso32` cancels `-72 B_r^4` pairwise (since every `B_r` in `iso32` has identical `B_r^4` top form on `A_b` with balanced `16` `+1` and `16` `-1` signs). The resulting complex `E_{W_F}^{all-Chern}` has total Chern character `ch(E_{W_F}^{all-Chern}) = 12 w in W_F \ {0}` and satisfies `kappa(s_a, s_b, t) _| ch_k(E_{W_F}^{all-Chern}) = 0` for all `k = 0 to 8` and all `8` moduli. Flipping to same parity restores `-72 * 32 B^4` and fails `ch_4` with norm `2.989619`.

### Section 1D. Explicit `dbar`-closed `(0, 2)`-harmonic Gaussian-theta `eta_{rev}` and minimal-pair controls `[T1][T2][T4]`

Every distinct pair `B_i - B_j` (`30 / 30`) and `108 / 132` distinct `A_i - A_j` pairs carry indefinite Hermitian signature `(2, 2, 0)`, so their nonzero cohomology sits in `H^2` with `H^0 = 0`. Switching to the mixed complex coordinates `w_tilde = (u_0, u_1, bar(v_0), bar(v_1))` (conjugating the two negative-eigenvalue directions `v_0, v_1`) flips the sign of `H_d` on the negative subspace and converts the period matrix into a positive-definite Siegel matrix `tau_4 in H_4`. In these coordinates, the Riemann theta series `theta_{c}(w_tilde, tau_4)` converges rapidly, and multiplying by the Gaussian factor `exp(-pi lam |v|^2) dbar(v_0) ^ dbar(v_1)` produces an exact `dbar`-closed `(0, 2)`-harmonic representative on `A_b` (or `A_a`). Taking the Kunneth product of one `(0, 2)`-harmonic class on `A_a` with one on `A_b` yields an explicit `(0, 4)`-harmonic representative in `E_1^{-3, 4}(E_r, E_{r'})`.

| Inter-block difference bundle | Frobenius divisors | Pfaffian dim | Siegel sym err | `16`-period QP err | Semichar fault | Cauchy-Riemann `dbar_u` err | Nontrivial `|dbar_{v_0}|` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `B_1 - B_2 = B(+1, 1, 1) - B(+1, 1, -1)` | `[4, 4, 12, 12]` | `2,304` | `3.05e-14` | `9.55e-14` | `2.000` | `2.40e-9` | `0.686` |
| `A_1 - A_2 = M1p(+1) - M1m(+1)` | `[32, 32, 32, 32]` | `1,048,576` | `1.13e-14` | `2.61e-14` | `2.000` | `8.86e-10` | `4.6251` |

We checked three minimal `2`-block lifting controls against Theorems 1 and 2:

- The same-bundle opposite-parity control `(E^+_cent, E^+_cent[1])` with full-rank `Phi = id` cancels `tr_k(o_1)` with error `0.0` for all `k = 0 to 4`.
- The planted `m = 1` rank-`1` bottleneck control fails `tr_1` with residual `32.115909` at `t_0`.
- The planted divisor-cone control `(E^+_cent, (E^+_cent (x) B_0^{-1})[1])` clears `tr_0` and `tr_1` (`ch_2 = 0`) yet fails `tr_2` because `ch_3 = 2 A_0 B_0^2` yields `||kappa(t_0) _| ch_3|| = 155.615741`.

## Frontier 2 (H1: patching `V^*(B8_d3_012)` with dual `K_{2, 4}` bricks and auditing `SEPARATED.md`'s rank-17 bundle `D`)

### Section 2A. Canonical `86`-orbit incidences, `CLUSTERS.md`, `INCIDENCE.md`, and `REGULAR_SQUARES.md` `[T1][T2]`

Rebuilding Wave 2r's canonical `86`-orbit witness in C++20 from the exact `51`-tuple generating set `H_51_CANON` gives `86` orbits, `668,036` vertices, and `962,304` rank-`1` incidence edges. Auditing the global witness against `CLUSTERS.md`, `INCIDENCE.md`, and `REGULAR_SQUARES.md` yields three structural facts:

- `B8_d3_012` is not directly incident to any of Wave 2t's four `K_{2, 4}` hubs `DG_d2_{36, 46, 78, 79}`. All four `DG_d2` hubs have `rk(S + P) = 6` (`0` regular-square links), and their shortest orbit-graph distances from `B8_d3_012` are `5` for `DG_d2_79` (`B8_d3_012 -> DG_d4_1239 -> DG_d3_239 -> DG_d2_39 -> DG_d3_379 -> DG_d2_79`) and `7` for `DG_d2_36`, `DG_d2_46`, and `DG_d2_78`.
- Across all `41` rank-`7` pole orbits in the `86`-orbit witness, `0 / 41` pass the `CLUSTERS.md` criterion (`min_cluster_rk >= 5`). At `B8_d3_012` (`rk(S + P) = 7`), the `16` regular neighbors split into `9` clusters of sizes `[8, 1, 1, 1, 1, 1, 1, 1, 1]` with projected row ranks `[5, 1, 1, 1, 1, 1, 1, 1, 1]`. Cluster `0` (`8` neighbors) passes rank `5`, whereas the `8` `DG_d4_1239` universal-conflict singletons each have projected row rank `1 < 5`.
- Across the `142,688` regular (`rk(S + P) = 8`) vertices, `2,496` regular-square links form `141,313` components consisting of `141,312` isolated singletons (`size = 1 < 138`) and `1` core component of size `1,376 >= 138` with `120` distinct row pole directions and `120` distinct column pole directions (both `>= 11`).

Thus the `1,376`-vertex regular core satisfies the `INCIDENCE.md` / `REGULAR_SQUARES.md` lower bounds, whereas the rank-`7` pole orbit `B8_d3_012` fails `CLUSTERS.md` solely through its `8` universal-conflict `DG_d4_1239` singletons.

### Section 2B. Constructive patched Schur bricks `W_patch(M)` and Three-Piece Inclusion-Exclusion Mumford Instability `[T1][T2]`

To test patching Wave 2u's `V^*(B8_d3_012)` with `n_att in {1, 3}` dual `K_{2, 4}` bricks `V_M^*` (`M = 4`) across shared `dim = 2` boundary vertices `v_0, v_1, v_2` (indices `0, 1, 2` of `B8_d3_012`), we first proved the Gauge-Splitting Lemma. Coupling a single `dim = 2` vertex `v_i` via a rank-`1` arrow from existing hub column `11 + i` into the `V_M^*` socle `S_0^*` is gauge-equivalent to a direct sum, forcing `dim End = 2` at `n_att = 1` and `dim End = 4` at `n_att = 3`. Splitting hub column `11 + i` into a pair `(11 + i, 15 + i)` and mixing `15 + i` irreducibly into `comp 0` while mapping `15 + i` into `S_0^*` breaks the gauge split and produces non-split `b^2 = 0` Schur bricks `W_patch(M = 4, n_att = 1)` and `W_patch(M = 4, n_att = 3)`.

| Patched brick or planted fault | Verts | Rank | Deg | `mu` | `b^2` / `c191` / cross-patch err | `dim End` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `W_patch(M = 4, n_att = 1)` (split col) | `83` | `170` | `228` | `114/85` | `0.0` / `0.0` / `0.0` | `1` |
| Planted rank-`1` gauge-splitting fault (`n_att = 1`) | `83` | `169` | `227` | `227/169` | `0.0` / `0.0` / `0.0` | `2` |
| Planted uncoupled fault (`n_att = 1`) | `83` | `169` | `227` | `227/169` | `0.0` / `0.0` / `0.0` | `2` |
| Planted fan / wing sign flip (`n_att = 1`) | `83` | `170` | `228` | `114/85` | `2.0` / `4.0` | n/a |
| `W_patch(M = 4, n_att = 3)` (split cols) | `123` | `254` | `310` | `155/127` | `0.0` / `0.0` / `0.0` | `1` |
| Planted rank-`1` gauge-splitting fault (`n_att = 3`) | `123` | `251` | `307` | `307/251` | `0.0` / `0.0` / `0.0` | `4` |

C++20 Burnside simplicity of the extended `comp 0 / (S_* + S_0^*)` quotient (`576 / 576 = 24^2`) together with `Hom(ext_comp 0 / (S_* + S_0^*), W_patch) = 0` and `Hom(wing_c / S_*, W_patch) = 0` fixes the exact subobject lattice of `W_patch(M = 4, n_att = 1)` at `257 + 32^4 * 513 - 2 = 537,919,743` proper nonzero subobjects. Exact integer DP over all `537,919,743` subobjects establishes a sharp split between King stability and fixed-weight Mumford stability:

- Under King stability `[T1][T2]`, assigning integer vertex weights `th_h = -1,400`, `th_d2_v0 = -294`, `th_d2_v1,v2 = 0`, `th_c0_d4 = +758`, `th_w_ext = +126`, `th_fm = +14`, and `th_ft = +252` yields `theta . dim(W_patch) = 0` and `0 / 537,919,743` destabilizing subobjects (`max theta = -14 < 0`). Crossing the `V_4^*` wall with the planted fault `th_d2_v0 = -280, th_c0_d4 = +752` creates `3,071` destabilizing subobjects (`max theta = +56`).
- **Theorem 3 (Three-Piece Inclusion-Exclusion Mumford Instability Theorem `[T1][T2]`).** Under fixed Mumford degree weights (`dim 2 -> 0`, `dim 3 -> 1`, `dim 4 -> 2`), any `b^2 = 0` patch `W` joining `V^*(B8_d3_012)` to `V_M^*` at a `dim = 2` vertex keeps `S_*` (`dim = 3`, `rk = 1`, `deg = 1`, `mu = 1`) as an invariant subobject because `DG_d4_1239` (`14 to 21`) conflicts with all three `dim = 2` rays (`0 to 2`). Since `mu(W) > 1`, the two subobjects `U_1 = S_* + 8 wings` (`rk = 105`, `deg = 153`, `mu = 51/35`) and `U_2 = S_0^* + S_* + ext_comp 0` (`rk = 26`, `deg = 36`, `mu = 18/13`) satisfy the exact inclusion-exclusion identity:

  `(deg(U_1) - mu(W) rk(U_1)) + (deg(U_2) - mu(W) rk(U_2)) = (10 M - 1)(mu(W) - 1) > 0`

  for every `M >= 1` (`261/70` at `M = 1`, `551/75` at `M = 2`, `841/80` at `M = 3`, `1131/85` at `M = 4`, `4031/135` at `M = 14`). Hence `max(mu(U_1), mu(U_2)) > mu(W)` unconditionally. On `W_patch(M = 4, n_att = 1)`, `219,798,198 / 537,919,743` subobjects destabilize `W_patch` (`max mu = 51/35 > 114/85`). Similarly, attaching `V_M^*` at a shared `dim = 4` `p1`-conflict socle gives a `dim = 4` invariant subobject of slope `2 > mu(W)`.

### Section 2C. Auditing `H^2(B, sl(D_0))` on `SEPARATED.md`'s rank-`17` single bundle `D = Q(-p) (+) H^{16 p}` `[T1][T2]`

`SEPARATED.md` constructs a rank-`17` bundle `D_0 = J (+) L` on the `16`-dimensional abelian variety `B = E_i^{16}` with `J = Q(-p)` (rank `16`, `c_1 = -16 p h`) and `L = H^{16 p}` (rank `1`, `c_1 = +16 p h`), satisfying `c_1(D_0) = 0` and `ch_2(D_0) = b Z` via Pell pairs `(z, x)` (`z^2 - 34 x^2 = -33`, `n / a = z + 1`, `p / a = 2 x`). The central question is whether the line summand `L = H^{16 p}` splits off from `H^2(B, sl(J))` or couples through `Q(-p)` to cancel or alter the `7,560`-type trace-free obstruction of `SOURCE.md`.

**Theorem 4 (Exact Splitting of `H^2(B, sl(D_0))` on `SEPARATED.md`).** Set `k = 2(n - a) + 17 p`. On every Pell step `m >= 0`, `k - n > 0` holds strictly, and the twisted bundles `Hom(L, J) = Q(-17 p)` and `Hom(J, L) = Q^v(17 p)` obey:

1. Because `R = O_B(n - 2 a)^{32}` and `O_B(2 n - 2 a)^{16}` are ample with negative twists `-k < 0` and `-(k - n) < 0`, Kodaira vanishing kills `H^q(B, Hom(L, J)) = Ext^q_B(L, J)` for all `q = 0 to 14`.
2. In the opposite direction, `0 -> O_B(k - n)^{16} -> O_B(k)^{32} -> R^v(k) -> 0` has `H^q = 0` for all `q > 0` on both ample middle and left terms, so `Ext^q_B(J, L) = H^q(B, R^v(k)) = 0` for all `q >= 2` (in particular `Ext^2_B(J, L) = 0`).
3. Meanwhile, Hirzebruch-Riemann-Roch gives `chi(B, R^v(k)) = (32 ((k - n) / k)^{16} - 16) (k^{16} / 16!) h^{16}` with negative leading coefficient across all `6` Pell steps (`-3.177502` at step `0`, converging to `-12.404025` at steps `4` and `5`), proving `Ext^1_B(J, L) = H^1(B, R^v(k)) != 0` is strictly nonzero.
4. Because `Ext^2_B(L, J) = Ext^2_B(J, L) = 0`, the trace-free obstruction space splits canonically as:
   `H^2(B, sl(D_0)) = H^2(B, sl(J)) (+) H^2(B, O_B) h_{17}`,
   where `h_{17} = diag(I_{16}, -16)`. Since `Ext^1_B(L, J) = 0`, first-order deformations `eta_{JL} in Ext^1_B(J, L)` are strictly upper-triangular nilpotent (`[eta_{JL}, eta_{JL}] = 0`), and `[h_{17}, sl(J)] = 0`. Therefore `L = H^{16 p}` cannot couple to or cancel any obstruction class in `H^2(B, sl(J))`.

Direct DGLA bracket evaluation in `Lambda^*(H^1(O_B)) (x) sl_{17}` (`120`-dimensional `H^2(B, O_B)`) verifies Theorem 4 alongside `SOURCE.md` and `ONE_BUNDLE.md` baselines and two planted faults:

| Regime in `Lambda^*(H^1(O_B)) (x) sl_{17}` | Total `[H^1, H^1]` dim | Projection to `H^2(sl(J))` | Projection to `H^2(O_B) h_{17}` | Exact diagnosis |
| --- | :---: | :---: | :---: | --- |
| `SOURCE.md` `O^8` (`sl_8`) baseline | `7,560` | n/a | n/a | Reference non-abelian `sl_8` obstruction |
| `SEPARATED.md` auxiliary (`Cartan_{15} + h_{17} + eta_{JL}`) | `0` | `0` | `0` | `5,760` filtered Cartan modes are abelian (`0` bracket) |
| `SEPARATED.md` intrinsic `O^8` in `J` + `h_{17}` + `eta_{JL}` | `7,560` | `7,560` | `0` | `L = H^{16 p}` decouples cleanly with `0` cancellation |
| Planted flat-line collision fault (`chi_1 = chi_2`) | `360` | `360` | `0` | Spawns non-abelian `sl_2` bracket inside `J` |
| Planted unseparated-twist fault (`eta_{LJ} != 0`) | `120` | `120` | `120` | Leaks bracket into both `H^2(O_B) h_{17}` and `H^2(sl(J))` |

For comparison against `ONE_BUNDLE.md`, the auxiliary abelian Cartan cohomology dimension `(1 + 15 + 32) * 120 = 5,760` avoids the massive non-abelian `O^{240}` (`6,911,880`) and `O^{256}` (`7,864,200`) obstruction spaces precisely because `SEPARATED.md` uses distinct flat twists and separated ample slopes, yet any intrinsic non-abelian obstruction living inside `Q(-p)` passes through untouched.

## Remaining open frontiers and verification receipts

### Exact open boundaries `[T4]`

- On Frontier 1 (`H4.2`), Theorem 1 rules out `m = 1` and `m = 2` split bottlenecks, and Theorem 2 removes all higher-Chern `ch_3` to `ch_8` obstructions via `E_{W_F}^{all-Chern}`. The remaining constructive step is to build an explicit global holomorphic `m >= 3` coupling between the centered opposite-parity `G(A_r, B_r)` blocks of `E_{W_F}^{all-Chern}` without introducing unbalanced base twists `M_r`, and to test whether explicit `(0, 4)`-harmonic Kunneth theta products in `Ext^1(E_r, E_{r'})` solve `[Phi_{inter}, eta_{rev}] + o_1(E_r; t) = 0` at the cochain level.
- On Frontier 2 (`H1`), `B8_d3_012` fails `CLUSTERS.md` on its `8` universal-conflict singletons inside the canonical `86`-orbit witness, and its patched Schur bricks `W_patch` are strictly King-stable yet fail fixed-weight Mumford stability by Theorem 3. Constructing a globally Mumford-stable `b^2 = 0` Schur bundle on `E_i^{16}` therefore requires either working inside the `1,376`-vertex regular-square core (`rk(S + P) = 8`, `120` row and `120` column pole directions) or finding a new flag graph outside the `86`-orbit support whose rank-`7` orbits pass `CLUSTERS.md`. On `SEPARATED.md`, canceling any intrinsic obstruction in `H^2(B, sl(J))` must occur inside `J = Q(-p)` itself (or via an unseparated construction with `Ext^1_B(L, J) != 0`) because the separated summand `L = H^{16 p}` decouples.

### Verification receipts `[T2]`

- The standalone verifier `verify_wave2v_t4v.py` uses Python 3 standard library code and a portable `.build_cache/` C++20 (`-std=c++20 -O3 -pthread`) shared library.
- The run writes `receipts/wave2v_t4v_receipt.json` with `all_checks_passed` set to `true`.
- Cross-platform verification passed in `11.89s` (`4.84s` Frontier 1, `7.04s` Frontier 2) with Linux `x86_64` `g++` on a 48-core Linux x86_64 test server, and passed in `199.77s` (`128.12s` Frontier 1, `71.59s` Frontier 2) with arm64 clang++ with matching exact invariants and machine-precision numerical agreement.
