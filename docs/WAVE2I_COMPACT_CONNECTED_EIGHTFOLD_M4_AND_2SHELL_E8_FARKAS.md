# Wave 2i compact 16/24-twist globally connected eightfold complexes (`m_4 = 0`, `dim End = 1`), 2-shell `E_8` Farkas closure, and `D_4 x D_4` 7th-axis theorems

Date: 2027-01-01. Executable verification suite: `python3 -B challenges/track2_nonsplit_eightfold_complex/verify_wave2i_connected_eightfold_m4_and_e8_farkas.py` (`4 / 4` pure-stdlib suites `1a, 1b, 2a, 2b` plus planted-fault negative controls in `~49s`, writing `challenges/track2_nonsplit_eightfold_complex/receipts/wave2i_t4i_receipt.json`).

---

## 1. Scope, epistemic grades, and attributions

Following [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), [docs/WAVE2H_DISTINCT_RAY_M3_COMPLEX_AND_BOTT_STABILIZER_HIERARCHY.md](WAVE2H_DISTINCT_RAY_M3_COMPLEX_AND_BOTT_STABILIZER_HIERARCHY.md), and [docs/WAVE3_SPIN27_METRIC_TRIANGLE_9813_SHEARS_AND_BINARY_CEILING.md](WAVE3_SPIN27_METRIC_TRIANGLE_9813_SHEARS_AND_BINARY_CEILING.md), this package advances both Sharp Line 1 and the non-split quartic-CM eightfold track:

1. **Hypothesis `H4.2` (Track 2, Non-Split Quartic-CM Eightfold `A_a x A_b`):** Compressing Wave 2h's `565`-twist complex down to **unit-multiplicity `16`-twist and `24`-twist complexes `E^*_conn(16)` and `E^*_conn(24)`**, connecting all positive and negative summands into a single rigid complex (`dim End_{theta, slope-pres} = 1`) via explicit forward and non-coboundary backward holomorphic Heisenberg-Jacobi theta arrows `delta_cross = (F, B)` satisfying `delta_tot^2 = 0`, solving `Cone(F)` fourth-order Massey `m_4 = 0` jointly with `delta^2 = 0` and `m_3 = 0`, and clearing `Phi_{3D}^{4D}(B_{12} o F_{21}) = 0`.
2. **Hypothesis `H4.1` (Track 6, `Spin(2, 7)` 2-Shell `E_8` Dual Farkas Certificates and 7th-Axis `XJZJ` Theorems):** Giving explicit `8 x 8` integer Farkas dual witnesses closing all `10` mandatory `d_W = 12` classes of 2-shell `E_8` (`|v|^2 in {2, 4}`) at Level `2 -> 3` (independently corroborating `notes/EXTENSION.md` and `verify_26_extension.py`), and proving four exact theorems ruling out iterated critical transforms and split `hbar_L != hbar_R` Moyal bimodules on block-diagonal `D_4 x D_4` for the single remaining 7th `Spin(2, 7)` direction `XJZJ`.

Every theorem carries an explicit `[T1]` or `[T2]` epistemic tag:

- **`[T1]`**: Exact integer, `Fraction`, or `F_p` linear-algebra / polynomial certificate verified deterministically in `verify_wave2i_connected_eightfold_m4_and_e8_farkas.py`.
- **`[T2]`**: Complete mathematical proof for the stated complex, lattice shell, or integral-transform family with planted-fault negative controls.

---

## 2. Compact `16`-twist and `24`-twist globally connected eightfold complexes (`E^*_conn(16)`, `E^*_conn(24)`, `m_4 = 0`, `[T1]`/`[T2]`)

1. **Why all-degree `A X B^T = 0` cost `576` equations while codimension-2 algebraicity needs `<= 24` twists (`Suite 1a`, `[T1]`/`[T2]`):**
   - At one real place, the `32` entries of `A X B^T` (`k_{23}, k_{14}`) span `18` dimensions inside the `25`-D basis `exp5(a) (x) exp5(b)`, leaving a `7`-D horizontal kernel; across both real places `(v_1, v_2)`, all-degree `A X B^T = 0` confines `ch(E^*)` to a `7^2 = 49`-D subring of the `625`-D `H^{even}(A_a x A_b)` (`625 - 49 = 576` equations).
   - Restricting to codimension-2 algebraicity (`rk = 0`, `c_1 = 0`, `deg <= 2` `A X B^T = 0` across all `4` normal operators, and `[ch_2]_{2,2} = c(W_1 + W_2) != 0`) yields two unit-multiplicity (`w_r in {+1, -1}`) complexes partitioned into `(L1+, L1-, L2+, L2-)`:
     - **`E^*_conn(16)` (`16` twists, `(N_a, N_b) = (160, 2)`):** `rk = 0`, `c_1 = 0`, `[ch_2]_{2,2} = 704(W_1 + W_2)` (`54 / 58` non-Weyl `deg <= 2` entries zero), `deg <= 2` `A X B^T = 0`.
     - **`E^*_conn(24)` (`24` twists, `(N_a, N_b) = (300, 3)`):** `rk = 0`, `c_1 = 0`, `[ch_2]_{2,2} = 1056(W_1 + W_2)`, `deg <= 2` `A X B^T = 0`.
2. **Non-coboundary backward cocycle `B`, global `delta_tot^2 = 0`, and `dim End_theta = 1` (`Suite 1a`, `[T1]`/`[T2]`):**
   - Placing positive twists in `K^*_base` (`degrees 0..3`, `K^2 = (11, 7, 11)`) and negative twists in `K^*_base[-1]` (`degrees 1..4`) makes both forward (`s^- - s^+ > 0`, internal degree `0`) and backward (`(w_2 - w_0) - (s^- - s^+) > 0`, internal degree `+2`) slope differences simultaneously totally positive at `v_1` and `v_2`.
   - Solving `d_K^2 o B^1 = B^2 o d_K^0` (`8 x 67`, rank `8`, nullity `59`) yields a non-coboundary backward cocycle `B` (`residual 1.73e-17`, distance `0.682` from `im(d_K^1(z))` inside `H^2(K^*_base) = C^{22}`), and five all-nonzero holomorphic theta blocks `(F_{21}, B_{12}, B_{11}, B_{22}, B_{21})` satisfy **global `delta_tot^2 = 0` (`<= 2.93e-14`)** and **`dim End_{theta, slope-pres}(E^*_conn) = 1`** on both `E^*_conn(16)` and `E^*_conn(24)` (planted disconnect jumps `dim End` to `5` and `7`).
3. **Exact 4D Fock `A_infinity` engine: joint `(delta^2 = 0, m_3 = 0, Cone(F) m_4 = 0)` and `Phi_{3D}^{4D}(B_{12} o F_{21}) = 0` (`Suite 1b`, `[T1]`/`[T2]`):**
   - Validated on the 24-permutation Koszul 4-cube (`|sum m_4^{lin}| <= 7.49e-18`, `|sum m_4^{quad}| <= 5.03e-22`), imposing all `36` `Cone(F)` `m_4^{lin} = 0` equations (`m_4^{quad} = 0` identically) jointly with `delta^2 = 0` (`46` eqs) and `m_3 = 0` (`36` eqs) on `K^2 = (11, 7, 11)` leaves **`joint nullity = 7`** (`rk = 87 / 94`, `res_d2 = 4.16e-16, res_m3 = 1.71e-18, rel_res_m4 = 3.49e-17`, all `3` faces connected!).
   - Across `k = 6` intermediates in `L2-` on `E^*_conn(24)`, `B_{12} o F_{21} = 0` and all `4` normal operators of `Phi_{3D}^{4D}(B_{12} o F_{21}) = 0` (`5 x 6`, rank `5`, nullity `1`) have an exact nonzero solution `w_6` (`residual 1.14e-16`), isolating bidirectional loop cancellation `m_3(F B F) = 0, m_4(F B F d_-) = 0` (`k >= 10` intermediates + the `59`-D internal `B`-cocycle space) as the next step.

---

## 3. Dual Farkas closure of 2-shell `E_8` (`m_0 >= 15` 3-shell floor) and 4 theorems on the 7th `Spin(2, 7)` axis (`[T1]`/`[T2]`)

1. **Explicit `8 x 8` Farkas dual matrices closing all `22` classes of 2-shell `E_8` at Level `2 -> 3` (`Suite 2a`, `[T1]`/`[T2]`):**
   - Grouping all `1,200` rays of 2-shell `E_8` (`|v|^2 in {2, 4}`) gives `22` valid plane classes (`20` with `>= 3` rays + `2` orthogonal quaternionic-line pairs). Deleting the `10` `d_W = 12` classes makes Level `0 -> 2` inconsistent over `Q` (`rk = 15 -> 14`), yet even with all `22` classes active, **every single one of the `10` mandatory `d_W = 12` classes has `Sym^2(W^perp)` outgoing normal span rank `13..19 < 21`** and an explicit integer `8 x 8` symmetric Farkas witness `M_F` (`M_F W = 0`, `n_V^T M_F n_V = 0` on all admissible 3-spaces `V supset W`, `tr(M_F C_j) != 0`).
   - Consequently, any `E_8` conormal lift to Levels `3` and `4` (`P_3 = 2008, P_4 = 3430`) must activate at least the **third shell `|v|^2 = 6`** (`3,360` rays), raising the palindromic trace floor `|v|^4 / m_0 <= 5/2` from `m_0 >= 7` to **`m_0 = m_8 >= 15`**.
2. **Four exact obstructions closing split `D_4 x D_4` iterated transforms and left/right Moyal bimodules for `XJZJ` (`Suite 2b`, `[T1]`/`[T2]`):**
   - *Output involution loss:* `S_1 = P - 2(S + P)^{-1}` fails `S_1^2 = I_8` on `360 / 368` invertible corners (`0 / 864` rank-7 adjugates anticommute with `P`; `1 - 2^{30}` mismatch on neutral lines).
   - *Composite transform curve:* For `W_2(t) o W_1` (`B(S, t) = (S + P)(P + t Q_5) - 2 I`), `JXJ / u = 3` while **`JZJ(t) / u(t) = (580 + 110 y) / (11(116 - y))` (`y = sin^2(8 arctan t) in [0, 1]`) stays trapped in `[5/11, 6/11]`**, missing `3` by `>= 27/11`.
   - *Rank-8 bivector singularity:* On `D_4 x D_4`, `V_const = {h in so(16) : E h E = const}` has dimension `2` (`span{JIII, JIIZ}` = disjoint rank-8 projectors `h_even, h_odd`), contradicting any rank-2 map from the rank-16 pencil `span{XJXJ, XJZJ}`.
   - *Moyal bimodule associator:* `(p *_L f) *_R q - p *_L (f *_R q) = 2 x^2 y^2 + (9/2) x y + 1 != 0` at `(hbar_L, hbar_R) = (1, 2)`, and `hbar_L = hbar_R` leaves nonzero target curvature `-JIII`.
   - **Open escape for the 7th axis (`codimension 1`):** Non-block-diagonal 8D reflection/quiver seeds (mixing all `8` coordinates, such as 3-shell `E_8` or `D_8`/`Spin(8)` triality seeds) before applying `TRANSFORM.md`, or `X_4 subset B` / `T_9` Kuga-Satake similarities.
