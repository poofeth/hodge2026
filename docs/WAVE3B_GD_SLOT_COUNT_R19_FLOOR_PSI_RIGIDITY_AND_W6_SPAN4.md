# Wave 3b unconditional `G_D`-equivariant slot-count law (`r >= 16 n`), `psi != 0` rank-`19` floor, `psi`-family `V_0` rigidity gate, and `3 -> 4` `Z`-lifted `W_6` span

Date: 2027-01-01. Executable verification suites:
- `python3 -B challenges/track5_dwork_level4_and_monic_fano/chiral_gd_and_w6_deg3/verify_gd_rank12_to_32_chiral.py` (`5 / 5` sections `A..E`, `exit 0`)
- `python3 -B challenges/track5_dwork_level4_and_monic_fano/chiral_gd_and_w6_deg3/verify_w6_multi_nonkoszul.py` (`10 / 10` checks `M1..M10`, `exit 0`, auto-compiling C++20 `hlab` and `blind_mf_eval_kernel` into `.build_cache/`).

---

## 1. Epistemic grades and prior-art attributions

Every claim carries an explicit `[T1]` or `[T2]` grade from [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), crediting `Chatzistamatiou 2008` (`arXiv:0804.2472`), `Zheng 2612.04681`, and `rStation #163` for generic off-`V_0` Dwork cycles, `Beukers-Heckman` for irreducibility of the `(1/6, ..., 5/6)` hypergeometric local system `V_0`, `Long 2612.12762` for the `4 + 1` `Q(sqrt(19))` split of `V_0` at Guillera's `psi = 5/3`, and `Eisenbud 1980` for non-Koszul linkage matrix factorizations.

---

## 2. Task 1 (Hypothesis `H2`): Unconditional slot-count theorem (`r >= 16 n`), `r >= 19` floor for `psi != 0`, and `psi`-rigidity gate (`[T1]`/`[T2]`)

1. **Theorem 1: Unconditional slot-count law `r >= 16 n_0` (`gd_slot_count_theorem.py`, Section `A`, `[T1]`/`[T2]`):**
   - Exhaustive check across `543,750` pairs in `Gamma = Z^6 / L_0` (`750` two-slot coincidences, `0` violations) proves that for a row type `R_0` with power columns `K = R_0 - d e_u` and `K' = R_0 - d' e_{u'}`, a row `R'` serves `(K, v)` (`v != u`) and `(K', v')` simultaneously iff `u != u', v = u', v' = u, f = 6 - d', f' = 6 - d` (the 2-cycle partner `R_0 - d e_u - d' e_{u'} + 6`).
   - If `R_0` has multiplicity `n_0` and power-column multiplicities `m_K`, then `5 sum_K m_K <= 2 (r - n_0)` and `sum_K m_K >= 6 n_0`, proving **`r >= 16 n_0` unconditionally**:
     - Every reduced `G_D`-equivariant MF of `F_psi` has **`r >= 16`** for all `psi` (closing `r = 12..15` with repeats or multiplicities!).
     - Every rank `r <= 31` is **strictly multiplicity-free** (`n_0 >= 2 => r >= 32`).
     - Row power-column count `c(R)` satisfies `5 c(R) <= 2 (r - 1)`: **no repeated symbols for `r <= 18`**, and at most `1` repeat per row for `r in {19, 20}`.
     - Equality `r = 16` forces the `(16, 6, 2)` Kummer biplane of degree-3 cells (`psi = 0` Fermat only).
2. **Theorem 2: Complete enumeration below rank `19` (`gd_enum_rowfirst.py`, Section `C`, `[T1]`/`[T2]`):**
   - Complete row-first enumeration across all `210` sorted degree vectors (`15,970` nodes at `r <= 16`; `50,610` seeds / `50,696` nodes at `r <= 17`; `5.7 x 10^6` seeds at `r <= 18` in `data/gd_rowfirst_configs_r18.json`) finds **exclusively the single rank-16 Kummer biplane (`psi = 0`)**.
   - **Therefore, for every `psi != 0` (including Guillera's `psi = 5/3`), every reduced `G_D`-equivariant MF has rank `r >= 19`!**
3. **Theorem 3: Algebraic `psi`-families are blind to `V_0` (linear `psi`-rigidity gate, `gd_deform_controls.py`, Section `D`, `[T1]`/`[T2]`):**
   - For any algebraic family `Q_psi` over a Zariski-open subset of the `psi`-line, the `V_0`-projection of `ch(Q_psi)` is a flat `(2, 2)`-section of the irreducible `(1/6, ..., 5/6)` local system `V_0` (`h^{4,0} = 1`), hence **identically zero (`lam_psi(Q_psi) = 0`)**.
   - Thus any `V_0` carrier at `psi = 5/3` must be **infinitesimally rigid along `prod x`** (`A' B + A B' = (prod x) I_r` unsolvable). Verified at `p = 13, 31, 61`: Kummer-16 at `psi = 0` has `tangent_dim = gauge_dim = 31` (`rigid`, `lam_0 != 0`), whereas Koszul-32 (`tangent_dim = 806`) and its asymmetric `c_v` variant deform freely in `psi` with `P_KL = 0, lam_{5/3} = 0`.
4. **Theorem 4: Rank-`32` Euler-Koszul gauge rigidity and `16 + 16` Kummer-extension threshold (`gd_rank32_structure.py`, Section `E`, `[T1]`/`[T2]`):**
   - Because `H^1(Q_6) = 0` on the 6-cube (`64` vertices, `192` edges, `240` squares, `rank_coboundary = dim_flat_cochains = 63`), every MF on the rank-32 Euler-Koszul support is gauge-equivalent to the `5`-dimensional `psi`-family `sum x_v (x_v^5 + c_v P_v)` (`sum c_v = -6 psi`, `lam = 0`, so all `Q(sqrt(19), i)` phase twists on Koszul-32 are pure gauges).
   - Across all `992` non-Kummer Jacobian/prodx column and row types, each serves at most one of the `16` Kummer rows/columns (`160 / 160` non-incident Kummer cells empty), proving any `psi != 0` extension of the Kummer biplane has **`rank >= 32` (`16 + 16`)**.

---

## 3. Task 2 (Hypothesis `H3.1`): Three planted weighted CIs + `deg(D) = 3` non-Koszul residual `R` over `Z` (`3 -> 4` span in `R(F)_12^{tau = +1}`, `[T1]`/`[T2]`)

- **Characteristic-zero `3 -> 4` span growth (`w6_multi_build.py`, `verify_w6_multi_nonkoszul.py` `M1..M10`, `[T1]`):**
  - On one smooth integer `x_5`-even sextic `F = w . g + D h` (`u = (2, 3, 3), u' = (2, 2, 3), deg D = deg h = 3`, `296` monomials, content `1`, smooth Macaulay tower `426 / 1751 / 426 / 1 / 0` with `dim R(F)_12^{tau = +1} = 730` at both `p = 251` and `p = 1009`), planting `3` weighted complete intersections `S_t = V(l_1^t, l_2^t, x_5^2 - q^t)` imposes `84` conditions of rank `81` (`kernel = 31`, `h`-projection `21 != 0`).
  - Together with the reduced rank-6 non-Koszul residual MF `R = V(w, D)` (accepted by the independent C++20 evaluation kernel with `r12_mismatches = 0`), the certified algebraic span inside `R(F)_12^{tau = +1}` grows **`3 -> 4`** at both `p = 251` and `p = 1009`.
- **Four-planting vertex singularity theorem (`M9`, `[T1]`/`[T2]`):** Planting `4` weighted CIs of shape `V(l_1^t, l_2^t, x_5^2 - q^t)` (`112` conditions of rank `102`) forces the `x_5^6` coefficient to vanish identically on the `10`-dimensional kernel, putting `P_5 = [0 : 0 : 0 : 0 : 0 : 1]` onto `X` where `x_5`-evenness forces all six partial derivatives to vanish (`X` singular at `P_5`).
