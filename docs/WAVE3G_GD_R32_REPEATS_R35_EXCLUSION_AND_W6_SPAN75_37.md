# Wave 3g: Complete `G_D` Rank-32 Repeat Classification (Every Rank-32 Factorization at `psi != 0` is Blind), Nonexistence of Ranks `33..35`, Closure of In-Class Ranks `36..40` & `12,930` `G_15 (x) K_2` Configs, and `W_6` Four-Quadric Grids Reaching Span `75` and `37`

Executable package: [challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/verify_all_w3g.py](../challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/verify_all_w3g.py)
Full technical report: [REPORT_W3G.md](../challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/REPORT_W3G.md)
Receipts: [verify_all_w3g.json](../challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/receipts/verify_all_w3g.json), [verify_all_w3g_quick.json](../challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/receipts/verify_all_w3g_quick.json), and [verify_all_w3g_full.json](../challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/receipts/verify_all_w3g_full.json)

## Epistemic tags and prior-art attribution

- `[T1]`: Exact proof or deterministic exhaustive certificate over `Z`, `Q`, or finite group/type configurations reproduced by `verify_all_w3g.py`.
- `[T2]`: Computational certificate over finite fields (`F_61`, `F_73`, `F_251`, `F_1009`) audited with positive and planted-fault controls.
- `[T3]`: Exact remaining open boundary.
- `[T4]`: Exploratory roadmap note.
- **Prior-art attribution:** Generic Dwork off-`V_0` cycle existence belongs to `Chatzistamatiou 2008`, `Zheng 2612.04681`, and `rStation #163`. Matrix-factorization Chern character and Kapustin-Li supertrace identities follow `Orlov 2009`, `Polishchuk-Vaintrob 2012`, and `Kapustin-Li 2003`.

## 1. Summary of verified theorems (`Theorems 28` to `36`)

| Theorem / Check | Verified statement | Grade |
| :--- | :--- | :--- |
| **Theorem 28** (`verify_gd_rep32_w3g.py`, `R1..R2`) | Nested `Z/6` level decomposition holds verbatim for repeat-allowing and higher-multiplicity `G_D` configurations (`S_5 = {16, 24, 28, 30, 31, 32, 34, 35, ...}`), immediately excluding rank `33` for every `psi` (`Corollary 28a`) and giving a second proof of `r >= 32` on any repeat or double type (`Corollary 28b`) | `[T1]` |
| **Theorems 29 & 30** (`R3..R9`) | Every rank-32 repeat configuration without double types decomposes into `R_0, R_1`, `10` unique slot servers, and `10 + 10` 2-cycle partners; two independent complete searches (`80` structured nodes and `31,292,681` generic nodes across `1,260` repeat seeds) classify them into `K(1, 3^5)` (gradable, hence `lam_psi = 0`) and `K(2, 3^5)` (no `P` term). Combined with Theorems 10 and 21(b), **every reduced `G_D`-equivariant factorization of rank `32` at `psi != 0` is blind** (`Corollary 30a`) | `[T1]` |
| **Corollary 30b & Theorem 30'** (`R10..R12`) | **No reduced `G_D`-equivariant factorization of `F_psi` for any `psi` has rank `33`, `34`, or `35`**; no repeat configuration without double types exists at ranks `33..38`; and a clean-room generic Hall/nested-level enumerator (`src/gd_ra_enum.cpp`) reproduces the entire `r <= 31` biplane-uniqueness corridor in **`52,116` nodes (`0.2 s`, `1,147x` fewer nodes than Wave 3f's `59.8M`)** and classifies all connected non-double configurations through rank `37` | `[T1]` |
| **Theorems 31, 32 & Corollaries 31a-b** (`verify_gd_pcell_w3g.py`, `P1..P4`) | Two-level pairs force `d_z(R) + d_w(R) = 6` without repeats (`Theorem 31`), and `m <= 4` symbols of degree `3` force `2^m | rank(X)` (`Theorem 32`), proving **zero in-class configurations exist at ranks `36, 37, 38, 39`** and only the four `P`-free folded classes exist at rank `40` | `[T1]` |
| **Theorem 33 & `G_15 (x) K_2` Closure** (`P5..P8`) | Classifies all `17` four-symbol degree-3 classes (`r <= 64`) and `44` three-symbol degree-3 classes (`r <= 48`, all blind; the unique every-generator-`P` rank-48 fold has `96` forced zeros and carries no `psi != 0` factorization), closes all **`12,930 / 12,930`** non-gradable `G_15 (x) K_2(d)` rank-60 configurations via the Theorem 14 sliced gate, and solves Theorem 23's linear homotopy `Q h + h Q = P I` on three explicit rank-48 factorizations at `psi = 5/3` over `F_61, F_73` | `[T1]`, `[T2]` |
| **Theorems 34, 35 & 36** (`verify_w6_span_w3g.py`, `S1..S10`) | Proves the `12`-plane / `3`-quadric-cone identity `prod_{j=1}^6 b_j - prod_{j=1}^6 c_j = beta_1 beta_2 beta_3` over `Z`, constructing smooth integer `x_5`-even sextics `g144` (`max |coeff| = 2,692`) and `g144b` (`3,140`) with `144` surfaces on four quadrics achieving certified `Q`-span **`75`** in `R(F)_12^{tau = +1}` (`dim = 730`, positive-definite `75 x 75` Gram determinant), and smooth integer determinantal sextic `grid16r` (`60` surfaces + rank-6 Eisenbud residual `R`) achieving certified span **`37`** (`36` from surfaces + `1` from `R`, positive-definite `37 x 37` Gram matrix) | `[T1]`, `[T2]` |

## 2. Updated `G_D`-equivariant rank floor for `Hypothesis H2`

Combining Theorems 10, 19, 21, and 28 through 33 raises the minimal rank of any non-blind `G_D`-equivariant matrix factorization of `F_psi` (`psi != 0`):

- **`r >= 36` unconditionally** across all repeats and multiplicities (`r <= 31` biplane only at `psi = 0`; `r = 32` completely classified and `100%` blind; `r = 33, 34, 35` nonexistent for every `psi`).
- **`r >= 39`** whenever no generator type has multiplicity `>= 2`.
- **`r >= 41`** whenever the configuration is in-class (repeat-free and multiplicity-free).

Wave 3h extends `src/gd_ra_enum.cpp` to multisets of multiplicity `<= 2` at ranks `36..40` and pushes repeat-allowing and in-class enumeration above rank `40` (`[T3]`).

## 3. Reproduction

```bash
python3 -B challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/verify_all_w3g.py --quick
python3 -B challenges/track5_dwork_level4_and_monic_fano/w3g_gd_r32_repeats_and_w6_span75_37/verify_all_w3g.py
```
