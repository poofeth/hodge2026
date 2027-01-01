# Wave 3 `G_D`-equivariant rank floor (`r >= 12` / `16` / `17`), Kummer `(16, 6, 2)` biplane chiral Fermat carrier, resolvent flatness, and `Z`-lifted `deg(D) = 3` non-Koszul `W_6` cycle

Date: 2027-01-01. Executable verification suites:
- `python3 -B challenges/track5_dwork_level4_and_monic_fano/chiral_gd_and_w6_deg3/verify_chiral_gd_mf.py` (`4 / 4` sections `A..D`, `exit 0`).
- `python3 -B challenges/track5_dwork_level4_and_monic_fano/chiral_gd_and_w6_deg3/verify_w6_deg3_nonkoszul.py` (`10 / 10` checks `W1..W10` including planted faults and `Z -> F_251, F_1009` characteristic-zero lift, `exit 0`).

---

## 1. Scope, epistemic grades, and attributions

Following [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), this package resolves the small-rank `G_D`-equivariant matrix-factorization question on the Dwork sextic pencil `F_psi = x_0^6 + ... + x_5^6 - 6 psi x_0 ... x_5` (`Hypothesis H2`, Guillera `psi = 5/3` fiber, `G_D = (Z/6Z)^5 / diag`) and constructs the first characteristic-zero genuinely non-Koszul (`h != 0`) residual matrix factorization on a weighted double solid `W_6 subset P(1^5, 2)` (`Hypothesis H3.1`, `Conte-Murre`, `Eisenbud 1980`, `Orlov 2009`).

Every result carries an explicit `[T1]` or `[T2]` epistemic tag:

- **`[T1]`**: Exhaustive finite combinatorial / modular / `SymPy` symbolic certificate verified deterministically in `verify_chiral_gd_mf.py` and `verify_w6_deg3_nonkoszul.py`.
- **`[T2]`**: Complete mathematical proof for the stated equivariant or determinantal family paired with positive and planted-fault negative controls.

---

## 2. Exact rank floor for reduced `G_D`-equivariant matrix factorizations and the rank-16 Kummer `(16, 6, 2)` chiral Fermat carrier (`[T1]`/`[T2]`)

1. **General `r >= 12` and multiplicity-free `r >= 16` (`psi = 0`) / `r >= 17` (`psi != 0`) rank floor theorem (`gd_equivariant_rank_floor.py`, `Section A & B`, `[T1]`/`[T2]`):**
   - In a graded reduced `G_D`-equivariant factorization `A B = B A = F_psi I_r`, `G_D`-isotypic spaces have dimension `1` in degrees `1..4` and dimension `2` only on the six degree-5 Jacobian pairs `span(x_a^5, prod_{l != a} x_l)` (`T0, T1`).
   - Every row and column requires at least `6` sixth-power cells (`1` per coordinate `x_a^6`). A character type of multiplicity `n` requires power blocks of total rank `n` per symbol, forcing `r >= 6 n` (hence all types are multiplicity-free for `r <= 11`).
   - **2-Cycle Rectangle Lemma (`T3`, verified exhaustively across `6^4 x 5^4` patterns):** Every `2 x 2` rectangle of power cells among simple types is a complementary 2-cycle (`s(i, j) = s(k, j')`, `s(i, j') = s(k, j)`, `d_{ij} + d_{kj'} = 6 = d_{kj} + d_{ij'}`). Combined with the no-repeat lemma (`T4` + `x_a^9` degree check at `r = 11`), two rows share at most `2` power columns, so `15 r <= r(r - 1)`:
     - **No reduced `G_D`-equivariant matrix factorization of `F_psi` has rank `r <= 11` for any `psi`** (independently cross-checked by Latin-square enumerations: `0 / 9,408` order-6 reduced Latin squares have commuting fixed-point-free row quotients; all `210` order-7 `(2, 2, 3)` systems fail hole-pair consistency on `24 / 42` pairs; all `32` zero-hole order-8 Latin squares force degree `3`).
     - **Multiplicity-free `G_D`-equivariant factorizations have `r >= 16`**, with `r = 16` iff the power support is a **`(16, 6, 2)` biplane** (`N N^T = 4 I + 2 J`), which forces every power entry to have degree `3` and **zero Jacobian cells**. Hence **for `psi != 0` (including `psi = 5/3`), every multiplicity-free `G_D`-equivariant MF has rank `r >= 17`** (realized at `r = 32` by the `S_6`-invariant Euler Koszul MF, where `lam_{5/3} = 0`).
2. **Constructive positive control at `r = 16`: `A_6`-chiral Kummer `(16, 6, 2)` biplane MF of the Fermat sextic over `Q(i)` (`biplane16_search.py`, `Section C`, `[T1]`/`[T2]`):**
   - Across all `480` abelian difference-set `(16, 6, 2)` biplanes (`168 + 72 + 168 + 72`, `0` in `Z/16Z`), the Kummer biplane on `(Z/2Z)^4` (`D = {0, e_1, e_2, e_3, e_4, 1111}`) assigns symbols `s(i, j) = sigma(i xor j)` and `16` distinct character types. While `+-1` signs fail (`no W(16, 6)` weighing matrix on that support), **fourth roots of unity in `Q(i)`** solve `A B = B A = F_0 I_{16}` (`A_{ij} = alpha_{ij} x_{s(i,j)}^3`, `B_{ji} = alpha_{ij}^{-1} x_{s(i,j)}^3`, verified at `p = 13, 61, 73, 97`), producing a nonzero multiple of `(x_0 ... x_5)^2` (`lam_0 != 0`) that is **`A_6`-chiral** at the minimal possible equivariant rank `16`!
3. **Exact flatness obstruction for Galois resolvent split surfaces (`resolvent_split_surfaces.py`, `Section D`, `[T1]`/`[T2]`):**
   - The `S_4 < A_6` pair-sum and pair-product quartic resolvents satisfy `Disc(prod_{i < j}(T - y_i - y_j)) = (Disc(q) R)^2` and `Disc(prod(T - y_i y_j)) = (e_4^3 Disc(q) R')^2`, yielding higher-degree rational graph surfaces `B_kappa` on which `Disc|_{B_kappa}` is a perfect square (`1,000 / 1,000` `F_p` points across `5` primes) and `B_kappa cap Delta subset Delta_2 U {T = 1/6}`. Because `B_kappa` exists for **all** `kappa`, its anti-invariant class is a flat `(2, 2)` section of `V_0` and therefore vanishes identically; any surface realizing `omega'` must split the `A_6` discriminant cover at `kappa_1 = 10^{-6}` alone.

---

## 3. Characteristic-zero `x_5`-even `deg(D) = 3` non-Koszul rank-6 residual cycle on `W_6` (`[T1]`/`[T2]`)

1. **Why 3-reflection evenness failed at `deg(D) = 3` (`W9`, `[T2]`):** Every 3-reflection-even (`x_3, x_4, x_5`-even) form of odd degree vanishes on `Pi = {x_0 = x_1 = x_2 = 0}` together with normal derivatives `d/dx_0, d/dx_1, d/dx_2`; at `u = (2, 3, 3), u' = (2, 2, 3), deg D = 3`, six odd-degree forms vanish on `Pi`, forcing `F|_Pi` to factor into conic `x` quartic (`8` nodes where `X` is singular!).
2. **Smooth integer `x_5`-even construction (`w6_deg3_lift_Q.py`, `verify_w6_deg3_nonkoszul.py`, `W1..W10`, `[T1]`/`[T2]`):**
   - Using `x_5`-evenness (`112` parameters vs `56` incidence equations of rank `54` for `2` planted weighted CIs, `58`-D solution space with `30`-D nonzero `h` projection!), an explicit **integer sextic over `Z`** (`data/w6_deg3_construction_Q.json`) has `h != 0` (`40` monomials), is genuinely non-Koszul (`F` in none of `(u)`, `(w)`, `(M g)`, and `D h not in (w)`), reduces to smooth sextics (`Macaulay 426 / 1751 / 426 / 1 / 0`, `dim R(F)_12^{tau = +1} = 730`) at **both `p = 251` and `p = 1009`**, carries a **reduced non-Koszul rank-6 Eisenbud MF** (`Betti 1, 4, 5, 2` after `1` degree-8 syzygy cancellation, `blind_mf_eval_kernel`: `PASS`, `c_scale = 1`, `r12_mismatches = 0`), and strictly enlarges the `tau`-invariant algebraic span in `R(F)_12^{tau = +1}` (`2 -> 3`).
