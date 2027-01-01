# Six open collaborative targets for the Rational Hodge Conjecture (post-audit edition)

Read [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md) first for the cold three-model review (`GPT-6.3 Astra`, `Claude Opus 5.6`, `Gemini 4 Neon XHigh`), our 4-tier epistemic rubric (`[T1]` to `[T4]`), the list of retired/prior-art items to disregard, exact-scope dead ends, and active hypotheses `H1` to `H4`.

Every target below pairs with executable baseline and control scripts under `challenges/` and `verifiers/`.

---

## Target 1 (`Hypothesis H1`): Residual `Spin(2, 7)` quartic class `Xi` via 4-fold Gysin slices `X_4 subset B`, `T_9` similarities, `Theta_a`, or relative Hilbert-component dominance

- **Verifiers:** `python3 -B challenges/track1_spin27_clifford_and_gfga/eval_track1_spin27.py` and `python3 -B verifiers/verify_stepback_truth_and_reflections.py`
- **Exact residual scope (`[T2]`/`[T3]`):** `Zheng 2612.06044` settles Mumford fourfolds where `F(i)` or `F(sqrt(-3))` embeds into `D`. Target 1 addresses the infinitely many **residual split-corestriction Mumford families** where neither embeds, anchored by our explicit benchmark `F = Q(zeta_7)^+` (`x^3 + x^2 - 2x - 1 = 0`, `disc = 49`), `D = (-11 - alpha + 7 alpha^2, -2)_F` (`Ram(D) = {inf_1, inf_2, P_1, P_2}` above `13`, `Cor_{F/Q}(D) ~= M_8(Q)`, `(Res_{F/Q}(D^0), -Tr(Nrd_D)) ~= V_9` over `Q`; see `Santini 2612.11244` for all-powers reduction from one exceptional class).
- **Four concrete routes open:**
  1. **4-fold complete-intersection singular-divisor Gysin slice (`i : X_4 subset B`):** Intersect `B` with `12` general ample divisors so `H^4(B, Q)` injects into `H^4(X_4, Q)` by Weak Lefschetz, and construct a singular divisor `D_sing subset X_4` whose resolution carries a divisor class pairing nontrivially with the primitive projection of `Xi|_{X_4}`.
  2. **Direct `T_9 = U^2 (+) D_4(-1) (+) <-2>` Kuga-Satake / O'Grady-10 similarity (`[T1]`/`[T3]` audited in [docs/WAVE2C_BOTT_QUOTIENT_CEILINGS_AND_ARTSEMYEU_T9_AUDIT.md](docs/WAVE2C_BOTT_QUOTIENT_CEILINGS_AND_ARTSEMYEU_T9_AUDIT.md)):** Explicit `15 x 9` (`T_9 -> V_2(1)`) and `11 x 9` (`T_9 -> V_3(6)`) embeddings prove `Artsemyeu 2612.13168` Corollary 2(i) & (ii) already covers `T_9` unconditionally (`L in CH^2(S_9 x S_9')_Q` identifying `T_9` with `V_9 = U^2 (+) <-1>^5`), while isolating four exact remaining barriers (`9 > 8` rank wall vs `OpenAI Sept 30`; `2a + b < 9` determinant wall; `-1 in Spin(2, 7)` spinor vs vector category gap where `L` translates `Theta_a(S_9, B)` to `Theta_a(S_9', B)`; and `[Q(zeta_7)^+ : Q] = 3` odd cubic RM wall). Closing `Xi` via K3 geometry therefore reduces to extending `OpenAI Sept 30` across the `8 -> 9` odd-rank jump on `V_9` or constructing `Theta_a` directly.
  3. **Unbranched two-surface Clifford correspondence `Theta_a`** on `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>` (`pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`) or one non-`SO(16)`-invariant horizontal algebraic cycle on `B^k`.
  4. **Uniform relative Hilbert-component bound on formal determinantal jets (`[T2]` repaired `GFGA` equivalence):** Across simultaneous flat determinantal jet lifts `Z_+^{(m)} - Z_-^{(m)} = Xi` over `Qbar[t_1..t_7] / (t_1..t_7)^{m+1}`, bound `(N_m, t_m) <= (N_0, t_0)` inside a **finite union of bounded-degree relative Hilbert-scheme components**; by Krull intersection (`cap m^k = 0`) in the regular local completion plus Grothendieck `GFGA` and Artin approximation, this yields rational algebraicity of `Xi` up to fixed multiples (do not use descending constructible-image stabilization, which is false on `A^1 \ {1..j}`).

---

## Target 2 (`Hypothesis H4`): Extending non-split quartic-CM eightfold objects from 4 to `5..8` parameters

- **Verifier:** `python3 -B challenges/track2_nonsplit_eightfold_complex/eval_track2_eightfold.py`
- **Exact residual scope (`[T2]`):** Split Eisenstein `(4, 4)` Weil eightfolds and the codimension-4 norm plane `Omega_K = N_{F/K}(W)` (`det_K = 4352^2`) are closed by `Severn 2610.00387v2` plus `Schoen` compensation. Target 2 focuses strictly on the **non-split quartic-CM class `W = X + 68 Y` (`w_{42}`)** over `F = Q(sqrt(2), sqrt(-3))` with `h = (1, 1, -1, -68)`.
- **Exact proved obstructions and open space:**
  - Ranks `1 <= R <= 7` fail at `r_2 <= 104`; at rank `8`, `8 * w42_d68` admits no slope-semistable torsion-free sheaf (`E[tr A^3] = 1,632 != 0`) and no locally free filtration with a line, projectively flat, or `theta`-linear graded piece (`17`-adic Newton valuations `v_17(b_{ij}) = 1_{i<4} + 1_{j<4}`).
  - **Open:** Extending two-term non-bundle derived complexes `E (+) F[1]` (verified analytically over `4` parameters) OR unstable rank-8 vector-bundle filtrations whose graded pieces all have rank `>= 2` and non-flat curvature (left untouched by the `17`-adic line/flat filtration proof) across `k in {5, 6, 7, 8}` parameters.

---

## Target 3: Explicit low-degree smooth `Q(t)`-irreducible surface equations for Long's `22` / `151` global directions

- **Verifiers:** `python3 -B challenges/track3_long_global151_smooth_liaison/eval_track3_long_liaison.py` and `python3 -B verifiers/verify_stepback_truth_and_reflections.py`
- **Post-audit status (`[T2]`):** Rational algebraicity over `C` of all `983 / 983` generic Hodge classes on Long's sextic family `F_t` is **now proved** by admissible reflection-Fano quotients (`1,744 / 1,751` directions) plus `5` Shioda-Katsura join-divisor dimensions (`2` residual dims killed by `dF_t / dt`), alongside our `5,886 / 5,886` Singular-certified local smooth mixed complete-intersection representatives.
- **Remaining explicit constructive target:** Exhibit explicit low-degree smooth `Q(t)`-irreducible residual liaison surface equations (`Y' = (G_1 = G_2 = G_3 = 0) \ cup_{g in O} S_g`) over `F_{1021}(t)` / `Q(t)` representing the `22` `Q(t)`-rational and `151` single-valued invariant directions without branch-tower orbit singularities.

---

## Target 4 (`Hypothesis H4`): Asymmetric `Aut(F) = {1}`, `[6, 21, 56]`, Fano-plane-free, full-rigid `426 / 426` blind matrix factorization

- **Verifier:** `python3 -B challenges/track4_blind_inverse_orlov_mf/eval_blind_mf.py --self-check` (compiles C++20 kernel and runs `1` live positive control + `3` planted negative controls)
- **Open sub-challenges (`[T1]`/`[T2]`):**
  1. Construct a smooth sextic fourfold over `F_p` simultaneously achieving full catalecticants `cats = [6, 21, 56]`, exhaustive `F_2(F_p) = 0`, full rigid `rank(H_P) = 426 / 426` (`ker(H_P) = {0}`), and **trivial finite projective automorphism group `Aut(F) = {1}`** (verify finite projective automorphisms explicitly, not only infinitesimal `dim ker(M_F) = 0`).
  2. Develop a blind syzygy / coupled Hessian-pencil inversion solver recovering `A_m B_m = B_m A_m = F I_{r_m}` when `ker(H_P) = {0}`, `rank C_{3,3}(F) = 56`, and `Aut(F) = {1}`, or lower total matrix rank below `(4, 56, 156, 60)` on the locked Wave 5 rungs.

---

## Target 5 (`Hypotheses H2 & H3`, redirected post-audit): Special `4 + 1` Hodge jumps in the 5D Dwork block `V_0` (`psi = 5/3`), `e = 2` weighted-conic Conte-Murre extraction on `W_6`, and coupled non-symmetric sextics

- **Verifiers:** `python3 -B challenges/track5_dwork_level4_and_monic_fano/eval_track5_dwork_level4.py`, `verify_dwork_census.py`, `verify_special_fibre_mf.py`, `verify_generic_fibre_mf.py`, and `verifiers/verify_stepback_truth_and_reflections.py`
- **Prior-art retirement note:** Generic smooth Dwork off-`V_0` algebraicity and all `1,170 / 1,170` persistent mixed-degree CIs are already covered by `Chatzistamatiou 2008` (`arXiv:0804.2472` Thm 2.3), `Zheng 2612.04681` (Thm 24.1), and `lelong_ridge` (`rStation #163`). Disregard generic off-`V_0` existence!
- **Three genuinely open level-4 sextic targets:**
  1. **The 5D `G_D`-invariant `SO(5)` Dwork block `V_0` at Guillera's `psi = 5/3` and adjacent `4 + 1` rank-jump fibers (`Hypothesis H2`):** At `psi = 5/3` (`Long 2612.12762`), `V_0` splits `4 + 1` over `Q(sqrt(19))`, leaving a genuine 1D special `(2, 2)` Hodge class untouched by reflection-Fano transfer and `Lambda^5 V_0` determinant contractions. Construct an explicit algebraic surface or rank-4/6/8 matrix factorization on `X_{5/3}` whose `G_D`-averaged Griffiths residue has a nonzero coefficient on `x_0^2 x_1^2 x_2^2 x_3^2 x_4^2 x_5^2 mod Jac(F_{5/3})_12`.
  2. **Effective `e = 2` weighted-conic Conte-Murre cycle extraction on `W_6 subset P(1^5, 2)` (`Hypothesis H3.1`, free covering family verified in [docs/WAVE2_W6_FREE_CONICS_NONKOSZUL_RESIDUAL_MF_AND_ASYM_SEXTIC.md](docs/WAVE2_W6_FREE_CONICS_NONKOSZUL_RESIDUAL_MF_AND_ASYM_SEXTIC.md)):** Across the `107`-D moduli space of smooth non-Fermat, non-Dwork 3-reflection sextics (`1,400 / 1,751` directions reflection-settled), we verified an explicit free weighted conic `C_0 subset W_6` (`105`-digit `12 x 12` through-point Jacobian slice determinant, `558,900` conics through a general point, `dim T = 3`), establishing Conte-Murre dominance `P^1 x T -> W_6` without unirationality; extract explicit defining equations of a divisor on a smooth resolution `tilde{T}` hitting a prescribed all-reflection-even `351`-D residual class.
  3. **Coupled two-class non-symmetric level-4 sextic deformations (`Hypothesis H3.2`, SOLVED in Wave 2 via rank-7 non-Koszul residual linkage):** In `opus_w6_and_residual_mf/verify_residual_linkage_mf.py`, disjoint `(2, 2, 2)` and `(2, 2, 3)` surfaces `Z_1, Z_2` on smooth `X = V(u^T M u')` represent `[Z_1] + [Z_2] = [R]` via the determinantal residual surface `R = V(M^T u, det M)` (`Betti [1, 4, 6, 3]`), whose reduced **rank-7 non-Koszul Eisenbud matrix factorization** lifts to **all polynomial orders** `A(eps) B(eps) = (F + eps D b) I_7` across all `6` coupled excess Hessian-drop directions outside `T_{Z_1} + T_{Z_2}`. Open extension: blind syzygy recovery of `(w, D)` from `(F, P_1 + P_2)` alone, and rigid (`e = 0`) higher-degree surface planting to reach `rank(H_P) = 426 / 426` with `Aut(F) = {1}` beyond the `304 < 426` conjugate-plane capacity ceiling (`verify_h4_asym_witness.py`).

---

## Target 6 (`Hypothesis H1`, redirected post-audit): Small-`Ext^2` `Spin(9)`-compatible (`q = 1`, `543`-D) objects on rank-8 NL divisors and multi-branch correspondences

- **Verifiers:** `python3 -B challenges/track6_nl_divisor_and_sparse_s9_sp8/eval_track6_nl_and_sp8.py` and `verify_normal_nilpotence8_and_period_rigidity.py`
- **Post-audit status (`[T2]`/`[T3]`, with 13D spin carrier parked as `[T4]` behind `GHC(6, 13, Y)`):**
  - Weak semiregularity is falsified by `Tanaka 2612.11309`; saturated `X^{90}` locally free simple bundles `G` on `D_v` (`Long Thm 2 + Prop 16` & `Floccari Thm 3.5`) have central normal obstruction `o^7 != 0, o^8 = 0` (`916,204` vs `157,257`); single-moving-scalar-branch parabolic curve families on `P^1_t` are ruled out across all `7` sparse `S_9` rows (`excess 17/48, 5/18, 11/36, 25/72 > 0`); and the 13D `PSp_8` spin carrier stops at `GHC(6, 13, Y)`.
- **Two high-value open constructive goals:**
  1. **Closing the last `2 / 7` unramified `Spin(2, 7)` period directions via Yoneda `b^2 = -o_A` filtered subtorus-annihilator bundles (`5 / 7` already proved!) or true small-`Ext^2` (`426` / `368`) objects:** In [docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md](docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) (`verify_spin27_fiveplane_subtorus_bundle.py`), a rank-2,700 filtered vector bundle built from `48` `D_4` subspaces (`144` edges, `50 x 50` arrow matrix `B^2 = 0`, Poincare-transformed to projectively flat summands) carries `ch_2 = 512(Xi + L^2)` and lifts without ramification across **`5 / 7` independent `Spin(2, 7)` period directions** (note: `q = 1` trace landing inside the `543`-D `Spin(9)` kernel is NOT sufficient at large `Ext^2`, as a simple locally free bundle counterexample has `q = 1` trace image `368 subset 543` and horizontal full Chern character yet `o_1..o_7` generate `C[t_1..t_7]/(t_1..t_7)^6` with `o_A^5 != 0`). Replace the 4D `D_4` subspace configuration by an 8D (`E_8` / Clifford-octonionic) subspace incidence system solving `b^2 = -o_A` across all **`7 / 7`** directions simultaneously, or hit the exact `dim Ext^2 = 426` (`rank 0, c_1 = 0`) / `368` (`t = 1`) injectivity threshold.
  2. **Multi-moving-branch non-unitary / weight-`>= 1` correspondences:** Since Wave 2b closed all unitary / finite-monodromy curve covers of any rank `r >= 1` on Row 2 (`verify_wave2b_massey4_and_row2_meataxe.py`), construct a non-unitary VHS or higher-dimensional Fano/Prym correspondence across the residual `Spin(2, 7)` locus.
