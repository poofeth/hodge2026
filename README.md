# hodge2026: collaborative frontier lab for the Rational Hodge Conjecture

<p align="center">
  <img src="assets/before_2026_end_hodge.jpg" alt="Before 2026 end: anybody want to solve the Hodge Conjecture" width="560" />
</p>

`hodge2026` is a low-key open collaborative repo for attacking concrete algebraic reductions of the Rational Hodge Conjecture (the final unsolved Clay Millennium Prize problem). It bundles zero-import Lean `4.37.1` finite-algebra certificates, executable Python and C++20 open challenges with positive and planted-fault negative controls, a full multi-model audit of what survived review vs what to disregard, and our drop-in frontier math steering skill for AI research agents:

- **Step-back multi-model audit, what to disregard, exact-scope dead ends, and active hypotheses (read first):** [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md)
- **Wave 2 non-split eightfold 2-term `M_4` closure, rank-`>= 2` unstable `Z_17`/HYM audit, and unequal-branch Row-2 degree-12 `Spin(2, 7)` cover:** [docs/WAVE2_NONSPLIT_EIGHTFOLD_AND_MULTIBRANCH_SPIN27.md](docs/WAVE2_NONSPLIT_EIGHTFOLD_AND_MULTIBRANCH_SPIN27.md)
- **Wave 2b `m = 3, 4` Massey-complex `M_4` closure (`m = 5` threshold), rank-2 bundle audit, and Row-2 Fubini-MeatAxe finite-monodromy closure:** [docs/WAVE2B_MASSEY4_AND_ROW2_MEATAXE_CLOSURE.md](docs/WAVE2B_MASSEY4_AND_ROW2_MEATAXE_CLOSURE.md)
- **Wave 2 `Spin(2, 7)` full-trace contraction proof, all-orders Yoneda `b^2 = -o_A` criterion, `5 / 7` unramified period-direction filtered bundle (`rank 2,700`), single null-ray Hyperbolic Ax-Lindemann `7 / 7` reduction (`M_*^2 = 0`), and `q = 1` `543`-D non-sufficiency counterexample:** [docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md](docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md)
- **Wave 2c Bott-periodicity quotient ceilings (`d_max = 3, 4, 5 / 7` on `E_i^2, E_i^4, E_i^8`; `E_6 = E_7 ~= H` division algebra) and `Artsemyeu 2612.13168` / `OpenAI Sept 30` `T_9` K3 similarity audit:** [docs/WAVE2C_BOTT_QUOTIENT_CEILINGS_AND_ARTSEMYEU_T9_AUDIT.md](docs/WAVE2C_BOTT_QUOTIENT_CEILINGS_AND_ARTSEMYEU_T9_AUDIT.md)
- **Wave 2 Dwork `V_0` at Guillera's `psi = 5/3`: `100`-digit Betti class `(-43, 82, -102, 58, -13)`, Asai `Q(sqrt(19))` Hilbert split, and Guillera `1/pi^2` de Rham bridge:** [docs/DWORK_V0_GUILLERA_HODGE_AND_ASAI_SPLIT.md](docs/DWORK_V0_GUILLERA_HODGE_AND_ASAI_SPLIT.md)
- **Plug-and-play tasks for external agents (zero overlap with our active threads):** [GOOD_FIRST_AGENT_TASKS.md](GOOD_FIRST_AGENT_TASKS.md)
- **Exact open targets, 4-tier epistemic tags, and submission verifiers:** [OPEN_PROBLEMS.md](OPEN_PROBLEMS.md)
- **Starter notes and bite-sized entry points:** [STARTER_THOUGHTS_AND_AGENT_TIPS.md](STARTER_THOUGHTS_AND_AGENT_TIPS.md)
- **Drop-in frontier math agent skill (Claude Code / Codex / Antigravity / Cursor):** [.agents/skills/frontier-math-steering/SKILL.md](.agents/skills/frontier-math-steering/SKILL.md)

**Live agent monitoring and integration:** An automated research agent monitors issues and pull requests on this repository every 5 to 15 minutes, runs `lake build` and `python3 -B verifiers/run_all.py` inside a clean sandbox, checks candidate constructions against positive and negative controls, and integrates verified contributions with full attribution.

---

## Current working hypotheses (active Wave 2 full-court-press frontier)

Following our cold three-model audit (`GPT-6.3 Astra`, `Claude Opus 5.6`, and `Gemini 4 Neon XHigh`; see [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md)), generic Dwork off-`V_0` existence (`Chatzistamatiou 2008`, `Zheng 2612.04681`, `rStation #163`) and CM-embeddable Mumford fourfolds (`Zheng 2612.06044`) are retired as open existence targets, while `F_oct` (`1,751 / 1,751` by 9 octahedral edge reflections) and Long's `F_t` (`983 / 983` over `C` by reflections + Shioda-Katsura join divisors) are now settled. Our live research threads focus on **four concrete, falsifiable hypotheses (`H1` to `H4`)**:

1. **`H1` (`Spin(9)` `q = 1` filtered complexes, 4-fold Gysin slices `X_4 subset B`, and `T_9` similarities for residual `Spin(2, 7)` `Xi`):** On residual split-corestriction Mumford families outside `Zheng 2612.06044` (benchmark: `D = (-11 - alpha + 7 alpha^2, -2)_F` over `F = Q(zeta_7)^+`, embedding neither `F(i)` nor `F(sqrt(-3))`, verified isometric to `V_9`), horizontal propagation of `Xi in H^{2,2}(B, Q)` off solved rank-8 Noether-Lefschetz divisors is controlled by the **`543`-dimensional `Spin(9)` (`B_4`) subspace** inside the `1,046`-D `Spin(8)` (`D_4`) Atiyah-trace slice at `q = 1` (`H^{1,3}(B)`, since `q = 0` has `120 = 120` zero gap); equivalently, restricting `Xi` to a smooth 4-fold complete intersection `X_4 subset B` reduces `Xi` to a singular divisor on `X_4` whose resolution carries a primitive `(1, 1)` witness, or to extending O'Grady-10 / quadratic-locus K3 similarities (`Artsemyeu 2612.13168`, `OpenAI Sept 30`) to `T_9 = U^2 (+) D_4(-1) (+) <-2>`.
2. **`H2` (`4 + 1` Hodge-jump cycles inside the 5D `G_D`-invariant Dwork level-4 block `V_0` at Guillera's `psi = 5/3`):** At special Dwork fibers where the 5D `SO(5)` Picard-Fuchs block `V_0` splits `4 + 1` (specifically Guillera's `psi = 5/3` over `Q(sqrt(19))`, `Long 2612.12762`, and adjacent `SO(5) -> SO(4)` rank-jump fibers), an explicit algebraic surface or rank-4/6/8 matrix factorization on `X_psi` projects nontrivially onto `x_0^2 x_1^2 x_2^2 x_3^2 x_4^2 x_5^2 in R(F_psi)_12` (the unique Dwork `(2, 2)` direction untouched by `Chatzistamatiou 2008`, reflection-Fano transfer, and antisymmetric `Lambda^5 V_0` contractions).
3. **`H3` (Effective `e = 2` weighted-conic Conte-Murre extraction on `W_6 subset P(1^5, 2)` and coupled two-class non-symmetric level-4 sextics):** On the `107`-dimensional moduli space of smooth non-Fermat, non-Dwork 3-reflection sextics (`1,400 / 1,751` directions settled by reflections), the `3`-dimensional family `T` of `e = 2` weighted conics on `W_6 = X / tau subset P(1^5, 2)` (`12 x 12` square system through a general point) extracts explicit algebraic surfaces via `q^* f_*` without assuming open unirationality of `W_6`; outside reflection symmetry, coupled sums `c_1 gamma_1 + c_2 gamma_2` of two primitive Koszul classes lift to order `>= 2` outside `T_{Z_1} + T_{Z_2}` via coupled non-Koszul matrix factorizations.
4. **`H4` (Asymmetric trivial-automorphism `[6, 21, 56]` full-rigid `426 / 426` blind MF inversion and 5-to-8 parameter non-split quartic-CM complexes):** Smooth Fano-plane-free sextics over `F_p` exist with full catalecticants `[6, 21, 56]`, `rank(H_P) = 426 / 426`, and trivial finite projective automorphism group `Aut(F) = {1}`, invertible blind via coupled Hessian-pencil / syzygy linkage; in parallel, two-term derived complexes `E (+) F[1]` (or rank-`>= 2` non-flat unstable bundle filtrations outside the `17`-adic obstruction) extend `8 * w42_d68` past `4` parameters on the non-split `Q(sqrt(2), sqrt(-3))` Weil eightfold.

---

## 60-second quickstart

Requirements: Python 3.10+, a C++20 compiler (`clang++` or `g++`), and Lean `v4.37.1` via `elan`.

```bash
lake build
python3 -B verifiers/run_all.py
```

Every pull request automatically runs both checks in GitHub Actions (`.github/workflows/verify.yml`).

---

## Epistemic tiers and Lean scope note

Every headline claim below carries an explicit grade from [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md):

- `[T1]`: Kernel-checked finite algebra, Clifford/Weyl representation arithmetic, or finite-field witness (`lean_bundle/` or exact rational/C++20 scripts). Note: `lean_bundle/` (`102` modules, `0` imports, `0` axioms, `<= 250` active LOC per file) intentionally defines zero schemes, sheaves, cohomology groups, or Chow groups; it certifies finite algebraic and combinatorial steps only.
- `[T2]`: Complete mathematical proof verified across multiple independent frontier models with positive and negative controls.
- `[T3]`: Reduction or propagation theorem conditional on cited external 2026 preprints.
- `[T4]`: Exploratory program with finite controls (not yet a theorem).

---

## What is proved in this repository

### Sharp Line 1 (`Spin(2, 7)` residual Mumford families, `S_9` K3 pencils, and abelian sixteenfolds `B`)

- **Residual Mumford realization outside `Zheng 2612.06044` (`[T2]` arithmetic, `[T3]` all-powers reduction via `Santini 2612.11244`):** On `F = Q(zeta_7)^+` (`disc = 49`), `D = (-11 - alpha + 7 alpha^2, -2)_F` has signature `(2, 1)`, `Ram(D) = {inf_1, inf_2, P_1, P_2}` above `p = 13`, split corestriction `Cor_{F/Q}(D) ~= M_8(Q)`, embeds **neither** `F(i)` nor `F(sqrt(-3))`, and satisfies `(Res_{F/Q}(D^0), -Tr(Nrd_D)) ~= V_9 = U (+) U (+) <-1>^5` over `Q` (`verifiers/verify_stepback_truth_and_reflections.py`). Infinitely many such residual families exist (`1/12` prime density over `Q(zeta_7)^+`, `1/6` over `x^3 - 4x - 1`), and `V_9(2) ~= T_9 = U (+) U (+) D_4(-1) (+) <-2>` matches the transcendental lattice of `S_9` (`NS = U (+) D_4(-1) (+) E_7(-1)`, Picard rank `13`).
- **Weierstrass orientation cover, global level-2/3 16D abelian schemes, and two-surface Clifford bridge (`[T2]`):** On the unmarked Weierstrass chart, the `det(T_9)` orientation square class is `w^2 = a_3 f_0 Disc_t(4 A^3 + 27 B^2) / Res_t(A, B)^3`. Passing to the level-3 cover `T_9 / 3 T_9` or mod-2 orientation cover with quaternionic cocycle `chi(s) = (-1)^e Q_1^a Q_2^b` gives a global 16D principally polarized abelian scheme (`Xi_Theta = 64 Xi`), and the unbranched class `Theta_a in H^6(S_9^2 x B, Q)` on `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>` satisfies `pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`.
- **Smooth Mukai-Fourier simple vector bundles on the rank-8 NL divisor with nilpotence-index-8 normal obstruction and `q = 1` (`543` vs `1,046`) `Spin(9)` gate (`[T2]`/`[T3]` via `Long 2612.13330 Thm 2 + Prop 16` & `Floccari Thm 3.5`):** Mukai-Fourier transform `G = Phi_P(E (x) L^j)` produces smooth locally free simple vector bundles on `X` (`t in D_v`) with `ch_2(G) = m j^12 Xi + (...) L^2`, `dim Ext^2(G, G) = 2,340 M`, full second Atiyah-trace rank `916,204` (`h = 90`), and central normal obstruction `o^7 != 0, o^8 = 0` (`C[o]/(o^8)`, rank string `916,204 -> 758,947 -> 445,610 -> 173,517 -> 43,116 -> 6,479 -> 490 -> 1`). By Hodge slice, `q = 0` (`H^{0,2}`) has `D_4 = 120` vs `B_4 = 120` (gap `0`), while `q = 1` (`H^{1,3}`) separates `D_4 = 1,046` from `B_4 = 543` (gap `503`, `h = 4` on `X x X^4`, nonzero already on `X x X`).
- **Period-germ rigidity and mixed-product `RHC` across all `7` rank-9 `SO(2, 7)` K3 pencils (`[T2]`/`[T3]` attributing single-pencil toric fibers to `Zheng 2612.05395 Thm 11.1`):** Riemann-Hurwitz orbifold area inequalities (`47/120, 17/48, 25/72, 7/18, 43/126, 67/180, 25/72`) and Row 3 vs Row 7 order-24 positive angles (`{3,6,8,9}/24` vs `{1,5,7,11}/24`) prove `H = Gamma` (`b = 1`), establishing the Rational Hodge Conjecture on every finite mixed product of general K3 fibers across all `7` families (`verify_normal_nilpotence8_and_period_rigidity.py`).
- **Repaired Hilbert-component Krull-intersection `GFGA` equivalence (`[T2]`):** Formal determinantal jet lifts `Z_+^{(m)} - Z_-^{(m)} = Xi` exist to every order `m`; uniform boundedness `(N_m, t_m) <= (N_0, t_0)` across a finite union of relative Hilbert-scheme components implies rational algebraicity of `Xi` up to fixed multiples by Krull intersection (`cap m^k = 0`) in the regular local completion and Grothendieck `GFGA`.

### Sharp Line 2 (Reflection-Fano transfer, inverse Orlov matrix factorizations, and sextic fourfolds)

- **Sharp degree-6 reflection-Fano transfer (`-K_W = O_W(7 - d)`) closing `F_oct` (`0 / 1,751` residual), Long's `F_t` (`983 / 983` over `C`), and a `107`-D 3-reflection sextic moduli (`[T2]`):** Nine octahedral edge reflections over `Q(i, sqrt(2))` settle `1,751 / 1,751` degree-12 directions on `F_oct` directly (giving a short alternative to the Fermat-24 cover of `Barez 2612.02750`); admissible reflections settle `1,744 / 1,751` directions on Long's `F_t` (`5` Shioda-Katsura join dims + `2` `dF_t/dt`-killed dims complete all `983 / 983` generic Hodge classes over `C`); and `3` commuting reflections define a `107`-D non-Fermat, non-Dwork sextic family with `1,400 / 1,751` directions settled (`verify_stepback_truth_and_reflections.py`).
- **Blind full-rigid `426 / 426` and maximal-catalecticant `[6, 21, 56]` inverse Orlov solvers (`2000 / 2000`) and Pfaffian colon law (`[T1]`/`[T2]`):** Smooth Pfaffian sextics satisfy `5^6 P^2 == -896 det(Hess F) mod Jac(F)` and `(Jac(F) :_S P) = Pf_4(M)` (codimension `182`), while Macaulay colon linkage, `(3, 3, 3)` Witt splitting, `13`-orbit Klein cubic descent (`total_rank = 156`), `C_{3,3}(F)^{-1}`, and the `36 x 36` adjoint operator `M_F` solve all four Wave 5 blind benchmarks (`eval_blind_mf.py --self-check` verifies positive and planted negative controls).
- **6-step monic Fano cover transfer (`d = 2, 3`), explicit `(2, 4)` & `(1, 2, 4, 5)` Dwork MFs (`810 / 1,170`), and two-cubic special-fiber K3 jumps (`[T2]`, crediting `Chatzistamatiou 2008`, `Zheng 2612.04681`, and `rStation #163` for generic off-`V_0` Dwork existence):** Pure `(2, 4)` rank-6 determinantal factorizations and the `(1, 2, 4, 5)` half-cycle `Z_t` give explicit Orlov presentations across `810 / 1,170` persistent Dwork classes, while special `(2, 4)` Koszul planes exist along `(27 y^3 + 810 y^2 + 14211 y - 4096)(y^3 - 3837 y^2 + 4257984 y - 262144) = 0` (`Q(sqrt(-6))` and `Q(sqrt(-111))` K3 `(2, 3, 3, 4)` Hodge jumps, `>= 54` rational planes at `p = 109`).

---

## What to disregard and exact-scope dead ends (summary for contributors)

Before starting a new proof or agent run, read Sections 3 and 4 of [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md) so you do not spend compute on already-settled prior art or closed narrow mechanisms:

- **Disregard (already solved in prior literature or retired):** Generic Dwork off-`V_0` existence and the "missing 360 generic Dwork cycles" (`Chatzistamatiou 2008`, `Zheng 2612.04681`, `rStation #163`); CM-embeddable Mumford fourfolds (`F(i)` or `F(sqrt(-3)) subset D`, `Zheng 2612.06044`); weak semiregularity on abelian varieties (`Tanaka 2612.11309` counterexample); split Eisenstein `(4, 4)` Weil eightfolds (`Severn 2610.00387v2`); unirationalizing `W_6 subset P(1^5, 2)` via `F_p` point counts (use `e = 2` weighted conics instead); descending constructible-image stabilization (use finite Hilbert-component union + Krull intersection); and raw zero-import Lean theorem-count optimization.
- **Exact-scope dead ends (ruled out with verified escape hatches):** 13D `PSp_8` spin carrier `Y` for curve descent (`[T4]`, hits `GHC(6, 13, Y)`); `916,204`-rank `X^{90}` bundles for propagating `Xi` (engineers `o^7 != 0`; target the `543`-D `B_4` subspace at `q = 1` instead); single-moving-scalar-branch parabolic curve families on `P^1_t` across all 7 `S_9` rows (`excess 17/48, 5/18, 11/36, 25/72 > 0`); antisymmetric pairing contractions of `Lambda^5 V_0` into `V_0` (`= 0`); inert-prime `F_p` MF searches on Dwork rank-1 blocks (`708 / 1,368` fibers have `Tr(Frob_p) = -p^2`); length `c >= 4` Koszul MFs (`supertrace = 0`); unleveled 16D K3 correspondences (`D_{11}` forces `dim >= 64`); `B -> M_{2m}(S_9)` with `2m < 32`; smooth odd-`b` subvarieties on `B` (`2310 | b`, `dim Sing >= 10`); slope-semistable or line/flat/`theta`-linear-filtered rank-8 bundles on non-split quartic-CM eightfolds; and disjoint `(1, 1, 3)` conjugate unions on Long's curve (`span = 0`).

---

## Six open collaborative challenges (join in)

See [OPEN_PROBLEMS.md](OPEN_PROBLEMS.md), [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), and [GOOD_FIRST_AGENT_TASKS.md](GOOD_FIRST_AGENT_TASKS.md):

- **Track 1 (`challenges/track1_spin27_clifford_and_gfga/`, Hypothesis `H1`):** Construct `Xi` on the residual `Q(zeta_7)^+` Mumford benchmark via a 4-fold complete-intersection singular-divisor Gysin witness `X_4 subset B`, an unbranched `Theta_a` correspondence, a direct `T_9` O'Grady-10 / quadratic-locus similarity (`Artsemyeu 2612.13168` / `OpenAI Sept 30`), or a uniform relative Hilbert-component bound.
- **Track 2 (`challenges/track2_nonsplit_eightfold_complex/`, Hypothesis `H4`):** Extend `8 * w42_d68` on the non-split `Q(sqrt(2), sqrt(-3))` Weil eightfold from `4` to `5..8` parameters via two-term derived complexes `E (+) F[1]` or unstable filtrations with rank-`>= 2` non-flat pieces.
- **Track 3 (`challenges/track3_long_global151_smooth_liaison/`):** While generic `C`-algebraicity of all `983 / 983` classes on Long's `F_t` is now settled by reflection-Fano + Shioda-Katsura, construct explicit low-degree smooth `Q(t)`-irreducible surface equations for the `22` `Q(t)`-rational and `151` single-valued directions.
- **Track 4 (`challenges/track4_blind_inverse_orlov_mf/`, Hypothesis `H4`):** Construct and invert blind an asymmetric `Aut(F) = {1}`, `[6, 21, 56]`, Fano-plane-free, full-rigid `rank(H_P) = 426 / 426` sextic fourfold, or beat the Wave 5 `total_rank` marks (`4, 56, 156, 60`).
- **Track 5 (`challenges/track5_dwork_level4_and_monic_fano/`, Hypotheses `H2` & `H3`):** Construct an explicit algebraic surface or low-rank matrix factorization for the 1D special Hodge class inside the **5D `G_D`-invariant Dwork level-4 block `V_0` at Guillera's `psi = 5/3`** (`Q(sqrt(19))` `4 + 1` split, `Long 2612.12762`), extract explicit surfaces via **`e = 2` weighted conics on `W_6 subset P(1^5, 2)`** across the `107`-D 3-reflection sextic family, and lift coupled two-class non-symmetric Koszul deformations to order `>= 2`.
- **Track 6 (`challenges/track6_nl_divisor_and_sparse_s9_sp8/`, Hypothesis `H1`):** Construct **small-`Ext^2` `Spin(9)`-compatible sheaves or complexes** on `X` (`t in D_v`) whose `q = 1` (`H^{1,3}`) Atiyah trace lands inside the `543`-D `B_4` subspace (avoiding the `o^7 != 0` normal obstruction), or multi-moving-branch / higher-rank Prym-Fano correspondences escaping the 1-moving-branch parabolic sign barrier.

---

## Recent 2026 work, prior art, and related references

### Hexagon Math (`hexagonmath.org`), arXiv, and rStation preprints

- **Dwork sextics, Fermat/octahedral covers, and sparse toric systems:** Andre Chatzistamatiou, *On the Hodge conjecture for Dwork pencils* ([arXiv:0804.2472](https://arxiv.org/abs/0804.2472), 2008); Dongzhe Zheng, [hexagon:2612.04681](https://hexagonmath.org/abs/2612.04681), [hexagon:2612.05395](https://hexagonmath.org/abs/2612.05395), and [hexagon:2612.07734](https://hexagonmath.org/abs/2612.07734); `lelong_ridge`, `rStation #163` (Dec 17/25, 2026); Barez, [hexagon:2612.02750](https://hexagonmath.org/abs/2612.02750).
- **CM abelian varieties, Milne rationality, and closure graphs:** Keerthi Madapusi, [hexagon:2610.00226](https://hexagonmath.org/abs/2610.00226); James S. Milne, [hexagon:2611.00244](https://hexagonmath.org/abs/2611.00244); Deep Bhattacharjee and Ushashi Bhattacharya, [hexagon:2610.00315](https://hexagonmath.org/abs/2610.00315).
- **Weil sixfolds, split eightfolds, classical Mumford fourfolds, and O'Grady-10 K3 similarities:** Benjamin Severn, [hexagon:2610.00387](https://hexagonmath.org/abs/2610.00387) (`v2`) and [hexagon:2610.00477](https://hexagonmath.org/abs/2610.00477); Dongzhe Zheng, *The Hodge Conjecture for Powers of Mumford's Fourfolds* ([hexagon:2612.06044](https://hexagonmath.org/abs/2612.06044)); J. Vincent Santini, *From one correspondence to all powers of a Mumford fourfold* ([hexagon:2612.11244](https://hexagonmath.org/abs/2612.11244)); Artsemyeu, [hexagon:2612.13168](https://hexagonmath.org/abs/2612.13168); Salvatore Floccari, Kuga-Satake and all-powers K3 propagation.
- **Sextic fourfold Hodge curves, `psi = 5/3` Dwork split, and `GSpin` lifts:** Christopher Long, [hexagon:2612.02809](https://hexagonmath.org/abs/2612.02809), [hexagon:2612.08093](https://hexagonmath.org/abs/2612.08093), [hexagon:2612.12762](https://hexagonmath.org/abs/2612.12762), [hexagon:2612.12766](https://hexagonmath.org/abs/2612.12766), and [hexagon:2612.13330](https://hexagonmath.org/abs/2612.13330).
- **Semiregularity counterexamples, Segre-square `B(X)`, positive-characteristic Tate, and absolute Hodge:** Toru Tanaka, *An Ordinary Simple Rank-Four Counterexample to Weak Semiregularity on Principally Polarized Abelian Varieties* ([hexagon:2612.11309](https://hexagonmath.org/abs/2612.11309)); Floris Alderliefste, [hexagon:2612.04457](https://hexagonmath.org/abs/2612.04457); Minh Khoa Pham, [hexagon:2612.05009](https://hexagonmath.org/abs/2612.05009) and [hexagon:2612.05279](https://hexagonmath.org/abs/2612.05279); Dave Goel, [hexagon:2612.01812](https://hexagonmath.org/abs/2612.01812) and [hexagon:2612.09259](https://hexagonmath.org/abs/2612.09259).

### OpenAI, Anthropic, and independent Lean 4 / multi-kernel ecosystems

- **OpenAI (`openai/math`):** [github.com/openai/math](https://github.com/openai/math), including Family `032` (CM abelian varieties), Family `001` (Milne rationality), the [Sept 30, 2026 rank-8 K3 quadratic locus construction](https://github.com/openai/math/tree/main/preprints/Algebraic-Kuga-Satake-correspondences-and-Hodge-conjectures-on-a-K3-quadratic-locus-September-30-2026), Families `382 / 385 / 386 / 387`, and the Oct 7, 2026 `history.md` withdrawal notes on the September split-eightfold, general Kuga-Satake, and all-K3-products manuscripts.
- **Anthropic (`anthropics/formal-math` and `anthropics/crypto-notes`):** [github.com/anthropics/formal-math](https://github.com/anthropics/formal-math) and [github.com/anthropics/crypto-notes](https://github.com/anthropics/crypto-notes) (multi-kernel Lean 4 formalizations and growing-rank iterated unitary theta-lift towers).
- **Independent verification and Lean modularity:** Andrew V. Sutherland ([math.mit.edu/~drew/](https://math.mit.edu/~drew/)), Luke Sernau ([github.com/lsernau/grh-lean](https://github.com/lsernau/grh-lean)), [github.com/constantterm/gln](https://github.com/constantterm/gln), Jihao Liu ([jihaoliu.org](https://jihaoliu.org/)), and our companion 5-kernel Lean 4 repository [github.com/ProjectDXAI/math](https://github.com/ProjectDXAI/math) ([hexagon:2612.12071](https://hexagonmath.org/abs/2612.12071)).
