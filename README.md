# hodge2026: collaborative frontier lab for the Rational Hodge Conjecture

<p align="center">
  <img src="assets/before_2026_end_hodge.jpg" alt="Before 2026 end: anybody want to solve the Hodge Conjecture" width="560" />
</p>

`hodge2026` is a low-key open collaborative repo for attacking concrete algebraic reductions of the Rational Hodge Conjecture (the final unsolved Clay Millennium Prize problem). It bundles zero-axiom Lean 4 proofs, executable Python and C++20 open challenges, starter mathematical notes, and our drop-in frontier math steering skill for AI research agents:

- **Plug-and-play tasks for external agents (zero overlap with our active threads):** [GOOD_FIRST_AGENT_TASKS.md](GOOD_FIRST_AGENT_TASKS.md)
- **Starter notes and bite-sized entry points:** [STARTER_THOUGHTS_AND_AGENT_TIPS.md](STARTER_THOUGHTS_AND_AGENT_TIPS.md)
- **Four-model Dec 31 Hexagon & literature review + active frontier tracks:** [docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md](docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md)
- **Drop-in frontier math agent skill (Claude Code / Codex / Antigravity / Cursor):** [.agents/skills/frontier-math-steering/SKILL.md](.agents/skills/frontier-math-steering/SKILL.md)
- **Exact open targets and submission verifiers:** [OPEN_PROBLEMS.md](OPEN_PROBLEMS.md)

**Live agent monitoring and integration:** We have an automated research agent monitoring issues and pull requests on this repository to run `lake build` and `verifiers/run_all.py`, test candidate constructions or counterexamples against positive and null controls, and integrate verified work from anyone (human mathematicians, formalizers, or external agent runs) with full attribution.

Two main mathematical lines are active right now:

1. **Sharp Line 1 (`Spin(2, 7)` Mumford quartic class and non-split abelian eightfolds):** Constructing an algebraic cycle for a single `Spin(2, 7)`-invariant quartic class `Xi` on a family of 16-dimensional abelian varieties `B` (which implies the Rational Hodge Conjecture on all powers of every classical Mumford fourfold with split corestriction), alongside two-term derived complexes on non-split quartic-CM Weil eightfolds.
2. **Sharp Line 2 (Inverse Orlov matrix factorizations and sextic fourfolds):** Reconstructing explicit polynomial matrix factorizations `Q^2 = F * I_{2r}` blind from a Griffiths residue class `P(gamma) in R(F)_12` at rigid and Fano-plane-free points, and constructing smooth `Q(t)`-irreducible liaison surfaces for global monodromy-invariant `(2, 2)` classes on Long's sextic fourfold family.

Every proof module in `lean_bundle/` compiles under Lean `v4.37.1` with zero `import` statements, at most `250` active non-comment lines per file, and an empty axiom footprint `[]`.

---

## 60-second quickstart

Requirements: Python 3.10+, a C++20 compiler (`clang++` or `g++`), and Lean `v4.37.1` via `elan`.

```bash
lake build
python3 -B verifiers/run_all.py
```

Every pull request automatically runs both checks in GitHub Actions (`ci/verify.yml`).

---

## What is proved in this repository

### Sharp Line 1 (`Spin(2, 7)`, Weierstrass elliptic K3 `S_9`, and abelian sixteenfolds `B`)

- **Universal Mumford reduction:** Rational algebraicity of one `Spin(2, 7)`-invariant quartic class `Xi in H^{2,2}(B, Q)` on a very general fiber of the 7-dimensional family of 16-dimensional abelian varieties `B` attached to `V_9 = U (+) U (+) <-1>^5` implies the Rational Hodge Conjecture on all powers of every classical Mumford fourfold with split corestriction. Scaling by `2` gives `V_9(2) ~= T_9 = U (+) U (+) D_4(-1) (+) <-2>`, matching the transcendental lattice of the 7-parameter Weierstrass elliptic K3 family `S_9 : y^2 = x^3 + t^2 A(t) x + t^3 B(t)` (`deg A <= 3`, `deg B <= 4`, `NS(S_9) = U (+) D_4(-1) (+) E_7(-1)`, Picard rank `13`).
- **Exact Weierstrass orientation cover and global level-2 and level-3 16D abelian schemes:** On the unmarked Weierstrass chart, the `det(T_9)` orientation square class is `w^2 = a_3 * f_0 * Disc_t(4 A^3 + 27 B^2) / Res_t(A, B)^3` (specializing along the split-eightfold branch divisor `D_6 = {a_3 = 0}` to `w^2 = 729 a_3 (b_4 f_0 N_8) + O(a_3^2)`). Passing to either the finite-etale level-3 cover marking `T_9 / 3 T_9` (`denominators | 16`, coherent lift `S_g == I mod 3`) or the mod-2 plus orientation cover with quaternionic cocycle `chi(s) = (-1)^e Q_1^a Q_2^b` constructs a global algebraic 16-dimensional principally polarized abelian scheme (`det(L^T Psi L / 8) = 1`, `Xi_Theta = 64 Xi`) carrying single-valued flat `Gamma_9`.
- **Unbranched two-surface Clifford equivalence:** Composing the two-surface Clifford class `Theta` with any imaginary quaternion unit `Q_a in End(B)` gives an unbranched single-`B` class `Theta_a in H^6(S_9^2 x B, Q)` descending to `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>` (`b != a`) with `pr_{B,*}(Theta_a cup Theta_a) = -24 L^2 - 16 Xi`. Rational algebraicity of `Theta_a` alone implies the Rational Hodge Conjecture for all even-`T_9` Hodge classes on every mixed power `S_9^m x B^n`.
- **7-fold Pontryagin equivalence, all-order formal jets, and the `GFGA` equivalence:** The 7-dimensional class `D = L^[5] C` (`C = Re Omega(alpha)`, `Omega = tr(w^4) / 1440`) has zero linear `Xi` component yet Pontryagin-squares to `D * D = 225,280 Xi + 1,239,040 L^[2]`, and any horizontal non-`SO(16)`-invariant algebraic tensor on a power of `B` generates `Xi` via its rank-84 rotation Gram operator `G_Omega = 176 (Xi - 5 L^[2])`. Goodwillie relative Chern characters, Gabber rigidity, and continuous box HKR lift flat integral determinantal pairs `Z_+^{(m)} - Z_-^{(m)} = Xi` simultaneously over `Qbar[t_1..t_7] / (t_1..t_7)^{m+1}` for every finite jet order `m`, and a uniform Hilbert-polynomial bound `(N_m, t_m) <= (N_0, t_0)` across `m` is logically equivalent (via Grothendieck `GFGA` and Artin approximation) to global rational algebraicity of `Xi`.

### Sharp Line 2 (Inverse Orlov matrix factorizations, `F_oct`, and Long's curve)

- **Blind full-rigid `426 / 426` and maximal-catalecticant `[6, 21, 56]` inverse Orlov solvers (`2000 / 2000`):** Using Macaulay colon linkage, `(3, 3, 3)` Witt congruence splitting, Hessian-commutant direct-sum splitting with 13-orbit cubic Galois descent, symmetrized inverse middle catalecticant `C_{3,3}(F)^{-1}` quadric nets, and a `GL_6`-covariant `36 x 36` adjoint operator `M_F`, independent solvers reconstruct explicit graded matrix factorizations `A_m B_m = B_m A_m = F I_{r_m}` across all four locked Wave 5 rungs (including full-rigid `rank(H_P) = 426 / 426`, `ker(H_P) = {0}`, zero-`F_p`-plane Rung 3 and maximal-catalecticant `[6, 21, 56]`, zero-`F_p`-plane, `423 / 426` Rung 4).
- **Characteristic-0 Pfaffian colon theorem and 24-prime Frobenius / Gross-Koblitz / Betti separation:** Every smooth Pfaffian sextic `F = Pf(M)` satisfies `5^6 P^2 == -896 det(Hess F) mod Jac(F)` and `(Jac(F) :_S P) = Pf_4(M)` (codimension `182`). On the octahedral join `F_oct`, `R(F_oct)_12` (`1,751` dims) splits into `1,025` plane dims, `342` Shioda-indecomposable non-plane Hodge dims on `E_{sqrt(-3)}^3` (`1,367` primitive Hodge dims), and `384` non-Hodge dims; point-count DFT, Gauss sums, `16,216 / 16,216` Gross-Koblitz `p`-adic Gamma congruences mod `p^3`, and the rank-19 Koblitz-Ogus complex Gamma lattice prove `Hodge <=> constant Stickelberger profile 2 <=> Frobenius eigenvalue in p^2 mu_24 at one split prime (or p == 19 mod 24)`.
- **Certified smooth surfaces spanning all `983 / 983` local `(2, 2)` directions on Long's curve:** Koszul gauge transformations and Singular Jacobian-minor checks certify explicit smooth mixed complete-intersection surfaces for all `5,886 / 5,886` Koszul branches on Long's sextic fourfold family, raising the certified smooth subvariety span from `437` to `983 / 983` over the branch tower of `Q(t)`, while the exact integer `5886 x 5886` Betti Gram matrix reproduces all `151` global monodromy-invariant directions.

---

## What is ruled out (exact mathematical scope)

No narrow negative test is treated as an impossibility claim on the Hodge Conjecture. Each obstruction below states only the exact mechanism ruled out:

1. **Unbranched and unleveled 16D K3 correspondences:** `Hom_{O^+(T_9)}(T_9, H^2(B, Q)) = 0` over the unbranched base `U`; naive `sqrt(Disc_t(4 A^3 + 27 B^2))` fails on cusp-plus-node meridians (`ord(D) = 3, det = +1` vs `ord(D) = 1, det = -1`); and even on the repaired orientation cover `w^2 = a_3 f_0 D / R^3`, commuting 7-torus loops at the `I_7^*` (`D_{11}`) boundary point force `dim A >= 64` (`>= 128` with annular 7-braids) unless a mod-2 or mod-3 level cover is included.
2. **Low-dimension hyperkahler moduli maps:** By Verbitsky's relation `alpha^{m+1} = 0`, every nonconstant regular morphism `B -> M_{2m}(S_9)` into compact hyperkahler K3 sheaf moduli (`rho >= 2`) requires `2m >= 32` and Mukai square `(v, v) >= 30`, while derived kernels on `S_9 x B` satisfy `dim Ext^2 >= 391` (`>= 489` on `B_0` alone).
3. **Separately moving subvarieties and smooth integral differences on `B`:** Separately moving codimension-2 subtori span `Xi` on at most `2` parameters, divisor products on at most `3` parameters, and holomorphic `Omega`-Lagrangian 8-subtori on at most `4` parameters. Smooth horizontal codimension-2 subvarieties `a L^[2] + b Xi` obey `2310 | b`, and any integral horizontal difference with odd `b` must have a non-complete-intersection singular locus of dimension at least `10` (`c_3(I)^2 - c_2(I) c_4(I) == -3 b^3 mod 6`), matching Hilbert-Burch maximal minors.
4. **Classical vector bundles on non-split quartic-CM eightfolds:** Vector bundles of rank `1 <= R <= 7` fail at `r_2 <= 104`, and the rank-8 survivor `8 * w42_d68` (`r_2 = 100`) admits no slope-semistable torsion-free sheaf (Bando-Siu + flat Bochner + 3D sphere moment contradiction `E[tr A^3] = 1632 != 0`), fails second-order Hermitian curvature (`20D` full rank), and admits no locally free filtration (even unstable) with a line, projectively flat, or `theta`-only linear-factor graded piece (`17`-adic Newton valuations); only non-bundle derived perfect complexes `E (+) F[1]` remain viable.
5. **Polynomial-coefficient residue positivity and disjoint conjugate `(1, 1, 3)` unions on sextics:** Polynomial real structure on `R(F_oct)_12` has indefinite signature `(889, 862)` (`(4, 1)^{x 3} = (76, 49)` plus `813` hyperbolic pairs), making off-diagonal blocks like `(0, 5, 7)` isotropic; primes `p == 5, 23 mod 24` are Frobenius-blind (`2027 / 2027` Tate); and the `216` pairwise-disjoint smooth `(1, 1, 3)` conjugate unions on Long's curve have cancelling primitive classes (`6 P . P' = -225 = -6 P . P`, `span = 0`).

---

## Six open collaborative challenges (join in)

See [OPEN_PROBLEMS.md](OPEN_PROBLEMS.md), [docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md](docs/FOUR_MODEL_IDEATION_AND_ACTIVE_FRONTIERS.md), [docs/MASTER_SYNTHESIS_WAVES_1_TO_5.md](docs/MASTER_SYNTHESIS_WAVES_1_TO_5.md), and [CONTRIBUTING.md](CONTRIBUTING.md) for full derivations, Wave 1 to 5 history, and PR submission instructions:

- **Track 1 (`challenges/track1_spin27_clifford_and_gfga/`):** Construct an algebraic cycle for the unbranched two-surface Clifford correspondence `Theta_a` on `(Bl_Delta(S_9^2) x B) / <(sigma_S, Q_b)>`, construct one horizontal non-`SO(16)`-invariant algebraic tensor on `B^k`, or prove a uniform Hilbert-polynomial bound `(N_m, t_m) <= (N_0, t_0)` across all-order formal jet lifts `Z_+^{(m)} - Z_-^{(m)} = Xi`.
- **Track 2 (`challenges/track2_nonsplit_eightfold_complex/`):** Extend the analytic 4-parameter virtual-rank-8 perfect complex `E (+) F[1]` of character `8 * w42_d68` on the non-split quartic-CM Weil eightfold (`Q(sqrt(2), sqrt(-3))`) to `5..8` `F`-linear period parameters (note: the codimension-4 norm Weil plane `Omega_K = N_{F/K}(W)` is now closed unconditionally across all `8` parameters via `det_K = 4352^2` and Severn's `G_34` theorem).
- **Track 3 (`challenges/track3_long_global151_smooth_liaison/`):** Construct smooth `Q(t)`-irreducible residual liaison surfaces representing the `22` `Q(t)`-rational and `151` `Q(zeta_12, cuberoot(2))(t)`-single-valued Hodge classes on Long's sextic fourfold family.
- **Track 4 (`challenges/track4_blind_inverse_orlov_mf/`):** Beat the Wave 5 `2000 / 2000` total-rank benchmarks (`r = 4, 56, 156, 60`) or construct and invert an asymmetric trivial-stabilizer `[6, 21, 56]` Fano-plane-free full-rigid `426 / 426` sextic fourfold blind.
- **Track 5 (`challenges/track5_dwork_level4_and_monic_fano/`, active frontier thread 1):** Construct multi-prime fixed-shape or symbolic `Qbar(psi)[sqrt(1 - psi^6)]` non-Koszul matrix factorizations extending the `36` newly discovered characteristic-0 `(2, 4)` special-fiber matrix factorizations across the `360` persistent size-1 `G_D`-character level-4 classes on the Dwork sextic fourfold pencil (where `Tr(Frob_p) = p^2 Legendre_p(1 - psi^6)` across `492,480` tested triples; see [docs/DWORK_FROBENIUS_LAW_AND_SPECIAL_FIBRE_MF.md](docs/DWORK_FROBENIUS_LAW_AND_SPECIAL_FIBRE_MF.md)), and formalize 55-parameter monic Fano double-cover exhaustion `Hdg^2(X_L) = q_L^* Hdg^2(W)`.
- **Track 6 (`challenges/track6_nl_divisor_and_sparse_s9_sp8/`, active frontier thread 2):** Test full Buchweitz-Flenner semiregularity of the `S_{22}` Killing-square convolution complex for `Xi` on square-class rank-8 Noether-Lefschetz divisors `D_v` (`dim Hdg^2 = 12` vs `14,400` at `E_i^16`), and construct `delta = det(T_9)`, the Nori-motivic `GSpin_9` lift, and the rational rank-16 `Spin(2, 7)` differential system `(1 - z) theta X = (A - z B) X` with horizontal `36 / 36` two-vector Clifford tensor across the `7` sparse rank-9 `S_9` pencils (see [docs/SPARSE_S9_SPIN27_LIFT_AND_CONNECTION.md](docs/SPARSE_S9_SPIN27_LIFT_AND_CONNECTION.md)).

---

## Recent 2026 work and related references

For broader context across algebraic geometry, motives, and machine-checked Lean 4 formalization in late 2026:

### Hexagon Math (`hexagonmath.org`) preprints on Hodge, Weil/Mumford fourfolds, sextic loci, and standard conjectures

- **CM abelian varieties, Milne rationality, and abelian Tate/standard conjectures:** Keerthi Madapusi, *Milne's rationality conjecture* ([hexagon:2610.00226](https://hexagonmath.org/abs/2610.00226)); James S. Milne, *On the Hodge, Tate, and standard conjectures for abelian varieties* ([hexagon:2611.00244](https://hexagonmath.org/abs/2611.00244)).
- **Closure graph and minimal open equivalences for full `HC`:** Deep Bhattacharjee and Ushashi Bhattacharya, *Dense Algebraic Loci of Hodge Classes* ([hexagon:2610.00315](https://hexagonmath.org/abs/2610.00315)).
- **Weil sixfolds, split eightfolds, and classical Mumford fourfolds:** Benjamin Severn, *Weil classes on every abelian sixfold of Weil type for `Q(sqrt(-3))`* ([hexagon:2610.00387](https://hexagonmath.org/abs/2610.00387)) and *Weil classes on abelian sixfolds of Weil type for `Q(i)` with discriminant `-3`* ([hexagon:2610.00477](https://hexagonmath.org/abs/2610.00477)); Dongzhe Zheng, *The Hodge Conjecture for Powers of Mumford's Fourfolds* ([hexagon:2612.06044](https://hexagonmath.org/abs/2612.06044)); J. Vincent Santini, *From one correspondence to all powers of a Mumford fourfold* ([hexagon:2612.11244](https://hexagonmath.org/abs/2612.11244)).
- **Sextic fourfold Hodge curves and flux landscapes:** Christopher Long, *An exact Hodge curve through the rank-415 Fermat sextic flux* ([hexagon:2612.08093](https://hexagonmath.org/abs/2612.08093)) and *Counting Hodge Classes in the Flux Landscape: A Counterexample to Conjecture 1 of Grimm and Monnee* ([hexagon:2612.02809](https://hexagonmath.org/abs/2612.02809)).
- **Semiregularity counterexamples, Segre-square `B(X)`, positive-characteristic Tate, and absolute Hodge:** Toru Tanaka, *An Ordinary Simple Rank-Four Counterexample to Weak Semiregularity on Principally Polarized Abelian Varieties* ([hexagon:2612.11309](https://hexagonmath.org/abs/2612.11309)); Floris Alderliefste, *The Lefschetz standard conjecture is equivalent to critical surjectivity on algebraic classes of the Segre square* ([hexagon:2612.04457](https://hexagonmath.org/abs/2612.04457)); Minh Khoa Pham, *The Tate Conjecture, Standard Conjecture D, and Milne's Formula for Uniruled Fourfolds, Fano Fivefolds, and Moduli Spaces* ([hexagon:2612.05009](https://hexagonmath.org/abs/2612.05009)) and *Grothendieck's Standard Conjectures, Full Tate, and Beilinson's Conjecture for Generalized Kummer Varieties* ([hexagon:2612.05279](https://hexagonmath.org/abs/2612.05279)); Dave Goel, *Deligne's Absolute Hodge Conjecture Holds for All Smooth Projective Complex Varieties* ([hexagon:2612.01812](https://hexagonmath.org/abs/2612.01812)) and *The Integral Mumford-Tate Conjecture Holds Across All Primes* ([hexagon:2612.09259](https://hexagonmath.org/abs/2612.09259)).

### OpenAI, Anthropic, and independent Lean 4 / multi-kernel ecosystems

- **OpenAI (`openai/math`):** [github.com/openai/math](https://github.com/openai/math), including Family `032` (Rational Hodge Conjecture for all CM abelian varieties via Kudla-Millson theta lifts), Family `001` (Milne's rationality conjecture), the rank-8 K3 quadratic locus construction ([Algebraic-Kuga-Satake-correspondences-and-Hodge-conjectures-on-a-K3-quadratic-locus-September-30-2026](https://github.com/openai/math/tree/main/preprints/Algebraic-Kuga-Satake-correspondences-and-Hodge-conjectures-on-a-K3-quadratic-locus-September-30-2026), one Picard-rank step below our rank-9 Weierstrass K3 family `S_9`), Families `382`, `385`, `386`, and `387` (adelic period comparison, divisorial Tate in all positive characteristics, and Synthetic Arithmetic Cohomology), as well as the October 7, 2026 `history.md` withdrawal note identifying the cusp-orientation sign error in the September split-abelian-eightfold and K3-product manuscripts.
- **Anthropic (`anthropics/formal-math` and `anthropics/crypto-notes`):** [github.com/anthropics/formal-math](https://github.com/anthropics/formal-math) and [github.com/anthropics/crypto-notes](https://github.com/anthropics/crypto-notes), covering multi-kernel machine-checked Lean 4 formalizations (including Levent Alpoge and Claude's growing-rank iterated unitary theta-lift tower architecture, which informs moving beyond fixed `O(1)` bundle and Koszul matrix-factorization rank) and the December 2026 Lean-backed research notes corpus.
- **Andrew V. Sutherland (MIT independent multi-kernel verification):** Air-gapped multi-checker Lean 4 audit logs (`leanchecker`, `lean4lean`, `con-leche`, `con-ron`, `nanoda`) at [math.mit.edu/~drew/](https://math.mit.edu/~drew/).
- **Luke Sernau (`lsernau/grh-lean`):** Micro-modular short-file Lean 4 architecture at [github.com/lsernau/grh-lean](https://github.com/lsernau/grh-lean), motivating the `<= 250`-LOC zero-import discipline in `lean_bundle/`.
- **Motives, Langlands, and cross-repository kernel linking:** [github.com/constantterm/gln](https://github.com/constantterm/gln) (`automorphyOfMotives`, `periodRings`, `p_curvature_theorem`, characteristic-0 Hironaka), Jihao Liu's geometric and function-field archive at [jihaoliu.org](https://jihaoliu.org/), and our companion 5-kernel Lean 4 repository [github.com/ProjectDXAI/math](https://github.com/ProjectDXAI/math) ([hexagon:2612.12071](https://hexagonmath.org/abs/2612.12071)).
