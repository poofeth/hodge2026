# Step-back multi-model audit, what to disregard, exact-scope dead ends, and current hypotheses

Date: 2026-12-31. Reviewers: cold independent audits by `GPT-6.3 Astra` (`xhigh`) and `Claude Opus 5.6` (`max`), adjudicated in a cold Stage 2 meta-assessment by `Gemini 4 Neon (XHigh)` with an independent `20 / 20` executable check suite (`python3 -B verifiers/verify_stepback_truth_and_reflections.py`).

This document gives external mathematicians and coding agents an honest map of `hodge2026`:

1. Our **4-tier epistemic claim grading** (`[T1]` to `[T4]`).
2. **What survived cold review** as genuinely novel and load-bearing.
3. **What to disregard** (targets already solved in prior literature, retired duplicate formulations, and retracted overclaims).
4. **Exact-scope dead ends and ruled-out mechanisms** (precise obstructions proved in code or paper, paired with the exact adjacent structure each negative test left open so nobody re-runs closed loops).
5. **Current working hypotheses (`H1` to `H4`)** driving our active Wave 2 full-court-press research threads.

---

## 1. Epistemic claim tiers used across `hodge2026`

Every headline statement in `README.md` and `OPEN_PROBLEMS.md` carries one of four explicit grades:

- **`[T1: Kernel-checked finite algebra/combinatorics]`**: Finite-field, integer-lattice, Clifford-algebra, Weyl-character, or graded polynomial identities verified in zero-import Lean `4.37.1` (`lean_bundle/`, `0` axioms) or exact rational/integer Python and C++20 scripts. Note: `lean_bundle/` contains `0` imports and therefore defines no schemes, sheaves, cohomology groups, Hodge structures, or Chow groups; it certifies the finite algebraic and combinatorial skeletons only.
- **`[T2: Proved and multi-model refereed]`**: Complete mathematical proofs audited across at least two independent frontier models (`Astra`, `Opus 5.6`, `Neon XHigh`) with zero unproved bridges and matching symbolic/numerical positive and negative controls.
- **`[T3: Conditional on cited 2026 preprints]`**: Reductions or propagation statements that rely on theorems from recent external preprints (such as `Zheng 2612.04681 / 2612.05395 / 2612.06044`, `Santini 2612.11244`, `Severn 2610.00387v2`, `Long 2612.12762 / 2612.12766 / 2612.13330`, `Artsemyeu 2612.13168`, or `OpenAI Sept 30 rank-8 K3 locus`).
- **`[T4: Exploratory program with finite controls]`**: Proposed geometric or motivic constructions whose finite sanity checks pass, while at least one analytic, cohomological, or Generalized Hodge Conjecture step remains unproved.

---

## 2. What survived review as genuinely novel and interesting

1. **Residual `Spin(2, 7)` Mumford fourfold families strictly outside `Zheng 2612.06044` (`[T2]` arithmetic realization, `[T3]` all-powers reduction):**
   - `Zheng 2612.06044` settles powers of Mumford fourfolds only when `F(i)` or `F(sqrt(-3))` embeds into the quaternion division algebra `D`.
   - In `verifiers/verify_stepback_truth_and_reflections.py` (Test 1), we construct `F = Q(zeta_7)^+` (`x^3 + x^2 - 2x - 1 = 0`, `disc = 49`) and `D = (-11 - alpha + 7 alpha^2, -2)_F`: `D` has signature `(2, 1)`, ramifies at `{inf_1, inf_2, P_1, P_2}` above `p = 13`, has split corestriction `Cor_{F/Q}(D) ~= M_8(Q)`, embeds **neither** `F(i)` nor `F(sqrt(-3))`, and satisfies an exact Hasse-Minkowski rational isometry `(Res_{F/Q}(D^0), -Tr(Nrd_D)) ~= V_9 = U (+) U (+) <-1>^5` (`0` local Hasse mismatches vs mismatch `[13, 29]` on a non-split negative control). Infinitely many such residual families exist (`1 / 12` prime density over `Q(zeta_7)^+`, `1 / 6` over non-Galois `S_3` cubic `x^3 - 4x - 1`).
   - Our repaired Weierstrass orientation square class `w^2 = a_3 f_0 Disc / Res^3`, `D_{11}` rank-6 symplectic Clifford dimension floor (`dim A >= 64` without level structure), global level-3 and mod-2 quaternionic-cocycle 16D abelian schemes, and repaired Hilbert-component Krull-intersection `GFGA` equivalence all apply directly to these open residual families.
2. **Smooth locally free simple vector bundles on the rank-8 Noether-Lefschetz divisor with nilpotence-index-8 normal obstruction and the `q = 1` (`543` inside `1,046`) `Spin(9)` design rule (`[T2]`/`[T3]`):**
   - Applying the Mukai Fourier transform `G = Phi_P(E (x) L^j)` (`j > a`) to point-modified sheaves removes all isolated singularities and produces smooth locally free simple vector bundles `G` on the 16D abelian variety `X` with `ch_2(G) = m j^12 Xi + (...) L^2`, `dim Ext^2(G, G) = 2,340 M`, and full Atiyah-trace rank `916,204` (`challenges/track6_nl_divisor_and_sparse_s9_sp8/verify_normal_nilpotence8_and_period_rigidity.py`).
   - On the 6D rank-8 divisor, the central normal obstruction `o in Ext^2(G, G)` generates `C[o] / (o^8)` (`o^7 != 0`, `o^8 = 0`), detected using a single copy of `X` (`N^7(8 e D^7) = 8 * 7! * 4^7 e^8 = 26,635,508,121,600 e^8 != 0`) with exact `B_4 -> D_4` branching rank string `916,204 -> 758,947 -> 445,610 -> 173,517 -> 43,116 -> 6,479 -> 490 -> 1`.
   - Slicing the Atiyah trace by Hodge bidegree reveals that `q = 0` (`H^{0,2}`, `120`-D) has **zero** `D_4` vs `B_4` gap (`120` vs `120`), whereas `q = 1` (`H^{1,3}`, `8,960`-D) is the first separating slice (`D_4 = 1,046` vs `B_4 = 543`, gap `503`, saturated already on `X x X^4` at `h = 4` and nonzero on `X x X` at `h = 1`). Strategically, any bundle or derived complex that propagates `Xi` off the rank-8 divisor must keep its `q = 1` Atiyah trace inside the `543`-D `Spin(9)` subspace.
3. **Sharp degree-6 reflection-Fano transfer (`-K_W = O_W(7 - d)`) closing `F_oct` (`1,751 / 1,751`), Long's `F_t` (`983 / 983` over `C`), and a `107`-D non-Dwork 3-reflection sextic family (`[T2]`):**
   - When a smooth degree-`d` hypersurface `X subset P^5` admits a reflection `tau` whose fixed hyperplane misses the isolation vertex, `W = X / tau subset P(1^5, 2)` has `-K_W = O_W(7 - d)`, which is ample if and only if `d <= 6` (`d = 6` is the sharp Fano ceiling). Since smooth Fano fourfolds have `H^{4,0}(W) = 0`, `CH_0(W)_Q = Q` (`Bloch-Srinivas` / `Conte-Murre`) makes all `H^{2,2}(W, Q)` algebraic and transfers `q^* H^{2,2}(W, Q) = H^{2,2}(X, Q)^{tau = +1}`.
   - On `F_oct`, `3` octahedral edge reflections per coordinate pair (`9` total over `Q(i, sqrt(2))`) drive the reflection-immune residual in `R(F_oct)_12` to **`0 / 1,751`**, giving a short direct reflection proof for `100%` of its `1,367` Hodge classes without passing through the degree-24 Fermat cover (`Barez 2612.02750`).
   - On Long's sextic family `F_t`, admissible reflections settle **`1,744 / 1,751`** directions on every smooth fiber; the `7`-D residual splits into `5` dims in `H^{1,1}(Z_1) (x) H^{1,1}(Z_2)` (algebraic via Shioda-Katsura join divisors) plus `2` dims killed at first order by `dF_t / dt`, settling all `983 / 983` generic Hodge classes over `C` (leaving only explicit low-degree `Q(t)`-irreducible surface equations open in Track 3).
   - Across general sextics invariant under `3` commuting reflections, `116 - 9 = 107` projective moduli parameters remain (far outside Fermat and Dwork), with `1,400 / 1,751` degree-12 directions settled automatically.
4. **Blind inverse Orlov matrix-factorization reconstruction and the characteristic-0 Pfaffian colon law (`[T1]`/`[T2]`):**
   - Zero overlap exists in the 439-preprint 2026 corpus for our characteristic-0 identity `5^6 P^2 == -896 det(Hess F) mod Jac(F)` with `(Jac(F) :_S P) = Pf_4(M)` (codimension `182`) or our blind finite-field Macaulay-colon / Witt / inverse-catalecticant `C_{3,3}(F)^{-1}` / `36 x 36` adjoint `M_F` solvers (`2000 / 2000` across Wave 5 rungs including `ker(H_P) = {0}` Fano-free sextics).
5. **Unconditional mixed-product `RHC` across all `7` rank-9 `SO(2, 7)` K3 pencils (`[T2]`/`[T3]`):**
   - Riemann-Hurwitz orbifold area inequalities (`47/120, 17/48, 25/72, 7/18, 43/126, 67/180, 25/72`) and oriented order-24 spin angles (`{3,6,8,9}/24` vs `{1,5,7,11}/24` separating Rows 3 and 7) prove that the normalized parameter `z` is uniquely recovered from any open period arc (`H = Gamma`, degree `b = 1`), establishing the Rational Hodge Conjecture on every finite mixed product of general K3 fibers across all `7` families without requiring joint algebraic independence of parameters.
6. **Non-split quartic-CM eightfold `17`-adic and spherical third-moment obstructions, 6-step monic Fano cover proof (`d = 2, 3`), and pure `(2, 4)` / `(1, 2, 4, 5)` Dwork determinantal MFs (`[T2]`):**
   - Confirmed sound after tightening the Track 2 bundle scope (see Section 3) and crediting prior art on Dwork existence.

---

## 3. What to disregard (prior-art overlaps, retired targets, and retracted overclaims)

External contributors and automated agents should **disregard** the items below as open problems or novel claims:

| Item to disregard | Why to disregard it | What replaces it in `hodge2026` |
| :--- | :--- | :--- |
| **Generic Dwork off-`V_0` existence and the "missing 360 generic Dwork cycles"** | `Chatzistamatiou 2008` (`arXiv:0804.2472`, Lemma 2.2 & Thm 2.3) already proved every smooth Dwork fiber algebraic outside the 5D `G_D`-invariant block `V_0`; `Zheng 2612.04681` (Thm 24.1) covers very general fibers and products; and `lelong_ridge` (`rStation #163`, Dec 17/25, 2026) gave explicit mixed-degree CIs spanning all `360 + 720 + 90 = 1,170` persistent classes and the `u^2 = 1 - psi^6` character. | Attack the **5D `G_D`-invariant level-4 block `V_0` at `4 + 1` special rank-jump fibers** (such as Guillera's `psi = 5/3`, `Long 2612.12762`), which none of those theorems touch. |
| **Mumford fourfolds where `F(i)` or `F(sqrt(-3))` embeds into `D`** | Already solved on all powers by `Zheng 2612.06044` (Dec 22, 2026), building on `Santini 2612.11244` / `Bhattacharjee-Mandal-Bhattacharya`. | Restrict Sharp Line 1 strictly to **residual split-corestriction families** where neither `F(i)` nor `F(sqrt(-3))` embeds (benchmark: `D = (-11 - alpha + 7 alpha^2, -2)_F` over `Q(zeta_7)^+`). |
| **All-powers `RHC` on very general single fibers of the 7 sparse `S_9` pencils as a new theorem** | Smooth toric compactifications of 1-relation sparse systems are already covered by `Zheng 2612.05395` (Thm 11.1) and `2612.04681 / 2612.07734`. | Treat the 7 Weierstrass pencils as explicit worked `SO(2, 7)` models for our period-germ mixed-product theorem and `Spin(2, 7)` connection tests. |
| **Weak Buchweitz-Flenner semiregularity on abelian varieties** | Falsified by `Tanaka 2612.11309` (Dec 29, 2026), which constructs ordinary simple rank-4 vector bundle counterexamples for every `g >= 3`. | Work strictly with the **full Atiyah-trace map** (`sigma^2` across all `H^{q,q+2}`, specifically the `q = 1` `543`-D `B_4` gate). |
| **Split Eisenstein `(4, 4)` Weil eightfolds and `G_34` norm plane** | Settled by `Severn 2610.00387v2` (plus `Schoen` compensation on our codimension-4 norm locus `det_K = 4352^2`). | Focus Track 2 strictly on the **non-split quartic-CM class `w_{42}`** across `5..8` `F`-linear parameters. |
| **Unirationalizing `W_6 subset P(1^5, 2)` or testing unirationality via `F_p` point counts** | `W_6` is a smooth index-1 degree-3 Fano fourfold (triple cover of `P^4` branched along a degree-12 surface, `h^{3,1} = 156`). Its unirationality is open in algebraic geometry and untestable by finite-field point counts, and `e = 1` weighted lines (`dim 2`) fail to cover `W_6`. | Use **`e = 2` weighted conics** (`dim T = 3`, square `12 x 12` system through a general point) for Conte-Murre uniruled cycle extraction `P^1 x T -> W_6` without unirationality. |
| **"Noetherian stabilization of descending constructible images" in Wave 5 `GFGA`** | False as stated (`A^1 \ {1, ..., j}` is a descending chain of constructible sets with non-empty terms and empty intersection). | Replaced by **finite union of bounded-degree relative Hilbert-scheme components + Krull intersection (`cap m^k = 0`)** in a regular local domain (proving rational existence up to fixed multiples). |
| **Overclaim that "all unstable rank-8 vector bundles are excluded" on Track 2, or that the special-plane Dwork sextic is irreducible** | The `17`-adic valuation filtration excludes semistable sheaves and filtrations with line, projectively flat, or `theta`-linear pieces, leaving general unstable filtrations with rank `>= 2` non-flat pieces open. And the Dwork special-plane sextic factors over `Q` into `(27 y^3 + 810 y^2 + 14211 y - 4096)(y^3 - 3837 y^2 + 4257984 y - 262144)` (`>= 54` planes at `p = 109`). | Corrected in `OPEN_PROBLEMS.md` and `docs/DWORK_FROBENIUS_LAW_AND_SPECIAL_FIBRE_MF.md`. |
| **Raw Lean theorem-count optimization in `lean_bundle/`** | `lean_bundle/` has `0` imports (`0` geometric definitions), and `366` of its `1,690` declarations are bare arithmetic facts or reproved Mathlib basics. | Score Lean contributions strictly by whether they certify load-bearing finite algebraic steps (or add a Mathlib-backed `lean_mathlib/` bridge), never by declaration count. |

---

## 4. Exact-scope dead ends and ruled-out mechanisms (do not re-run)

Following constructive frontier math discipline, no narrow failure below is packaged as an impossibility claim on the Hodge Conjecture. Every row records **(a) exact mechanism ruled out**, **(b) exact proof/verifier**, and **(c) adjacent structure left open**:

1. **13D `PSp_8` spin Kummer carrier `Y` for curve descent (`[T4]` parked):**
   - *Exact dead end:* Even if nonstandard-stratum Fourier-Deligne cleanness and algebraic Davenport-Hasse switches were completed on `Y` (`dim Y = 13`), `N^6 H^{13}(Y, Q)` already equals curve-correspondence images `H^1(C)(-6)` (via resolution + Weak Lefschetz + Poincare reducibility). Proving geometric coniveau `6` from Hodge level `1` on a 13-fold is an open instance of the Generalized Hodge Conjecture `GHC(6, 13, Y)`.
   - *Left open:* Direct weight-1 / codimension-2 constructions on `B`, 4-fold complete-intersection slices `X_4 subset B`, `q = 1` `B_4`-compatible sheaves, and direct `T_9` Kuga-Satake/O'Grady similarities.
2. **Saturated `X^{90}` (`916,204`-rank) Buchweitz-Flenner bundles as a constructive path to `Xi`:**
   - *Exact dead end:* Engineering a simple bundle `G` on `X` (`t in D_v`) whose second Atiyah trace surjects onto the `916,204`-D `Spin(8)` joint kernel guarantees a `758,947`-D normal obstruction (`o^7 != 0`) blocking horizontal deformation into the 7th `Spin(2, 7)` parameter.
   - *Left open:* Small-`Ext^2` bundles, twisted sheaves, or two-term complexes whose `q = 1` (`H^{1,3}`) Atiyah trace lands inside the `543`-D `Spin(9)` (`B_4`) subspace (`q = 0` has `120 = 120`, zero obstruction!).
3. **Single-moving-scalar-branch parabolic curve families on `P^1_t` for the 16D `Spin(2, 7)` local system:**
   - *Exact dead end:* For any finite local system `P` on `P^1_t` with arbitrary fixed punctures twisted by one moving scalar character at `t = s` (even after finite base pullback when defined on the `s`-line), the parabolic Hermitian cup-pairing changes sign at most once after a single eigenvalue-circle cut, violating the spin weight signs on all `7` sparse `S_9` rows with positive Riemann-Hurwitz ramification excess `17/48, 5/18, 11/36, 25/72 > 0` (`verify_normal_nilpotence8_and_period_rigidity.py`).
   - *Left open:* Curve families with `>= 2` moving branch points, moving non-scalar inertia, or higher-dimensional Prym/Fano correspondences.
4. **Antisymmetric pairing contractions of `Zheng 2612.04681`'s `Lambda^5 V_0` determinant cycle into `V_0`:**
   - *Exact dead end:* On the 5D `G_D`-invariant `SO(5)` Dwork block `V_0`, full antisymmetry of `Lambda^5 V_0` identically zeroes out every self-pairing contraction to a 1D vector in `V_0`, and every coordinate reflection fixes `x_0^2 ... x_5^2` (`verify_stepback_truth_and_reflections.py` Test 3B).
   - *Left open:* Direct algebraic surfaces or low-rank graded matrix factorizations at special `4 + 1` Hodge-jump fibers such as Guillera's `psi = 5/3` (`SO(5) -> SO(4)` over `Q(sqrt(19))`).
5. **Inert-prime `F_p` matrix-factorization searches on Dwork rank-1 blocks (`708 / 1,368` smooth fibers):**
   - *Exact dead end:* Whenever `Legendre_p(1 - psi^6) = -1`, `Tr(Frob_p) = -p^2` on all `360` rank-1 persistent Dwork blocks, so zero `F_p`-rational cycles or `F_p`-defined matrix factorizations can project onto them.
   - *Left open:* Searches restricted to split fibers (`1 - psi^6` a nonzero square mod `p`) or over `F_{p^2}`.
6. **Length `c >= 4` Koszul matrix factorizations and single-coordinate sections `x_i = t x_j` for Aoki-Shioda Dwork blocks:**
   - *Exact dead end:* 6-fold Kapustin-Li supertraces vanish identically on length `c >= 4` Koszul factorizations (`Cl_8` parity trace = `0`), and `X_1 cap {x_0 = x_1}` (216 nodes, defect `12`) carries only `(0, 1, 3, 4)` defect characters, missing `(1, 1, 3, 4, 4, 5)` and `(1, 2, 2, 3, 5, 5)`.
   - *Left open:* Two-pair weighted quotients `P(2, 2, 2, 2, 1, 1)` and non-Koszul rank-6/8 matrix factorizations.
7. **Earlier Waves 1 to 5 narrow mechanisms (`eval_track1..4`):**
   - Unbranched / unleveled 16D K3 correspondences (`D_{11}` forces `dim >= 64` without level-2/3 structure); compact hyperkahler K3 sheaf moduli maps `B -> M_{2m}(S_9)` with `2m < 32` (Verbitsky `alpha^{m+1} = 0`); separately moving subtori (`<= 4` of `7` parameters); smooth odd-`b` codimension-2 subvarieties `a L^[2] + b Xi` on `B` (`2310 | b`, forcing `dim Sing >= 10` for odd `b`); `64,824` finite Hurwitz quotients and `(1, d)` `C_1 x C_2` double covers; rank `<= 7` and slope-semistable rank-8 bundles on non-split quartic-CM eightfolds; and pairwise-disjoint `(1, 1, 3)` conjugate unions on Long's curve (`span = 0`).

---

## 5. Current working hypotheses (`H1` to `H4`: active full-court-press frontier)

Our live research threads and open repository challenges are focused on four explicit, falsifiable hypotheses:

### Hypothesis `H1` (`Spin(9)` `q = 1` filtered complexes, 4-fold Gysin slices `X_4 subset B`, and `T_9` similarities for residual `Spin(2, 7)` `Xi`)

- **Statement:** For the open residual split-corestriction Mumford fourfold locus (benchmark: `D = (-11 - alpha + 7 alpha^2, -2)_F` over `F = Q(zeta_7)^+`, outside `Zheng 2612.06044`), `Xi in H^{2,2}(B, Q)` can be constructed or propagated across all `7` parameters via one of three concrete lower-dimensional mechanisms (bypassing 13D carriers and `X^{90}`):
  1. **All-orders Yoneda `b^2 = -o_A` / fixed-fiber zero-RHS `b^2 = 0` irreducible hyperholomorphic quivers (`5 / 7` unramified period directions + `6` moving rank-448 slope-stable bundles achieved; `3 / 4` quaternionic-surface norm ceiling isolated):** In Wave 2 (`docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md`), we proved the unconditional full-trace identity `sigma_q(o_A x) = N_A sigma_{q+1}(x)` on arbitrary `Ext^*`, the all-orders Yoneda lifting criterion `b^2 = -o_A`, the 3-equation conic-pencil Hyperbolic Ax-Lindemann `7 / 7` reduction, and the **fixed-period zero-RHS stability theorem**: on a direct sum `D = (+)_i D_i (x) V_i` of pairwise nonisomorphic slope-0 stable hyperholomorphic bundles on the marked Gaussian sixteenfold with `c_1(D) = 0, ch_2(D) = a(Xi + L^2)` (`a != 0`), finding **one irreducible arrow system `b in Ext^1(D, D)` with `b^2 = 0`** deforms `D` to a slope-stable hyperholomorphic bundle that propagates `Xi` across all `7 / 7` `Spin(2, 7)` period directions (`34_stability.json`). Pure rank-2 quaternionic-surface line pairs reach an exact maximum of `5760 / 7680 = 3 / 4` of `||Xi + L^2||^2` via an explicit `392`-frame irreducible `b^2 = 0` bundle (`35_projection.json`), isolating higher-rank (`rank >= 2` or Mukai-transformed subtorus) stable hyperholomorphic summands reaching the `21`-dimensional degree-1 `-8` eigenspace (alongside directional single-ray `E_8` / Gaussian `Q(i)` flags) as the exact algebraic target.
  2. **4-fold complete-intersection singular-divisor Gysin slice (`i : X_4 subset B`):** By Weak Lefschetz, `H^4(B, Q)` injects into `H^4(X_4, Q)` on a smooth complete intersection of `12` ample divisors; `Xi` is algebraic if and only if a singular divisor `D_sing subset X_4` carries a resolution divisor pairing nontrivially with the primitive projection of `Xi|_{X_4}` (where the rank-2,700 defect-1 determinant already moves across `5 / 7` spin directions on `X_4`).
  3. **Direct `T_9` Kuga-Satake / O'Grady-10 similarity bridge:** Extending multiplier-2 or multiplier-3 K3 Hodge similarities from singular O'Grady tenfolds (`Artsemyeu 2612.13168`, rank up to `15`) or quadratic K3 loci (`OpenAI Sept 30` rank-8 locus) directly to `T_9 = U^2 (+) D_4(-1) (+) <-2>`.
- **Falsifiable test:** `challenges/track1_spin27_clifford_and_gfga/eval_track1_spin27.py`, `challenges/track6_nl_divisor_and_sparse_s9_sp8/verify_normal_nilpotence8_and_period_rigidity.py`, and `challenges/track6_nl_divisor_and_sparse_s9_sp8/verify_spin27_fiveplane_subtorus_bundle.py`.

### Hypothesis `H2` (Algebraicity of the 1D Hodge jump inside the 5D `G_D`-invariant Dwork level-4 block `V_0` at Guillera's `psi = 5/3` and `4 + 1` fibers)

- **Statement:** On the Dwork sextic fourfold pencil `F_psi = sum x_i^6 - 6 psi x_0...x_5`, at special fibers where the 5D `G_D`-invariant `SO(5)` Picard-Fuchs local system `V_0` splits `4 + 1` (specifically Guillera's Ramanujan-type fiber `psi = 5/3` where `V_0` splits off a 4D piece over `Q(sqrt(19))` as analyzed in `Long 2612.12762`, and adjacent `SO(5) -> SO(4)` / `SO(3) x SO(2)` rank-jump fibers), there exists an explicit algebraic surface or rank-4/6/8 graded matrix factorization on `X_psi` whose `G_D`-symmetrized Griffiths residue projects nontrivially onto `x_0^2 x_1^2 x_2^2 x_3^2 x_4^2 x_5^2 in R(F_psi)_12`.
- **Why this is the exact open Dwork frontier:** Every smooth fiber off `V_0` is already settled (`Chatzistamatiou 2008`), and `Lambda^5 V_0` determinant contractions into `V_0` vanish identically by antisymmetry.
- **Falsifiable test:** Nonzero `G_D`-averaged residue coefficient on `x_0^2...x_5^2 mod Jac(F_psi)_12` from a verified `A B = B A = F_psi I_r` witness at `psi = 5/3` across split primes `p == 1 mod 6` (`Legendre_p(19) = +1`) and over `Q(sqrt(19))`.

### Hypothesis `H3` (Effective `e = 2` weighted-conic Conte-Murre extraction on `W_6 subset P(1^5, 2)` and coupled two-class non-symmetric level-4 sextic deformations)

- **Statement:**
  1. On smooth non-Fermat, non-Dwork 3-reflection sextic fourfolds (`107` moduli parameters, `1,400 / 1,751` directions reflection-settled), the `3`-dimensional family `T` of `e = 2` weighted conics on `W_6 = X / tau subset P(1^5, 2)` (`12 x 12` square incidence through a general point) yields an effective cycle correspondence `q^* f_* : CH^1(T)_Q (+) CH^2(T)_Q -> H^{2,2}(X, Q)^{tau = +1}` producing explicit algebraic surfaces without assuming unirationality of `W_6`.
  2. Beyond reflection-symmetric families, a coupled linear combination `c_1 gamma_1 + c_2 gamma_2` of two non-symmetric primitive Koszul surface classes (`285..364` individual moduli parameters inside `426`) admits unobstructed second- and third-order deformations along directions in `ker(cdot (c_1 P_1 + c_2 P_2)) \ (T_{Z_1} + T_{Z_2})` via coupled rank-8/12 non-Koszul matrix factorizations.
- **Falsifiable test:** Explicit incidence equation of `T` on a non-Dwork 3-reflection sextic over `F_p` / `Q` spanning the reflection-even `H^{2,2}` block, and non-zero order-2/3 coupled MF lift outside `T_{Z_1} + T_{Z_2}`.

### Hypothesis `H4` (Asymmetric trivial-automorphism `[6, 21, 56]` full-rigid `426 / 426` blind MF inversion and 5-to-8 parameter non-split quartic-CM complexes)

- **Statement:**
  1. Smooth sextic fourfolds over `F_p` exist with full catalecticants `[6, 21, 56]`, zero `F_p`-planes (`F_2(F_p) = 0`), full rigid `rank(H_P) = 426 / 426` (`ker(H_P) = {0}`), and trivial finite projective automorphism group `Aut(F) = {1}`, and coupled Hessian-pencil / higher-syzygy linkage recovers `A B = B A = F I_{2r}` blind from `(F, P_target)`.
  2. On the non-split `Q(sqrt(2), sqrt(-3))` quartic-CM Weil eightfold (`h = (1, 1, -1, -68)`), two-term non-bundle derived complexes `E (+) F[1]` (or unstable rank-8 filtrations with rank-`>= 2` non-flat graded pieces outside the `17`-adic obstruction) extend `8 * w42_d68` from `4` to `5..8` `F`-linear period parameters.
- **Falsifiable test:** `challenges/track4_blind_inverse_orlov_mf/eval_blind_mf.py`, `challenges/track2_nonsplit_eightfold_complex/eval_track2_eightfold.py`, and `challenges/track2_nonsplit_eightfold_complex/verify_wave2_nonsplit_and_multibranch.py` (see [docs/WAVE2_NONSPLIT_EIGHTFOLD_AND_MULTIBRANCH_SPIN27.md](WAVE2_NONSPLIT_EIGHTFOLD_AND_MULTIBRANCH_SPIN27.md), which closes zero-`c_1` / negative-norm-slope unstable filtrations and all coupled 2-term semi-homogeneous / Postnikov complexes extending off `M_4`, narrowing `H4b` to `m >= 3`-term Massey-coupled complexes and nonzero-`H`-slope `2+6`/`3+5`/`4+4` bundles, while establishing unequal-exponent 2-branch local compatibility on `z = 1 - (s^6 - 2)^2`).
