# Wave 3 Spin(2, 7) exact metric triangle, 98.1357% finite square-zero shears, and all-n binary-factor Lie ceiling

Date: 2027-01-01. Executable verification suite: `python3 -B challenges/track6_nl_divisor_and_sparse_s9_sp8/wave3_spin27_cone_and_shears/verify_wave3_spin27_cone_and_shears.py` (`11 / 11` pure-stdlib exact integer and rational suites plus `4 / 4` planted-fault negative controls, `0` third-party dependencies). Complete step-by-step proofs live in `challenges/track6_nl_divisor_and_sparse_s9_sp8/wave3_spin27_cone_and_shears/notes/`.

---

## 1. Scope, epistemic grades, and attributions

Following [docs/STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md](STEPBACK_REVIEW_DEAD_ENDS_AND_HYPOTHESES.md), Sharp Line 1 targets the residual split-corestriction Mumford fourfold families outside `Zheng 2612.06044` (benchmark: `D = (-11 - alpha + 7 alpha^2, -2)_F` over `F = Q(zeta_7)^+`, where neither `F(i)` nor `F(sqrt(-3))` embeds into `D`, conditional on `Santini 2612.11244` for all-powers reduction from one correspondence `[T3]`). By our Wave 2 fixed-period quiver stability theorem ([docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md](SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md), `34_stability.json`, `[T2]`/`[T3]` using Mukai's elliptic-product Fourier equivalence, `Mukai 1981`, Theorem 2.2), constructing one finite irreducible square-zero arrow system `b in Ext^1(D, D)` (`b^2 = 0`) on a polystable slope-zero hyperholomorphic direct sum `D = (+)_i D_i (x) V_i` on `E_i^{16}` with `c_1(D) = 0` and `ch_2(D) = a Z` (`a != 0, Z = Xi + L^2`) produces a slope-stable hyperholomorphic bundle that propagates `Xi` across all `7 / 7` `Spin(2, 7)` period directions (avoiding `Tanaka 2612.11309` weak-semiregularity pitfalls by working in full `Ext^*`).

Every theorem below carries an explicit `[T1]` or `[T2]` grade:

- **`[T1]`**: Exact integer, rational, or modular certificate verified deterministically in `challenges/track6_nl_divisor_and_sparse_s9_sp8/wave3_spin27_cone_and_shears/verify_01_trace.py` through `verify_11_shears.py`.
- **`[T2]`**: Complete mathematical proof for finite hyperholomorphic presentations on `E_i^{16}` with planted-fault negative controls.

---

## 2. Exact closed metric triangle for finite irreducible `b^2 = 0` systems (`[T1]`/`[T2]`)

1. **Full-Ext sum-of-squares trace inequality (`notes/TRACE_BOUND.md`, `verify_01_trace.py`, `receipts/01_trace.json`, `[T2]`):**
   - For any finite irreducible `b in Ext^1(D, D)` with `b^2 = 0` and `c_1(D) = 0` (allowing arbitrary vertex ranks, multiplicities, and non-scalar matrix loops), minimizing `||b||^2` over multiplicity bases balances `[b, -]` against `[b^natural, -]` and expresses the `Spin(7)`-color block-trace functional `ell = 7 tau_0 + 2 tau_1 + tau_3` (on the `(1, 21, 63, 35)` blocks satisfying `tau_1 + tau_2 + tau_3 = 7 tau_0`) as an exact sum of seven harmonic norms:
     $$8(7\tau_0 + 2\tau_1 + \tau_3) = \sum_{j=0}^6 \|o_j - d d' h_j\|^2 \ge 0.$$
   - Equality `ell = 0` holds if and only if the **unaveraged** character already satisfies `ch_2(D) = a Z` (`a >= 0`), in which case all seven period lowerings `N_{g_j}` kill `ch_k(D)` for every `k`. Consequently, positive tensor-product or Clifford-color orbit averaging can never repair an off-target ray into `a Z`, and no character supported on a proper common quaternionic subspace can attain equality (`9,180` mixed norm pairs verified in `01_trace.json`).
2. **Closed metric triangle and rational Gram certificates at all three extremal rays (`notes/TRIANGLE.md`, `notes/UPPER_CORNER.md`, `verify_06_triangle.py`, `verify_07_sharp.py`, `[T1]`/`[T2]`):**
   - Varying the flat metric through positive quaternionic Hermitian metrics and degenerating onto quaternionic two-planes `W` yields a continuous family of linear positivity tests on `ch_2(D)`. Three explicit rational two-plane witnesses cut out the closed triangle (`t = tau_0, u = tau_1, v = tau_3`):
     $$v \ge 0, \qquad 7t + 2u - v \ge 0, \qquad 35t - 8u - 5v \ge 0,$$
     with extremal rays `A = (2, -7, 21, 0)` (the exact target `Z`), `B = (8, 35, 21, 0)`, and `C = (1, 0, 0, 7)`.
   - The triangle is **sharp for the entire family of mixed degree-two quaternionic metric tests**:
     - At target vertex `A = (2, -7, 21, 0)`, nonnegativity holds for all unnormalized real `8 x 8` test pairs `(X, Y)` by an exact `45,568`-monomial biquadratic polynomial identity (`06_triangle.json`).
     - At vertex `C = (1, 0, 0, 7)`, an explicit rank-2 real spatial line pair realizes the ray.
     - At upper vertex `B = (8, 35, 21, 0)`, `verify_07_sharp.py` verifies an exact `14`-block rational Kneser-inclusion sum-of-squares certificate across `2,080` symmetric `64 x 64` Pauli words (`167` commuting-pair polarization orbits, `32` strict fraction-free principal minors, `12` frame terms, `0` residual in `07_sharp.json`).

---

## 3. Constructive climb of finite irreducible `b^2 = 0` quivers (`75.00% -> 88.10% -> 95.48% -> 97.7222% -> 98.1357%`, `[T1]`/`[T2]`)

| Rung | Construction on `E_i^{16}` | Quaternionic slope rank `q` | Trace ray `(tau_0, tau_1, tau_2, tau_3)` | Unaveraged null directions | Squared projection `cos^2_Z` onto `Xi + L^2` | Verifier & receipt |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Wave 2 surface ceiling | Quaternionic-surface line pairs (`PROJECTION.md`) | `q = 1` | `(3, 0, 14, 4)` | `2 / 7` | `3 / 4 = 75.000000%` | `35_projection.json` |
| Wave 2 4-cycle | 4-vertex Mukai-Poincare cycle on `E_i^2 x E_i^2` (`CYCLE.md`) | `q = 2` | `(15, -7, 77, 35)` | `3 / 7` | `1029 / 1168 = 88.099315%` | `37_cycle.json`, `38_orbit.json` |
| Wave 3 full-rank 8-cube | 256-corner sheared looped 8-cube (`rank = 10,450,944`, `1,024` edges) | `q = 8` (full complex rank `16`) | `(41, -75, 333, 29)` (`tau_3 < tau_0`) | `4 / 7` | `83167 / 87104 = 95.480116%` | `verify_02_cube.py`, `verify_03_orbit.py` |
| Wave 3 projected Riccati ODE | `n > 8` sheared product + Mukai-Poincare + pullback `V^t` (`y_* = 33 - 2 sqrt(249)`) | `q = 8` | `(46 - 2 sqrt(249), ...)` | `<= 4 / 7` | `(68437 + 351 sqrt(249)) / 75700 = 97.722175%` | `verify_09_limit.py`, `09_limit.json` |
| **Wave 3 4-step finite shears** | **4 heat-operator determinant-weighted Riccati steps (`613/100, 313/50, 27/4, 9`) separating `(JJI, JXJ, JZJ)`** | **`q = 8`** | **`(43.678186, -103.172785, 387.311013, 21.609072)`** | **`<= 4 / 7`** | **`983222021285706920004044836 / 1001900100549013650005056045 = 98.135734%`** | **`verify_11_shears.py`, `11_shears.json`** |

Key constructive details:

- **Breaking `tau_3 >= tau_0` at full rank (`notes/CUBE.md`, `02_cube.json`, `03_orbit.json`):** Tensoring `8` external copies of `{y = 0} (+) {y = 2x}` on `E_i x E_i` (with multiplicity `(3, 1)` and diagonal scalar loop `diag(1, 2, 3)` for Vandermonde irreducibility), pushing forward along `f(x, y) = (x + (I_8 + G) y, y)` (`G = C_3 + C_4 + C_5`, `G^2 = 3 I_8`), applying relative Mukai-Poincare transform, and pulling back by `R (x) 3(I_8 + G)` yields `256` connected vertices of centered complex rank `16`, `1,024` complex-rank-2 step edges, `4 / 7` unaveraged horizontal period directions, and `tau_3 / tau_0 = 29 / 41 < 1` (`cos^2_Z = 83167 / 87104`).
- **Determinant-weighted Riccati cone and 4-step heat-operator shears (`notes/LIMIT.md`, `notes/SHEARS.md`, `09_limit.json`, `11_shears.json`):** Taking `n > 8` copies of `{y = 0, 2x}`, shearing by `f(x, y) = (d x + B y, y)`, Mukai-Poincare transforming, and pulling back spatially to `8` dimensions along `V^t` realizes every centered law `(p_I = det(K_{II})^2 / Z, S_I = V pad(K_{II}^{-1}) V^t)` as a limit of finite irreducible `b^2 = 0` line quivers. This closed cone is preserved under determinant-weighted Riccati updates `S -> S(I + U S)^{-1}` weighted by `det(I + U S)^2`. Evaluating exact polynomial Gaussian moments via the 8-eigenvalue radial Dyson heat operator `exp(4 D)` across four rational shifts (`613/100, 313/50, 27/4, 9`) pushes finite `b^2 = 0` quivers strictly above `98.13573436%` (`gap = 0.01864266`). Note: `cos^2_Z` measures projection norm onto `Z`, not the count of horizontal period directions.

---

## 4. Four exact-scope structural obstructions and what remains open (`[T1]`/`[T2]`)

None of the four negative results below claims impossibility of `H1`; each closes a concrete mechanism family and pinpoints the exact structure required to escape it:

1. **Single-ray ordinary-Ext expansion and closure of all loopless/scalar-loop 8D rational conormal flags (`notes/DIRECTIONS.md`, `notes/CONORMAL.md`, `verify_04_mixed.py`, `[T2]`):**
   - *Exact scope proved:* Any finite hyperholomorphic solution of `b^2 = -o_{g(z)}` on a single rationally independent non-isotropic ray `z in C^7` (`sum z_j^2 != 0`) automatically forces all simple factors to be horizontal (`ch_2 = a Z`) and expands via formal power series `d delta + delta^2 + sum t_j o_j = 0` (`delta = d' u`) to a Zariski-open subset of `C^7` on the **exact same multiplicity spaces and undirected edges**. Applying this 7-parameter expansion to loopless (or scalar-loop) 8D rational subtorus conormal flags `O_{A_U} [x] O_{hat{A}_{U^perp}}` forces `R_v = 0` identically, collapses mixed lengths to equal-length equilateral frames, and hits the `L = 1/2` vs mean `3/8` contradiction (`107` incidences checked in `04_mixed.json`).
   - *Left open:* Non-scalar matrix loops on vertex self-`Ext^1`, extra torsion intersection labels on covers, and non-conormal higher-rank summands.
2. **All-height mod-2 parity closure of saturated real symplectic Lagrangian plane matchings (`notes/LAGRANGIAN.md`, `verify_05_lagrangian.py`, `[T1]`/`[T2]`):**
   - *Exact scope proved:* In the real 4D `J_0`-Lagrangian plane model (`Z^4`), every matched corner of a saturated unimodular pair or triangle has even squared length `p`, and any corner with `p == 2 (mod 4)` requires odd `b = (I_0 v) . w`. Reducing a fully matched triangle modulo `2` gives a 2D `F_2` Lagrangian plane containing `(1, 1, 1, 1)` and two weight-2 vectors where `(I_0 v) . w == 0 (mod 2)`, excluding closed saturated families at **all** determinants (`0` closed supports across `636` planes, `4,840` edges, `2,802` cliques through `det <= 36` in `05_lagrangian.json`, even though the relaxed linear trace equations already admit positive weights at `det <= 4`).
   - *Left open:* Unsaturated / multi-decomposition edge sums and complex/quaternionic non-Lagrangian incidences spanning all `36` symmetric Pauli directions.
3. **Zero decomposable quadratic relations at `ch_2 = a Z` (`notes/RELATIONS.md`, `verify_08_relations.py`, `[T1]`/`[T2]`):**
   - *Exact scope proved:* At any equality presentation `ch_2(D) = a Z` (`a > 0`), `D_5 = so(10)` invariance of `ch_4` (`2112 G` across `14,400` entries) forces `1/36 < rho <= 1`, caps quadratic relations among the `32` degree-1 central generators `T (+) Q` at `<= 9`, and allows **zero decomposable rank-2 quadratic relations** `(x, eta) ^ (y, zeta)`. By contrast, any common invertible graph coordinate transform of `8` independent 2-state binary factors retains `>= 32` decomposable quadratic relations (`08_relations.json`).
   - *Left open:* Spatial projections from higher dimension (`n > 8 -> 8`, used in `09_limit` and `11_shears` to destroy the two independent per-bit linear forms) and non-binary factor geometries.
4. **All-`n` quaternionic 4-direction ceiling for products of binary factors (`notes/BINARY.md`, `verify_10_binary.py`, `[T1]`/`[T2]`):**
   - *Exact scope proved:* For **any** number `n` of 2-state binary factors, **any** skew-Hermitian quaternionic `n x n` shear matrix `K` (including singular principal blocks by polynomial continuation and positive bit weights `prod_{i in I} c_i`), and **any** quaternionic `8 x n` spatial projection `V`, the weighted centered Schur-complement character `Y = -E_w[Lambda^2 M_I]` (`w_I = det_C K_{II}`, `S_I = V pad(K_{II}^{-1}) V^*`) satisfies an exact hypercube vertex-and-square Laplacian sum-of-squares identity:
     $$\sum_I w_I Q(A_I) = \sum_I w_I \|A_I - (L h)_I\|^2 + 2 \sum_{\text{squares}} W_{I;jl}(\Delta_{jl} h)^2 \ge 0.$$
     Zero test on a Clifford generator forces additive bit potential `Delta_{jl} h = 0` and lifts the null Clifford operators into a product of **11-dimensional** single-bit quaternionic graph-stabilizer Lie algebras (`1 + 3 + 3 + 4 = 11`). Because `5` orthonormal Clifford axes generate a **15-dimensional simple Lie algebra** (`so(6) ~= su(4)`), no subalgebra of a product of `11`-D algebras can surject onto it. Therefore every nonzero binary-factor Schur-complement law (`n` arbitrary) has **at most `4 / 7` horizontal period directions** and strictly positive `ell(Y) > 0` (`10_binary.json`).
   - *Concrete non-binary structures left open:*
     1. **Irreducible multi-coordinate base factors with local graph-stabilizer dimension `>= 15`** (for example, coupled `m >= 2` quaternionic-coordinate factors whose graph stabilizer `R (+) u^*(2m)` or `sp(2m)` has dimension `>= 15`, or `>= 3`-sheeted non-square quiver faces where `Delta_{\text{face}} h = 0` does not split into 1-bit blocks).
     2. **Non-flat rank-`>= 2` hyperholomorphic bundle summands `D_i`** (such as Mukai-transformed higher-rank bundles or Atiyah extensions whose endomorphism curvature breaks the rank-1 scalar Schur-complement update `S_{I+j} - S_I = r_{Ij} k^{-1} r_{Ij}^*`).
     3. **Non-quiver routes in `H1`:** 4-fold complete-intersection singular-divisor Gysin slices `X_4 subset B` and direct `T_9` Kuga-Satake / O'Grady-10 similarities (`Artsemyeu 2612.13168`, `OpenAI Sept 30`).
