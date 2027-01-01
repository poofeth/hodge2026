# Wave 2h Thread 5h: plane-free quadric-surface sextic with blind recovery, and `psi = 5/3` closures

Thread `w2h_t5h` of `poofeth/hodge2026`. Pure projective hypersurface geometry in `P^5`, no elliptic curves.

Epistemic tags:

- `[T1]` exact certificate over finite-field or rational arithmetic, reproduced by `verify_wave2h_t5h.py`.
- `[T2]` computational result audited with positive and planted-fault controls.
- `[T3]` exact open boundary.
- `[T4]` roadmap note.

## 0. Summary

| Item | Result | Tag |
| --- | --- | --- |
| Seed builder `build_guaranteed_426.cpp` | fails (no witness; 0 survivors at step 13); its schedule cannot reach `nb_rk = 426` | `[T1]` |
| New deterministic builder `src/build426.cpp` | smooth witness with `h_Z = 461`, `nb_rk = 419`, `e_proj = 7` | `[T1]` |
| Smoothness of `X = V(F)` | `R(F)_25 = 0` | `[T1]` |
| Plane-freeness over `F_13`-bar | `F_2(X) = empty`, via hyperplane sections with no lines (5 independent hyperplanes) | `[T1]` |
| Rigidity | `rank(H_P) = 419 / 426`, computed two independent ways; **not** rigid | `[T1]` |
| Matrix factorizations | 12 / 12 orbits: exact division, `4x4` Koszul `AB = BA = F I_4`, `12x12` Weil restriction `AB = BA = F I_12` | `[T1]` |
| Kapustin-Li class | `STr((dQ)^6) = 8 det Jac` mod 13; residue identity for all 12 orbits | `[T1]` |
| Blind recovery from `(F, P_target)` | 11 `F_13`-orbits + 1 `F_{13^3}`-orbit, exact weights, plain and dense `GL_6(F_13)` scramble | `[T1]`, `[T2]` |
| Planted faults | non-algebraic `P`, corrupted MF entries, planted `F_13`-plane, planted `F_{13^3}`-plane orbit: all rejected | `[T2]` |
| Rigid `426 / 426` plane-free quadric-surface witness | open; precise obstruction recorded | `[T3]` |
| Task 2: `C_5` `(2,1,1)` mod 61 | 0 solutions at `psi = 5/3`; planted controls recovered | `[T1]`, `[T2]` |
| Task 2: sign-twisted `D_5` `Pf_6` mod 331 | 0 solutions at `psi = 5/3`; planted controls recovered | `[T1]`, `[T2]` |
| Task 3: quadratic-linear `4x4` MFs at `psi = 5/3` | degree lemmas; no `C_5`- or `D_5`-stable `(1,1,2)` surface on `X_{5/3}` in any characteristic outside `{2,3,5}` | `[T1]`, `[T2]` |

## 1. Deliverables

- `verify_wave2h_t5h.py`: standalone verifier. Compiles every source with `c++ -std=c++20 -O3 -pthread` into `.build_cache/` on demand, runs all certificates and controls, writes `receipts/wave2h_t5h_receipt.json`, exits 0 iff all checks pass. Modes: default, `--full`, `--quick`; `--threads N`, `--cxx`, `--only task1|task2|task3`.
- `receipts/wave2h_t5h_receipt.json`: machine-readable results with SHA-256 digests of every source and of the witness.
- Sources (portable C++20, `std::thread` only, no platform intrinsics):
  - `src/ff13.hpp` field arithmetic for `F_13`, `F_{13^2} = F_13[u]/(u^2 - 2)`, `F_{13^3} = F_13[t]/(t^3 - 2)`, monomial indexing in the seed order.
  - `src/quadsurf.hpp` split `(1,1,2)` quadric surfaces, `h_Z`, joint normal-bundle rank `nb_rk`, incidence helpers.
  - `src/jacring.hpp` Jacobian ring `R(F)` in degrees 0 to 25.
  - `src/kl426.hpp` exact division, `4x4` Koszul MF, `12x12` Weil restriction, `det Jac`, supertrace, residue functional.
  - `src/build426.cpp` deterministic witness builder.
  - `src/verify426.cpp` independent witness verifier and blind-input generator.
  - `src/fano2_f4.cpp` F4 unit-ideal certificates for planes (`--mode planes`) and for lines on a hyperplane section (`--mode section-lines`).
  - `src/blind426.cpp`, `src/recover426.hpp`, `src/blindline.hpp` blind solver.
  - `src/f2_psi53_certs.cpp` Task 2; `src/t3_psi53_qlmf.cpp` and `tools/t3_psi53_exact.py` Task 3.
- `data/witness_planefree_p13.json` frozen witness (SHA-256 `c283ea38389932a5652308ffe20d280f4673c90cfaacef5c96898eaab13c5a78`). `data/candidates/` holds two further smooth witnesses with `nb_rk = 417`.
- `notes/task2_notes.md`, `notes/task3_notes.md`: detailed notes for Tasks 2 and 3.

## 2. Task 1: plane-free quadric-surface sextic fourfold and blind recovery (`H4.1`)

### 2.1 Audit of the Wave 2g seed sources `[T1]`

1. `build_guaranteed_426.cpp` does not produce a witness. Compiled unmodified and run on a 48-thread Linux x86_64 test server, it ran 4.5 minutes and stopped at step 13 with `0 survivors`; the best `nb_rk` it saw at `h_Z = 461` was 420. Its output also depends on thread scheduling (atomic early stops and unsorted merges), so a run is not reproducible.
2. The reason is structural. With expected-dimension bookkeeping (each split quadric surface imposes 49 conditions on sextics and contributes 32 to `nb_rk`; a ruling line shared by two surfaces removes 7 conditions and 1 from `nb_rk`; a transversal intersection point removes 1 condition), `nb_rk = 32 n - L` for `n` surfaces and `L` shared lines. The seed starts from two free surfaces (`nb_rk = 64`) and then only adds two-line bridges (`+30`) and three-line bridges (`+29`). No combination gives `426 - 64 = 362`. Every step of this bookkeeping was confirmed exactly by the new builder (for example `h_Z = 141`, `nb_rk = 96` for three free surfaces meeting in 6 points).
3. `test_fano2_gb.cpp` accumulates row operations in `uint16_t` and reduces only entries at least 32768 every 4000 operations, so an entry can wrap modulo `2^16`. Since `65536 = 3 mod 13`, a wrap corrupts the value mod 13, and a false `1 in I` is possible. The port uses `uint32_t` with a proved bound (`13 + 144 * ncols < 2^32` for `ncols < 29,000,000`, checked at run time).
4. `blind_quadric_426_solver.cpp`:
   - `lie_dim = 35 - rank{x_j dF/dx_i}` is off by one. `Lie(Aut X)` is `{A : A F in k F} / k I`, of dimension `36 - rank`. On a smooth sextic the rank is 36, so the seed reported `-1` and its `overall_pass` could never be true.
   - Its `F_{13^3}` line finder interpolates the `4x4` Bezout determinant in `s` from 25 points as a polynomial of degree at most 24. With `c3` padded to formal degree 4 the determinant equals `f_4(s) Res_u(c4, c3)` and has degree up to 28, so the interpolant is wrong. At 30 sample `F_{13^3}`-points of a rational surface the seed finder returned no lines at all; with 29 points it returns both rulings at the 18 points where the tangent quadric is split. This defect disables the seed's `F_{13^3}`-orbit recovery.
   - Its quadric reconstruction fails on this witness (0 reconstructions from 27 sample points that had at least two lines). In the traced cases one of the two probe points had a non-split tangent quadric (no lines returned), or the probe returned only a line outside the candidate `P^3`. This is consistent with rulings of two different surfaces being combined at points of a shared ruling, where three lines pass. The routine was replaced (section 2.6).

### 2.2 Construction `[T1]`

`src/build426.cpp --relaxed --seed 12` starts from three free `F_13`-surfaces (the second through 2 points of the first, the third through 2 points of each), adds two-line bridges (a quadric in `W = span(l_a, l_b)` through ruling lines of two surfaces, with its three free coefficients fixed by intersection points of `W` with the rest of `Z`), one Galois orbit of three `F_{13^3}`-bridges along non-rational rulings, and stops exactly at `h_Z = 461`. Among the final configurations it keeps the one with the largest `nb_rk` whose unique sextic is smooth. The search is deterministic: a rebuild with 24 threads reproduces the 10-thread witness exactly (same `F`, same vertices, same log; `data/task1_evidence/rebuild_seed12_threads24.json`, `build_seed12_threads10.log`). The unmodified seed builder log is `data/task1_evidence/seed_builder_unmodified_run.log`.

Witness `data/witness_planefree_p13.json`:

- 12 Galois orbits: 11 over `F_13` and 1 of size 3 over `F_{13^3}`, so 14 geometric split quadric surfaces, with 22 shared ruling lines.
- `h_Z = 461`, so `(I_Z)_6` is spanned by `F`: the sextic through `Z` is unique.
- `nb_rk = 419` and `e_proj = h_Z - 35 - nb_rk = 7`.

### 2.3 Independent verification of the witness `[T1]`

`src/verify426.cpp` recomputes everything from the JSON:

- All 14 surfaces are nondegenerate, pairwise distinct, and lie on `X`: `F` vanishes on the `7 x 7` grid of each `P^1 x P^1` parametrization, which determines a bidegree `(6,6)` form. The `F_{13^3}` orbit has three distinct conjugates.
- `h_Z = 461`, `nb_rk = 419`, smooth along `Z` on every grid point.
- `R(F)_d` has the complete-intersection dimensions `1, 6, 21, 56, 126, 246, 426, 666, 951, 1246, 1506, 1686, 1751, ...` and `R(F)_25 = 0`. The construction only ever enlarges the computed quotient, so a computed `R_25 = 0` proves that the partials have no common zero over `F_13`-bar, hence `X` is smooth (13 does not divide 6).
- `dim Lie(Aut X) = 36 - rank = 0`, so the automorphism group scheme is finite and reduced. Triviality of `Aut(X)` is not claimed.
- Catalecticant ranks `[6, 21, 55]`. The cubic catalecticant has a one-dimensional kernel, unlike the Wave 2f plane witness `[6, 21, 56]`. This is reported, not required.
- For each orbit: exact division `F = L1 Q1 + L2 Q2 + q G4` over `F_{13^3}` (identity rechecked term by term); the `4x4` Koszul factorization `A = [[0,f1,f2,f3],[f1,0,g3,-g2],[f2,-g3,0,g1],[f3,g2,-g1,0]]`, `B = [[0,g1,g2,g3],[g1,0,-f3,f2],[g2,f3,0,-f1],[g3,-f2,f1,0]]` satisfies `AB = BA = F I_4` over `F_{13^3}[x]`; for the `F_{13^3}` orbit the Weil restriction (each entry `c0 + c1 t + c2 t^2` replaced by `[[c0, 2c2, 2c1], [c1, c0, 2c2], [c2, c1, c0]]`) satisfies `AB = BA = F I_12` over `F_13[x]`. A planted corruption of one coefficient is detected in every `4x4` and `12x12` check.
- Kapustin-Li class: for the `8x8` odd operator `Q = [[0, A], [B, 0]]`, the supertrace of `sum_sigma sgn(sigma) d_{sigma 1} Q ... d_{sigma 6} Q` equals `8 * det d(L1, L2, q, Q1, Q2, G4)/dx` (mod 13) at three random `F_{13^3}`-points of every orbit, with the same constant `8` throughout.
- Residue identity: for every orbit `S`, the Jacobian-ring functional `h -> soc_R(P_S h)` on all 6188 monomials of `S_12` equals `kappa_S * phi_S(h)`, where `phi_S` is the unique functional on `H^0(O_S(12))` that kills `Q1|S H^0(O(7))`, `Q2|S H^0(O(7))`, `G4|S H^0(O(8))`. It is computed on a `13 x 13` grid of `P^1 x P^1`, with nullity exactly 1. For the `F_{13^3}` orbit the identity is `Tr(kappa phi_S)` with `kappa` in `F_{13^3}`. So the class of `det Jac` in `R(F)_12` is the residue of the complete intersection `S/(L1, L2, q, Q1, Q2, G4)`, and `Ann_R(P_S)` contains these six generators. The Hankel matrix of each `phi_S` on `S_6` has rank exactly 32, the Hilbert function of that complete intersection in degree 6.
- `P_target = sum_m w_m Tr(P_m)` with weights `[4, 6, 7, 5, 3, 12, 10, 3, 5, 10, 9, 9]`. The twelve classes are linearly independent in `R(F)_12` (column rank 12 of 1751).
- Multiplication by `P_target` has ranks `[1, 6, 21, 56, 126, 246, 419]` on `R_0` to `R_6`. Independently, the `462 x 462` Hankel matrix `lambda(m_a m_b)` with `lambda = soc_R(P_target *)` has rank 419. So `rank(H_P : R_6 -> R_18) = 419 / 426`.

Consequence `[T1]`: `Ann(P_target)_d = 0` for `d <= 5`, but in degree 6 the kernel is 7-dimensional modulo `J_6`. The first-order deformations of `F` that keep `P_target` of Hodge type form a space of dimension 7 beyond the `PGL_6` orbit. **This witness is smooth and plane-free, and its quadric-surface Hodge class has no annihilator in degrees up to 5, but it is not rigid.**

### 2.4 Plane-freeness over the algebraic closure `[T1]`

Lemma. A 2-plane in `P^5` meets every hyperplane `H` in a line or lies in `H`. Hence if the hyperplane section `Y = X cap H` contains no line over `F_13`-bar, then `X` contains no 2-plane over `F_13`-bar.

`src/fano2_f4.cpp --mode section-lines` certifies `F_1(Y) = empty` on the 10 Schubert cells of `Gr(2,5)` (at most 6 variables, 7 equations each) by reaching `1` in an F4 elimination. It chooses `H` so that every `S cap H` is a smooth conic, so no ruling of a quadric surface lies in `H`. Results for the witness:

- Hyperplane seeds 202, 303, 404, 505, 606: all 10 cells give `1 in I`. Each of these is an independent proof that `F_2(X)(F_13-bar) = empty`. The verifier reruns seed 202 by default (about 40 to 60 s) and adds 303 in `--full` mode.
- Hyperplane seeds 7 and 101: the 6-variable cell is not unit, so that section contains a line. This is expected, since a sextic fourfold carries a one-dimensional family of lines and a hyperplane containing one of them is a codimension-one condition. It says nothing about planes.
- Controls `[T2]`: a sextic containing a planted `F_13`-plane gives 9 / 10 unit cells, and a sextic containing a planted Galois orbit of three `F_{13^3}`-planes gives 8 / 10. Neither is certified plane-free.
- Evidence files (remote runs, x86_64): `data/task1_evidence/section_lines_hseed{7,101,202,303,404,505,606}.json`, `control_planted_f13_plane.json`, `control_planted_fp3_plane_orbit.json`. In every certifying run the hardest cell (6 variables) reaches `1` at degree 13 with about 21,000 to 22,000 matrix columns, in 39 to 60 s.

The direct 20-cell `Gr(3,6)` certificate of the seed (`--mode planes`, up to 9 variables and 28 sextic equations per cell) is ported and sound, but it is not practical here. One 9-variable cell exceeded 20 GB and 30 CPU minutes without finishing, and the Singular `std` cross-check of a non-unit 6-variable cell was stopped after 20 minutes. The hyperplane reduction replaces both.

### 2.5 Blind input and controls

`verify426` writes four inputs containing only `F` and a degree-12 polynomial:

- plain `(F, P_target)`;
- scrambled by a dense `g` in `GL_6(F_13)` (all entries nonzero): `F^g(y) = F(g y)`, `P^g(y) = det(g) P_target(g y)`;
- scrambled with planted zero weights on one `F_13`-orbit and on the `F_{13^3}`-orbit;
- scrambled with a planted non-algebraic perturbation (40 random coefficient changes in `S_12`).

It also records the canonical keys of the expected surfaces `g^{-1} S` for comparison.

### 2.6 Blind solver `[T1]`, `[T2]`

`src/blind426.cpp` reads only the input file:

1. Stage 1: `R(F)_25 = 0`, catalecticants, `dim Lie(Aut X)`, multiplication ranks of `P_target`.
2. Stage 2A: all 32598 `F_13`-points of `X`; at each, all `F_13`-lines of `X` through it (directions on the second fundamental form quadric with `F(v + lambda w) = 0` for `lambda = 1..4`). Result: 319 `F_13`-lines.
3. Stage 2B: for each line `l`, the further lines through points of `l` are grouped by the `P^3` they span with `l`. Three skew transversals and `l` give 9 independent conditions, so a unique quadric. A candidate is kept only if exact division shows `F in (L1, L2, q)`, which proves `S subset X`. Result: 11 `F_13`-surfaces.
4. Stage 2C: along every non-rational ruling of every recovered `F_13`-surface (Frobenius representatives), the corrected `F_{13^3}` line finder is run at 12 random points, and the same grouping recovers surfaces sharing that ruling. Result: the `F_{13^3}` orbit.
5. Stage 3: exact division, `4x4` and `12x12` MF checks, `Tr det Jac` projected into `R(F)_12`, and the `1751 x 12` system `sum w_m P_m = P_target` solved over `F_13` with the residual counted on all rows.

| input | orbits found | MFs | `R_12` residual | weights |
| --- | --- | --- | --- | --- |
| plain | 11 + 1 | verified | 0 | exact |
| dense `GL_6(F_13)` scramble | 11 + 1 | verified | 0 | exact, matched to `g^{-1} S` by canonical keys |
| scramble, planted zero weights | 11 + 1 | verified | 0 | exact, zeros recovered |
| scramble, planted non-algebraic `P` | 11 + 1 | verified | 1619 of 1751 | rejected |

Each run takes about 16 s with 24 threads on the remote node.

### 2.7 Open boundary for rigidity `[T3]`

The rigid target `rank(H_P) = 426 / 426` for a plane-free quadric-surface configuration remains open. What is known exactly:

- With the bookkeeping of 2.1, `h_Z = 461` and `nb_rk = 426` force `n = 14` surfaces, `L = 22` shared lines and `P = 71` transversal point incidences, and then the expected excess `17 n - 6 L - P - 35` is 0.
- The witness has `n = 14` and `L = 22`, and its condition count `h_Z = 49 * 14 - 7 * 22 - P = 461` gives `P = 71` effective point incidences, yet its exact excess is `e_proj = 7`. So 7 of its point incidences are dependent on the others and do not cut the moduli of the configuration. Across all runs (the seed's and this builder's) the smallest exact excess at `h_Z = 461` was 6 (a singular sextic) and 7 (a smooth one).
- Quadric trapping lemma `[T1]`: if `Z` lies on a quadric hypersurface `Q` and a new bridge contains two rulings of one family and 3 further points of `Z` with distinct coordinates in the other factor, then the bridge lies on `Q`. (`Q` restricted to the bridge is a bidegree `(2,2)` form divisible by the two rulings, leaving a binary quadratic that vanishes at 3 points.) The search therefore has to keep `(I_Z)_2 = 0` early, which limits which incidences are available when there are few surfaces.

The missing step is a configuration in which all 71 point incidences are independent conditions on moduli. The schedule `(1 free, 4 one-line attachments, 9 bridges)` also satisfies `nb_rk = 426` and is implemented (`src/build426.cpp` without `--relaxed`). It reaches `E = 1` with four surfaces, where the union already lies on a quadric hypersurface, so the quadric trap stops it. `[T4]`: a natural next attempt is to start with two free surfaces in general position (18 quadric conditions), then one-line attachments chosen by search for many point hits.

## 3. Task 2: exhaustive `psi = 5/3` closures (`H3`)

Packaged by a dedicated sub-thread; full notes in `notes/task2_notes.md`. The target is `F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 ... x_5` in the `C_5` Fourier coordinates `(x5, u0, ..., u4)`.

- Partition test mod 61 `[T1]`. The seed's ten "linear ranks" only exclude a partition if `F_{5/3}` is outside the span of the allowed cubic products; `rank < 94` alone does not. Span membership was computed: 9 of 10 partitions are excluded (the rank rises by one when `F` is appended, also over `Q`). `(2,1,1)` has full span rank 94 and needs the exhaustive search.
- `C_5` `(2,1,1)` over `F_61` `[T1]`, `[T2]`: 2 fixed-line cubic pairs, 459168 slice survivors, **0 full solutions at `psi = 5/3`**, matching the seed. The seed's "Fermat" control is actually a planted decomposition reusing Guillera's fixed-line data; it is renamed. It, three randomized planted instances and two degenerate in-scope instances are all recovered.
- Sign-twisted `D_5` `Pf_6` over `F_331` `[T1]`, `[T2]`: 6 permutations, 24 permutation and gauge cases, 16 slice survivors on each slice, **0 full 39-parameter solutions at `psi = 5/3`**, matching the seed. The closure is already forced at the gauge matching between the two slices. The seed's "32 planted solutions" are 8 distinct tuples each counted 4 times by the redundant sign pair `(sg2, sg4)`. The planted point is among the 8, and randomized and branch-degenerate controls are recovered.
- Seed defects `[T1]`: a data race in the positive control, unchecked inverses of zero (now a checked inverse that aborts), hard-coded arithmetic facts now verified at run time, a mislabeled control, and dead code. One cost boundary: in the `qU = 0` stratum three cascade divisions degenerate into full sweeps (about `p^5` per cell instead of `p^2`), so planted controls placed in that stratum are gated behind `--qu-zero-controls`; on the Guillera target that stratum has 0 survivors. Part A controls also pass an unrestricted capped scan (`--deep-controls`), the faithful analogue of the seed's own positive control.
- Scope `[T3]`: these are counts of `F_p`-rational points on specific normalized charts. They show that no such `F_61`-rational (respectively `F_331`-rational) decomposition exists. They do not show nonexistence over `F_p`-bar, over `Q`-bar, or in characteristic zero.
- Reproducibility: the certificate JSONs are identical, apart from thread and timing fields, on x86_64 (48 threads, 507 s with 3 randomized controls per solver) and arm64 (4 threads, 2855 s under heavy load). The verifier's default mode uses 1 randomized control per solver (390 s on 24 threads); `--full` uses 3.

## 4. Task 3: quadratic-linear `4x4` matrix factorizations at `psi = 5/3` (`H3`)

Packaged by a dedicated sub-thread; full notes in `notes/task3_notes.md`.

- Degree lemmas `[T1]`.
  - The literal request (`4x4` blocks with `deg A = 2`, `deg B = 3`) cannot exist, since every entry of `AB` would have degree 5.
  - Uniform `(d, 6 - d)` needs `det A = c F^j`, so `d = 3`; uniform `(2, 4)` is impossible.
  - With every entry of `A` of degree at most 2, exactly three twist profiles survive, all with `det A = c F`.
  - No smooth hypersurface in `P^5` is the determinant of a square matrix of forms of positive degree: the rank-drop locus has codimension at most 4 and is nonempty by Thom-Porteous, and there all partials of `det A` vanish.
  - So the surviving quadratic-linear reading is the Koszul factorization of `F = f1 g1 + f2 g2 + f3 g3` with `deg f = (1, 1, 2)`: rank 8, `4x4` blocks, `det A = c F^2`, and a nonzero Kapustin-Li class `det Jac` in `R_12`.
- The detecting functional `[T1]`: the `V_0` functional killing `J_12` is unique up to scale at `p = 11, 31, 41, 61, 71, 101, 131, 331`, with closed form `lambda(x^a) = psi^(-c)`, where `c` is the common residue of the exponents mod 6 (values `1, 1, 3/5, 9/25` at `psi = 5/3`). We spot-checked this against the relations `x_i^7 dF/dx_i`, `x_j^6 x_i dF/dx_i`, `x_i^2 prod_{j != i} x_j dF/dx_i`.
- Classification `[T1]`: there are exactly 7 `C_5`-stable `(1,1,2)` quadric-surface families in `P^5`. By exact elimination over `Q` (and independent exhaustive search over 8 primes, 81,053,718 candidates, 0 solutions), **none lies on `X_{5/3}` in any characteristic outside `{2, 3, 5}`**. The `D_5`-stable families are 3 of the 7.
- Controls `[T2]`: planted controls for each family shape are recovered exactly by both methods; for one planted control the `4x4` MF is verified entry by entry and `det Jac` is nonzero.
- Open `[T3]`: non-equivariant `(1,1,2)` surfaces on `X_{5/3}`, the `(1,2,2)` and `(2,2,2)` Koszul shapes, and other subgroups. No `lambda_{5/3}` pairing value exists to report, because no such surface exists.

## 5. How to run

```
python3 verify_wave2h_t5h.py              # default mode
python3 verify_wave2h_t5h.py --full       # adds a second hyperplane certificate, Task 2 with 3 controls, witness rebuild
python3 verify_wave2h_t5h.py --quick      # smoke mode
```

The receipt records platform, compiler, thread count, timings, every check and the SHA-256 of every source and of the witness.

Platform runs of the default mode:

- `receipts/wave2h_t5h_receipt.json`: arm64 darwin, Apple clang 21, 12 threads. All 12 checks pass, including the sympy elimination, in 9168 s. This machine was under load average 150 to 290 from other jobs during the run, so its timings are not representative.
- `receipts/wave2h_t5h_receipt_x86_64.json`: 48-thread x86_64 Ubuntu 22.04, g++ 11.4, 24 threads. 11 checks pass in 858 s. The node has no sympy, so the sympy companion of Task 3 is recorded as skipped there.
- `receipts/wave2h_t5h_receipt_default_task2.json` and `receipts/wave2h_t5h_receipt_default_task3.json`: separate arm64 runs of Tasks 2 and 3 (4031 s and 28 s), both all-pass.

In both full receipts, every recorded SHA-256 matches the files shipped in this directory.
