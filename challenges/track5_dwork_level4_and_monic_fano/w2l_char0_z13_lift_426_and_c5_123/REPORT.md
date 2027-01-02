# Wave 2j Thread 5j: a characteristic-zero lift of the asymmetric `426 / 426` plane-free sextic fourfold, the last exceptional characteristics at `psi = 5/3`, and two `(1,2,3)` surfaces on `X_{5/3}` over `Q(sqrt 57)`

Thread `w2j_t5j` of `poofeth/hodge2026`. Pure projective hypersurface geometry in `P^5`, no elliptic curves.

Epistemic tags:

- `[T1]` exact certificate or proof over a finite field, `Z / 13^k`, `Q`, `Q(zeta_5)` or a number field, reproduced by `verify_wave2j_t5j.py`.
- `[T2]` computational result audited with positive and planted-fault negative controls.
- `[T3]` exact open boundary.
- `[T4]` roadmap note.

## 0. Summary

| Item | Result | Tag |
| --- | --- | --- |
| Incidence scheme `Inc` of the witness | `664` variables, `531` equations, every equation vanishes at the witness | `[T1]` |
| Exact Jacobian of `Inc` over `F_13` | rank `531`, full row rank, kernel `133` | `[T1]` |
| Gauge directions | `148` generators of rank exactly `133` (`98` Segre reparametrisations plus `35` of `PGL_6`), all annihilated by the Jacobian | `[T1]` |
| `Inc / PGL_6` at the witness | smooth over `Z_13` of relative dimension `133`, so the quotient by the gauge groupoid is etale of dimension `0`; the witness lifts uniquely in a frozen slice | `[T1]` |
| Parameter bookkeeping | `14 * 17 - (22 * 6 + 71 * 1) = 238 - 203 = 35 = dim PGL_6`; the Jacobian has full row rank at every prefix `n = 4 .. 14` and the gauge rank there is `7 n + 35` | `[T1]` |
| Scheme-theoretic pairwise intersections | `22` shared lines, `23` pairs of degree `2`, `25` of degree `1`, `21` empty; total intersection degree `71` (`43` `F_13`-points and `14` conjugate pairs over `F_169`), computed twice by independent methods that agree on all `91` pairs | `[T1]` |
| Triple and higher overlaps | all `364` triples empty in degree `6`, so the Cech complex of the closed cover is exact | `[T1]` |
| `h^0(O_Z(6))` | `686 - 225 = 461`, with `rank(delta) = 225` (surjective) and `h^1(O_Z(6)) = 0` | `[T1]` |
| Surjectivity and flatness | `S_6 -> H^0(O_Z(6))` is onto (`461 = 461`), `dim (I_Z)_6 = 1`, and both hold over `Z_13` by unit minors of sizes `225` and `461` | `[T1]` |
| `13`-adic Hensel lift | `531 x 531` pivot block inverted over `Z / 13^k`; residual valuation reaches `k` at `k = 8` (`13^8 = 815730721`) and at `k = 16` (`13^16 = 665416609183179841`) | `[T1]` |
| Lifted sextic | `461 x 461` solve, all `686` surface conditions vanish modulo `13^k`, `F_k` reduces to the witness sextic | `[T1]` |
| Lifted Koszul factorisations | `14` of `14` exact divisions and `14` of `14` verified `8x8` operators `Q_{i,k}^2 = F_k I_8` modulo `13^8` and `13^16` | `[T1]` |
| Characteristic zero | a smooth plane-free sextic fourfold over a number field `K` with a degree-one prime above `13`, with `dim Lie(Aut X) = 0`, catalecticant `[6, 21, 56]` and `rank(H_P : R_6 -> R_18) = 426 / 426`, reducing to the witness | `[T1]` |
| Height of the lift | not rational below height `20195`: only the `50` frozen integer coordinates reconstruct and survive eight further `13`-adic digits | `[T2]` |
| New structural identity | excess of `Inc / PGL_6` equals the builder's joint Hodge excess `E` at every stage `n = 5 .. 14` (`5, 5, 4, 4, 3, 1, 0, 0, 0, 0`) | `[T1]`, `[T4]` |
| Task 2 `(2,2,2)` at `p = 11, 3109, 8854169` | all three closed over `Fbar_p`, so the shape is settled in every characteristic where `X_{5/3}` is smooth | `[T1]` |
| Task 2 `(1,2,3)` | not empty: two `S_5`-invariant complete intersections `(3 e_1 - 5 x_5, e_2 - e_1^2, e_3 - lambda e_1^3)` on `X_{5/3}`, conjugate over `Q(sqrt 57)`, verified three independent ways | `[T1]` |
| Plane-free certificate rerun here | two independent hyperplanes, `10` of `10` Schubert cells each; both planted-plane controls refused | `[T1]`, `[T2]` |

## 1. Deliverables

- `verify_wave2j_t5j.py`: standalone verifier, modes `--quick`, default, `--full`, options `--threads N`, `--cxx`, `--only task1|task2`, `--keep-going`, `--receipt`. No interpreter or compiler path is hardcoded: the compiler comes from `--cxx`, then `CXX`, then `c++` on `PATH`, and the one Python helper runs under `sys.executable -I`. It compiles every program with `c++ -std=c++20 -O3 -pthread` into `.build_cache/` on demand and writes `receipts/wave2j_t5j_receipt.json` with every check, its timing, the platform, and the SHA-256 of every source and data file.
- `receipts/wave2j_t5j_receipt_quick.json` (`8` checks, all pass, `29.7` s),
  `receipts/wave2j_t5j_receipt.json` (default mode, `18` checks, all pass, `485.4` s on `6` threads of
  an Apple M4 Max at load average `99`), and `receipts/wave2j_t5j_receipt_full.json`
  (`28` checks, all pass, `1033.4` s), produced on the shared validation node (Ubuntu 22.04 x86-64) (Ubuntu 22.04, GCC 11.4, Python 3.10, x86-64, `12` threads at load average
  `27`) because the local machine was carrying other threads at load `200` or more. Every receipt records
  the platform, the compiler, the load average, the per-check timings and the SHA-256 of `49` sources
  and data files. Check timings scale with the load: the same default run took `1682.9` s at load
  `130` earlier, with the inherited `verify426` certificate alone accounting for `1114.6` s of that
  against `80` to `130` s on a quiet machine.
- New Task 1 sources, all portable C++20 with no platform intrinsics:
  - `src/zlift.hpp`: `Z / 13^K` with `unsigned __int128` products where the compiler provides that extension and a portable shift-and-add fallback otherwise, Newton inverses, the unramified quadratic extension `Z2 = (Z / 13^K)[u] / (u^2 - 2)`, forward-mode jets with sparse gradients, forward elimination over `F_13` with pivot records, and dense `LU` over `Z / 13^K` with unit pivots.
  - `src/incdata.hpp`: split `(1,1,2)` quadric surfaces over `Z / 13^K`, bidegree `(d,d)` forms, the variable and equation layout of `Inc` and `Inc+`, and the exact assembly of all equations with their gradients.
  - `src/incextract.hpp`: reading the witness, finding the shared ruling lines by canonical plane keys, the scheme-theoretic pairwise intersections with roots in `P^1(F_169)`, the chart choices and the pivot columns.
  - `src/select.hpp`: the per-surface overlap functionals and the selection of complementary coefficient equations behind the implication lemma.
  - `src/gauge.hpp`: the `36 + 14 * 8` gauge generators.
  - `src/kl_lift.hpp`: exact division `F = L1 Q1 + L2 Q2 + q G4` over `Z / 13^K` and the `8x8` Koszul operator.
  - `src/inc_jac.cpp`, `src/cech_h0.cpp`, `src/hensel13.cpp`: the three drivers.
  - `tools/ratrec.py`: rational reconstruction of the lift.
- Independent cross-checks of the Task 2 results, sharing no code with the sub-threads:
  - `src/t2_indep.cpp`: rebuilds `F_{5/3}` in Fourier coordinates from the definition and decides
    ideal membership in `P^5` by exact linear algebra, with the generators given as raw monomials.
  - `tools/indep_sym_check.py`: the same membership redone in the ring of symmetric functions.
- Inherited from Wave 2i without change, recompiled and rerun here because the characteristic-zero theorem rests on them: `src/ff13.hpp`, `src/quadsurf.hpp`, `src/jacring.hpp`, `src/kl426.hpp`, `src/quick426.cpp`, `src/verify426.cpp`, `src/fano2_f4.cpp`.
- Data: `data/witness_rigid426_planefree_p13.json` (SHA-256 `79c2315a7dbc38578fa836caae59264d9a12036c6e27f409eeea9b7c4be285d4`), `data/lift_13adic_k8.json` and `data/lift_13adic_k16.json` (the lifted surfaces, the lifted sextic and the lifted ruling parameters), `data/t1_*.json` (all check outputs), `data/prefix/` (the prefix runs), `data/inherited/` (the rerun Wave 2i certificates and the plane-free certificates).
- Task 2 packages `task2_p/` (the three exceptional characteristics) and `task2_123/` (shape `(1,2,3)`), each with its own `src/`, `data/`, `notes/` and an `entry.json` that the parent verifier consumes.

## 2. Task 1.1: the incidence scheme and its differential

### 2.1 Formulation `[T1]`

A split `(1,1,2)` quadric surface is recorded by a `4 x 6` matrix `V` whose rows span the `3`-plane `Lambda`, the surface being the image of the Segre quadric `z_0 z_3 = z_1 z_2` under `z -> sum_r z_r V_r`. Two surfaces are equal exactly when the matrices differ by the `7`-dimensional subgroup of `GL_4` preserving the Segre quadric projectively, so a surface carries `24 - 7 = 17` parameters, matching `dim Gr(4,6) + dim P(S_2(Lambda)) = 8 + 9`.

`Inc` is cut out in the affine space of the `14` matrices together with one affine chart coordinate per ruling parameter and per point parameter:

| block | count | variables |
| --- | --- | --- |
| surface matrices | `14 * 24` | `336` |
| ruling parameters of shared lines, two per line | `22 * 2` | `44` |
| parameters of intersection points, `4` per surface pair and per residue degree | `43 * 4 + 14 * 8` | `284` |
| total | | `664` |

Chart convention: a point of `P^1` is written `(w, 1)` or `(1, w)` according to which coordinate is a unit at the witness, and a conjugate pair of intersection points is carried as one point with coordinates in `Z2`, Weil restricted to two `Z_13`-coordinates per parameter.

The equations are:

- For each shared line, the statement that the ruling line of `S_a` with parameter `alpha` equals the ruling line of `S_b` with parameter `beta`. With `A_0, A_1` spanning the first line and `B_0, B_1` the second, and with `(c_1, c_2)` a column pair where the `2 x 2` minor of `[A_0; A_1]` is a unit at the witness, the condition is the vanishing of the eight `3 x 3` minors `det [A_0; A_1; B_r]` on the column triples `(c_1, c_2, c)`, `r = 0, 1`, `c` outside `{c_1, c_2}`. Near the witness these eight cubics cut out exactly the coincidence of the two `2`-planes. Count `22 * 8 = 176`.
- For each intersection point, the statement that the point of `S_a` with parameters `((s:t),(u:v))` equals the point of `S_b` with parameters `((s':t'),(u':v'))` in `P^5`. With `c_0` a column where the first point is a unit, the condition is the vanishing of the five `2 x 2` minors `det [[P_a[c_0], P_a[c]], [P_b[c_0], P_b[c]]]`, `c != c_0`. A conjugate pair contributes ten `Z_13`-equations. Count `43 * 5 + 14 * 10 = 355`.

So `Inc` has `664` variables and `531` equations, and every one of the `531` equations vanishes at the witness, which is the first check of the package.

The gauge groupoid has two parts. The Segre reparametrisation acts per surface through `gl_2 + gl_2` on `((s,t),(u,v))`, moving `V` by `V -> T^{-1} V` with `T = (I + eps g') tensor (I + eps h')` and moving every chart coordinate of that surface; one combination (`g' = lambda I`, `h' = -lambda I`) acts trivially, so each surface contributes `7`. The group `PGL_6` acts by `delta V_{r,c} = sum_d A_{cd} V_{r,d}` and fixes every chart coordinate; its scalar direction already lies in the per-surface part. Expected total `14 * 7 + 36 - 1 = 133`.

### 2.2 The differential `[T1]`

Every equation is assembled as a forward-mode jet, so the Jacobian is exact rather than a finite difference. At the witness over `F_13`:

```
rank Jac(Inc)  = 531 of 531 equations in 664 variables,  kernel 133
gauge directions 148,  all 148 annihilated by the Jacobian,  rank of their span exactly 133
```

Full row rank has three consequences. First, `Inc` is smooth at the witness of dimension `664 - 531 = 133`, and since the `133` gauge directions are independent and annihilated, the tangent space is exactly the gauge space, so `Inc / (Segre gauge x PGL_6)` has dimension `0` at the witness. Second, a `531 x 531` minor of the Jacobian is a unit, so by the Jacobian criterion `Inc` over `Z_13` is smooth over `Z_13` of relative dimension `133` at the witness and the witness lifts; the `133` columns outside the pivot set span a subspace complementary to the kernel, hence transverse to the gauge orbit, so freezing those `133` coordinates pins down the `35` `PGL_6` directions and the `98` Segre reparametrisation directions at once. That frozen set is the `35`-parameter `PGL_6` gauge slice of the brief, extended by the Segre coordinates that the matrix presentation of a surface carries. Third, the lift is unique once those `133` coordinates are frozen, which is what section 4 computes.

Parameter bookkeeping agrees: `17` per surface, `6` per shared line (a line of `Gr(2,6)` has `8` parameters, of which one is the ruling position on each side), `1` per intersection point, hence `238 - 132 - 71 = 35`.

### 2.3 The pair and prefix structure `[T1]`

| `n` | shared lines | intersection degree | variables | equations | rank | kernel | gauge rank |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `4` | `5` | `1` | `110` | `45` | `45` | `65` | `63` |
| `5` | `7` | `3` | `146` | `71` | `71` | `75` | `70` |
| `6` | `9` | `8` | `194` | `112` | `112` | `82` | `77` |
| `7` | `11` | `14` | `246` | `158` | `158` | `88` | `84` |
| `8` | `13` | `19` | `294` | `199` | `199` | `95` | `91` |
| `9` | `15` | `25` | `346` | `245` | `245` | `101` | `98` |
| `10` | `17` | `32` | `402` | `296` | `296` | `106` | `105` |
| `11` | `19` | `38` | `454` | `342` | `342` | `112` | `112` |
| `12` | `20` | `49` | `524` | `405` | `405` | `119` | `119` |
| `13` | `21` | `60` | `594` | `468` | `468` | `126` | `126` |
| `14` | `22` | `71` | `664` | `531` | `531` | `133` | `133` |

Every prefix has full row rank, so every prefix configuration is smooth over `Z_13` of relative
dimension `24 n - 6 L - P` and lifts. The gauge rank is `7 n + 35` at every `n`, and the identity
`17 n - 6 L - P = 35` holds exactly for `n = 11 .. 14`; for smaller `n` the left side exceeds `35` by
the excess below. The kernel equals the gauge span from `n = 11` onward, so the configuration becomes
rigid modulo `PGL_6` three steps before the last surface is attached.

The excess `kernel - gauge`, equal to `17 n - 6 L - P - 35`, reads `2, 5, 5, 4, 4, 3, 1, 0, 0, 0, 0`
for `n = 4 .. 14`. From `n = 5` on this is exactly the builder's joint Hodge excess `E = h_Z - 35 - nb` recorded in the Wave 2i build log (`5, 5, 4, 4, 3, 1, 0, 0, 0, 0`). The two quantities are computed from unrelated data, the first from the differential of the incidence equations and the second from the normal-bundle obstruction map on sextics, so the agreement at ten consecutive stages is a nontrivial identity. A proof is not attempted here `[T4]`; the natural statement is that both compute the tangent space of the functor of deformations of the pair (hypersurface, configuration) modulo `PGL_6`, which at `n = 14` is `0`.

### 2.4 The enhanced scheme `Inc+` and the implication lemma `[T1]`

`Inc+` adds the `461` free coefficients of the sextic (the coefficient of the lexicographically first monomial is normalised to `1`) and the `686` equations saying that the `(6,6)` expansion `F(su V_0 + sv V_1 + tu V_2 + tv V_3)` vanishes identically on each surface. Measured at the witness:

```
Inc+   1125 variables, 1217 equations,  rank 992,  kernel 133
```

The `1217 - 992 = 225` dependencies are exactly the dimension of the Cech target of section 3, which is the arithmetic reason the sextic block is not of full row rank. Selecting, for each surface `i`, a set of coefficient equations complementary to the functionals that the earlier surfaces already impose gives a subsystem of full row rank:

```
overlap rank per surface  0 7 14 15 16 19 20 19 20 21 20 18 18 18   (total 225)
selected equations        49 42 35 34 33 30 29 30 29 28 29 31 31 31 (total 461)
rank of the selected subsystem 992 of 992 equations
```

**Implication lemma `[T1]`.** For each surface `i` let the overlap functionals be the `7` values of `F|_{S_i}` along each ruling line shared with an earlier surface and the value at each intersection point with an earlier surface (two `F_13`-functionals for a conjugate pair). The `49 x 49` matrix formed by these functionals and the selected coefficient functionals is invertible over `F_13` for all `14` surfaces, hence over `Z / 13^k`. Consequently, if `F` vanishes on `S_1, ..., S_{i-1}` then the selected equations of surface `i` force `F|_{S_i} = 0`. By induction the `531 + 461 = 992` selected equations imply all `1217`. The lemma is also verified numerically at every precision: after the lift, all `686` sextic equations vanish modulo `13^k`, not only the `461` selected ones.

### 2.5 Controls `[T2]`

| control | outcome |
| --- | --- |
| perturb the witness by `1` in one pivot variable | `84` of the `1217` equations become nonzero |
| corrupt one Jacobian entry | `9` of the `148` gauge directions are no longer annihilated, so the gauge identity is not vacuous |
| drop one shared line from `Inc` | `523` equations, `662` variables, kernel `139 = 133 + 6`, so a line is worth exactly `6` conditions and the configuration stops being rigid |
| drop one degree-`1` intersection point | `526` equations, `660` variables, kernel `134 = 133 + 1`, so a point is worth exactly `1` condition |

## 3. Task 1.2: exact `h^0(O_Z(6))`

### 3.1 The pairwise intersections `[T1]`

For every one of the `91` pairs the four linear forms of `Lambda_i` and `Lambda_j` have rank `4`, so `Lambda_i cap Lambda_j` is a line `l`, and `S_i cap S_j = V(q_i|_l, q_j|_l)` inside `l`. Two independent computations agree on all `91` pairs:

- the degree of the greatest common divisor of the two binary quadrics, with the roots taken in `P^1(F_169)` (`2` is a non-square modulo `13`, so `F_169 = F_13[u]/(u^2 - 2)`), and
- the Hilbert function `dim (S / (I_i + I_j))_6` computed by linear algebra in `S_6` from the four linear forms and the two quadrics.

| class | pairs | contribution to `h^0(O_{S_ij}(6))` each |
| --- | --- | --- |
| shared ruling line | `22` | `7` |
| degree `2` (two `F_13`-points or one conjugate pair) | `23` | `2` |
| degree `1` | `25` | `1` |
| empty | `21` | `0` |

Total `22 * 7 + 23 * 2 + 25 * 1 = 154 + 71 = 225`, with `71 = 43 + 14 * 2` points of which `43` are `F_13`-rational and `28` form `14` conjugate pairs over `F_169`. For a shared-line pair the four linear forms already generate the ideal of `l` and both quadrics vanish on `l`, so `I_i + I_j = I_l` and the intersection is the reduced line; this is why the contribution is `h^0(O_{P^1}(6)) = 7`.

A brute-force enumeration of all `196` `F_13`-points of each surface finds `351` points lying on at least two surfaces, none on three, of which `43` are off the shared lines. That is the same `43`, reached without any of the linear algebra above.

### 3.2 Triple overlaps and exactness `[T1]`

For all `364` triples the degree-`6` part of `S / (I_i + I_j + I_k)` is zero: `341` because the six linear forms have rank `6`, which already makes the triple intersection of the `3`-planes empty, and the remaining `23` by the explicit Hilbert function computation. Hence no point of `Z` lies on three surfaces, and the complex of sheaves

```
0 -> O_Z -> (+)_i O_{S_i} -> (+)_{i<j} O_{S_ij} -> 0
```

is exact on stalks: at a point of exactly one surface it is trivially exact, and at a point of exactly two it is the standard sequence `0 -> R/(I cap J) -> R/I (+) R/J -> R/(I+J) -> 0`, which is exact for any two ideals. Twisting by `O(6)` and using `H^1(P^1 x P^1, O(6,6)) = 0`, which makes the cokernel of the differential equal to `H^1(O_Z(6))`, gives

```
h^0(O_Z(6)) = 14 * 49 - rank(delta),    h^1(O_Z(6)) = 225 - rank(delta).
```

### 3.3 The Cech differential `[T1]`

The `225 x 686` matrix of `delta(g)_{ij} = g_i| - g_j|` has rank `225`, so `delta` is surjective and

```
h^0(O_Z(6)) = 686 - 225 = 461,    h^1(O_Z(6)) = 0.
```

Surjectivity is confirmed a second way by the greedy argument: for each surface the restriction to the overlaps with the strictly earlier surfaces is onto, with ranks `0, 7, 14, 15, 16, 19, 20, 19, 20, 21, 20, 18, 18, 18` summing to `225`, and one can therefore choose the sections surface by surface.

Independently, the rank of `S_6 -> (+)_i H^0(O_{S_i}(6))` is `461` and `dim (I_Z)_6 = 1`. Since the image of `S_6` in `H^0(O_Z(6))` has dimension `461` and `h^0(O_Z(6)) = 461`, the map

```
S_6 -> H^0(O_Z(6))
```

is surjective, with kernel the line spanned by `F`. This is exactly the step that the Wave 2i roadmap assumed; it is now certified.

### 3.4 Flatness over `Z_13` `[T1]`

Two unit minors do all the work.

1. `rank(delta) = 225` modulo `13` means `delta` has a `225 x 225` minor that is a unit in `Z_13`, so `delta` is surjective over `Z_13` and its kernel `H^0(O_{Z / Z_13}(6))` is free of rank `461` and commutes with base change. The same minor shows the Cech sequence stays exact after reduction modulo `13^k`.
2. The condition matrix `S_6 -> (+)_i H^0(O_{S_i}(6))` has rank `461` modulo `13`, so it has a `461 x 461` unit minor. Writing `C` for the `461` pivot columns and `c_f` for the remaining one, the pivot rows give
`A[C] x_C = - A[c_f] x_{c_f}` with an invertible left factor, so any element of the kernel over
`Z / 13^k` is determined by its `c_f`-coordinate and the coordinate map `x -> x_{c_f}` is injective on
the kernel. Modulo `13` the kernel is the line spanned by `F`, so `F` has a nonzero `c_f`-coordinate,
and the lifted generator `F_k` of section 4 therefore has a unit `c_f`-coordinate. Hence `(I_{Z_k})_6`
is free of rank `1` with generator `F_k`, it is a direct summand of `S_6`, and `S_6 / (I_Z)_6` is free
of rank `461`. That is the flatness required, and surjectivity of `S_6 -> H^0(O_Z(6))` over `Z_13` then follows from surjectivity modulo `13` by Nakayama.

Control `[T2]`: declaring one degree-`1` pair empty (that is, deleting its row from the Cech target) raises the computed `h^0` to `462` and breaks the identity `h^0 = h_Z`, so the bookkeeping is sensitive to a single missing incidence.

## 4. Task 1.3: the `13`-adic lift and characteristic zero

### 4.1 The lift `[T1]`

Arithmetic is exact in `Z / 13^K` with `K <= 16`, so `13^16 = 665416609183179841 < 2^60` and a product of two residues needs `120` bits. Those products use `unsigned __int128` where the compiler provides it and a shift-and-add fallback otherwise. Inverses of units come from the `F_13` table by Newton doubling, five steps covering `K = 16`.

Stage A solves the `531` incidence equations for the `531` pivot variables with the other `133` frozen at their witness residues. The Jacobian at the constant lift is inverted once over `Z / 13^K` and reused, which gains at least one `13`-adic digit per step.

| `K` | modulus | residual valuation of the constant lift | Newton steps | final residual valuation | frozen coordinates moved |
| --- | --- | --- | --- | --- | --- |
| `8` | `815730721` | `1` | `8` | `8` | `0 of 133` |
| `16` | `665416609183179841` | `1` | `16` | `16` | `0 of 133` |

The constant lift of the witness already fails modulo `13^2`, so the Newton iteration is doing real work rather than reproducing the input.

Stage B solves for the sextic. The `461` selected equations are linear in the `461` free coefficients with an invertible `461 x 461` block, so one exact solve gives `F_k`. Then all `686` surface conditions vanish modulo `13^k`, `F_k` reduces to the witness sextic modulo `13`, and the condition matrix still has rank `461` modulo `13`, which is the unit minor of section 3.4.

Stage C rebuilds, for each lifted surface, the reduced linear forms `L_1, L_2` and the quadric `q` over `Z / 13^k`, divides `F_k` exactly, and verifies the factorisation. Over a ring the division needs one change from the field version: after reducing `q` modulo `(L_1, L_2)`, the lexicographically first coefficient of `q` can be a nonzero non-unit at higher precision, so term rewriting by the leading monomial is not available. Instead the division by `q` is a linear system of `84` equations in the `35` coefficients of a quartic in the four non-pivot variables; multiplication by `q` is injective modulo `13`, so a unit `35 x 35` minor solves it over `Z / 13^k`. Result: `14` of `14` exact divisions and `14` of `14` verified operators

```
Q_{i,k} = [[0, A_i], [B_i, 0]],    Q_{i,k}^2 = F_k I_8   (mod 13^k),
```

with `(f_1, f_2, f_3) = (L_1, L_2, q)` and `(g_1, g_2, g_3) = (Q_1, Q_2, G_4)` in the Koszul pattern, checked entry by entry and degree by degree (products of different total degree occur in the same matrix entry and are accumulated separately).

### 4.2 Controls `[T2]`

| control | at `K = 8` | at `K = 16` |
| --- | --- | --- |
| perturb `F_k` by `13^{K-1}` in one coefficient | `599` of `686` surface equations nonzero | `599` of `686` |
| exact division of the perturbed sextic along `S_1` | refused, nonzero remainder | refused |
| perturb one lifted coordinate by `13^{K-3}` | incidence residual valuation drops to `K - 3` | drops to `K - 3` |
| corrupt one Koszul entry by `13^{K-1}` | factorisation refused | refused |

### 4.3 The height of the lift `[T2]`

Rational reconstruction of all `842` dumped coordinates from the `K = 8` lift, with the bound `20195` forced by `2 B^2 < 13^8`, and then tested against the `K = 16` lift: `50` coordinates reconstruct and survive, and all `50` are integers, namely frozen slice coordinates. `439` reconstruct at the shallow precision and are contradicted eight digits deeper, and `353` admit no reconstruction at all. So the lift is not a rational point of height below `20195`, and the field `K` below is a proper extension of `Q` unless its generators have large height `[T3]`.

### 4.4 The characteristic-zero theorem `[T1]`

**Theorem.** There exist a number field `K`, a prime `v` of `K` above `13` with residue field `F_13`, a smooth sextic fourfold `X = V(F) subset P^5_K`, and `14` split `(1,1,2)` quadric surfaces `S_1, ..., S_14 subset X` defined over `K`, such that

1. the surfaces meet pairwise exactly as in the Wave 2i witness: `22` of the `91` pairs share a ruling line and the other pairs meet in a scheme of total degree `71`;
2. `Z = S_1 cup ... cup S_14` satisfies `h^0(O_Z(6)) = 461` and `(I_Z)_6 = <F>`, so `F` is the unique sextic through the configuration;
3. `X` contains no `2`-plane over `Kbar`;
4. `dim Lie(Aut X) = 0`;
5. the catalecticant ranks of `F` are `[6, 21, 56]`;
6. with the witness weights `w` and `P = sum_i w_i P_{S_i}`, the multiplication `H_P : R(F)_6 -> R(F)_18` has rank `426 = dim R(F)_6`, so `Ann_{R(F)}(P)_6 = 0`;
7. the reduction of `X` and of the `S_i` modulo `v` is the witness.

Any embedding `K subset C` realises this over a subfield of `C`. The same specialisation argument
applied to the rank of the `14` classes in `R(F)_12`, which is `14` modulo `v`, shows that the `14`
surface classes stay linearly independent in the degree-`12` piece of the Jacobian ring over `K`, so
the configuration does not collapse in the lift.

*Proof.* Write `w` for the witness point of `Inc(F_13)` and keep the notation of sections 2 and 3.

(a) *Lift.* The `531` incidence equations, viewed as `531` equations in the `531` pivot variables over the ring `R = Z_{(13)}^h` (the henselisation of `Z` at `13`, with residue field `F_13`) after freezing the other `133` variables at integer representatives of their witness residues, have a solution modulo `13` whose Jacobian determinant is a unit. Since `R` is henselian, Hensel's lemma for systems gives a unique solution in `R^{531}` reducing to `w`. The ring `R` is the direct limit of localisations of rings of integers of number fields at primes above `13` of residue degree `1`, so the finitely many coordinates of that solution already lie in `O_{K,v}` for one such number field `K` with a degree-one prime `v` above `13`, and the surfaces `S_i` are defined over `K` with good reduction at `v` equal to the witness surfaces. Validity of each `V^{(i)}` (a `4 x 4` minor being a unit) and pairwise distinctness are open conditions satisfied modulo `v`. Artin approximation would give the same conclusion with more machinery; the simple Jacobian makes it unnecessary. The computation of section 4.1 is the same iteration carried out in `Z / 13^k` for `k <= 16`, so the report exhibits the solution to `16` digits.

(b) *The sextic.* The `461` selected sextic equations are linear in the `461` free coefficients with an invertible block, so `F in K[x]_6` is determined, and by the implication lemma it vanishes on every `S_i`. By section 3.4 the condition matrix has rank `461` over `R` and hence over `K`, so `(I_Z)_6 = <F>` is one-dimensional and `h^0(O_Z(6)) = 461` with `S_6 -> H^0(O_Z(6))` onto.

(c) *Smoothness.* Over `F_13` the Jacobian ring satisfies `R(F)_25 = 0`, that is, the map `(S_20)^6 -> S_25`, `(h_i) -> sum h_i d F / d x_i`, is surjective modulo `13`. Surjectivity of a matrix over `R` can be tested modulo the maximal ideal, so the same map is surjective over `R` and over `K`, the partial derivatives have no common zero over `Kbar`, and `X` is smooth. Characteristic `0` makes `6` invertible, so no Euler-relation subtlety arises.

(d) *Plane-freeness.* The Fano scheme of `2`-planes `F_2(X / Spec O_{K,v})` is proper over `Spec O_{K,v}`. Its special fibre is `F_2(X_{F_13})`, which is empty over `Fbar_13`: for each of two independent hyperplanes `H` the section `X cap H` contains no line over `Fbar_13`, certified by an `F4` elimination reaching `1` in the ideal on all `10` Schubert cells of `Gr(2,5)`, and a `2`-plane would meet `H` in a line. The image of a proper morphism is closed; if the generic fibre were nonempty the image would contain the generic point and hence all of `Spec O_{K,v}`, contradicting the empty special fibre. So `F_2(X_K) = empty`, geometrically.

(e) *The three rank statements.* `dim Lie(Aut X)` is the dimension of `{A in gl_6 : A . F in <F>}` modulo scalars, the kernel of a linear map whose rank is computed over `F_13`; kernel dimension is upper semicontinuous under specialisation, and it is `0` modulo `v`, so it is `0` over `K`. The catalecticant ranks `[6, 21, 56]` are lower semicontinuous and attain the maximum possible values `dim S_1, dim S_2, dim S_3`, so equality modulo `v` forces equality over `K`. For `H_P`, the Jacobian ring of a smooth sextic in `P^5` is Gorenstein with socle degree `24`, so `dim R_18 = dim R_6 = 426` in both fibres; the matrix of `H_P` has rank `426` modulo `v` and rank is lower semicontinuous, while `426` is the maximum, so the rank over `K` is `426` and the annihilator of `P` in degree `6` vanishes. The weights are lifted as the integers `0 .. 12` representing the witness weights, and each class
`P_{S_i} = det Jac(L_1, L_2, q, Q_1, Q_2, G_4)` is the Jacobian determinant of the six forms that
stage C produces explicitly modulo `13^k` and that (a) and (b) produce over `R`, so `P` is defined
over `K` and reduces to the witness class modulo `v`. `qed`

The certificates behind (c), (d) and (e) are rerun inside this package rather than quoted: `verify426` recomputes `R(F)_25 = 0`, `lie_aut_dim = 0`, the catalecticants `6, 21, 56`, `h_Z = 461`, `nb_rk = 426`, `e_proj = 0`, `rank(H_P) = 426` twice (multiplication and Hankel), the `14` exact divisions with their `4x4` and `12x12` factorisations, the planted coefficient faults, the supertrace identity and the residue identities, in `80` to `92` s depending on machine load; `fano2_f4` recomputes the plane-free certificate twice, for hyperplane seeds `202` and `303`, each
reaching `1` in the ideal on all `10` Schubert cells of `Gr(2,5)`, in `245.6` s and `223.8` s. The
two planted-plane controls behave as they must `[T2]`: a sextic with a planted `F_13`-plane reaches
`1` in only `9` of `10` cells and a sextic with a planted Galois orbit of three `F_{13^3}`-planes in
only `8` of `10`, so neither is certified plane-free.

### 4.5 Open boundaries `[T3]`

- The degree and the defining polynomial of `K` are not computed. The lift is known to `16` digits and is not rational of height below `20195`; bounding `[K : Q]` would need an effective form of the implicit function theorem over `Z_{(13)}^h` or a direct algebraic elimination, neither of which is attempted.
- The statements about `Aut X`, the catalecticants and `H_P` are obtained by specialisation, so they are proved for the generic fibre but no independent characteristic-zero computation of the `426 x 426` rank is performed. A direct certificate over `Z / 13^k` would also follow from the same unit minors, but the Jacobian ring machinery here runs over `F_13` only `[T4]`.
- Plane-freeness is proved over `Kbar` through properness and the two `F_13` hyperplane certificates. Nothing is claimed about planes over intermediate fields beyond what this gives, which is everything, nor about higher-dimensional linear subspaces, of which there are none in a smooth fourfold of degree `6` other than planes and lines.
- The identity between the excess of `Inc / PGL_6` and the joint Hodge excess `E` is verified at ten stages and is not proved.

## 5. Task 2.1: the three exceptional characteristics for `C_5`-stable `(2,2,2)` on `X_{5/3}`

Built by a dedicated sub-thread; full notes in `task2_p/notes/task2_p_notes.md`, interface in
`task2_p/entry.json`. Target `F_{5/3} = sum_j x_j^6 - 10 x_0 ... x_5`, group `C_5` acting by
`u_k -> zeta^k u_k` in the Fourier coordinates `(x_5, u_0, ..., u_4)` of weights `(0,0,1,2,3,4)`.

### 5.1 Result `[T1]`

| characteristic | admissible `(b, beta_1, beta_2)` triples | verdict |
| --- | --- | --- |
| `11` | `2` (both with `beta_1` in `F_121 \ F_11`) | closed |
| `3109` | `3` | closed |
| `8854169` | `3` | closed |

No `C_5`-stable, hence no `D_5`-stable, `(2,2,2)` complete intersection in `P^5` has an ideal
containing `F_{5/3}` over `Fbar_p` for `p` in `{11, 3109, 8854169}`. With the prior wave this settles
the shape in characteristic `0` and in every positive characteristic except `2`, `5` and `7`, all
three of which lie outside the smooth range `{2,3,5,7,19}` of the pencil. So for every field over
which `X_{5/3}` is smooth, `X_{5/3}` carries no `C_5`-stable `(2,2,2)` complete intersection surface.

### 5.2 Method `[T1]`

After the prior wave's normal form, which this package recomputes from scratch (the integral Fourier
form of `3125 F`, the forcing of the weight type from `35` candidates to the two that form one
multiplier orbit, the divisibility and proportionality conditions that pin `b` and `beta_2`, and the
cubic `25 (c-1)^3 = 151` that pins `beta_1`), membership reads

```
3125 F = A_1 B + A_2 Q_1 + A_3 Q_4,   deg A_i = 4,   weights (0, 4, 1),
```

a linear system `M(theta) A = Fvec` whose entries are affine-linear in the four remaining parameters
`theta = (gamma_1, delta_1, gamma_4, delta_4)`, of size `94 x 76` at every `p` (`94 = dim S_6^{(0)}`
and `76 = 26 + 25 + 25`). Instead of eliminating `theta`, the package searches for uniform left
syzygies: vectors `lambda(theta)` of polynomials of degree at most `D` with `lambda(theta)^T M(theta)`
identically zero in `theta`. Each one yields `h(theta) = lambda(theta)^T Fvec`, which must vanish at
every witness, so the ideal generated by those `h` is a set of necessary conditions and a unit ideal
is a proof of non-existence. The search is a linear system in the coefficients of `lambda`:

| `D` | unknowns | equations | syzygies found | nonzero `h` | resulting ideal |
| --- | --- | --- | --- | --- | --- |
| `0` | `68` | `250` | `7` | `0` | nothing, so no parameter-blind obstruction exists |
| `1` | `340` | `750` | `37` | `4` | pins `gamma_1 = gamma_4` to one explicit value |
| `2` | `1020` | `1750` | `123` | `35` | `{1}` |

Every certificate is re-verified against the full `94 x 76` matrices (`35` of `35` at each `p`), and
no saturation is used, so the conclusion covers the degenerate parameter values as well, including
those where the three quadrics fail to be a regular sequence. Minimal certificate sets have `3`
generators at `3109` and `8854169` and `6` at `11`.

Two corrections to the prior wave's record come out of the recomputation `[T1]`: `3109` and
`8854169` are both `4` modulo `5`, not `1`, so a primitive fifth root of unity needs `F_{p^2}` at
both, and the cubic at `8854169` has three roots, one in `F_p` and two in `F_{p^2}`, where the prior
wave recorded only the `F_p` one. The pinned data agrees with the prior wave after normalisation:
`(B1, B2) = (2, 6)` at `11`, `(1173, 2114)` at `3109`, `(3132206, 8052184)` at `8854169`.

### 5.3 Controls and the independent search `[T2]`, `[T1]`

At each characteristic a planted positive control `F_ctrl = A_1 B + A_2 Q_1 + A_3 Q_4` is recovered
exactly: the pipeline reports membership and returns all four planted parameters. The planted-fault
control, obtained by adding the single weight-zero monomial `x_5 u_0 u_1 u_2 u_3 u_4` which is
invisible on every proper `C_5`-stable coordinate subspace, produces the identical `1750 x 1020`
system, the identical nullity `123`, the identical `35` certificates and the identical pinned point,
and is separated from the positive control only by the final exact membership test, which returns no
solution. An independent certificate-free search at `p = 11` visits `14641` points of `F_11^4` with a
full exact membership test at each, and all `121^4` points of `F_121^4` in two stages (`14641`
pairs `(gamma_1, gamma_4)` filtered by the verified degree-`1` certificates, leaving one, then
`14641` exact tests in `(delta_1, delta_4)`), with zero solutions in both.

### 5.4 Independent cross-check by this thread `[T1]`

`tools/indep_pinning_check.py` recomputes the pinned data from the package's own JSON with nothing but
integer arithmetic: at each of the three characteristics the reported quadratic `b` divides
`f = 3125 X^6 - 10 X + 1` modulo `p` with zero remainder, `b(3/5, 1)` agrees with the reported value
(`8`, `2072`, `2494006`), and the roots of `25 (c-1)^3 = 151` in `F_p` are `{0}` at `11`,
`{1233, 2028, 2960}` at `3109` and `{3213098}` at `8854169`, matching the package. At `p = 11` the
only `F_p`-root is `c = 0`, which is inadmissible because `b(3/5,1) = 8` is nonzero, so `beta_1`
there is forced into `F_121`, as the package reports. The modular Groebner bases also agree with the
prior wave after normalisation: `(B1, B2) = (2, 6)`, `(1173, 2114)` and `(3132206, 8052184)`.

### 5.5 Open boundary `[T3]`

The closure rests on the normal form and the pinning of `(b, beta_1, beta_2)`, both recomputed here
as exact statements. The fully free eight-parameter version of the question, in which `B1`, `B2`,
`beta_1` and `beta_2` are also treated as unknowns, is not settled by the certificate method at
degree `1` (`94` unknowns against `684` equations, then `846` against `3420`, giving `18` syzygies
that all annihilate `F`); degree `2` there would need a `4230 x 12540` system, which was outside the
budget. Characteristics `2`, `5` and `7` remain unexcluded for `(2,2,2)` and lie outside the smooth
range. No degree bound is proved for the certificate method in general.

## 6. Task 2.2: `C_5`-stable `(1,2,3)` complete intersections on `X_{5/3}`

Built by a dedicated sub-thread; full notes in `task2_123/notes/task2_123_notes.md`, interface in
`task2_123/entry.json`. This is the first shape in this line of work that is not empty.

### 6.1 The witness `[T1]`

Let `e_1, ..., e_5` be the elementary symmetric polynomials in `x_0, ..., x_4`. For a scalar `lambda`
put

```
I_lambda = ( 3 e_1 - 5 x_5,  e_2 - e_1^2,  e_3 - lambda e_1^3 ).
```

Then `F_{5/3}` lies in `I_lambda` exactly when

```
3 lambda^2 - 6 lambda + 2 + psi^{-6} = 0   at psi = 5/3,
that is   46875 lambda^2 - 93750 lambda + 31979 = 0,   lambda = 1 +- (28/375) sqrt(57).
```

So `X_{5/3}` carries exactly two complete intersections of type `(1,2,3)` of this symmetric shape,
conjugate over `Q(sqrt 57)` with `57 = 3 * 19`. They are `C_5`-stable, `D_5`-stable, and in fact
invariant under the full symmetric group of `x_0, ..., x_4`. The first generator is the form
`l = 3 u_0 - 5 x_5` that governed the whole `(1,2,2)` and `(2,2,2)` analysis, and in Fourier
coordinates the other two read

```
-5 (e_2 - e_1^2) = 3 u_0^2 + u_1 u_4 + u_2 u_3,
25 (e_3 - lambda e_1^3) = (2 - 25 lambda) u_0^3 - 3 u_0 u_1 u_4 - 3 u_0 u_2 u_3
                          + u_1^2 u_3 + u_1 u_2^2 + u_2 u_4^2 + u_3^2 u_4.
```

The discriminant of the quadratic is `2793000000 = 2^6 * 3 * 5^6 * 7^2 * 19`, whose prime support
`{2,3,5,7,19}` is exactly the set of bad characteristics of the Dwork pencil. So wherever `X_{5/3}`
is smooth the quadratic is separable, there are exactly two members over `Fbar_p`, and they are
`F_p`-rational exactly when `57` is a square modulo `p`.

Equivalently, `F_{5/3}` admits `C_5`-equivariant and `D_5`-equivariant rank-`8` Koszul matrix
factorisations of type `(1,2,3)` over `Q(sqrt 57)`, where the shapes `(1,1,2)` (Wave 2h), `(1,2,2)`
and `(2,2,2)` (Wave 2i and section 5 here) admit none.

### 6.2 Independent verification by this thread `[T1]`

The sub-thread's result was checked twice more, by code that shares nothing with it.

- `src/t2_indep.cpp` rebuilds `F_{5/3}` from the definition by substituting
  `x_j = (1/5) sum_k zeta^{jk} u_k` with an explicit fifth root of unity in `F_p`, cross-checks it at
  `20` random points against the `x` coordinates, and decides `F` in `(L, Q, C)` by exact linear
  algebra on the `462 x 434` system. The generators are supplied as raw monomials in the order
  `(x_5, u_0, u_1, u_2, u_3, u_4)`, so no coefficient convention is shared. Results: membership holds
  at `p = 41` for `lambda = 6` and `lambda = 37` and at `p = 61` for `lambda = 22` and `lambda = 41`,
  the exact values that `1 +- (28/375) sqrt(57)` takes there, and fails for a non-root `lambda` at
  both primes and for every `lambda` at `p = 11`, where `57` is not a square. Positive and negative
  controls for the checker itself: `F` lies in the irrelevant ideal `(x_5, u_0, ..., u_4)` and does
  not lie in `(x_5, u_0)`.
- `tools/indep_sym_check.py` redoes the membership in the ring of symmetric functions. Substituting
  `x_5 = (3/5) e_1` and then `e_2 -> e_1^2`, `e_3 -> lambda e_1^3` through Newton's identities, the
  reduction of `F` is `e_1^6 (46875 lambda^2 - 93750 lambda + 31979) / 15625` with every coefficient
  of `e_4` and of `e_5` vanishing identically. That cancellation is the reason the construction works
  at all: the quotient still has `e_1, e_4, e_5` free, so a surviving `e_4` or `e_5` term would have
  killed it. In characteristic zero the invariant ring is a direct summand of the polynomial ring, so
  membership of a symmetric polynomial in the big ideal is equivalent to membership in the ideal of
  the invariant ring, and the reduction above is a proof rather than a necessary condition.

### 6.3 Classification, exclusions and searches `[T1]`, `[T2]`

| item | value |
| --- | --- |
| `C_5`-stable weight types of shape `(1,2,3)` | `125` (`5` types of `L` times `5` weights of `Q` times `5` of `C`) |
| multiplier orbits | `32` |
| parameter dimensions | `4` to `9` |
| `D_5`-stable types | `1` |
| `L = u_m` | impossible outside characteristic `2` |
| `L` of weight `0` not proportional to `l` | impossible outside characteristic `2` |
| with `L = l`, the six coordinate lines | `25` types down to `9`, obstructions `15` and `20`, outside characteristics `2, 3, 5` |
| the point `P(W_0) cap V(l)` | kills the `8` types with `w_Q != 0 != w_C` while `Phi = 2200000 = 2^6 * 5^5 * 11` is nonzero |
| parameter dimension histogram | `{4: 4, 6: 32, 7: 24, 8: 61, 9: 4}` |
| Koszul data of `I_lambda` | `8x8` factorisation verified across `32` graded blocks, cofactors of `45`, `12` and `5` terms, `det Jac` nonzero with `198` terms, not in `J(F)_12`, socle degree `12` |

Exhaustive `F_p`-rational searches over all `125` weight types, all `p + 1` weight-zero linear forms
and all four `L = u_m`:

| `p` | nodes | exact tests on `H` | raw solutions | distinct ideals |
| --- | --- | --- | --- | --- |
| `11` | `1483174` | `0` | `0` | `0` |
| `31` | `36331369` | `0` | `0` | `0` |
| `41` | `109567017` | `164` | `82 = 2 p` | `2` |
| `61` | `528676739` | `244` | `122 = 2 p` | `2` |
| `101` | `3923861261` | `0` | `0` | `0` |
| `131` | `11290025548` | `0` | `0` | `0` |

The factor `2 p` in the raw count is the redundancy `C -> C + t Q v`, so the two distinct ideals are
exactly the two `I_lambda`. Nothing else appears at any prime, and `L = u_m` is killed in the
pre-pass for `22` of the `25` types at each `m`.

Controls `[T2]`: two planted positive controls are recovered by the identical pipeline (`101798`
core nodes, `31208` lift nodes and `22` exact tests for the weight-zero one), and the planted-fault
control, built by adding `x_5 u_0 u_1 u_2 u_3 u_4`, the unique weight-zero degree-`6` monomial of full
support, visits the identical `101798`, `31208` and `22` counts and returns zero solutions.

### 6.4 Open boundary `[T3]`

Existence is settled; completeness is not. The eight non-`D_5` types `(w,w)` and `(w,4w)` are excluded
in characteristic zero, and inside the `D_5`-stable type `(0,0)` the core conditions reduce to five
equations in four ratios. One branch gives exactly the symmetric family above and another is empty by
a resultant `-242 = -2 * 11^2`; what remains is a single irreducible quartic
`11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176` together with the two non-`D_5` orbits `(w,w)` and `(w,4w)`
over `Qbar`. So the exact open question is whether the two `I_lambda` are the only `C_5`-stable
`(1,2,3)` ideals over `Qbar` containing `F_{5/3}`, not whether any exist. The quartic splits completely modulo `131`,
which is why that prime shows `9 = 1 + 8` passing cores where the others show `1`, and none of the
eight lifts to a solution, so the branch is empty over `F_131`. That is evidence for `Qbar`, not a
proof. The value of `lambda_{5/3}(det Jac)` in the original `x` coordinates is deliberately not
asserted.

## 7. How to run

```
python3 verify_wave2j_t5j.py --quick     # smoke mode, about 9 s of checks with a warm .build_cache
python3 verify_wave2j_t5j.py             # default mode
python3 verify_wave2j_t5j.py --full      # adds the plane-free certificates and the wide Task 2 runs
```

Useful options: `--threads N`, `--cxx PATH`, `--only task1|task2`, `--keep-going`, `--receipt PATH`.
The first run in a fresh checkout also compiles the six Task 1 programs, the independent checker and
the two Task 2 packages. That build is the slowest part of a cold start, about `40` s for the Task 1
programs and up to `130` s for the large Task 2 `(1,2,3)` program on a loaded machine. Check timings
in the receipts scale with the load average, which the receipt records; the runs quoted in this
report were taken between load `20` and load `200` on a `16` core machine shared with other threads.

Quick mode runs: the witness SHA-256; the inherited fast `F_13` certificate; the Task 1.1 incidence
scheme, Jacobian, gauge and selection with its four controls; the Task 1.2 Cech computation with the
triple check, the brute-force point enumeration and the planted-fault control; the Task 1.3 lift at
`13^8` with its four controls; and the Task 2 quick checks.

Default mode adds the lift at `13^16`, the prefix rigidity sweep `n = 4 .. 14` with the excess
identity, the rational-reconstruction test, the inherited full `F_13` certificate (`verify426`, which
recomputes smoothness through `R(F)_25 = 0`, `lie_aut_dim = 0`, the catalecticants, `nb_rk`, `e_proj`
and `rank(H_P)` twice), and the Task 2 default checks.

Full mode adds both plane-free certificates (`101.5` s and `114.4` s on the validation node), both
planted-plane controls (`129.1` s and `161.3` s) and the wide Task 2 runs, of which the `(1,2,3)`
search over `p = 101` and `p = 131` is the longest single check at `294.3` s there and about `3375` s
on a loaded laptop.

### Cross-platform reproduction `[T1]`

The whole package was also run on the shared validation node running Ubuntu 22.04 on x86-64 with GCC 11.4 and Python 3.10, against the local Apple clang on arm64. Every
integer in the report comes out the same on both: the ranks `531`, `992`, `133`, `225`, `461`, the
intersection degree `71` with its `14` conjugate pairs, the excess list `2, 5, 5, 4, 4, 3, 1, 0, 0,
0, 0`, the residual valuations `8` and `16`, the `14` of `14` factorisations, and the
rational-reconstruction count `50` of `842`. Since the two platforms differ in compiler, standard
library and instruction set, this is a check that nothing in the package depends on a compiler
extension beyond the `unsigned __int128` type, for which `src/zlift.hpp` also carries a portable
fallback.

The cross-platform run also found and fixed one real defect, inherited from the Wave 2i Task 2
sources. The helper `gaussian_binom` in `task2_123/src/t2_core_impl.inc` evaluated the Gaussian
binomial coefficient as a `long double` product and called `powl` without including `<cmath>`, which
Apple clang accepted and GCC rejected, and which was inexact besides. It is now an exact integer
recurrence `[n,k]_p = [n-1,k-1]_p + p^k [n-1,k]_p` with overflow detection. The function turned out
to be dead code in both packages, so no result moved, but a floating-point helper inside a package
that claims exact arithmetic is worth removing on sight. The verifier was also changed so that a
failed build inside a sub-package is recorded as a failed check instead of ending the run.
