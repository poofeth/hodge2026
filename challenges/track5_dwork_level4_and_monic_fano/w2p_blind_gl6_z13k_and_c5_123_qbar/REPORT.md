# Wave 2p Thread 5p: a blind `GL_6(Z / 13^k)` inverse Orlov solver, the joint lift to `13^64` with gauge-free cross ratios, and the `Qbar` closure of `C_5`-stable `(1,2,3)` on `X_{5/3}`

Thread `w2p_t5p` of `poofeth/hodge2026`. Pure projective hypersurface geometry in `P^5`, no elliptic curves.

Epistemic tags:

- `[T1]` exact certificate or proof over `F_13`, `Z / 13^k`, `Q`, `Q(sqrt 57)` or a number field, reproduced by `verify_wave2p_t5p.py`.
- `[T2]` computational result audited with positive and planted-fault negative controls.
- `[T3]` exact open boundary.
- `[T4]` roadmap note.

## 0. Summary

| Item | Result | Tag |
| --- | --- | --- |
| Blind recovery of the `14` surfaces from `F'` alone modulo `13` | `14` of `14`, matching the hidden truth exactly as point sets, found through `418` lines of `X'` | `[T1]` |
| Per-surface normal-bundle Hensel lift | `49 x 24` differential of rank `17` with kernel `7` and cokernel `32 = -chi(N_{S/X})` for all `14`; `14` of `14` lifts in `3` Newton steps with residual valuation `k`, at `k = 8` and `k = 16` | `[T1]` |
| Koszul operators over `Z / 13^k` | `14` of `14` exact divisions and `14` of `14` verified `8x8` operators `Q'^2 = F'_k I_8` at `13^8` and `13^16` | `[T1]` |
| Grothendieck residues over `Z / 13^k` | `14` of `14` with per-surface Hankel rank `32`, matrix `phi_i(P_j)` symmetric with diagonal `200`, each annihilating all `4752` degree-`12` Jacobian generators | `[T1]` |
| `rank(H_{P'_k}) = 426 / 426` over `Z / 13^k` by unit minors | `426` unit pivots with the complementary `36 x 462` block vanishing exactly, at `13^8` and `13^16`; this closes a stated open boundary of Wave 2j | `[T1]` |
| Exact weight recovery | zero degree-`12` residual and exact agreement with the hidden weights at both precisions | `[T1]` |
| Zero-weight control | with `P' = 0` the `14` surfaces are still recovered and the weights come back as `0` with zero residual | `[T2]` |
| Joint lift differential | `686` equations in `797` unknowns, rank `664`, kernel exactly `133 = 14 * 7 + 35`, row defect `22` | `[T1]` |
| Joint lift to `Z / 13^64` | zero residual on all `686` equations at `k = 8, 16, 32, 64`, reducing to the witness modulo `13` | `[T1]` |
| Independent recovery of the incidence numbers | `44 = 2 * 22` shared ruling incidences and `86 = 2 * 43` rational intersection-point incidences, from the lift alone | `[T1]` |
| Cross ratios are gauge free | all `40` agree digit for digit modulo `13^16` with those read off the Wave 2j incidence lift, which uses a different gauge slice and different arithmetic | `[T1]` |
| Lattice bound on `[K : Q]` | no minimal polynomial of degree at most `12` and height below `1.39 * 10^5` for five cross ratios; at degree `1` the bound is `2.16 * 10^35`, against `11` and `3` for the two positive controls | `[T2]` |
| `lambda_{5/3}(det Jac(I_lambda))` in `x` coordinates | all `28` `V_0` coordinates vanish in `Z[sqrt 57]`, so the functional is `0` in both normalisations; the reason is that all six Koszul forms are `S_5`-invariant and every `V_0` monomial is fixed by a transposition of `x_0 .. x_4` | `[T1]` |
| `(1,2,3)`-linked residual on `X_{5/3}` | `D = V(g_1, f_2, f_3)` of type `(5,2,3)` and degree `30`, residual to `S` in `X cap V(f_2, f_3)` of degree `36`; its class has the same vanishing `V_0` part | `[T1]` |
| `Qbar` closure of `C_5`-stable `(1,2,3)` | the quartic branch dies at the first graded level of the lift with a unit certificate over the degree-`8` branch algebra, in both square-root assignments; with `Phi = 2200000` closing the eight non-`D_5` types, the classification over `Qbar` is complete | `[T1]` |
| Chiral `(2,2,3)` weight types | two parameter-free obstructions cut `75` unordered types to `17` in `5` multiplier orbits, three of which are chiral | `[T1]` |
| Existence of a chiral `(2,2,3)` on `X_{5/3}` | not decided; the degrees-of-freedom count is strongly negative but the same count is negative for the `(1,2,3)` shape that does exist, so it obstructs nothing | `[T3]` |

## 1. Deliverables

- `verify_wave2p_t5p.py`: standalone verifier, modes `--quick`, default, `--full`, options `--cxx`, `--only task1|task2`, `--keep-going`, `--receipt`. No interpreter or compiler path is hardcoded: the compiler comes from `--cxx`, then `CXX`, then `c++` on `PATH`, and every Python helper runs under `sys.executable -I`. It compiles the two C++ programs with `-std=c++20 -O3 -pthread` into `.build_cache/` on demand and writes a receipt with every check, its timing, the platform, the load average and the SHA-256 of every source and input file.
- `receipts/wave2p_t5p_receipt_quick.json` (`12` checks including both compilations from an empty build cache, `43.3` s cold and `35.9` s warm), `receipts/wave2p_t5p_receipt.json` (default mode, `17` checks, `88.1` s) and `receipts/wave2p_t5p_receipt_full.json` (`23` checks, `535.1` s), all with zero failures, taken on an Apple M4 Max at load average `19`. The degree-`12` lattice sweep over five cross ratios accounts for `395` s of the full run; the exact integer LLL here recomputes the Gram-Schmidt coefficients after every size reduction, which is correct and slow.
- C++ sources, all portable ISO C++20 with no platform intrinsics and no 128-bit extension:
  - `src/zp.hpp`: `Z / 13^K` for `K` in `{8, 16, 32, 64}` in limbs of base `B = 13^8`. Since the modulus is exactly `B^NL`, a product reduces by truncating the convolution, so no division by the modulus ever happens and limb products stay below `2^60`. Newton inverses from the table modulo `13`, exact division by `13`, valuations, and dense reduced echelon with unit pivots.
  - `src/poly6.hpp`: dense homogeneous forms in six variables in the same descending-lex monomial order the Wave 2i and Wave 2j witness files use, composition with a linear substitution, and bidegree `(a,b)` forms on `P^1 x P^1`.
  - `src/surf.hpp`: the canonical presentation of a split `(1,1,2)` quadric surface, exact Koszul division, the `8x8` Koszul operator, the degree-`12` class `det Jac`, the Grothendieck residue, and the syzygy shift used when the canonical cofactors are not a regular sequence.
  - `src/f13.hpp` and `src/blind_recover.hpp`: the blind stage over `F_13`, which sees nothing but the `462` coefficients of `F'`.
  - `src/blind_orlov.cpp` and `src/lift64.cpp`: the two drivers.
- Python tools, no third-party libraries: `tools/lll_minpoly.py` (exact integer LLL), `tools/lambda53_detjac.py` (the functional in `x` coordinates over `Q(sqrt 57)`), `tools/psi53_fourier.py` (the integral Fourier form of `3125 F_{5/3}`), `tools/psi53_tower.py` (the `16`-dimensional branch algebra and its quotients), `tools/psi53_123_closure.py`, `tools/psi53_223_chiral.py`.
- Data: `data/blind_input_k8.json` and `data/blind_input_k16.json` (the blind inputs, holding only `F'` and `P'`), `data/hidden_truth_k*.json` (never read by the solver), `data/joint_lift_k{8,16,32,64}.json` (the lifted surfaces and sextic), and one JSON per check.
- Inputs read but never modified: the Wave 2j witness `data/witness_rigid426_planefree_p13.json` and the lifts `data/lift_13adic_k8.json`, `data/lift_13adic_k16.json` of the sibling thread `w2j_t5j`.

## 2. Task 1.1: the blind `13`-adic inverse Orlov solver

### 2.1 What blindness means here `[T1]`

The package has two phases that do not share memory. The scramble phase reads the Wave 2j lift, rebuilds the Koszul data of every surface over `Z / 13^K` from scratch, draws a hidden `g in GL_6(Z / 13^K)` from a seed, and writes two files. The blind input holds exactly two arrays: the `462` coefficients of `F' = F o g` and the `6188` coefficients of the degree-`12` class `P'`. The hidden truth holds `g`, the scrambled surfaces and the weights. The solve phase opens the blind input and nothing else. The audit that compares the solver output with the hidden truth runs inside the verifier, after the solver has finished.

Conventions. A surface is recorded by a `4 x 6` matrix `V` whose rows span the `3`-plane, the surface being the image of `z_0 z_3 = z_1 z_2` under `z -> sum_r z_r V_r` with `z = (s u, s v, t u, t v)`. Everything downstream is built from the point set alone: `L_1, L_2` are the reduced echelon basis of the linear forms vanishing on `Lambda`, and `q` is the unique quadric in the four free variables vanishing on the surface, scaled so that its first coefficient that is a unit modulo `13` equals `1`. Two matrices differing by the seven-dimensional subgroup of `GL_4` that preserves the Segre quadric give the same `L_1, L_2, q`, hence the same Koszul data, the same class and the same residue. That is what lets the solver reproduce the scrambler's `P'_i` exactly without knowing which representative the scrambler used.

The scramble phase verifies two things before writing anything. First, the Wave 2j lift really does carry the surfaces: all `14` restrictions `F_k|_{S_i}` vanish as bidegree `(6,6)` forms modulo `13^k`, at `k = 8` and `k = 16`. This code shares nothing with Wave 2j except the input file, so it is an independent confirmation of that lift. Second, the same holds after scrambling.

### 2.2 Recovering the surfaces modulo `13` from `F'` alone `[T1]`

Every line of `P^5` meets a fixed hyperplane, so listing the lines of `X'` through each `F_13` point of `X' cap H` finds every `F_13` line of `X'`. For a point `p`, a direction `v` gives a line inside `X'` exactly when the binary sextic `F'(s p + t v)` vanishes identically. Writing `v` in a basis of the tangent hyperplane modulo `p` turns the first two conditions into the vanishing of the second and third polar forms of `F'` at `p`, two forms of degrees `2` and `3` on `P^3`, which a direction survives about one time in `169`. Survivors are tested by evaluating `F'` at five further points of the line, which together with `p` and `v` gives seven points of `P^1(F_13)` and therefore decides the identity.

Two disjoint lines span a `3`-plane. Grouping the disjoint pairs by that `3`-plane and keeping the groups with three pairwise disjoint lines gives the candidate rulings. Three pairwise disjoint lines in a `3`-plane determine a unique split quadric surface, reconstructed here directly in the Segre parametrisation: with `A_1 = span(V_0, V_1)` and `A_2 = span(V_2, V_3)` the first-ruling lines at `(1:0)` and `(0:1)`, the third line pins the relative scaling through the unique vectors of `A_3` congruent to the basis of `A_1` modulo `A_2`. A candidate is accepted only when all `49` coefficients of `F'` restricted to the reconstructed surface vanish.

With the hyperplane `x_5 = 0` the run reports

```
points of X' in H   2586
direction nodes     6154680
lines of X'         418
disjoint pairs      83820
3-planes with three pairwise disjoint lines   4780
distinct triples tested                       11362
surfaces accepted                             14
```

and the `14` accepted surfaces are, as point sets, exactly the `14` hidden ones, in the permutation `[0, 8, 9, 5, 7, 1, 10, 13, 12, 6, 11, 3, 2, 4]` of the witness order. Of the `418` lines, `370` lie on the configuration: `14` surfaces carry `28` ruling lines each and `22` of those are shared by two surfaces, so `14 * 28 - 22 = 370`. The remaining `48` lines of `X'(F_13)` lie on no surface of the configuration, which is consistent with the Fano scheme of lines of a sextic fourfold being a curve with components beyond the `28` rulings `[T1]`.

### 2.3 The per-surface `49 x 17` normal-bundle Hensel lift `[T1]`

The sextic `F'_k` is now held fixed and each surface is lifted inside `{F'_k = 0}` on its own. The equations are the `49` coefficients of `F'_k` restricted to the surface, and the unknowns are the `24` entries of `V`. The differential is exact rather than a difference quotient: since `x_c = sum_r z_r V_{r,c}`, one has

```
d(F|_S) / dV[r][c] = (dF / dx_c)|_S * z_r,
```

so all `24` columns come from the six restricted partial derivatives, each a bidegree `(5,5)` form, shifted by the index pattern of `z = (s u, s v, t u, t v)`.

At every one of the `14` surfaces, at both precisions:

```
rank of the 49 x 24 differential   17
kernel                              7   (the Segre reparametrisations)
cokernel                           32
```

and `49 - 17 = 32` is exactly `-chi(N_{S/X}) = 32` with `h^0(N_{S/X}) = 0`, the vanishing of `h^0` being the statement that the kernel is pure gauge. Freezing the `7` non-pivot coordinates and Newton-iterating on the square system cut out by `17` pivot rows and `17` pivot columns reaches zero residual on all `49` equations in `3` steps at `k = 8` and `3` steps at `k = 16`. The other `32` equations are checked, not solved; they come along because the gauge directions are annihilated by every row, not only by the pivot rows.

### 2.4 Koszul operators and residues over `Z / 13^k` `[T1]`

Exact division `F' = L_1 Q_1 + L_2 Q_2 + q G_4` runs in three steps over the ring. Two synthetic divisions in the pivot variables reduce `F'` to a sextic in the four free variables, and division by `q` is an `84 x 35` linear system solved by a unit `35 x 35` minor, after which the identity is re-verified as an exact polynomial identity. The `8x8` operator is the Koszul differential on the exterior algebra of a rank-`3` free module split by parity,

```
Q' = [[0, A], [B, 0]],    A B = B A = F' I_4,
```

checked entry by entry and degree by degree, since products of different total degree occur in the same off-diagonal entry and have to cancel. Result: `14` of `14` exact divisions and `14` of `14` verified operators at `13^8` and at `13^16`.

The residue is the part that is new. The quotient of `S` by `(L_1, L_2, q)` is the coordinate ring of the surface, so the Grothendieck residue of the six-form complete intersection is a functional on the bidegree `(12,12)` forms annihilating

```
Q_1|_S H^0(O(7,7)) + Q_2|_S H^0(O(7,7)) + G_4|_S H^0(O(8,8)),
```

a span of `209` vectors in a space of dimension `169` whose quotient is one-dimensional. That makes the residue a left kernel of a `209 x 169` matrix, computed here over `Z / 13^k` with unit pivots and normalised by `phi_S(P_S) = 200`, the product of the six degrees. Four checks pin it down:

| check | value |
| --- | --- |
| rank of the `209 x 169` generator matrix | `168` for all `14`, with the complementary rows vanishing exactly over `Z / 13^k` |
| Hankel rank of `phi_i` alone on `S_6 x S_6` | `32` for all `14`, matching `dim (S / (L_1, L_2, q, Q_1, Q_2, G_4))_6` |
| `phi_i` against the Jacobian ideal | all `14` annihilate all `6 * 792 = 4752` degree-`12` generators of `J(F')` |
| the matrix `M_{ij} = phi_i(P_j)` | symmetric, with diagonal `200` |

The symmetry of `M` is the load-bearing one. The transformation law for residues says that if `g = A f` then `Res_g(h det A) = Res_f(h)`; applied to `f = (L_1, L_2, q, Q_1, Q_2, G_4)` and `g = (dF/dx_0, ..., dF/dx_5)`, for which `A = [Jac(Q_1, Q_2, G_4) | Jac(L_1, L_2, q)]` and `det A = ± P_S`, it gives `soc_R(P_S h) = kappa phi_S(h)` with one constant `kappa` for every surface. Symmetry of `soc_R(P_i P_j)` then forces `kappa_i phi_i(P_j) = kappa_j phi_j(P_i)`, so observing `M` symmetric with a unit diagonal certifies that all `14` normalisations are simultaneously compatible with a single socle functional on `R(F')`. Two surfaces of the fourteen need a syzygy shift of the cofactors before their residue exists, because the canonical division is not a regular sequence there; the shift changes the matrix factorisation within its homotopy class and therefore not the class in `R(F')_12`, and the four checks above are what confirms it.

### 2.5 `rank(H_{P'_k}) = 426 / 426` over `Z / 13^k` by unit minors `[T1]`

Write `lambda = sum_i w_i phi_i` and `H[a][b] = lambda(m_a m_b)` on the `462` monomials of degree `6`. Two facts make the rank statement exact over the ring rather than a specialisation of a statement modulo `13`.

1. `lambda` annihilates `J(F'_k)_12` over `Z / 13^k`, checked on all `4752` generators. Since `h in J_6` gives `h g in J_12` for every `g in S_6`, the `36`-dimensional space `J_6` lies in the radical of `H` and the rank is at most `462 - 36 = 426`.
2. Reduced echelon with unit pivots finds `426` unit pivots, and the complementary block of `36` rows by `462` columns vanishes exactly, not merely modulo `13`.

So the symmetric form has a `426 x 426` minor that is a unit of `Z / 13^k` and nothing larger, which is `rank(H_{P'_k}) = 426 = dim R(F'_k)_6` and `Ann_{R(F'_k)}(P')_6 = 0`, directly over `Z / 13^8` and `Z / 13^16`. Wave 2j listed this as an open boundary, obtaining the same conclusion for the generic fibre by lower semicontinuity from `F_13` and noting that its Jacobian-ring machinery runs over `F_13` only. The residue route replaces the degree-`24` socle computation, which is out of reach over the ring, by fourteen `209 x 169` kernels, which are not.

One observation on the weights. The weight vector matters: at `13^8` the witness residue weights give unit rank `425`, so `Ann(P')_6` is one-dimensional for that combination, and `12` of the first `13` deterministic candidates also give `425`. The scrambler therefore selects the hidden weight vector by testing the Hankel rank modulo `13` and keeping the first candidate that reaches `426`; candidate `13` does. The rank-`426` locus in weight space is thin, which is worth recording `[T1]`.

### 2.6 Exact weight recovery and the zero-weight test `[T1]`, `[T2]`

The solver forms the `6188 x 14` matrix whose columns are the recovered classes `P'_i` and solves for the weights over `Z / 13^k` with a consistency check on every row. At both precisions the system is solvable with **zero degree-`12` residual**, and the recovered weights agree with the hidden ones under the recovered permutation, entry for entry:

```
permutation         [0, 8, 9, 5, 7, 1, 10, 13, 12, 6, 11, 3, 2, 4]
recovered weights   [1, 12, 6, 8, 2, 8, 2, 4, 3, 5, 12, 4, 9, 9]
hidden, permuted    [1, 12, 6, 8, 2, 8, 2, 4, 3, 5, 12, 4, 9, 9]
```

With the weights set to zero the target class `P'` is the zero polynomial. The solver still recovers the `14` surfaces from `F'` alone, still lifts all `14`, still produces `14` residues with every check passing, and returns the weight vector `0` with zero residual. The Hankel rank is then `0`, which is correct and is the only check the zero-weight run does not meet, since `426` is a statement about a nonzero class.

### 2.7 Controls `[T2]`

| control | outcome |
| --- | --- |
| perturb `F'` by `13^{K-1}` in one coefficient | the blind stage is blind to it and still finds `14` surfaces modulo `13`, and then `0` of `14` lift: the residual never drops below valuation `1` |
| scramble with a non-unimodular `g` (one row multiplied by `13`) | refused at the first surface, because the scrambled matrix no longer spans a `3`-plane |
| perturb one recovered surface by `1` in one entry | `13` of `14` lift and the weight recovery fails: `P'` is not in the span of `13` classes |
| set all weights to zero | `14` surfaces, `14` lifts, weights `0` with zero residual, Hankel rank `0` |

## 3. Task 1.2: the joint lift to `Z / 13^64` and gauge-free cross ratios

### 3.1 The joint system and its differential `[T1]`

The lift used here takes the `14 * 24 = 336` entries of the surface matrices together with the `461` free coefficients of the sextic, the coefficient of `x_0^6` being normalised to `1`, and imposes the `14 * 49 = 686` coefficients of `F` restricted to each surface. At the witness modulo `13`:

```
686 equations, 797 unknowns,  rank 664,  kernel 133,  row defect 22
```

and `133 = 14 * 7 + 35` is exactly the gauge: `98` Segre reparametrisations plus `35` for `PGL_6`. So the kernel is pure gauge, freezing `133` coordinates pins a unique lift, and this is the same gauge slice the Wave 2j incidence scheme used, presented without chart variables for the shared lines and the intersection points and without the Weil restriction of the conjugate pairs. The `22` dependencies among the rows are the price of that presentation.

Arithmetic stays inside `Z / 13^64` because the lift runs by linear Hensel: the inverse of the `664 x 664` pivot block is taken once modulo `13` and reused, which gains one `13`-adic digit per step. The cost is `64` residual evaluations at full precision rather than one matrix inversion over the ring.

| `K` | modulus | steps | final nonzero equations | reduces to the witness |
| --- | --- | --- | --- | --- |
| `8` | `13^8` | `8` | `0` of `686` | yes |
| `16` | `13^16` | `16` | `0` of `686` | yes |
| `32` | `13^32` | `32` | `0` of `686` | yes |
| `64` | `13^64` | `64` | `0` of `686` | yes |

The whole `13^64` run takes `5.6` s.

### 3.2 Marked points, and two incidence numbers recovered from the lift alone `[T1]`

On a surface the first ruling at parameter `(a : b)` is spanned by `a V_0 + b V_2` and `a V_1 + b V_3`, so the statement that this line lies in another surface's `3`-plane is four equations linear in `(a, b)`, of rank `1` exactly when the line is shared. Running that over all ordered pairs gives `44` shared ruling incidences, that is `22` shared lines each seen from both sides. For the intersection points, `Lambda_i cap Lambda_j` is a line, found as a rank-`2` kernel over `Z / 13^k` with unit pivots, and the points are the common zeros of the two quadrics restricted to it, lifted by one-variable Newton from each of the `14` points of `P^1(F_13)` in turn. That gives `86` incidences, that is `43` points each seen from both sides.

Both numbers come out of the lift with no reference to Wave 2j, and both match it: `22` shared lines and `43` `F_13`-rational intersection points, the remaining `28` of the total intersection degree `71` forming `14` conjugate pairs over `F_169` which this search does not visit.

### 3.3 The cross ratios `[T1]`

On a single surface the marked points of one `P^1` factor are the shared ruling lines of that family together with the images of the intersection points with the other surfaces. Four marked points of one factor have a cross ratio invariant under the `PGL_2` that the Segre reparametrisation induces on that factor, and `PGL_6` moves the whole configuration equivariantly, so the value depends only on the point of `Inc` modulo the gauge groupoid. Since the Wave 2j theorem puts that point over a number field `K` with a degree-one prime `v` above `13`, and the denominators are units, every such cross ratio lies in `O_{K,v}` and satisfies `[Q(kappa) : Q] <= [K : Q]`.

The run produces `40` of them. The decisive check is that the same `40`, computed from the Wave 2j incidence lift instead of from this one, agree digit for digit modulo `13^16`:

```
identical cross-ratio lists: True   (40 of 40)
first value, base 13^8 limbs: [281320446, 376539863]
```

The two lifts use different equations, different frozen coordinates and different arithmetic, so this is at once a confirmation that the cross ratios are gauge free, that the two lifts are the same point of `Inc` modulo gauge, and that both implementations are right.

### 3.4 Lattice bound on `[Q(kappa) : Q]` and hence on `[K : Q]` `[T2]`

For `kappa` known modulo `N = 13^64` and a degree bound `d`, the lattice spanned by `(e_j, N kappa^j)` for `j = 0 .. d` together with `(0, N^2)` has the property that every reduced vector with vanishing last coordinate is an integer relation `sum_j c_j kappa^j = 0` modulo `N`. Counting tuples shows that relations of height about `N^{1/(d+1)}` exist for every value, genuine or not, so the test is informative only when the shortest relation found sits far below that threshold. The exact integer LLL in `tools/lll_minpoly.py` is validated on two controls first:

| value | degree at which it is found | height of the relation | pigeonhole threshold |
| --- | --- | --- | --- |
| `7 / 11` | `1` | `11` | `4.43 * 10^35` |
| a square root of `3` in `Z_13` | `2` | `3` | `5.81 * 10^23` |

Against that, five cross ratios at degrees `1` through `12`, which is the sweep the `--full` mode runs, give shortest relations whose heights are between `0.18` and `0.74` of the threshold at every single degree, that is lattice noise rather than minimal polynomials. For example, the first cross ratio gives height `3.14 * 10^35` at degree `1` against the threshold `4.43 * 10^35`, and `1.58 * 10^5` at degree `12` against `3.05 * 10^5`.

The conclusion, stated with its hypothesis: for each `d` at most `12`, `kappa` has no minimal polynomial of degree `d` with height below the measured `H_d`, the weakest of those bounds being `1.39 * 10^5` at `d = 12` and the strongest `2.16 * 10^35` at `d = 1`. Hence `[Q(kappa) : Q] > 12` unless `kappa` is algebraic of degree at most `12` and height at least `1.39 * 10^5`, and therefore `[K : Q] > 12` under the same hypothesis. Wave 2j could only say that the lift is not rational below height `20195`; the degree-`1` bound here is stronger by thirty-one orders of magnitude, and degrees `2` through `12` are new.

### 3.5 Open boundaries `[T3]`

- The bound above is conditional on a height hypothesis, as every lattice bound is. Turning it into an unconditional statement about `[K : Q]` needs either a height bound for the cross ratios, which would follow from an effective form of the implicit function theorem over the henselisation, or a direct algebraic elimination.
- The defining polynomial of `K` is still not computed, and neither is `[K : Q]` from above.
- The lift is known to `64` digits in one explicit gauge slice. Nothing here identifies the Galois closure or the ramification of `K` away from `13`.

## 4. Task 2.1: `lambda_{5/3}` on `det Jac(I_lambda)` in `x` coordinates

### 4.1 The functional and the class `[T1]`

`V_0` is the span of the `28` degree-`12` monomials whose exponents are all congruent modulo `6`: `6` of shape `(12,0,0,0,0,0)`, `15` of shape `(6,6,0,0,0,0)`, `6` of shape `(7,1,1,1,1,1)` and the single `(2,2,2,2,2,2)`. The functional is `lambda(x^a) = psi^{-c}` when every exponent of `a` is congruent to `c` modulo `6` and `0` otherwise, which at `psi = 5/3` takes the four values `1, 1, 3/5, 9/25` (normalisation B, `lambda(x_0^12) = 1`); normalisation A multiplies by `psi^2` so that `lambda(m^2) = 1` with `m = x_0 ... x_5`. Both are reproduced here, and the functional annihilates all `4752` degree-`12` generators of `Jac(F_{5/3})` exactly over `Q`.

The class is the Jacobian determinant of the six forms of the Koszul division of `F_{5/3}` along the `Q(sqrt 57)` pair

```
I_lambda = (3 e_1 - 5 x_5,  e_2 - e_1^2,  e_3 - lambda e_1^3),   46875 lambda^2 - 93750 lambda + 31979 = 0.
```

The division is carried out in `x` coordinates and not in the Fourier coordinates, which is the step Wave 2j deliberately did not take. One synthetic division in `x_5` removes `f_1`; the remainder is symmetric in `x_0 .. x_4`, so it is rewritten in the elementary symmetric polynomials, where the two remaining divisions are synthetic divisions in `e_2` and in `e_3`, and then pushed back to `x`. The remainder is exactly zero, and the identity

```
F_{5/3} = f_1 g_1 + f_2 g_2 + f_3 g_3,   deg g = (5, 4, 3),
```

is verified as an exact polynomial identity over `Q(sqrt 57)`, with cofactors of `252`, `70` and `35` terms in `x` coordinates.

### 4.2 Why `S_5` transposition parity controls the value `[T1]`

Each of the six forms is individually invariant under the symmetric group of `x_0, ..., x_4`, which the package checks on the transposition of `x_0` and `x_1` for all six. For a transposition `tau` in that group, `f o tau = f` gives

```
det Jac(f)(x) = det(D tau) * det Jac(f)(tau x) = - det Jac(f)(tau x),
```

so the class `P` satisfies `P o tau = -P`, and therefore `coeff_{tau a}(P) = -coeff_a(P)` for every exponent vector `a`. Now every one of the `28` `V_0` monomials is fixed by at least one transposition of `x_0 .. x_4`, and the package exhibits one for each: `x_i^{12}` with `i <= 4` is fixed by any transposition avoiding `i`, of which there are six; `x_5^{12}`, `x_5^7 x_0 ... x_4` and `(x_0 ... x_5)^2` are fixed by all of `S_5`; and the mixed shapes are fixed either by the transposition of their own two indices or by one avoiding them. A monomial fixed by `tau` has `coeff_a(P) = -coeff_a(P)`, hence zero away from characteristic `2`. So every single `V_0` coordinate vanishes, not just the weighted sum, and the value of the functional is zero for that reason and for no other.

The computation confirms the argument. Over `Z[sqrt 57]`, after clearing denominators row by row with the scalings `(1, 1, 125, 3125, 1, 125)`, all `28` coordinates are exactly `(0, 0)` and

```
lambda_{5/3}(det Jac(I_lambda)) = 0   in normalisation A and in normalisation B.
```

### 4.3 Controls `[T2]`

- Positive control for the extraction. Six monomial forms of degrees `(1,2,3,5,4,3)`, namely `x_0`, `x_1 x_5`, `x_2 x_4 x_5`, `x_0 x_1 x_2 x_3^2`, `x_1 x_2 x_3 x_4` and `x_0 x_4 x_5`, have a Jacobian determinant whose identity permutation contributes `2 (x_0 ... x_5)^2`. The extraction returns the coordinate `3` on `(2,2,2,2,2,2)` and `lambda = 27/25`, nonzero, so the vanishing above is a property of the target and not of the arithmetic.
- Cross check of the extraction. The targeted Laplace expansion used for the `28` coordinates is compared against a full `720`-term permutation expansion on pseudo-random sparse forms of the same degrees, and the two agree on all `28` coordinates.
- Planted wrong `psi`. Building the functional with `psi = 8/3` instead of `5/3` breaks annihilation of the Jacobian ideal on `42` of the `4752` generators, which is exactly the number of generators that meet `V_0` at all.
- Positive control for the functional. `lambda(m^2) = 1` in normalisation A and `lambda(x_0^{12}) = 1` in normalisation B.

### 4.4 The `(1,2,3)`-linked residual on `X_{5/3}` `[T1]`

Reading the same identity as `F = g_1 f_1 + f_2 g_2 + f_3 g_3` exhibits a second complete intersection contained in `X_{5/3}`:

```
D = V(g_1, f_2, f_3),   type (5,2,3),   degree 30,
```

residual to `S = V(f_1, f_2, f_3)` inside `X cap V(f_2, f_3)`, which has degree `36 = 6 + 30`. Its Koszul class is the determinant of the same six gradients in a permuted order, so it differs from the class of `S` only by the sign of that permutation, and the package confirms that all `28` of its `V_0` coordinates vanish as well. So the first and most natural linkage on `X_{5/3}` does not escape the parity obstruction: it returns the same class up to sign.

## 5. Task 2.2: complete `Qbar` closure of `C_5`-stable `(1,2,3)`

### 5.1 The integral Fourier form, rebuilt `[T1]`

With `x_j = (1/5) sum_k zeta^{jk} u_k` for `j <= 4`, the cyclic shift acts by `u_k -> zeta^k u_k` and fixes `x_5`, so isotypic pieces are spanned by monomials of fixed weight `sum_k k a_k` modulo `5`. The package rebuilds

```
3125 F = sum_{|a| = 6, weight 0} multinomial(a) u^a + 3125 x_5^6 - 10 x_5 prod_{j=0}^4 ( sum_k zeta^{jk} u_k )
```

from the definition, the product of the five linear forms having integer coefficients because the Galois group permutes the factors. The result has `69` terms, every one of weight `0`, and on the hyperplane `H = {3 u_0 - 5 x_5 = 0}` written with `u_0 = 5 v` and `x_5 = 3 v` it reproduces the two numbers the previous wave published:

```
coefficient of v^6                      2200000 = 2^6 * 5^5 * 11
restriction to the plane P(<v, u_1, u_2>)   2200000 v^6 + 3750 v^3 u_1 u_2^2 + 2250 v^2 u_1^3 u_2 + 15 u_1^2 u_2^4
```

This closes the eight non-`D_5` types `(w, w)` and `(w, 4w)` with `w` nonzero in characteristic zero: on the single point `P(W_0) cap V(l)` a degree-six form restricts to its `v^6` coefficient, neither generator has a weight-zero monomial when both weights are nonzero, so membership forces `Phi = 0`, and `Phi = 2200000` is not zero `[T1]`.

### 5.2 The quartic branch, derived again `[T1]`

Inside the `D_5`-stable type `(0,0)` with `L = l`, write

```
Q = a v^2 + beta_1 u_1 u_4 + beta_2 u_2 u_3,
C = c_0 v^3 + c_1 v u_1 u_4 + c_2 v u_2 u_3 + gamma_1 u_1^2 u_3 + gamma_2 u_1 u_2^2 + gamma_3 u_2 u_4^2 + gamma_4 u_3^2 u_4,
```

which the package confirms are the full weight-zero spaces of degrees `2` and `3` on `H`. In the ratios `B = beta_2/beta_1`, `g = gamma_2/gamma_1`, `h = gamma_3/gamma_2`, `i = gamma_4/gamma_3` the core conditions on `P(<u_1, u_2, u_3, u_4>)` put `p = g + 1/g = 4 - 2B` and `q = h + 1/h = 4 - 2/B`, and in the branch `i = 1/g` the two quantities

```
X = g h + 1/(g h),    Y = h/g + g/h
```

satisfy `X + Y = p q` and `X Y = p^2 + q^2 - 4` for any `g, h`. Solving the fifth condition for `Y` and substituting into the second identity eliminates both square roots and leaves, with `s = 2B`,

```
11 s^6 - 132 s^5 - 240 s^4 + 1840 s^3 - 960 s^2 - 2112 s + 704
  = (11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176) (s - 2)^2,
```

so the eliminant is exactly the published quartic times the square of the symmetric point `s = 2`, that is `B = 1`. The quartic has no rational root, checked by the rational root test on its divisors.

### 5.3 The branch lift, decided `[T1]`

Let `R = Q[s, g, h]` modulo the quartic together with `g^2 - (4 - s) g + 1` and `h^2 - (4 - 4/s) h + 1`, a `16`-dimensional `Q`-algebra with basis `s^i g^j h^k`, `i < 4`, `j < 2`, `k < 2`. All three relations are verified to hold in `R`, as are `g + 1/g = 4 - s`, `h + 1/h = 4 - 4/s`, `X + Y = p q` and `X Y = p^2 + q^2 - 4`. The fifth condition is a nonzero zero divisor of `R`, which is exactly what it has to be: `R` is a product of fields and the condition holds in some factors only. Cutting `R` by the ideal it generates leaves a quotient algebra of dimension `8`, the branch locus, whose residue fields are the four quartic roots paired with the compatible square roots.

The lift from the core `3`-space to all of `P^4` is graded by the power of `v`. Writing `A = sum_d v^d A_d` and `B' = sum_d v^d B_d` for the two cofactors, the membership equations are

```
F_d = A_d q_0 + B_d c_3 + a A_{d-2} + c_0 B_{d-3} + (c_1 u_1 u_4 + c_2 u_2 u_3) B_{d-1},   d = 0 .. 6,
```

a triangular chain in which level `0` is the core system. Over the degree-`8` branch algebra, level `0` has `11` unknowns and `16` equations and is solvable of rank `11`, so `A_0` and `B_0` are uniquely determined with no choice left. Level `1` then has `8` unknowns, namely `A_1`, `B_1`, `c_1` and `c_2`, against `12` equations, and it is **inconsistent with a unit certificate**: the elimination reaches a row reading `0 = unit`, in both assignments of `X` and `Y`. A contradiction obtained with unit pivots and a unit residual is a contradiction in every residue field of the algebra, hence at all eight branch points, hence over `Qbar`.

So no root of `11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176` extends to a `C_5`-stable `(1,2,3)` ideal containing `F_{5/3}`. Together with section 5.1 and the two branches the previous wave settled, this closes the classification:

**Theorem `[T1]`.** Over `Qbar`, the only `C_5`-stable complete intersections of type `(1,2,3)` whose ideal contains `F_{5/3}` are the two conjugate

```
I_lambda = (3 e_1 - 5 x_5,  e_2 - e_1^2,  e_3 - lambda e_1^3),   lambda = 1 +- (28/375) sqrt 57,
```

defined over `Q(sqrt 57)`.

The reduction to the four ratios presupposes `beta_1, gamma_1, gamma_2, gamma_3` nonzero, which is where the previous wave's treatment of the ten single-generator core equations enters; that part is inherited and not recomputed here `[T3]`.

### 5.4 Controls `[T2]`

- Positive control. In the coordinates of `H` the known family reads `Q = 75 v^2 + u_1 u_4 + u_2 u_3` and `C = 125 (2 - 25 lambda) v^3 - 15 v u_1 u_4 - 15 v u_2 u_3 + u_1^2 u_3 + u_1 u_2^2 + u_2 u_4^2 + u_3^2 u_4`. Membership of `3125 F` on `H` is solved directly as one linear system of `42` equations in `21` cofactor unknowns with no parameter unknowns, with cofactor rank `20`, the one defect being the Koszul syzygy. That both validates the level decomposition and re-derives the witness in the Fourier coordinates.
- Negative control. Moving `lambda` off its quadratic, from `28/375` to `29/375` in the `sqrt 57` coefficient, makes the identical system inconsistent with a unit certificate.

## 6. Task 2.3: chiral `C_5`-stable `(2,2,3)` and liaison

### 6.1 Two parameter-free obstructions on the weight types `[T1]`

A `C_5`-stable ideal of shape `(2,2,3)` has two quadric generators of pure weights `w_1, w_2` and one cubic of pure weight `w_3`, giving `75` unordered types. Two restrictions need no parameters at all.

The weight-zero plane `P(<x_5, u_0>)`. Every monomial in `x_5` and `u_0` has weight zero, so a generator of nonzero weight restricts there to zero. If all three weights are nonzero the restricted ideal is zero and membership forces the restriction of `F` to vanish, but

```
3125 F | = u_0^6 - 10 x_5 u_0^5 + 3125 x_5^6
```

is not zero. Hence at least one of the three weights is zero.

The six coordinate lines `P(<u_k, u_l>)` with `1 <= k < l <= 4`. There the three quadratic monomials `u_k^2, u_k u_l, u_l^2` have pairwise distinct weights modulo `5`, as do the four cubic ones, so each generator restricts to at most one monomial, and `3125 F` restricts to a single monomial as well, namely

```
u_1 u_2: 15 u_1^2 u_2^4     u_1 u_3: 15 u_1^4 u_3^2     u_1 u_4: 20 u_1^3 u_4^3
u_2 u_3: 20 u_2^3 u_3^3     u_2 u_4: 15 u_2^2 u_4^4     u_3 u_4: 15 u_3^4 u_4^2
```

recomputed here from the definition and agreeing with the table the previous wave published for shape `(1,2,3)`. Membership then forces that monomial to be divisible by one of the at most three available generator monomials.

Intersecting the two obstructions leaves `17` of the `75` types, in `5` orbits under the multiplier action `u_k -> u_{ck}`, which sends `w -> c w`:

| orbit representative | members | `D_5`-stable |
| --- | --- | --- |
| `(0, 0, 0)` | `1` | yes |
| `(0, w, 0)` | `4` | no, chiral |
| `(0, w, w)` | `4` | no, chiral |
| `(0, w, 4w)` | `4` | yes |
| `(w, 2w, 0)` | `4` | no, chiral |

The last orbit is the only survivor with two nonzero quadric weights, so it is the genuinely chiral family of the shape. The obstructions used are the coefficients `15`, `20`, `3125` and `1`, so the reduction is valid outside characteristics `2, 3, 5` and in particular over `Qbar`.

### 6.2 Liaison by `(2,2,3)` cannot produce a non-Koszul residual `[T1]`

**Proposition.** Let `S = V(f_1, f_2, f_3)` be a complete intersection of type `(1,2,3)` in `P^5` with `f_1` linear. Then every complete intersection `Y = V(A, B, C)` of type `(2,2,3)` containing `S` splits as `Y = S cup D` with `D` again a complete intersection of type `(1,2,3)`.

*Proof.* The degree-two part of the ideal of `S` is `f_1 S_1 + <f_2>`, so `A = f_1 m_1 + alpha f_2` and `B = f_1 m_2 + beta f_2`. If `alpha` and `beta` both vanish then `(A, B, C)` contains no form cutting `V(f_1)` properly and `V(A, B, C)` is not of codimension three, so one of them is nonzero; say `beta`. Then `beta A - alpha B = f_1 (beta m_1 - alpha m_2) = f_1 m`, so `(A, B, C) = (f_1 m, B, C)` and

```
V(A, B, C) = V(f_1, B, C) u V(m, B, C).
```

On `V(f_1)` the form `B` reduces to `beta f_2` and `C` reduces to its `f_3` coefficient times `f_3`, so the first piece is `S`; the second is the complete intersection `V(m, B, C)` of type `(1,2,3)`. `qed`

So the `(2,2,3)` linkage route returns a Koszul residual, and when that residual also lies on `X_{5/3}` its class is the Koszul class again, on which `lambda_{5/3}` vanishes by section 4.2. Section 4.4 exhibits the one linkage that does stay on `X`, the type `(5,2,3)` residual of degree `30`, with the same conclusion. The brief's phrase "`(1,2,3)`-linked non-Koszul residual surfaces" therefore has an empty answer for `(2,2,3)` linkage in `P^5`.

### 6.3 A degrees-of-freedom count, and why it decides nothing `[T2]`

For each surviving orbit the free parameters are the coefficients of the two quadrics and the cubic,
less one scaling each and less the redundancy `C -> C + l_1 Q_1 + l_2 Q_2`, and the conditions are the
codimension of the degree-`6` weight-zero part of the ideal generated by generic forms of those
weights, computed from the graded dimensions with the three Koszul syzygies subtracted. The graded
dimensions of `S_d` in the Fourier coordinates are `(2,1,1,1,1)` in degree `1`, `(5,4,4,4,4)` in degree
`2`, `(12,11,11,11,11)` in degree `3`, `(26,25,25,25,25)` in degree `4` and `(94,92,92,92,92)` in
degree `6`, by weight. The result:

| orbit | free parameters | conditions | expected dimension |
| --- | --- | --- | --- |
| `(0,0,0)` | `15` | `39` | `-24` |
| `(0,w,0)` | `15` | `38` | `-23` |
| `(0,w,w)` | `14` | `38` | `-24` |
| `(0,w,4w)` | `14` | `39` | `-25` |
| `(w,2w,0)` | `15` | `38` | `-23` |

The same count applied to shape `(1,2,3)`, where two complete intersections are known to exist, gives
`7` parameters against `23` conditions, expected dimension `-16`, for the type `(0,0,0)` that carries
them. So a strongly negative count is what the existing family also shows, and the count has no
predictive power for this target: `F_{5/3}` is special precisely because of the cancellations that
make such a count wrong. The table is recorded because it quantifies how far from generic any witness
would have to be, and it is explicitly not evidence that the shape is empty.

### 6.4 Open boundary `[T3]`

Whether any of the five surviving weight orbits carries an actual `C_5`-stable `(2,2,3)` complete intersection whose ideal contains `F_{5/3}` is not decided here. What is ruled out is the `58` of `75` weight types that the weight-zero plane and the six coordinate lines kill, by an argument that uses no parameters. What is untouched is the parameter level: for each surviving orbit the quadrics and the cubic still carry between `4` and `12` free coefficients, and deciding membership there needs either the uniform left syzygy certificates the `(2,2,2)` sub-thread used or a graded lift of the kind section 5.3 carries out for `(1,2,3)`. No claim is made that the shape is empty, and no claim is made that a chiral witness exists.

Two further boundaries. A surface whose `C_5`-orbit has size `5` is invisible to this search, as in every earlier shape. And `lambda_{5/3}(ch(D)) != 0` remains unwitnessed on `X_{5/3}`: every class this thread evaluates, the `(1,2,3)` Koszul class and its `(5,2,3)` linked residual, gives `0`, and the reason in both cases is the transposition parity of section 4.2 rather than a coincidence `[T3]`.

## 7. New structural observations

1. **The residue route to `rank(H_P)` over a ring.** Replacing the degree-`24` socle functional of the Jacobian ring by the Grothendieck residues of the fourteen six-form complete intersections turns an intractable computation over `Z / 13^k` into fourteen `209 x 169` kernels. The bridge is the transformation law `Res_g(h det A) = Res_f(h)` together with the observation that the change-of-basis matrix from the surface tuple to the partial derivatives of `F` has determinant `± P_S`. The symmetry of `phi_i(P_j)` is the certificate that all fourteen normalisations share one socle functional `[T1]`.
2. **Thinness of the rank-`426` locus.** Over `F_13`, candidates `0` through `12` of the deterministic weight sequence fail to reach `rank(H_P) = 426`, candidate `0` being the witness residue weight vector, for which the rank is exactly `425`; candidate `13` is the first to reach `426`. The determinant of the `426 x 426` block is a form of degree `426` in fourteen variables, so a high vanishing rate over a small field is not surprising, but the effect is large enough to matter when picking weights `[T1]`.
3. **Two presentations of the same lift.** The `686`-equation joint system and the `531`-equation incidence scheme of Wave 2j have differential kernels of the same dimension `133` and produce identical cross ratios to `16` digits. The joint system needs no chart variables and no Weil restriction, at the cost of `22` dependencies among its rows `[T1]`.
4. **Parity is not broken by small chirality.** Replacing `f_3` by the chiral `f_3 + x_0^3`, which is a Koszul division of a different sextic, still gives all `28` `V_0` coordinates zero. Breaking `S_5` in one generator is not enough to make the functional see the class; the other five forms staying symmetric appears to be enough to force the orbit sums to cancel. No proof is offered `[T4]`.

## 8. How to run

```
python3 verify_wave2p_t5p.py --quick     # 43.3 s from an empty build cache, 35.9 s warm
python3 verify_wave2p_t5p.py             # 17 checks, 88.1 s: adds 13^16 blind, 13^16 and 13^32 lifts, the Wave 2j cross check
python3 verify_wave2p_t5p.py --full      # 23 checks, 535.1 s: adds every planted fault and the degree 12 lattice sweep
```

Options: `--cxx PATH`, `--only task1|task2`, `--keep-going`, `--receipt PATH`. A cold start compiles the two C++ programs, under `4` s each on an Apple M4 Max. Quick mode runs the blind solver at `13^8` with its audit, the joint lift at `13^8` and `13^64`, the lattice probe with both positive controls, the rational evaluation of `lambda_{5/3}`, the Fourier self check, the `Qbar` closure and the `(2,2,3)` weight types. Timings in the receipts scale with machine load, which the receipt records.
