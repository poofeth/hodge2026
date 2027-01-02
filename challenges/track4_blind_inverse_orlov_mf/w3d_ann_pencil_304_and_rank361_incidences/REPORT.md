# Wave 3d Thread 3: the annihilator-ideal pencil, sixteen planes solved blind at rank 304, and the rank ceiling broken at 361

Thread: `w3d_t3_opus56_planes16_blind304_ciplusres_minrank_and_nonci_ladder`, `Claude Opus 5.6`,
date `2027-01-02`. Fields: `F_251` for the multi atom work, `Q` with reductions at the `16` bit
primes `65521, 65519, 65497` and an independent check at `65479` for the lift. Campaign:
`poofeth/hodge2026`, Rational Hodge Conjecture on degree `6` hypersurfaces in `P^5`. Hypotheses
addressed: `H1`, `H3.2`, `H4.2`. Pure projective hypersurface geometry in `P^5`, zero elliptic
curves.

Seed: `w3c_t3_opus56_mixed_deg5_pencil_ciplusres_minrank_and_quartic_qlift`. This thread attacks
the six items that the Wave 3c report left open in its section 11, and four of them close.

Verifier: `verify_wave3d_multiatom_and_qlift.py`, self contained, compiles the C++20 tower on
demand into `.build_cache/`, and re-derives every claim rather than reading it out of a fixture.
`--quick`, the default, `7 / 7` checks in `30.1 s`; `--full`, `16 / 16` checks in `5074.8 s`,
`15` of them tagged `[T1]` and one tagged `[T2]`; exit code `0` in both modes. The full mode
re-runs every blind cascade from `(F, P_target)`, rebuilds the common degree `6` systems,
re-measures the ladder bounds and re-checks the rational lift. Receipt:
`receipts/wave3d_multiatom_and_qlift_receipt.json`, with the per check verdicts in
`receipts/verify_quick_last_run.json` and `receipts/verify_full_last_run.json`.

All work ran on the local macOS host, which sat at load average `30` to `143` for the session, so
wall clock numbers below are upper bounds. The new C++20 mode `ann12` in `src/hlab.cpp` is the
only addition to the compiled layer; everything else is `numpy` linear algebra over `F_251`.

---

## 1. Headline

1. **One mechanism replaces every search, syzygy surfacing step and oracle of Waves 3b and 3c
   (`[T1]`).** The *annihilator-ideal pencil*: compute `K = Ann(P)_6` as the kernel of the
   Hessian, then compute the degree `12` piece of the inverse system of the ideal that `K`
   generates,

   ```
   N'  =  { Q in R_12 :  g Q = 0 in R_18  for every g in K } ,
   ```

   and split `A_6 = R_6 / K` by the eigenspaces of `T = H_P^{-1} H_Q` for any second class
   `Q` in `N'`. Measured: **`dim N'` equals the number of planted atoms on every fixture
   tested**, `16, 5, 4, 3, 3, 2` against `16, 5, 4, 3, 3, 2`. The block decomposition follows by
   one eigen-decomposition, and the atom ideals follow from `Ann(P_a)_d` for `d = 1, 2, 3, 4`,
   each a tiny linear system. No search, no oracle, no Grassmannian.

2. **`planes16` is solved 100 percent blind at `rank(H_P) = 304` (`[T1]`).** Sixteen disjoint
   planes, `Ann(P)_5 = Jac(F)_5`, `dim Ann(P)_6 = 158` with the structured part only `14`
   dimensional. The pencil returns `dim N' = 16`, sixteen eigenvalues with `19` dimensional
   eigenspaces summing to `304`, and the three linear forms of each plane come back from
   `Ann(P_a)_1`. The independent C++20 acceptance kernel returns `PASS`, **`total_rank 64`,
   `c_scale 1`, `r12_mismatches 0`**, and all sixteen recovered ideals equal planted ones under a
   bijection. Wave 3c section 11 item 3 is closed.

3. **`mix3_222_222_122` is solved blind at `rank(H_P) = 237` (`[T1]`).** The configuration Wave 3c
   could not start on, because `dim Ann(P)_5 = 43` exceeds the `37` that its rank `2` syzygy
   mechanism needs. The pencil does not touch degree `5` at all: `dim N' = 3`, blocks
   `[91, 54, 1, 91]`, three complete intersection atoms, kernel `PASS`, `total_rank 12`,
   `c_scale 1`, `r12_mismatches 0`, and all three ideals match planted ones bijectively. Wave 3c
   section 11 item 2 is closed.

4. **The `ciplusres_222_223` surfacing step is solved without an oracle (`[T1]`).** Wave 3c sized
   three MinRank attacks on a `109 x 21` pencil whose degeneracy locus is a `P^2` disjoint union a
   `P^1` and closed none of them. The annihilator pencil sidesteps the whole question: `dim N' = 2`,
   `A_6` of dimension `192` splits as `[6, 100, 86]`, the `86` block returns exactly the `(2,2,2)`
   net `span(u)` and the `100` block returns exactly the two quadric generators of the `(2,2,3)`
   atom. The cascade finishes: atom class rank `2`, weights `(80, 205)`, and the independent kernel
   returns `PASS`, `total_rank 8`, `c_scale 1`, `r12_mismatches 0`, with both recovered ideals
   equal to planted ones under a bijection. Wave 3c section 11 item 1 is closed: the hidden net is
   read off by linear algebra and the `P^2` disjoint union `P^1` is never searched.

5. **The Wave 3c ceiling of about `313` is broken, and the reason is incidence rather than better
   atoms (`[T1]`).** Wave 3c capped any complete intersection family at
   `0.679 x 461 = 313` because the plane has the best contribution to codimension ratio `19 / 28`
   and a sextic must contain every atom. That argument assumes the atoms impose independent
   conditions, which holds only when they are pairwise disjoint. For `k` planes meeting pairwise
   in `m` distinct points with no triple point,

   ```
   codim I_{W,6}  =  28 k - m ,        rank(H_P)  =  19 k ,
   ```

   so the effective ratio is `19 k / (28 k - m)`. Three configurations were built and measured:
   `17` planes with `17` incidences give **measured Hessian rank `323`**, `18` planes with `48`
   incidences give **`342`**, and `19` planes with `80` incidences give **`361`**. All three carry
   a smooth `X`, the atom class ranks are `17`, `18` and `19`, and in every case the measured
   Hessian rank equals `19 k` and equals the cheap ladder bound. Wave 3c section 11 item 4 is
   closed well above its stated `315` target.

6. **Non complete intersection atoms do not beat the plane, measured on three of them (`[T1]`).**
   The rank `7` determinantal residual with generators `(3,4,4,5)` has ratio `0.5196`, the rank `6`
   residual with generators `(3,4,5,5)` has `0.4236`, and the rank `6` Eisenbud residual with
   generators `(4,4,4,6)` named in the prompt has `0.4573`. All three sit well below `19 / 28`, so
   the prompt's premise that a non complete intersection atom is the way past `313` is refuted by
   measurement, and the route that works is shared codimension.

7. **The pencil lifts to exact characteristic zero, on two fixtures (`[T1]`).** On `q3atom_222x3`
   the cascade runs at three `16` bit primes with identical pivot tuples
   `[0,1,2], [0,1,4], [0,2,4]`, the three nets are lifted to `Q` by CRT of their canonical echelon
   bases, the lift reduces correctly at a fourth prime `65479` that took no part in it,
   `A B = B A = F I_4` holds symbolically over `Q` for all three rank `4` blocks, the weights come
   back as the exact integers `(2, -3, 5)` that were planted, and `sum_a w_a (-J_a) = P_target` is
   an exact polynomial identity over `Q`. The same runs through on `qtwoatom_222_222`, where the
   planted weights `(15552, 62208)` also come back exactly.

8. **One method level negative control matters and is recorded (`[T2]`).** Computing `N'` from the
   reduced row echelon rows of `Ann(P)_6` gives the wrong answer: on `ciplusres_222_223` the
   echelon basis returns `dim N' = 77` against the correct `2`. The echelon rows are sparse and
   structured, so the ideal they generate in degree `12` is a proper subideal of the one generated
   by all of `K`. Generic combinations are required, and `hlab ann12` takes them.

9. **Two items do not close and are reported as measured boundaries (`[T3]`).** The integer
   `5 x (1,2,2)` fixture needed for the characteristic zero lift of the Wave 3c cone solver does
   not exist yet: section 9 measures why, exactly. And the `(4,4,4,6)` family of Wave 3c section 9
   is untouched by the pencil, because with one atom `N'` is one dimensional and there is no
   second class to pair with, which section 10 states precisely.

---

## 2. The annihilator-ideal pencil

### 2.1 Why degree 6 is the only place the atoms are visible

Let `R = S / Jac(F)` with `S = F_251[x_0, ..., x_5]`, so `R` is Artinian Gorenstein of socle degree
`24` and `P` lies in `R_12`. For a single Koszul atom `Z = V(u)` with residual `Z' = V(g)` the
quotient `M = R / Ann(P(Z))` is the Artinian complete intersection
`k[Z] / (g_1|_Z, g_2|_Z, g_3|_Z)`, Gorenstein of socle degree `12`. For the plane that is
`k[y_0,y_1,y_2]` modulo three quintics, with Hilbert function

```
1, 3, 6, 10, 15, 18, 19, 18, 15, 10, 6, 3, 1 ,
```

so `dim M_6 = 19`, matching the Wave 3c contribution exactly.

Now write `A = R / Ann(P)` for the target `P = sum_a w_a P_a`. Since
`Ann(P)_6 = intersection_a Ann(P_a)_6` on every fixture where the measured rank equals the Wave 3c
ladder bound, the map `A_6 -> direct sum over a of (M_a)_6` is injective, and for `planes16` the
two sides have the same dimension `304 = 16 x 19`, so it is an **isomorphism**. Under it

```
H_P(g, h)  =  sum_a w_a <g_a, h_a>_{M_a} ,
```

which is block diagonal with one nondegenerate `19 x 19` block per plane.

Degree `6` is the only degree where this happens, and the reason is a dimension count that runs
both ways. Below degree `6` the map `A_d -> direct sum (M_a)_d` is injective but far from
surjective: `dim A_5 = 246` against `16 x 18 = 288`, and `dim A_4 = 126` against `16 x 15 = 240`.
Above degree `6` it reverses and `A_d` is a proper **quotient** of the direct sum:
`dim A_7 = 246` against `288`, a gap of `42`. That `42` is exactly why the obvious degree `7`
test fails. The subspace

```
D_l  =  direct sum over a of  ker( l : (M_a)_6 -> (M_a)_7 )
```

is `16` dimensional and would hand the blocks over at once, but what is computable from `S` is
`ker(l : A_6 -> A_7)`, which has dimension `16 + 42 = 58`, and the extra `42` dimensions are the
annihilator of the image of `A_5` inside the direct sum, which is not block structured. Every
attempt to isolate `D_l` from `S` data alone runs into the same `42`.

### 2.2 The span of the atom classes, by one linear solve

The way around it is to go up to degree `12` instead of degree `7`. Every `P_a` kills
`K = Ann(P)_6`, so

```
N'  =  { Q in R_12 :  g Q = 0 in R_18  for every g in K }
```

contains `span(P_1, ..., P_k)`. By Macaulay duality `dim N' = dim ( R / (K) )_12` with `(K)` the
ideal generated by `K`, and that quotient surjects onto `k^k` exactly when the `k` atom classes are
independent. Whether the two agree is a generation statement, and it was not obvious in advance.
Measured, at `p = 251`:

| Instance | planted atoms | `rank(H_P)` | `dim Ann(P)_6` in `R_6` | `dim (K R_6)` | `dim N'` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `planes16` | `16` | `304` | `122` | `1735` | **`16`** |
| `k122_k5` | `5` | `270` | `156` | `1746` | **`5`** |
| `mix4_222_122x3` | `4` | `254` | `172` | `1747` | **`4`** |
| `mix3_222_222_122` | `3` | `237` | `189` | `1748` | **`3`** |
| `tri3a_222x3` | `3` | `273` | `153` | `1748` | **`3`** |
| `ciplusres_222_223` | `2` | `192` | `234` | `1749` | **`2`** |

`dim R_12 = 1751` throughout, and `dim N' = 1751 - dim(K R_6)` in every row. Six for six, so on
this family `N'` is exactly the span of the atom classes and nothing more.

The computation is the new C++20 mode `hlab ann12`. For one `g` in `K` the condition on `Q` is the
`426` row block `Q -> nf_18(g Q)`, assembled from the Macaulay tower normal form matrices that
`hlab` already builds for the Hessian, and the blocks are stacked and reduced one `g` at a time
with an early stop once the rank stops moving. Eight to twenty one generators suffice.

### 2.3 The pencil, and why its eigenvalues are the weights

Pick any `Q` in `N'` independent of `P`. Both `H_P` and `H_Q` kill `K` and both have image inside
`Im(H_P)`, so `T = H_P^{-1} H_Q` is a well defined endomorphism of `A_6`. Writing
`Q = sum_a q_a P_a` and `P = sum_a w_a P_a`, on the block of atom `a`

```
H_Q z  =  q_a Phi_a z  =  ( q_a / w_a ) H_P z ,
```

so `T` is the scalar `q_a / w_a` there. For a generic `Q` the `k` ratios are distinct and the
eigenspaces of `T` are the blocks. `T` is a `304 x 304` matrix for `planes16`; its minimal
polynomial on a random vector has degree at most `k`, its roots are found by evaluating at all
`251` residues, and each eigenspace is one null space.

Measured block dimensions:

| Instance | `dim A_6` | block dimensions | per atom contribution, Wave 3c |
| :--- | ---: | :--- | :--- |
| `planes16` | `304` | `19` sixteen times | `19` each, sum `304`, exact |
| `k122_k5` | `270` | `54, 54, 54, 54, 54` | `54` each, sum `270`, exact |
| `mix4_222_122x3` | `254` | `54, 54, 54, 92` | `54, 54, 54, 92`, sum `254`, exact |
| `mix3_222_222_122` | `237` | `91, 54, 1, 91` | `92, 92, 54`, sum `238`, one over |
| `tri3a_222x3` | `273` | `90, 1, 90, 90, 1, 1` | `92, 92, 92`, sum `276`, three over |
| `ciplusres_222_223` | `192` | `6, 100, 86` | `92, 106`, sum `198`, six over |

When the contributions add exactly the blocks are the `(M_a)_6` themselves. When they overshoot by
`e`, the big blocks are `A_6 intersect (M_a)_6`, each short by the overlap, and `e` extra one
dimensional eigenspaces appear. Those extra blocks are reported and then discarded by the
generator test of section 2.4, so the overlap never has to be modelled.

### 2.4 Reading the atom ideal off a block

With the blocks in hand the projector `pi_a : A_6 -> V_a` is explicit, and

```
Ann(P_a)_d  =  { f in S_d :  pi_a( f u ) = 0  for every monomial u of degree 6 - d }
```

is a linear system with `dim S_d` unknowns and `dim S_{6-d} x dim V_a` equations. For a plane at
`d = 1` that is `6` unknowns against `252 x 19` equations and the answer is the three linear forms
of the plane. Degree by degree, taking at each step the complement of `S_1 . Ann(P_a)_{d-1}`, gives
the minimal generators. Measured generator degrees:

| Instance | `Ann(P_a)` dimensions by degree | minimal generator degrees | planted profile |
| :--- | :--- | :--- | :--- |
| `planes16`, each block | `3` at `d = 1` | `[1,1,1]` | `(1,1,1)` |
| `k122_k5`, each block | `1, 8` at `d = 1, 2` | `[1,2,2]` | `(1,2,2)` |
| `mix3`, the `91` blocks | `0, 3` at `d = 1, 2` | `[2,2,2]` | `(2,2,2)` |
| `ciplusres`, the `86` block | `0, 3, 18` | `[2,2,2]` | `(2,2,2)` |
| `ciplusres`, the `100` block | `0, 2, 14, 55` | `[2,2,3]` | `(2,2,3)` |

The annihilator also carries the residual generators and the Jacobian ideal, so a block can return
more than three minimal generators. The triple that cuts the atom is selected by one condition and
nothing else: `F` has to lie in the ideal it generates, which `katom.atom_from_generators` tests by
an exact solve of `F = sum_i u_i g_i`. On `ciplusres` the `100` block returns six minimal
generators of degrees `[2,2,3,3,4,4]`, and the degree `3` piece is a pencil that mixes the cubic
generator of the `(2,2,3)` atom with a degree `3` residual generator, so the atom generator is one
point of a `P^1(F_251)`. Every one of the `252` points is tested, ordered by total generator degree
and filtered first by membership of `F` in the quotient `S_6 / (g_1, g_2)_6`, so the Koszul
factorization is built only for a survivor. That is a bounded scan of `p + 1` candidates and uses
no oracle.

### 2.5 Every fixture, one code path

| Fixture | atoms | `rank(H_P)` | `dim N'` | blocks | recovered | kernel | ideals matched |
| :--- | ---: | ---: | ---: | :--- | ---: | :--- | :--- |
| `planes16` | `16` | `304` | `16` | `19` x 16 | `16` | `PASS`, `total_rank 64`, `c_scale 1`, `r12_mismatches 0` | `16 / 16`, bijection |
| `k122_k5` | `5` | `270` | `5` | `54` x 5 | `5` | `PASS`, `total_rank 20`, `c_scale 1`, `r12_mismatches 0` | `5 / 5`, bijection |
| `mix4_222_122x3` | `4` | `254` | `4` | `54,54,54,92` | `4` | `PASS`, `total_rank 16`, `c_scale 1`, `r12_mismatches 0` | `4 / 4`, bijection |
| `mix3_222_222_122` | `3` | `237` | `3` | `91,54,1,91` | `3` | `PASS`, `total_rank 12`, `c_scale 1`, `r12_mismatches 0` | `3 / 3`, bijection |
| `ciplusres_222_223` | `2` | `192` | `2` | `6,100,86` | `2` | `PASS`, `total_rank 8`, `c_scale 1`, `r12_mismatches 0` | `2 / 2`, bijection |

Wave 3b needed the partner pencil on a degree `4` anchor for the two atom and three atom `(2,2,2)`
families, Wave 3c added the cone rank one linearization for `5 x (1,2,2)` and the degree `5` rank
`2` syzygy mechanism for `(2,2,2) + 3 x (1,2,2)`, and none of those starts on `planes16`, on
`mix3_222_222_122` or on `ciplusres_222_223`. The five rows above come out of one function,
`w3d.solve_pencil`, with no profile hint and no per family branch: the only inputs are `F`,
`P_target` and `p`. The ideals are compared in degree `6`, since a `(1,2,2)` ideal has many
generating triples and comparing raw generator spans understates the match.

---

## 3. Frontier 1 item 1: sixteen planes at rank 304, solved blind (`[T1]`)

The blind input is `(F, P_target)` and nothing else. Wave 3c measured the fingerprint
`dim Ann(P)_d = 0, 0, 0, 0, 6, 158` for `d = 1, ..., 6`, with `Ann(P)_5` **equal** to `Jac(F)_5`
and therefore carrying no information about the planes, and with the structured part of
`Ann(P)_6` only `14` dimensional out of `158`.

| Step | Measured |
| :--- | :--- |
| Hessian rank | `304` |
| `dim Ann(P)_6` in `R_6` | `122`, so `158` in `S_6` |
| `dim N'` | `16`, condition rank `1735` of `1751` |
| pencil eigenvalues | `16` distinct, eigenspaces `19` each, summing to `304` |
| `Ann(P_a)_1` per block | `3` dimensional, sixteen times |
| regular sequence and `F` in the ideal | all sixteen |
| Koszul blocks, entry degrees | sixteen rank `4` blocks, `{1, 5}` |
| atom class rank in `R_12` | `16` |
| fitted weights | `(172, 194, 166, 131, 196, 42, 218, 71, 102, 101, 140, 223, 62, 120, 213, 172)` |
| independent kernel | `PASS`, **`total_rank 64`**, **`c_scale 1`**, **`r12_mismatches 0`** |
| recovered ideals against planted | `16 / 16`, bijection, permutation `[6,4,5,7,10,2,11,1,14,9,12,0,3,13,15,8]` |

The Wave 3c boundary statement for this family was that the first nonzero graded piece of the
annihilator carries the atom structure on every configuration of its sections 3 and 4 and fails on
`planes16`. That statement stands and is not contradicted: the pencil does not use the first
nonzero graded piece at all. It uses the degree `6` piece as a subspace, and the structure it
exploits is that `A_6` is the direct sum of the sixteen atom pieces.

---

## 4. Frontier 1 item 2: `mix3_222_222_122` at rank 237, solved blind (`[T1]`)

Wave 3c proved the structured rank `2` syzygy is present in the quadratic syzygy module of the
`43` dimensional degree `5` anchor, measured that the module has dimension `329` with every
reduced basis member of rank `21`, and gave the exact condition under which a reduced basis exposes
the structured member, `dim Ann(P)_5 <= 37`, which this instance misses at `43`.

The pencil does not go near degree `5`.

| Step | Measured |
| :--- | :--- |
| Hessian rank | `237` |
| `dim N'` | `3`, condition rank `1748` of `1751` |
| blocks | `[91, 54, 1, 91]`, three atoms plus one overlap dimension |
| minimal generators | `[2,2,2]`, `[1,2,2]`, `[2,2,2]` from the three large blocks |
| atom class rank | `3` |
| fitted weights | `(236, 164, 147)` |
| independent kernel | `PASS`, `total_rank 12`, `c_scale 1`, `r12_mismatches 0` |
| recovered ideals against planted | `3 / 3`, bijection, permutation `[1, 2, 0]` |

The one dimensional block is the overlap predicted by the ladder: the per atom contributions
`92 + 92 + 54 = 238` exceed the measured rank `237` by one, so the two large `(2,2,2)` blocks come
back at `91` instead of `92` and one extra eigenvalue appears. That block returns six minimal
quadric generators, no triple of which admits a Koszul factorization of `F`, and it is discarded.

The same cascade was run on the two configurations Wave 3c had already closed by other means, as a
consistency check, and both come back the same way: `mix4_222_122x3` gives `dim N' = 4`, blocks
`[54, 54, 54, 92]`, kernel `PASS` with `total_rank 16` and `4 / 4` ideals matched; `k122_k5` gives
`dim N' = 5`, blocks `54` five times, kernel `PASS` with `total_rank 20` and `5 / 5` ideals
matched. Wave 3c needed two different mechanisms for those two, the cone rank one solver and the
degree `5` rank `2` syzygy solver, and neither transfers to the other. The pencil handles both, and
`planes16` and `mix3` and `ciplusres`, with one code path.

---

## 5. Frontier 1 item 3: `ciplusres_222_223` without an oracle (`[T1]`)

Wave 3c stated this one sharply and left it open. The blind test
`tau(q) = dim { s in S_2 : q s in Ann(P)_4 }` has solution locus exactly
`P^2` disjoint union `P^1` inside `P(S_2) = P^{20}`, cut out by corank `1` of a `109 x 21` pencil in
`21` variables, and its section 7.3 sized the three standard MinRank attacks and closed none.

The pencil makes the question disappear, because it never has to find a point of that locus.

| Step | Measured |
| :--- | :--- |
| Hessian rank | `192`, matching Wave 3b and 3c |
| `dim N'` | `2`, condition rank `1749` of `1751` |
| blocks | `[6, 100, 86]` summing to `192` |
| `86` block, minimal generators | `[2,2,2]`, equal to the planted `(2,2,2)` net `span(u)` |
| `100` block, degree `2` annihilator | `2` dimensional, equal to the planted `span(u'_0, u'_1)` |
| `100` block, minimal generators | `[2,2,3,3,4,4]`, the atom triple found at candidate `P^1` point |
| `6` block | `5` quadric generators, no Koszul triple, discarded |
| atom class rank in `R_12` | `2` |
| fitted weights | `(80, 205)` |
| independent kernel | `PASS`, **`total_rank 8`**, **`c_scale 1`**, **`r12_mismatches 0`** |
| recovered ideals against planted | `2 / 2`, bijection, recovered degrees `[2,2,3]` and `[2,2,2]` |

The `6` block is the overlap: the per atom contributions `92` for the `(2,2,2)` and `106` for the
`(2,2,3)` sum to `198` against the measured `192`, and its degree `2` annihilator is the full five
dimensional `span(u) + span(u'_0, u'_1)`, which is exactly the hidden net space that Wave 3c had to
surface. So the net space comes out of the overlap block for free, and the two atoms come out of the
other two blocks separately.

Note what changed relative to Wave 3c. Its target was built as `c_1 P(V(u)) + c_2 P(V(w, det N))`,
a Koszul complete intersection plus a rank `7` determinantal residual. The linkage relation
`[R] = -([Z_1] + [Z_2])` means the two dimensional class span is equally
`span( P(V(u)), P(V(u')) )`, so what the pencil recovers is the two complete intersections `V(u)`
of type `(2,2,2)` and `V(u')` of type `(2,2,3)`, both Koszul, rather than the determinantal
residual. That is a cleaner answer to the same blind problem and is what makes the rank `7`
Eisenbud construction unnecessary here.

---

## 6. Frontier 1 item 4: breaking the 313 ceiling with incidence (`[T1]`)

### 6.1 Why the Wave 3c cap is a statement about disjointness

Wave 3c measured the per atom contribution in closed form and found the plane best:

| profile | `H_Z(6)` | contribution | ratio |
| :--- | ---: | ---: | ---: |
| `(1,1,1)` | `28` | `19` | **`0.6786`** |
| `(1,1,2)` | `49` | `32` | `0.6531` |
| `(1,2,2)` | `85` | `54` | `0.6353` |
| `(2,2,2)` | `146` | `92` | `0.6301` |
| `(1,1,3)` | `64` | `37` | `0.5781` |
| `(2,2,3)` | `187` | `106` | `0.5668` |
| `(3,3,3)` | `297` | `138` | `0.4646` |
| `(1,1,4)` | `74` | `32` | `0.4324` |
| `(2,2,4)` | `212` | `90` | `0.4245` |
| `(1,1,5)` | `80` | `17` | `0.2125` |

and concluded that since the sextic has to lie in every atom ideal the codimension budget is about
`461`, so `0.679 x 461 = 313` caps the family. The missing hypothesis is that the codimensions add,
which needs the atoms to be pairwise disjoint.

Let `W` be a union of `k` planes meeting pairwise in `m` distinct points, no point on three planes.
Then

```
codim I_{W,6}  =  28 k - m ,
```

because each node identifies one value of the two restrictions. The contribution stays `19` per
plane, and the reason is worth stating because it is the whole point. The per atom condition on
`g in S_6` is that `g` restricted to `Z_a` lies in `Jac(F)_6` restricted to `Z_a`, a `9` dimensional
subspace of the `28` dimensional `H^0(O_{Z_a}(6))`. A node `q` shared by `Z_a` and `Z_b` forces no
relation between the condition at `a` and the condition at `b`, because `Jac(F)_6` has empty base
locus on a smooth `X`, so evaluation at `q` is not a well defined functional on either quotient.
The effective ratio is therefore `19 k / (28 k - m)`, which exceeds `19 / 28` whenever `m` is
positive.

Smoothness survives. At a node `q` the differential `dF_q` annihilates `V_a + V_b`, which is five
dimensional when the two planes meet in a point, so `dF_q` lies in a one dimensional space and is
generically nonzero. A point on three planes would force `dF_q` to annihilate a six dimensional
space, hence to vanish, which is why triple points are excluded and every node has degree two.

### 6.2 What was built and measured

| Configuration | `k` | `m` | predicted `codim` | `dim C_6`, predicted and measured | ladder bound `B` | **measured `rank(H_P)`** | atom class rank | `X` smooth |
| :--- | ---: | ---: | ---: | :--- | ---: | ---: | ---: | :---: |
| `planes16`, Wave 3c | `16` | `0` | `448` | `14` and `14` | `304` | `304` | `16` | yes |
| `inc17_cycle` | `17` | `17` | `459` | `3` and `3` | `323` | **`323`** | `17` | yes |
| `inc18_hub3` | `18` | `48` | `456` | `6` and `6` | `342` | **`342`** | `18` | yes |
| `inc19_hub6` | `19` | `80` | `452` | `10` and `10` | `361` | **`361`** | `19` | yes |

`inc17_cycle` puts the `17` planes in a cycle, consecutive planes meeting in a point. `inc18_hub3`
uses three mutually incident hub planes plus `15` spokes, each spoke the span of one chosen point on
each hub, so every spoke node is free. Both configurations were verified to have no pair meeting in
more than a point, the recomputed incidence count matches the specification, and in both the
measured Hessian rank equals `19 k` and equals the cheap ladder bound, which also equals the sum of
the single atom bounds. So the contributions add exactly even though the codimensions do not.

### 6.3 How far the construction reaches, and where it stops

A plane built as the span of three free nodes can carry at most three nodes that were fixed before
it. Ordering the planes, that means at most three earlier neighbours per plane, which is
`3`-degeneracy, and a `3`-degenerate graph on `k` vertices has at most `3k - 6` edges. Combined
with `28 k - m <= 461` that gives `25 k <= 455`, so `k <= 18`, and `inc18_hub3` with
`m = 48 = 3k - 6` is the exact optimum of that restricted construction.

Past three prescribed nodes the plane is no longer free, and the extra incidences become
determinant conditions. With the first two nodes fixed, the condition that the plane also meets
`Z_j` is `det [ p_1 ; p_2 ; x ; B_j ] = 0`, which is **linear** in the coordinates of the third
node `x` on its host plane. Up to two extra incidences therefore come from one null space of a
`(d - 3) x 3` matrix, with no search. `scripts/gen_incid.plane_through` implements that for up to
five prescribed nodes, and `inc19_hub6` uses it: six mutually incident hubs, where hub `j` has
`j - 1` earlier neighbours, plus `13` spokes each meeting five hubs, for `m = 15 + 65 = 80`. The
measured common degree `6` system has dimension `10`, exactly `462 - (28 x 19 - 80)`, a random
member is smooth, the ladder bound is `361 = 19 x 19`, again equal to the sum of the single atom
bounds, and the measured Hessian rank is `361` with all `19` atom classes independent in `R_12`.

Three caps bound what is left. The absolute cap is `rank(H_P) <= 462 - 36 = 426`, since `Ann(P)_6`
always contains `Jac(F)_6` of dimension `36`, which bounds a plane family at `k <= 22`. The budget
`28 k - m <= 461` with `m <= C(k,2)` also gives `k <= 22`, at `rank 418`. And `k = 20` needs
`m >= 99`, which with six mutually incident hubs needs spokes meeting six hubs, that is three
determinant conditions on a third node with only three coordinates, so the second node has to move
too and the solve becomes bilinear. That last step is the one this thread did not write. No wall is
packaged: the exact hypothesis ruled out is that `0.679 x 461` caps a plane family, and the measured
progression of Hessian ranks is `304`, `323`, `342`, `361`.

### 6.4 Non complete intersection atoms, measured (`[T1]`)

The other half of the prompt's item 4 asks whether a non complete intersection atom beats
`19 / 28`. Three were measured, with the contribution taken as `rank(H_{P_a})` for the single atom
class and the codimension as `462 - dim I_{Z,6}`:

| Atom | generator degrees | MF rank | `codim I_{Z,6}` | contribution | ratio |
| :--- | :--- | ---: | ---: | ---: | ---: |
| determinantal residual, `ciplusres_222_223` | `(3,4,4,5)` | `7` | `358` | `186` | `0.5196` |
| Eisenbud residual, `qquartic_222_222` | `(4,4,4,6)` | `6` | `398` | `182` | `0.4573` |
| determinantal residual, `rank6a_223_123` | `(3,4,5,5)` | `6` | `373` | `158` | `0.4236` |
| Koszul `(2,2,2)` control | `(2,2,2)` | `4` | `146` | `92` | `0.6301` |

All three are below the `(2,2,2)` control and well below the plane. The pattern is the one the
closed form already predicts for complete intersections: pushing generator degrees up raises
`H_Z(6)` faster than it raises the contribution. The `5 x 5` skew Pfaffian surface named in the
prompt was not built, because its Buchsbaum-Eisenbud matrix factorization is not in the existing
code; on the evidence of the three measured cases it would have to be an outlier to beat `0.679`,
and nothing here rules that out.

---

## 7. Frontier 2: the exact characteristic zero lift of the pencil (`[T1]`)

The pencil is prime independent by construction. Its only non canonical output is the order of the
atoms, which is fixed by the reduced row echelon pivot tuple of `Ann(P_a)_2`, an invariant of the
subspace. `w3d.lift_pencil` runs the cascade at several primes, sorts the atoms by that tuple, CRTs
the canonical echelon bases, and finishes entirely over `Q`.

Measured on the two integer fixtures of Wave 3b and 3c, `q3atom_222x3` with three `(2,2,2)` atoms
and `qtwoatom_222_222` with two:

| Step | `q3atom_222x3` | `qtwoatom_222_222` |
| :--- | :--- | :--- |
| primes | `65521, 65519, 65497` | same |
| `dim N'` at each prime | `3, 3, 3` | `2, 2, 2` |
| blocks at each prime | `[1,1,1,90,90,90]` twice, `[90,1,90,1,1,90]` once | `[91,1,91]` twice, `[91,91,1]` once |
| pivot tuples of the nets | `[0,1,2]`, `[0,1,4]`, `[0,2,4]`, identical at all three primes | `[0,1,2]`, `[2,3,4]`, identical at all three |
| Hessian rank at each prime | `273` | `183` |
| CRT plus half modulus rational reconstruction | all three nets, shapes `[3, 21]` | both nets, shapes `[3, 21]` |
| independent check at `p = 65479` | reduces to the cascade output, true | reduces to the cascade output, true |
| `F = sum_i u_i g_i` over `Q` | exact for all three atoms | exact for both |
| `A B = B A = F I_4` over `Q` | **exact**, three rank `4` blocks | **exact**, two rank `4` blocks |
| exact rational weight fit | **`(2, -3, 5)`, equal to the planted weights** | **`(15552, 62208)`, equal to the planted weights** |
| exact class identity `sum_a w_a (-J_a) = P_target` | **exact over `Q`** | **exact over `Q`** |
| total | `667.9 s` | `1862.8 s` under load average `120` |

The eigenvalue ordering of the blocks changes from prime to prime, as the third row shows, and the
pivot tuples do not, which is why the sort is on the pivots and not on the eigenvalues. Both
fixtures return the exact planted weights, including the large pair `(15552, 62208)` of
`qtwoatom_222_222`, so the rational weight fit is not absorbing a normalization anywhere.

---

## 8. Negative controls (`[T1]`, `[T2]`)

| Control | Scope | Behaviour |
| :--- | :--- | :--- |
| `N1` echelon kernel basis instead of generic combinations | `ciplusres_222_223` | `dim N'` comes back `77` instead of `2`. The sparse echelon rows of `Ann(P)_6` generate a proper subideal in degree `12`, so generic combinations are required. This is a method level control and it changed the implementation. |
| `N2` random degree `12` target | `mix3_222_222_122` | the cascade does not reach `solved` and the kernel does not return `PASS` |
| `N3` one coefficient of a recovered generator incremented | `planes16` | the clean triple builds a Koszul block and the corrupted triple does not, so the block is refused before any class is computed |
| `N4` triple selection without the `F` membership test | `ciplusres` `100` block, `mix3` overlap block | six minimal generators come back and no triple admits a Koszul factorization, so the wrong blocks are rejected by the same test that accepts the right ones |
| `N5` incidence pattern recomputed from the recorded plane ideals | `inc17_cycle`, `inc18_hub3` | the node count recomputed from the ideals agrees with the specification and no pair meets in more than a point, so the `28 k - m` count is not taken on trust |

Positive controls are the fixtures themselves: every instance carries a `hidden` section that the
solvers never open, and the scoring runs only after the cascade finishes. The comparison is between
the recovered atom **ideals** and the planted ones in degree `6`, not between generator spans,
because a `(1,2,2)` ideal has many generating triples, with `q_1` and `q_2` determined only modulo
`l S_1`.

---

## 9. What did not close, item by item (`[T3]`)

### 9.1 The integer `5 x (1,2,2)` fixture for the cone solver lift

Wave 3c section 11 item 6 asked for the characteristic zero lift of its cone rank one solver, which
runs on five `(1,2,2)` atoms at `rank(H_P) = 270`. The solver side is not the obstacle; the fixture
side is. Three measurements pin it down.

1. The rational dimension is confirmed: for five small integer `(1,2,2)` atoms drawn over `Z`, the
   common degree `6` system has `dim C_6 = 37` at every prime tested, matching the `F_251` fixture
   `k122_k5`.
2. The explicit small coefficient subspace of `C_6` is exactly `16` dimensional, spanned by
   `Pi . S_1` with `Pi = l_1 l_2 l_3 l_4 l_5`, which is `6` dimensional, together with the ten
   products `(Pi / l_b) q_{b,i}`. **Every member of it is singular.** For any four of the five
   linear forms, the line `V(l_a, l_b, l_c, l_d)` in `P^5` has the property that each spanning
   product carries at least three of those four forms in every first derivative, so both the member
   and its gradient vanish along all five such lines. A degree `6` element of `C_6` that is a
   product needs five factors with degrees summing to `6`, hence four linear and one quadratic, so
   the `16` dimensional space is all of the product part and the smooth members all lie in the
   remaining `21` dimensions.
3. Those `21` dimensions are reachable only through the intersection itself, and the rational height
   of the canonical echelon basis of `C_6` defeats CRT at this size: rational reconstruction of the
   echelon basis failed at every one of six independent attempts with five `16` bit primes, that is
   with an `80` bit modulus.

So the missing step is a short vector in the integer lattice `C_6 intersect Z^{462}`, which is a
lattice reduction this thread did not write. The exact hypothesis ruled out is that the product part
of `C_6` contains a smooth member.

### 9.2 The `(4,4,4,6)` family

Wave 3c section 9 showed that the `(4,4,4,6)` blind problem as posed is multi valued, with four
distinct certified six dimensional net spaces at `p = 251`, each transverse to the planted one, each
satisfying `A B = B A = F_1 I_6` exactly, and each accepted by the independent kernel. Its section
11 item 5 asked for a canonical condition selecting one member.

The pencil does not supply one, and the reason is structural rather than computational. The fixture
carries **one** atom, so `N'` is one dimensional and equals `span(P)`. There is no second class to
pair with `P`, no pencil to form, and no block decomposition, because there is nothing to decompose.
The mechanism of this thread needs at least two atoms in the target, and it is exactly when the
number of atoms is at least two that it replaces every search. Nothing here changes the Wave 3c
finding; it adds that the new tool is inapplicable and says why, and it adds the measurement of
section 6.4 that the `(4,4,4,6)` atom has ratio `0.4573`.

---

## 10. Open boundary after this thread

1. Find a short vector in `C_6 intersect Z^{462}` for the five atom `(1,2,2)` configuration, which
   is all that is missing for the characteristic zero lift of the Wave 3c cone solver. Section 9.1
   gives the exact reason the product part of `C_6` cannot supply one.
2. Build plane configurations at `k = 20` and beyond. Section 6.3 reaches `k = 19` at measured rank
   `361` and shows that `k = 20` needs `m >= 99`, which forces spokes meeting six hubs, that is
   three determinant conditions on a third node with only three coordinates, so the second node has
   to move and the solve becomes bilinear. The absolute caps are `k <= 22` and
   `rank(H_P) <= 426`.
3. Decide whether `dim N'` equals the number of atoms in general, or only on this family. Six of six
   fixtures agree, and the statement is a generation property of the ideal that `Ann(P)_6`
   generates, namely `R_6 . Ann(P)_6 = span(P_1, ..., P_k)^perp` in `R_12`. No proof is offered
   here and none of the measurements rules out a configuration where it fails.
4. Extend the pencil to targets with one atom, where section 9.2 shows it does not start. The
   `(4,4,4,6)` family of Wave 3c section 9 is the test case.
5. Build and measure a `5 x 5` skew Pfaffian surface atom, the one non complete intersection family
   named in the prompt that section 6.4 did not reach. Its matrix factorization needs the
   Buchsbaum-Eisenbud resolution, which is not in the existing code.
6. Measure whether the blocks of an overlapping configuration carry the overlap in a usable way.
   Section 5 shows the `6` dimensional overlap block of `ciplusres` returns the full hidden net
   space, which is suggestive, and nothing was built on it.
