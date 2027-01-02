# Wave 3b Thread 3b: high rank multi atom blind decomposition, the ciplusres closure, and the exact `Q` lift

Thread: `w3b_t3_opus56_highrank_multiatom_and_qlift`, `Claude Opus 5.6`, date `2027-01-01`.
Fields: `F_251` for the multi atom work, `Q` with reductions at `p = 251` and `p = 1009` for the
lift. Campaign: `poofeth/hodge2026`, Rational Hodge Conjecture on degree `6` hypersurfaces in
`P^5`. Hypotheses addressed: `H1`, `H3.2`, `H4.2`.

Verifier: `verify_highrank_multiatom_and_qlift.py`, self contained, compiles both C++20 kernels on
demand, regenerates any missing fixture from its seed, re-runs every blind cascade rather than
trusting fixture metadata, `79 / 79` checks in `3385 s` on a warm Hessian dump cache and `12 820 s` from cold,
exit code `0`.
Receipt: `receipts/highrank_multiatom_and_qlift_receipt.json`.

Twenty instances are scored. Every instance file has a `blind` section holding only
`(F, P_target)` and a `hidden` section that the solvers never open and that is used solely for
scoring.

---

## 1. Headline

1. **`rank(H_P) > 260` is reached and solved blind (`[T1]`).** Three disjoint `(2,2,2)` Koszul
   complete intersection surfaces on a smooth trilinear sextic give `rank(H_P) = 273` on three
   independent instances, and the blind solver recovers all three hidden quadric nets **exactly**
   from `(F, P_target)` alone. The independent C++20 kernel accepts the three reduced rank `4`
   factorizations with fitted weights at `status PASS`, `total_rank 12`, `c_scale 1` and
   `r12_mismatches 0`. This passes the Wave 3 two atom ceiling of `198` by `75`.

2. **A new search free separation mechanism: the partner pencil (`[T1]`).** For `k` atoms whose
   ideals are generated in one degree, the lowest graded piece of the annihilator is the direct
   sum of the `k` partner triples, the quadratic syzygy module of that anchor has dimension
   exactly `k - 1`, and the rank of the syzygy with parameter `lambda` is `3` times the size of
   the support of `lambda`. One generalized eigenvalue problem on a pencil of two generic members
   therefore separates all `k` atoms at once: measured on the trilinear instances, the syzygy
   module has dimension `2`, the rank drops from `9` to `6` at exactly `3` points of
   `P(Syz) = P^1`, each left kernel has dimension `3`, and each net comes back on the nose.

3. **Blind `k` atom recovery for four families (`[T1]`).** `3 x (2,2,2)` at `rank(H_P) = 273`,
   `3 x (1,2,2)` at `162`, `4 x (1,2,2)` at `216`, and `(2,2,2) + 2 x (1,2,2)` at `200`, all
   accepted by the kernel with `c_scale 1` and `r12_mismatches 0`, and in every case the recovered
   complete intersection ideals equal the planted ones exactly.

4. **Exact characteristic zero lift of blind two atom recovery (`[T1]`).** On small integer sextics
   over `Z` that are smooth at both `p = 251` and `p = 1009`, blind recovery is run at three
   independent `16` bit primes, the two nets are lifted to `Q` by CRT of their canonical reduced
   row echelon bases, the lift is confirmed at a fourth prime that took no part in it, and the
   finish is entirely rational: `A B = B A = F I_4` holds symbolically over `Q`, the weights come
   back as the exact rationals that were planted, the class identity is an exact polynomial
   identity over `Q`, and the kernel accepts the lifted blocks modulo both evaluation primes.
   The identity that makes this exact is

   ```
   P_KL(Koszul block of F = sum_i u_i g_i)  =  - det( d(u_0, u_1, u_2, g_0, g_1, g_2) / dx )
   ```

   in `R(F)_12`, measured against the kernel at both primes (check `Q1`). Section 6 item 5 of the
   Wave 3 report is closed for the two atom family.

5. **The `ciplusres` closure is reduced to exactly one step, and a Wave 3 bug is fixed (`[T1]`,
   `[T3]`).** The degree `4` anchor of `ciplusres_222_223` splits exactly as
   `6 + 6 + 2 + 3 = 17`, the linkage syzygy is exhibited with projected rank `5` and projected
   coefficient span **equal to the planted net space**, the commutant split from that net space
   returns `span(u)` and the quadric generators of `u'` exactly, and the chain then closes with
   `PASS`, `total_rank 8`, `c_scale 1`, `r12_mismatches 0` and an exact ideal match. Closing it
   required fixing a genuine defect in the Wave 3 cascade: `complete_net_with_cubic` tried only the
   basis vectors of a complement instead of the projective family of classes, and the planted
   cubic is a combination of them, so the chain would have failed even with the correct net space
   in hand. What remains open is only the surfacing of a rank `5` member of a `26` dimensional
   module by row reduction.

6. **Two premises of the prompt are corrected by measurement and reported as findings.** The
   degree `4` annihilator of a three atom `(2,2,2)` configuration is `9` dimensional, not zero, and
   the degree `6` annihilator is `189` dimensional, not the `62` that the product ideal predicts:
   `Ann` of a sum is much larger than the intersection of the `Ann`s. And `rank(H_P)` tops out near
   `273` across every configuration built here rather than reaching `400+`. Section 4.

---

## 2. The rank ladder (`[T1]`)

For any class `P` in `R(F)_12` on a smooth sextic fourfold,
`rank(H_P) = 462 - dim Ann(P)_6`, since `dim Jac(F)_6 = 36` and
`dim R(F)_6 = dim R(F)_18 = 426` with a perfect pairing into the socle `R(F)_24`. Every row below
is measured twice, once by the C++20 kernel (`hessian_rank` with the Macaulay quotient tower) and
once by the Python downward recursion on the Hessian dump (`462 - dim a_6`), and the two agree on
every instance.

| Instance | atoms | profiles | `dim C_6` | `dim Ann(P)_d`, `d = 1..6` | `rank(H_P)` | blind |
| :--- | :---: | :--- | ---: | :--- | ---: | :--- |
| `tri3a_222x3`, `tri3b_222x3`, `tri3c_222x3` | `3` | `3 x (2,2,2)` | `27` | `0, 0, 0, 9, 54, 189` | **`273`** | solved |
| `k122_k5`, `k122_k5b` | `5` | `5 x (1,2,2)` | `37` | `0, 0, 0, 0, 7, 192` | **`270`** | open |
| `mix4_222_122x3` | `4` | `(2,2,2) + 3 x (1,2,2)` | `61` | `0, 0, 0, 0, 21, 208` | `254` | open |
| `mix3_223_222_122` | `3` | `(2,2,3) + (2,2,2) + (1,2,2)` | `51` | `0, 0, 1, 13, 66, 217` | `245` | open |
| `mix3_222_222_122` | `3` | `2 x (2,2,2) + (1,2,2)` | `86` | `0, 0, 0, 0, 43, 225` | `237` | open |
| `k122_k4` | `4` | `4 x (1,2,2)` | `122` | `0, 0, 0, 1, 52, 246` | `216` | solved |
| `mix3_222_122_122` | `3` | `(2,2,2) + 2 x (1,2,2)` | `146` | `0, 0, 0, 3, 70, 262` | `200` | solved |
| `mix2_333_222` | `2` | `(3,3,3) + (2,2,2)` | `54` | `0, 0, 3, 21, 90, 264` | `198` | measured |
| `mix2_223_223` | `2` | `2 x (2,2,3)` | `105` | `0, 0, 2, 20, 90, 267` | `195` | measured |
| `ciplusres_222_223` | `2` | `(2,2,2)` plus its determinantal residual | | `0, 0, 1, 17, 88, 270` | `192` | see section 5 |
| `twoatom1_222_222` | `2` | `2 x (2,2,2)` | | `0, 0, 0, 15, 90, 279` | `183` | Wave 3 |
| `mix2_333_122` | `2` | `(3,3,3) + (1,2,2)` | `93` | `0, 0, 3, 23, 98, 280` | `182` | measured |
| `k122_k3` | `3` | `3 x (1,2,2)` | `207` | `0, 0, 1, 12, 102, 300` | `162` | solved |
| `rank6a_223_123` | `1` | determinantal residual, deformed | | `0, 0, 4, 29, 112, 304` | `158` | see section 5 |

`dim C_6` is the dimension of the common degree `6` space of the planted ideals, that is the
dimension of the linear system of sextics containing all `k` surfaces. Each `(2,2,2)` ideal has
codimension `146` in `S_6`, each `(1,2,2)` ideal `85`, each `(2,2,3)` ideal `187`, each `(3,3,3)`
ideal `297`, and the measured `dim C_6` matches `462 - sum of codimensions` up to the small
positive corrections the table records. At `k = 6` for `(1,2,2)` the common space collapses to
dimension `1` and its unique member is singular at both primes, which is what bounds that family.

**Construction (`[T1]`).** Plant `k` complete intersections by drawing random forms and testing the
Hilbert function of the quotient against the Koszul prediction through degree `7`, intersect the
degree `6` parts of the ideals, and take a random smooth member. Smoothness of `X` forces the
surfaces to be pairwise disjoint, which is the hypothesis every later argument needs: if `Z_a` and
`Z_b` met at `Q` then writing `F = sum_i u^{(a)}_i h_i` with every `h_i` in `I^{(b)}` gives
`dF(Q) = sum_i h_i(Q) du^{(a)}_i = 0`. On every family through `k = 5` the first random member of
the common system was already smooth.

---

## 3. The partner pencil: blind `3 x (2,2,2)` recovery (`[T1]`)

### 3.1 The anchor is the direct sum of the partner triples

Let `Z_a = V(u^{(a)})` for `a = 1, 2, 3` be disjoint `(2,2,2)` complete intersections on a smooth
sextic `X = V(F)`. Since the surfaces are pairwise disjoint the ideals are pairwise coprime, so
`I^{(1)} cap I^{(2)} cap I^{(3)} = I^{(1)} I^{(2)} I^{(3)}` and `F` lies in the product ideal.
Writing `F = sum_i u^{(1)}_i A^{(1)}_i` with the partner quartics chosen inside
`I^{(2)} I^{(3)}`, which is possible exactly because `F` lies in the product, gives two facts at
once:

* `A^{(1)}_i` lies in `I^{(2)} cap I^{(3)}`, so it annihilates `P(Z_2)` and `P(Z_3)`;
* the transposed Koszul factorization of the same expression carries `-P(Z_1)`, and `A^{(1)}` lies
  in the ideal of the surface that block cuts out, so `A^{(1)}_i` annihilates `P(Z_1)` as well.

Hence every `A^{(a)}_i` lies in `Ann(sum_b c_b P(Z_b))_4`. Measured on `tri3a_222x3`: the degree
`4` anchor has dimension exactly `9 = 3 x 3`, the product ideal contributes `0` in degrees `4` and
`5`, and the first product ideal contribution appears in degree `6` with dimension `27`, which is
the trilinear system itself. Checks `L1`, `M1`, `M6`.

### 3.2 The syzygy module has dimension `k - 1` and its rank is `3` times the support

The `k` expressions `sum_i u^{(a)}_i A^{(a)}_i = F` give, for every `lambda` with
`sum_a lambda_a = 0`, a genuine quadratic syzygy of the anchor

```
sum_a lambda_a ( sum_i u^{(a)}_i (x) A^{(a)}_i )  =  ( sum_a lambda_a ) F  =  0 ,
```

and no other combination vanishes, so the module of quadratic syzygies of the anchor has dimension
exactly `k - 1`. Because the anchor is the direct sum of the blocks, the syzygy with parameter
`lambda` is block diagonal with block `a` scaled by `lambda_a`, and its rank, which is both the
dimension of its entry span in `S_2` and the dimension of its support in the anchor, equals
`3` times the number of nonzero `lambda_a`. Measured: `dim Syz = 2`, and over the whole of
`P(Syz) = P^1(F_251)` the rank is `6` at exactly `3` points and `9` at the other `249`. Checks
`M2`, `M3`.

### 3.3 One generalized eigenvalue problem separates all `k` atoms

Take two generic members `M` and `M'` of the module. Then `M - t M' = sum_a (lambda_a - t lambda'_a)
G_a` drops rank by exactly `3` at the `k` generalized eigenvalues `t_a = lambda_a / lambda'_a`.
Interpolating `det(M_sq - t M'_sq)` on a square block of columns gives a degree `3k` univariate
polynomial whose roots are those eigenvalues, each with multiplicity `3`; at `t = t_a` the left
kernel is the anchor block of atom `a`, and the rows of `M` in that block span the hidden net
`U_a`. Measured on the three trilinear instances: `3` roots in `F_251` each of multiplicity `3`,
the cofactor has degree `0`, the rank at each root is `6`, each left kernel has dimension `3`, the
three recovered nets are pairwise independent with joint rank `9`, and each equals a planted net
exactly. One determinant interpolation and `k` kernels replace any search over `Gr(3, 21)`, which
has about `10^{43}` points over `F_251`. Checks `M4`, `M5`, `B1`, `B3`.

### 3.4 Result

| Instance | blind cascade | atoms recovered | fitted weights | kernel verdict |
| :--- | ---: | :--- | :--- | :--- |
| `tri3a_222x3` | `46 s` | all three nets exactly equal to the planted ones | `(227, 81, 41)` | `PASS`, `total_rank 12`, `c_scale 1`, `r12_mismatches 0` |
| `tri3b_222x3` | `44 s` | all three exactly | fitted | same |
| `tri3c_222x3` | `45 s` | all three exactly | fitted | same |

All nine rank `4` blocks have entry degrees in `{2, 4}` and satisfy `A B = B A = F I_4` exactly on
the Python side, independently of the kernel.

---

## 4. Two corrections to the prompt, measured (`[T2]`)

**Correction 1: `Ann` of a sum is far larger than the intersection of the `Ann`s.** The prompt, and
the obvious first estimate, predict that for three disjoint `(2,2,2)` surfaces the annihilator is
generated by the product ideal, which would give `dim Ann(P)_4 = 0` and
`dim Ann(P)_6 = 27 + 36 - 1 = 62`, hence `rank(H_P) = 400`. Measured:
`dim Ann(P)_4 = 9` and `dim Ann(P)_6 = 189`, hence `rank(H_P) = 273`. The reason is structural.
`Ann(sum_a c_a P_a)_d` is the kernel of `sum_a c_a H_{P_a}`, a single map into `R(F)_{d + 12}`, and
that kernel is bounded below by the intersection of the individual kernels but is generically much
bigger: three maps of rank at most `146` each cannot sum to rank more than `438`, and the measured
value `273` records how much their images overlap. The degree `4` surplus is not noise either: it
is exactly the `9` dimensional span of the three partner triples, which is what the whole cascade
of section 3 runs on, so the correction is what makes the problem solvable rather than harder.

**Correction 2: `400+` is not reached.** Across fourteen configurations spanning `k = 2` to `k = 5`
and five generator profiles, the largest measured `rank(H_P)` is `273`. The per atom cap is
`462 - dim I^{(a)}_6`, that is `146` for `(2,2,2)`, `85` for `(1,2,2)`, `187` for `(2,2,3)` and
`297` for `(3,3,3)`, and a sum of `k` maps cannot exceed the sum of the caps; the measurements sit
well below those sums because the images overlap. The two configurations whose cap is largest,
`3 x (2,2,2)` with cap `438` and `(2,2,2) + 3 x (1,2,2)` with cap `401`, reach `273` and `254`.
Reaching `400+` would need atoms whose degree `6` annihilators are nearly transverse, and no
configuration built here has that property. What the prompt asked for, `rank(H_P) > 260` with
`k >= 3` independent atoms, is delivered twice over, at `273` with a full blind solve and at `270`
as a measured five atom fixture.

---

## 5. Frontier 1a: `ciplusres` and the `(2,2,3) + (1,2,3)` cubic scan

### 5.1 The anchor decomposition, exactly (`[T1]`)

`ciplusres_222_223` plants a `(2,2,2)` complete intersection `Z_1 = V(u)` together with the
determinantal residual `R = V(w, D)` of the `(2,2,2) + (2,2,3)` linkage on one smooth sextic, with
`P_target = c_1 P(Z_1) + c_2 P(R)`. Since `[R] = -([Z_1] + [Z_2])`, the target lies in the plane
spanned by the two Koszul atom classes, so this is a genuine two atom problem for the unequal
profiles `(2,2,2)` and `(2,2,3)`. Measured annihilator `0, 0, 1, 17, 88, 270`, Hessian rank `192`,
matching Wave 3 exactly. The degree `4` anchor splits as

```
17  =  6  (w_3 S_1, generated by the one dimensional cubic anchor)
     + 6  (Segre piece u_i u'_j with deg u'_j = 2)
     + 2  (quartic part of w)
     + 3  (v)
```

with all four pieces verified inside the anchor and jointly spanning all `17` dimensions.
Check `C2`.

### 5.2 The certificate chain after the syzygy is complete (`[T1]`)

Projecting out the stale part `w_3 S_1` kills the terms in which the cubic generator `u'_2` carries
the coefficient, and the linkage syzygy `sum_j u'_j w_j - sum_i u_i v_i = 0` survives with
**projected rank `5`** and projected coefficient span **equal to the planted net space**
`span(u) + span(u'_0, u'_1)`, which is `5` dimensional. That is exhibited explicitly and measured,
not assumed. From that net space:

* the commutant of the multiplication forms `beta_k(q, q') = [q q']_k` in `S_4 / Ann(P)_4` has
  dimension exactly `2`, and its eigenspaces return `span(u)` with `want = 3` and the two quadric
  generators of `u'` with `want = 2`, both exactly equal to the planted spaces (check `C3`);
* the missing cubic generator is pinned by `q t` in `Ann(P)_5` for every `q` in `span(u)`, giving a
  `14` dimensional space of which `12` dimensions come from the short net itself, and enumerating
  the `252` classes of the `2` dimensional quotient finds the generator after `47` tries, yielding
  a `(2,2,3)` complete intersection (check `C4`);
* the two rank `4` Koszul blocks are assembled, the kernel accepts them with `PASS`,
  `total_rank 8`, `c_scale 1` and `r12_mismatches 0`, and the two recovered ideals equal the two
  planted ones exactly (checks `C5`, `C6`).

**A Wave 3 defect, found and fixed.** The Wave 3 routine `complete_net_with_cubic` enumerated only
the basis vectors of a complement of the part generated by the short net. The ideal
`(q_0, q_1, t)` depends only on the class of `t` modulo that part, and the planted generator is a
combination of the complement basis vectors rather than one of them, so the Wave 3 routine returns
`None` even when handed the correct net space. Measured here: the complement has dimension `2`, the
planted class is the `47`th of the `252` projective classes, and the Wave 3 routine tries only `2`
of them. `multi.complete_net_with_generator` enumerates the classes and closes.

### 5.3 The one step that stays open (`[T3]`)

What is left is to surface that rank `5` member of the projected module by row reduction. Measured:
the projected module has dimension `26` inside an `11 x 21` matrix space. The locus of rank at most
`5` there has codimension `(11 - 5)(21 - 5) = 96`, far above `26`, so the rank `5` members exist
only because of the planted structure and a reduced row echelon basis hits them only by accident.
Over `25` randomized but prime independent bases the profile is `{8: 2, 10: 154, 11: 494}` with
nothing at or below rank `6`; over `200` bases it is `{5: 2, 8: 24, 10: 1228, 11: 3946}`, so rank
`5` members do appear, but neither of the two has the planted net space as its coefficient span and
the commutant certifies neither. Check `C8`. Running the same search without the projection gives
`{2: 22, 4: 2, 5: 8, 13: 4, 14: 60}`, where the `22` rank `2` members are exactly the Koszul
syzygies of the stale part and die under projection, and none of the rank `4` or rank `5`
coefficient spans is the net space either.

Three approaches to the surfacing step were designed, measured and rejected here, and the reasons
are recorded because each is a natural next guess:

1. **Clustering the rank `2` stratum.** The Segre piece forces Koszul syzygies of rank `2` whose
   coefficient spans are `2` dimensional subspaces of a single hidden net, and transitive
   clustering of those spans reconstructs the nets with no commutant at all. This works and is
   implemented (`multi.two_atom_net_candidates`, route A), but on `ciplusres_222_223` the rank `2`
   members that row reduction surfaces are the stale ones, not the Segre ones.
2. **Minimal support expressions of `F`.** Modulo the stale part, `F` is expressible from only `2`
   anchor elements, namely the quartic part of `w`, and from `3`, namely `v`, so minimal support
   solutions of `F = sum c_alpha f_alpha` would hand over each atom's net directly. The test
   "does a solution exist with support inside `ker phi`" is vacuous: measured, the homogeneous
   solution space has dimension `26`, above `dim S_2 = 21`, so contracting it with any functional
   covers `S_2` and every `phi` passes. Recorded as a measured negative.
3. **Projecting the Segre piece out as well.** That would leave the `5` dimensional partner space,
   whose syzygy module is one dimensional and whose single member is the linkage syzygy. No
   blind characterization of the Segre piece inside the anchor was found; every ideal theoretic
   test is vacuous because `Ann(P)` is an ideal.

### 5.4 The `(2,2,3) + (1,2,3)` cubic scan is provably uninformative (`[T1]`)

On `rank6a_223_123` the measured annihilator is `0, 0, 4, 29, 112, 304` with Hessian rank `158`,
matching Wave 3, and both planted cubic linkage generators `w_3` and `v_3` span `2` of the `4`
dimensions of the cubic anchor. The prompt asks for an `F_1` coupled cubic scan over
`P(a_3) = P^3`, which has `15,813,251` points over `F_251`. The natural `F_1` coupled test is

```
theta(c)  =  dim { h in S_3 : F_1 - c h  lies in  (Ann(P)_4) S_2 } .
```

Measured: `dim (a_4) S_2 = 296` and `dim a_6 = 304`, so the test is not trivially vacuous;
`theta = 4` on random cubics outside the anchor; and `theta = 56`, that is the whole of `S_3`, on
both planted generators and on every random member of the anchor. The reason is exact: `a_3 S_1`
lies in `a_4`, so `c S_3 = (c S_1) S_2` lies in `a_4 S_2` for every `c` in `a_3`, and `F_1` itself
lies in `a_4 S_2`. Checks `S3`, `S4`. Every test of that shape is therefore constant on `P(a_3)`
and the scan carries no information; a separating test has to use `F_1` in a way that is not
implied by `Ann(P)` being an ideal, and no such test was found. Two further measurements pin the
profile down:

* after projecting out the part generated by the cubic anchor, the fresh part of the degree `4`
  anchor has dimension `5`, so every projected quadratic syzygy is a `5 x 21` matrix of rank at
  most `5` and the rank filter carries no information at all on this profile;
* the degree `4` Segre products `u_i u'_j` are `3` dimensional and, as on the Wave 3 deformed
  quartic profile, do **not** lie in the anchor, so the Segre mechanism is absent here. The net of
  this profile is spread across degrees `1`, `2` and `3`, which is what puts it outside the reach
  of a degree `4` anchor with quadratic coefficients.

---

## 6. Frontier 2: the exact characteristic zero lift

### 6.1 The identity that makes the target exact (`[T1]`)

For a Koszul complete intersection `Z = V(u)` on `X = V(F)` with `F = sum_i u_i g_i`, the six forms
`u_0, u_1, u_2, g_0, g_1, g_2` have degrees summing to `18`, so the determinant of their `6 x 6`
Jacobian matrix is homogeneous of degree `12`, and

```
P_KL(Koszul block)  =  - det( d(u_0, u_1, u_2, g_0, g_1, g_2) / dx )   in  R(F)_12 .
```

Measured against the independent kernel: feeding that determinant as `P_target` with the block at
weight `1` returns `PASS` with `c_scale = -1` and `r12_mismatches = 0`, at both `p = 251` and
`p = 1009` (check `Q1`). Everything in the lift rests on this. It replaces the modular Kapustin-Li
normal form, whose rational height is uncontrollable, by an explicit integral degree `12` form, so
the blind input over `Q` is an honest pair of polynomials with integer coefficients and no modular
normalization anywhere in the statement of the problem.

### 6.2 The fixtures over `Z` (`[T1]`)

`qtwoatom_222_222` and `qtwoatom2_222_222` plant `u`, `u'` and a `3 x 3` matrix `M` of quadrics
with coefficients in `[-2, 2]` and set `F = u^T M u'`. The generators are replaced by the canonical
reduced row echelon basis of their span with denominators cleared, and the partner triple is the
deterministic particular solution of `F = sum_i u_i g_i`, so a solver that recovers the net **as a
subspace** reproduces the same partner and therefore the same determinant, with no residual gauge
freedom. Measured on `qtwoatom_222_222`: `F` has largest coefficient `70`, the canonical generators
have largest coefficients `10` and `6`, `P_target` has largest coefficient `4.18 x 10^{14}`, and
`X` is smooth at both `p = 251` and `p = 1009` by the Macaulay quotient tower (check `Q2`).

### 6.3 The lift, and why it is legitimate (`[T1]`)

Every step of the cascade is a deterministic function of the input reduced modulo `p`: the graded
annihilator, its reduced row echelon basis, the quadratic syzygy module, the low rank members and
their coefficient spans, the commutant and its eigenspaces are plain linear algebra with a fixed
pivot order. The one prime dependent choice in the Wave 3 code, re-coordinatizing the anchor with
`rng.integers(0, p, ...)`, is replaced here by integer matrices drawn once over `Z` and reduced at
each prime (`multi.fixed_bases`), so the recovered objects at two good primes are reductions of one
and the same object over `Q`. The one genuinely non canonical piece of output, the order of the two
recovered nets, is fixed without appealing to anything outside the blind data: each net is a three
dimensional subspace of `S_2`, its reduced row echelon pivot columns are an invariant of the
subspace, and sorting the pair by that pivot tuple gives the same order at every good prime.
Measured on `qtwoatom_222_222`: pivots `[0, 1, 2]` and `[2, 3, 4]` at all three lift primes.

| Step | What it produces | Measured on `qtwoatom_222_222` |
| :--- | :--- | :--- |
| blind cascade at `p = 65521, 65519, 65497` | the two nets as `3 x 21` echelon bases | identical pivot tuples, `dim Ann(P)_d = 0, 0, 0, 15, 90, 279`, Hessian rank `183` at every prime |
| CRT plus half modulus rational reconstruction | the two nets over `Q` | both reconstruct |
| independent check at `p = 65479` | confirmation | the lift reduces to the cascade output at a prime that took no part in it |
| `F = sum_i u_i g_i` over `Q` | the partner triples | exact, certified by polynomial identity |
| `zkoszul_block` over `Q` | two rank `4` factorizations | `A B = B A = F I_4` exactly over `Q` |
| exact rational weight fit against the determinants | the weights | `(15552, 62208)`, **equal to the planted weights** |
| exact class identity | `sum_a w_a (-J_a) = P_target` | exact polynomial identity over `Q` |
| independent kernel at `p = 251` and `p = 1009` | acceptance | `PASS`, `total_rank 8`, `c_scale 1`, `r12_mismatches 0` at both |

The recovered rational ideals equal the planted ones (check `Q4`), and corrupting a single rational
coefficient of a lifted block breaks `A B = B A = F I_4` over `Q` (check `Q6`). Total lift time
`2342 s` for three lift primes plus one check prime.

### 6.4 The cubic anchor free `(4,4,4,6)` linkage over `Q` (`[T1]`, `[T3]`)

`qquartic_222_222` plants `F_1 = u^T M u' + lambda det(M^T)` over `Z` with `lambda = -1` and lifts
the reduced rank `6` Eisenbud factorization of the residual ideal `I_R = (w_0, w_1, w_2, D)`,
generator degrees `(4,4,4,6)`, to `Q` by CRT of the deterministic modular construction, skipping
primes at which `solve_N` reports that `w` is not in the ideal `(u)`, which is what a bad prime
looks like here. The blind target is the unreduced Kapustin-Li sum of the rational block,
reconstructed adaptively through the `emit_raw` output of section 7: primes are added one at a
time and a candidate is accepted only when it reduces correctly at a prime that took no part in
it. Measured and checked:

| Quantity | Value |
| :--- | :--- |
| `F_1` over `Z`, largest coefficient | `66` |
| `P_target` over `Z`, largest coefficient | `26 144 965` |
| rational block, largest numerator or denominator | `8` bits |
| Eisenbud data | raw rank `7`, one unit cancelled, reduced rank `6`, entry degrees `{2, 4}`, Betti `1, 4, 6, 3`, graded shifts `E_1 = (4,4,4,6)`, `E_2 = (8,8,8,8,8,8)`, `E_3 = (10,10,10)` |
| `A B = B A = F_1 I_6` over `Q` | exact, by polynomial arithmetic with no modular reduction |
| smoothness of `X_1` | true at `p = 251` and at `p = 1009`, Macaulay quotient tower |
| kernel at both primes | `PASS`, `total_rank 6`, `c_scale 1`, `r12_mismatches 0` |
| fingerprint at `p = 251` | `dim Ann(P)_d = 0, 0, 0, 15, 90, 280`, `rank(H_P) = 182`, so the instance is cubic anchor free with a `15` dimensional quartic anchor, matching the Wave 3 `F_251` quartic profile coefficient for coefficient |

Checks `Q7` to `Q10`. One cost note worth recording: the first version of the reconstruction
required every prime to succeed and failed outright, and the first version of the lift used
`16` primes where the measured height of `8` bits makes `6` ample, which cost `26` minutes per
attempt for nothing.

What is **not** delivered for this family is the blind rational recovery. The Wave 3 cascade for
this profile ends in an interpolated rank drop scan over a projective section, which locates
`F_p` points of a zero dimensional locus, and that is the one step of the whole pipeline that is
not a reduction of a single rational computation. The design that would close it is written down
and not executed: lift the canonical intermediates, namely the degree `4` anchor, the syzygy
module, the deterministic rank `6` member and the six dimensional linkage plane, then encode the
unordered pair of support planes as the two dimensional commutant algebra `span(I, e)`, which is
fixed by the swap `e -> I - e` and therefore prime independent, CRT that, and recover the
idempotents over `Q` by one quadratic solve. `qlift.commutant_encoding` and
`qlift.split_from_commutant` implement the encoding and the split; what is missing is wiring them
through the quartic cascade and measuring the heights.

---

## 7. One change to the evaluation kernel, and why it does not weaken anything

`src/blind_mf_eval_kernel.cpp` gained a single output only addition: when the input JSON carries
`"emit_raw": true`, `--compute-kl` additionally prints `P_raw_monomials`, the unreduced weighted
Kapustin-Li sum in `S_12` modulo `p`. No verification logic is touched, the `--eval` acceptance
path is untouched, and with the flag absent the output is byte identical to Wave 3, which the
verifier checks. The field exists so that the characteristic zero lift can CRT an exact integral
representative of a non Koszul class across primes, which is needed only for the `(4,4,4,6)` family,
where no Jacobian determinant formula applies. For the Koszul families the target is built from the Jacobian
determinant of section 6.1 and the flag is not used at all.

---

## 8. Negative controls (`[T1]`)

| Control | Scope | Behaviour |
| :--- | :--- | :--- |
| `N1` corrupted entry of a recovered `A` | trilinear three atom | `A B != F I` and the kernel returns `FAIL` |
| `N2` correct blocks against a monomial target class | trilinear three atom | kernel returns `FAIL` |
| `N3` random degree `12` form in place of `P_target` | trilinear three atom | annihilator is `0, 0, 0, 0, 0, 36`, exactly `Jac(F)_6`, Hessian rank the full `426`, and every cascade refuses to start |
| `N4` one atom alone against the three atom target | trilinear three atom | kernel returns `FAIL` |
| `N5` the three fitted weights rotated | trilinear three atom | kernel returns `FAIL` |
| `N6` a degenerate triple in place of a recovered net | trilinear three atom | the regular sequence test rejects it before any block is built |
| `Q6` corrupted rational coefficient of a lifted block | `Q` lift | `A B = B A = F I_4` fails over `Q` |

---

## 9. Open boundary after this thread

1. Surface a rank `5` member of the `26` dimensional projected syzygy module of
   `ciplusres_222_223` without an oracle. Everything downstream of that step is implemented and
   verified to close, including the generator completion bug fix. Section 5.3 lists the three
   approaches measured and rejected here.
2. Find the totally split quintic inside the `7` dimensional degree `5` annihilator of
   `k122_k5`, equivalently locate the `5` hyperplanes, which are `5` isolated points of a
   codimension `120` determinantal locus in `P(S_1) = P^5`. The cone vertex linearization, which
   turns the condition into a rank `1` element of a kernel, was implemented and measured: the
   kernel has dimension `16` rather than `1`, so the rank `1` element is not read off directly.
   That would bring a five atom configuration at `rank(H_P) = 270` into the solved column.
3. Solve the two configurations whose annihilator vanishes through degree `4`,
   `mix3_222_222_122` at `237` and `mix4_222_122x3` at `254`. Their anchors sit in degree `5` with
   dimensions `43` and `21`, so the partner pencil of section 3 does not apply as written; the
   right generalization is a mixed degree pencil coupling `S_1 (x) a_5` with `S_2 (x) a_4`.
4. Push `rank(H_P)` above `273`. Section 4 shows the obstruction is image overlap between the
   individual Hessian multiplications, not the per atom caps, so the question is whether atoms with
   nearly transverse degree `6` annihilators exist at all on one smooth sextic.
5. Close the blind rational recovery for the `(4,4,4,6)` family along the route written down in
   section 6.4, and measure the heights of the intermediate rational objects.
6. Lift a `k >= 3` atom configuration to `Q`. The machinery of section 6.3 applies verbatim to the
   partner pencil, whose only non canonical output is the order of the `k` nets, and the pivot
   tuple ordering already handles that; what was not done is running it.
