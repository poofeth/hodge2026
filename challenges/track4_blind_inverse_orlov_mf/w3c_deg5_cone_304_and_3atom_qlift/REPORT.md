# Wave 3c Thread 3: degree 5 anchor blind solvers, the rank ladder past 300, the ciplusres MinRank, and the exact `Q` lift of three atoms

Thread: `w3c_t3_opus56_mixed_deg5_pencil_ciplusres_minrank_and_quartic_qlift`, `Claude Opus 5.6`,
date `2027-01-01`. Fields: `F_251` for the multi atom work, `Q` with reductions at `16` bit primes
for the lift and at `p = 251` and `p = 1009` for kernel acceptance. Campaign:
`poofeth/hodge2026`, Rational Hodge Conjecture on degree `6` hypersurfaces in `P^5`. Hypotheses
addressed: `H1`, `H3.2`, `H4.2`. Pure projective hypersurface geometry in `P^5`, zero elliptic
curves.

Seed: `w3b_t3_opus56_highrank_multiatom_and_qlift`. This thread attacks the six items that the
Wave 3b report left open in its section 9.

Verifier: `verify_wave3c_multiatom_and_qlift.py`, self contained, compiles both C++20 kernels on
demand into `.build_cache/`, regenerates missing fixtures from their recorded seeds, and re-runs
every blind cascade from `(F, P_target)` rather than trusting fixture metadata.
`--quick`, the default, `6 / 6` checks in `52.6 s`; `--full`, `52 / 52` checks in `1423.5 s`,
`45` of them tagged `[T1]`, `3` tagged `[T2]` and `4` tagged `[T3]`; exit code `0` in both modes.
Receipt: `receipts/wave3c_multiatom_and_qlift_receipt.json`, with the per check verdicts in
`receipts/verify_quick_last_run.json` and `receipts/verify_full_last_run.json`.

---

## 1. Headline

1. **Two degree 5 anchor families are solved blind, both of which Wave 3b left open (`[T1]`).**
   * `k122_k5` and `k122_k5b`, five disjoint `(1,2,2)` surfaces at `rank(H_P) = 270`, are
     recovered exactly from `(F, P_target)` alone by a new **cone rank one** mechanism. The
     kernel returns `PASS`, `total_rank 20`, `c_scale 1`, `r12_mismatches 0` on both, and all
     five recovered complete intersection ideals equal the planted ones.
   * `mix4_222_122x3`, one `(2,2,2)` plus three `(1,2,2)` surfaces at `rank(H_P) = 254`, is
     recovered exactly by a new **degree 5 rank 2 syzygy** mechanism. Kernel `PASS`,
     `total_rank 16`, `c_scale 1`, `r12_mismatches 0`, all four ideals equal the planted ones.

   Neither family has any degree 4 annihilator at all, so the Wave 3b partner pencil cannot
   start on either.

2. **`rank(H_P) = 304` is reached and measured, clearing the `300` target (`[T1]`).** Sixteen
   pairwise disjoint planes on one smooth sextic fourfold give a measured Hessian rank of `304`
   with all sixteen atom classes independent. Seventeen planes have an empty common degree `6`
   system, so sixteen is the end of that family. The Wave 3b ceiling was `273`.

3. **The rank ladder has an exact closed form, and it is the tool that found the `304` (`[T1]`).**
   For a Koszul atom `Z` with residual `Z'` in `X`,

   ```
   rank(H_P)  =  462  -  dim ( intersection over a of ( I_{Z_a} + I_{Z'_a} + Jac F )_6 ) ,
   ```

   which is plain linear algebra with no Hessian and no C++ kernel. It **equals** the measured
   Hessian rank on all `14` Wave 3b fixtures and on every plane configuration built here, and the
   per atom contribution factors as `H_Z(6) - sum_i H_Z(d_i)` with `H_Z` the Hilbert function of
   the complete intersection quotient. The plane is the profile with the best ratio of
   contribution to codimension, `19 / 28 = 0.679`, which is what puts `304` inside reach.

4. **Exact characteristic zero blind recovery of a three atom configuration (`[T1]`).** Two
   independent trilinear sextics over `Z` are solved blind at three `16` bit primes, the three
   nets are lifted to `Q` by CRT of their canonical echelon bases, the lift is confirmed at a
   fourth prime that took no part in it, and the finish is entirely rational: `A B = B A = F I_4`
   holds symbolically over `Q` for all three rank `4` blocks, the weights come back as the exact
   rationals that were planted, and `sum_a w_a (-J_a) = P_target` is an exact polynomial identity
   over `Q`. Wave 3b section 9 item 6 is closed.

5. **The `(4,4,4,6)` blind problem is shown to be multi valued, which is why its lift cannot
   close (`[T3]`).** The commutant encoding is wired through and is demonstrably required, since
   both support planes share their pivot tuple at every prime. The lift still fails, and the
   measurement says why: ten fixed integer bases at `p = 251` certify four **distinct** six
   dimensional net spaces, each transverse to the planted one, each yielding
   `A B = B A = F_1 I_6` exactly and each accepted by the independent kernel with
   `total_rank 6` and `r12_mismatches 0`. Section 9.

6. **The `ciplusres` surfacing step is given a sharp algebraic statement, and the reason the new
   cone mechanism does not transfer to it is quantitative (`[T3]`).** The blind test whose
   solution locus is exactly the hidden net is measured:
   `tau(q) = dim { s in S_2 : q s in Ann(P)_4 }` is `0` on random quadrics, `2` on each of the
   three `(2,2,2)` generators, and `3` on each of the two quadric generators of the `(2,2,3)`
   atom. The locus `{tau >= 1}` is therefore `P^2` disjoint union `P^1` inside `P(S_2) = P^{20}`,
   cut out by corank `1` of a `109 x 21` matrix pencil in `21` variables. Section 7 shows the
   quadratic linearization that closes `k122_k5` in `0.1 s` is off by a factor of roughly `1.2`
   in equation count here, and says exactly by how much.

7. **One prompt premise is corrected by measurement (`[T2]`).** The degree `5` annihilator is not
   always informative: on the sixteen plane instance `Ann(P)_5` is **exactly** `Jac(F)_5`, a
   `6` dimensional space computable from `F` alone that says nothing about the planes. The
   informative piece starts in degree `6`, where the structured part is `14` dimensions out of
   `158`. Section 6.3.

---

## 2. What the degree 5 anchor contains

Both new mechanisms run on `Ann(P)_5`. Since `Ann(P)` is computed in `S` as the preimage of the
annihilator in `R(F) = S / Jac(F)`, it always contains `Jac(F)_d`, and in degree `5` that is the
`6` dimensional span of the partial derivatives of `F`. The measured split is

| Instance | `dim Ann(P)_4` | `dim Ann(P)_5` | `Jac(F)_5` inside | informative dimensions | `rank(H_P)` |
| :--- | ---: | ---: | :---: | ---: | ---: |
| `k122_k5`, `k122_k5b` | `0` | `7` | yes, `6` | `1` | `270` |
| `mix4_222_122x3` | `0` | `21` | yes, `6` | `15` | `254` |
| `mix3_222_222_122` | `0` | `43` | yes, `6` | `37` | `237` |
| `planes16` | `0` | `6` | **equal**, `6` | `0` | `304` |

The one informative dimension of `k122_k5` is the class of the totally split quintic
`Pi = l_1 l_2 l_3 l_4 l_5`, the product of the five linear generators, which lies in
`Ann(P)_5` because it lies in every atom ideal. The fifteen informative dimensions of
`mix4_222_122x3` contain the three dimensional space `Pi_3 . span(u)`, with `Pi_3` the product of
the three linear generators and `span(u)` the quadric net of the `(2,2,2)` atom. Both facts are
confirmed directly against the hidden section as a diagnosis, and neither is used by the solvers.

---

## 3. The cone rank one mechanism: five atoms at `rank(H_P) = 270` (`[T1]`)

### 3.1 Why a totally split form is a cone, and why that linearizes

`Pi = l_1 ... l_5` with five independent linear forms in six variables vanishes on the single
point `v = V(l_1, ..., l_5)` of `P^5` together with its whole derivative: by Euler,

```
D_v Pi  =  sum_j v_j  d Pi / d x_j  =  sum_a ( Pi / l_a ) l_a(v)  =  0
```

identically, because every `l_a(v)` is zero. So `Pi` is a cone with vertex `v`, and the pair
`(v, Pi)` is a rank one element of the kernel of one explicit linear map. Write a basis
`f_1, ..., f_n` of the anchor and define

```
phi :  F^6 (x) Ann(P)_5  ->  S_4 ,      z  |->  sum_{j,k} z_{j,k}  d f_k / d x_j .
```

A rank one element `v (x) c` of `ker phi` says precisely that the member `sum_k c_k f_k` is a cone
with vertex `v`. Measured on `k122_k5`: the source has dimension `6 x 7 = 42`, the target
`dim S_4 = 126`, the image has rank `26`, so `dim ker phi = 16`. The planted tensor built from
the hidden vertex and the hidden coefficient vector is confirmed to lie in that kernel with rank
`1`, as a diagnosis.

### 3.2 Finding the rank one elements without any search

The rank one elements of a linear space of `6 x 7` matrices are cut out by the `2 x 2` minors,
which are quadratic forms in the `16` kernel coordinates. Linearizing them on `Sym^2` turns the
question into one linear system: `C(6,2) . C(7,2) = 15 . 21 = 315` equations in
`16 . 17 / 2 = 136` unknowns. Measured on both five atom instances the solution space has
dimension exactly **`1`**, that single solution has rank `1`, and reading a nonzero row off the
rank one symmetric matrix returns `(v, c)` up to scale. The whole step takes `0.1 s` and
`0.2 s` on the two instances.

This replaces a search over `P(Ann(P)_5) = P^6(F_251)`, which holds about `2.5 x 10^{14}` points,
and it uses no randomized row reduction anywhere: the anchor basis is the reduced row echelon
basis, the kernel is a nullspace, and the minors are a fixed list.

### 3.3 The rest of the cascade

The recovered cone member splits into five linear forms by restricting to a generic line through
the vertex and reading each factor off the gradient at each root, with every candidate accepted
only after exact division. For each linear form `l_j` the complementary product
`Pi / l_j` of degree `4` gives the colon space
`{ q in S_2 : (Pi / l_j) q in Ann(P)_6 }`, measured at dimension `8` on every atom of both
instances, which is `l_j S_1` of dimension `6` plus exactly the two missing quadrics. Stripping
the multiples of `l_j` leaves a two dimensional space, and the first regular sequence found there
is the atom.

### 3.4 Result

| Instance | cascade | atoms recovered | fitted weights | planted weights | kernel |
| :--- | ---: | :--- | :--- | :--- | :--- |
| `k122_k5` | `6.5 s` | all five nets exactly | `(173, 171, 66, 210, 195)` | `(171, 210, 195, 66, 173)` | `PASS`, `total_rank 20`, `c_scale 1`, `r12_mismatches 0` |
| `k122_k5b` | `37.3 s` | all five nets exactly | `(161, 197, 241, 36, 66)` | same multiset | same |

The ideal match permutations are `[4, 0, 3, 1, 2]` and `[4, 3, 1, 2, 0]`, so every recovered
degree `3` ideal piece equals a planted one and the matching is a bijection. Wave 3b section 9
item 2 is closed.

---

## 4. The degree 5 rank 2 syzygy mechanism: four atoms at `rank(H_P) = 254` (`[T1]`)

### 4.1 The mechanism

For one `(2,2,2)` atom `V(u)` together with `k` atoms carrying linear generators `l_2, ..., l_{k+1}`,
the products `u_i Pi_k` with `Pi_k = l_2 ... l_{k+1}` lie in every atom ideal and therefore in the
annihilator, in degree `2 + k`. Those three products carry the Koszul syzygies of the net,

```
u_j . ( u_i Pi_k )  -  u_i . ( u_j Pi_k )  =  0 ,
```

which are syzygies of the anchor with quadratic coefficients and rank exactly `2`. Measured on
`mix4_222_122x3`: the quadratic syzygy module of the `21` dimensional degree `5` anchor has
dimension exactly **`3`** and **all three members have rank `2`**, while the linear coefficient
syzygy module is empty. So the entire module is the structured part and nothing has to be
surfaced out of a larger space.

A rank `2` syzygy matrix `M`, rows indexed by the anchor basis and columns by `S_2`, reads
`M[b] = alpha_b e_1 + beta_b e_2` for the two reduced row echelon coefficient rows, so the
relation `sum_b M[b] f_b = 0` becomes `e_1 G_alpha + e_2 G_beta = 0` with `G_alpha` and `G_beta`
the anchor elements `sum_b alpha_b f_b` and `sum_b beta_b f_b`. In the planted situation
`e_1, e_2` are two generators of the net and `G_alpha, G_beta` are the matching multiples of
`Pi_k`, so **one exact division of `G_alpha` by `e_2` returns `Pi_k`**. The support is read from
the echelon pairing rather than from which basis rows happen to be nonzero, which is the detail
that made the first version of this step fail.

### 4.2 Result

Measured on `mix4_222_122x3`: the union of the three rank `2` coefficient spans has dimension
exactly `3` and is the quadric net; the exact division returns a form of degree `3`, so the
configuration is read off blind as one quadric atom plus three linear atoms; that cubic splits
into three linear forms; the three colon spaces all have dimension `8`; four complete
intersections come back with generator degrees `[[2,2,2],[1,2,2],[1,2,2],[1,2,2]]` in `8.0 s`
total. The kernel returns `PASS`, `total_rank 16`, `c_scale 1`, `r12_mismatches 0` with fitted
weights `(50, 21, 236, 176)`, and the ideal match permutation is `[0, 3, 1, 2]`.

### 4.3 The configuration where it fails, and exactly why (`[T2]`, `[T3]`)

`mix3_222_222_122`, two `(2,2,2)` atoms plus one `(1,2,2)` atom at `rank(H_P) = 237`, has the
same kind of structure and the mechanism still does not start. Measured:

* the nine products `u^{(1)}_i u^{(2)}_j l_3` all lie in `Ann(P)_5` and span `9` of its `43`
  dimensions;
* the structured Koszul syzygy
  `u^{(1)}_0 . ( u^{(1)}_1 u^{(2)}_0 l_3 ) - u^{(1)}_1 . ( u^{(1)}_0 u^{(2)}_0 l_3 ) = 0`
  **does lie in the quadratic syzygy module**, with rank `2` and a two dimensional coefficient
  span, exactly as the mechanism needs;
* but the module has dimension `329` and **every member of a reduced basis has rank `21`**, the
  maximum.

The arithmetic reason is clean. The syzygy source `Ann(P)_5 (x) S_2` has dimension
`43 . 21 = 903` against a target `dim S_7 = 792`, so a generic module of dimension at least `111`
exists for reasons that have nothing to do with the atoms, and it swamps the structured part. On
`mix4_222_122x3` the source is `21 . 21 = 441` against the same `792`, so the generic part is
empty and only the structured syzygies survive. **The mechanism works exactly when
`dim Ann(P)_5 . 21 < dim S_7 = 792`, that is when `dim Ann(P)_5 <= 37`.** That is a crisp
boundary, it is where Wave 3c stops on this family, and it is the same shape of obstruction as
the `ciplusres` step of section 7: the object exists in the module and a reduced basis does not
expose it.

---

## 5. The rank ladder, in closed form (`[T1]`)

### 5.1 The linkage pair bound

Let `Z = V(u)` be a Koszul atom on `X = V(F)` and write `F = sum_i u_i g_i`. The transposed
Koszul factorization of that expression carries `-P(Z)` and its block cuts out the residual
surface `Z' = V(g)`, so

```
Ann( P(Z) )   contains   I_Z + I_{Z'} + Jac(F) ,
```

and for a target `P = sum_a c_a P(Z_a)` with every `c_a` nonzero,
`Ann(P)_6` contains the intersection over `a` of `( I_{Z_a} + I_{Z'_a} + Jac F )_6`. Hence

```
rank(H_P)  =  462 - dim Ann(P)_6   <=   B  :=  462 - dim ( intersection_a ( I_{Z_a} + I_{Z'_a} + Jac F )_6 ) .
```

`B` is computed by `scripts/ladder.py` from the planted data with nothing but row reduction: one
exact solve for each partner triple, three ideal degree `6` spans per atom, and one chain of
subspace intersections. Measured wall clock is `3.3 s` to `18 s` per configuration, against `30`
to `900 s` to build a fixture and run the Hessian.

### 5.2 It is not merely a bound

| Instance | profiles | measured `rank(H_P)` | `B` | per atom contributions |
| :--- | :--- | ---: | ---: | :--- |
| `tri3a_222x3`, `tri3b_222x3`, `tri3c_222x3` | `3 x (2,2,2)` | `273` | `273` | `92, 92, 92` |
| `k122_k5`, `k122_k5b` | `5 x (1,2,2)` | `270` | `270` | `54` each |
| `mix4_222_122x3` | `(2,2,2) + 3 x (1,2,2)` | `254` | `254` | `92, 54, 54, 54` |
| `mix3_223_222_122` | `(2,2,3) + (2,2,2) + (1,2,2)` | `245` | `245` | `106, 92, 54` |
| `mix3_222_222_122` | `2 x (2,2,2) + (1,2,2)` | `237` | `237` | `92, 92, 54` |
| `k122_k4` | `4 x (1,2,2)` | `216` | `216` | `54` each |
| `mix3_222_122_122` | `(2,2,2) + 2 x (1,2,2)` | `200` | `200` | `92, 54, 54` |
| `mix2_333_222` | `(3,3,3) + (2,2,2)` | `198` | `198` | `141, 92` |
| `mix2_223_223` | `2 x (2,2,3)` | `195` | `195` | `106, 106` |
| `mix2_333_122` | `(3,3,3) + (1,2,2)` | `182` | `182` | `141, 54` |
| `k122_k3` | `3 x (1,2,2)` | `162` | `162` | `54` each |
| `planes8` | `8 x (1,1,1)` | `152` | `152` | `19` each |
| `planes16` | `16 x (1,1,1)` | `304` | `304` | `19` each |

Equality on `14` of `14` Wave 3b fixtures, every one of them, and on both plane
configurations that were built and measured here. The contributions add exactly
whenever the profiles are equal (`3 x 92 = 273`, `5 x 54 = 270`, `4 x 54 = 216`) and fall short
by a small amount on mixed profiles, which is where the annihilators start to overlap.

### 5.3 The per atom contribution, in Hilbert function terms

Write `H_Z` for the Hilbert function of the complete intersection quotient of
`Z = (d_1, d_2, d_3)`. The residual in a sextic is `Z' = (6 - d_1, 6 - d_2, 6 - d_3)`, and the
contribution of `Z` is the codimension of `I_Z` in `S_6` minus the dimension of the image of
`I_{Z'}` in `H^0( O_Z(6) )`, which the degree count bounds by `sum_i H_Z(d_i)`:

| profile | `H_Z(6)` | `sum_i H_Z(d_i)` | predicted | measured | ratio |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `(1,1,1)` | `28` | `3 . 3 = 9` | `19` | **`19`** | `0.679` |
| `(1,1,2)` | `49` | `4 + 4 + 9 = 17` | `32` | **`32`** | `0.653` |
| `(1,2,2)` | `85` | `5 + 13 + 13 = 31` | `54` | **`54`** | `0.635` |
| `(2,2,2)` | `146` | `3 . 18 = 54` | `92` | **`92`** | `0.630` |
| `(2,2,3)` | `187` | `19 + 19 + 43 = 81` | `106` | **`106`** | `0.567` |
| `(3,3,3)` | `297` | `3 . 53 = 159` | `138` | `141` | `0.475` |

Exact on five of six profiles. The plane wins the ratio, and since the sextic has to lie in every
atom ideal the codimension budget is about `462`, so the plane is the profile to push.

### 5.4 Sixteen planes, measured at `rank(H_P) = 304`

| `k` planes | `dim C_6` | `462 - 28 k` | `B` | measured `rank(H_P)` |
| ---: | ---: | ---: | ---: | ---: |
| `1` | `434` | `434` | `19` | |
| `4` | `350` | `350` | `76` | |
| `8` | `238` | `238` | `152` | |
| `12` | `126` | `126` | `228` | |
| `14` | `70` | `70` | `266` | |
| `15` | `42` | `42` | `285` | |
| `16` | `14` | `14` | **`304`** | **`304`** |
| `17` | `0` | `-14` | empty common system | |

The common degree `6` system has dimension exactly `462 - 28 k` at every `k`, with no correction
at all, and `B` is exactly `19 k`. For `k = 16` a random member of the fourteen dimensional system
is smooth at `p = 251` on the first try, all sixteen Koszul blocks assemble with entry degrees
`{1, 5}`, the sixteen atom classes are independent in `R(F)_12` (rank `16`), and the combined
Kapustin-Li computation with random weights returns `hessian_rank = 304`. Build time `897.5 s`.
At `k = 17` the intersection of the seventeen degree `6` ideal pieces is zero, so no sextic at all
contains seventeen planes in general position and the family ends.

The Wave 3b report concluded that `400+` is out of reach and that `273` was the ceiling. The
first half stands: section 5.3 caps any complete intersection family at about
`0.679 x 461 = 313`. The second half is now `304`.

---

## 6. What a blind solver can and cannot see on sixteen planes (`[T2]`)

### 6.1 The fingerprint

`planes16` has `dim Ann(P)_d = 0, 0, 0, 0, 6, 158` for `d = 1, ..., 6` and `rank(H_P) = 304`.

### 6.2 The degree 5 anchor is exactly the Jacobian

Measured: `Ann(P)_5` has dimension `6`, `Jac(F)_5` has dimension `6`, and their joint rank is
`6`, so the two spaces are **equal**. `Jac(F)_5` is the span of the six partial derivatives of
`F`, computable from the blind input `F` without touching `P_target`, and it carries no
information about the planes whatsoever. The cone mechanism of section 3 therefore has nothing to
run on: its kernel would only see the cones among the partial derivatives of `F`.

The arithmetic is consistent. For a plane, `Ann(P(Z))_5` contains `I_{Z,5}` of dimension `231`
plus the three degree `5` residual generators, codimension `18`; sixteen such conditions overshoot
`dim S_5 = 252` by a wide margin, so the intersection collapses onto the part that is forced,
namely `Jac(F)_5`.

### 6.3 Degree 6 is informative but thin

`Ann(P)_6` has dimension `158`, contains `Jac(F)_6` of dimension `36`, and contains the fourteen
dimensional common sextic system `C_6` of the sixteen planes, which is the structured part and
which a solver would want. Fourteen dimensions out of `158` is where blind recovery of this family
stands: the structured subspace exists inside the blind object, and no test found here separates
it. Forty eight linear forms have to come out of that, against three for a `(1,2,2)` atom and five
for `k122_k5`.

**This is reported as a measured boundary and nothing is claimed closed.** The exact hypothesis
ruled out is that the first nonzero graded piece of the annihilator carries the atom structure,
which holds on every configuration of section 3 and section 4 and fails on `planes16`.

---

## 7. Frontier 1 item 3: the `ciplusres` surfacing step, stated sharply (`[T3]`)

### 7.1 The blind test, and its solution locus, measured exactly

`ciplusres_222_223` plants a `(2,2,2)` complete intersection `V(u)` together with the
determinantal residual of a `(2,2,2) + (2,2,3)` linkage, and the target lies in the plane spanned
by the two Koszul atom classes. Measured annihilator `0, 0, 1, 17, 88, 270`, Hessian rank `192`,
matching Wave 3b. Define the blind colon profile

```
tau(q)  =  dim { s in S_2 :  q s  lies in  Ann(P)_4 } .
```

| argument | `tau` |
| :--- | ---: |
| six random quadrics | `0, 0, 0, 0, 0, 0` |
| `u_0`, `u_1`, `u_2`, the `(2,2,2)` generators | `2, 2, 2` |
| `u'_0`, `u'_1`, the quadric generators of the `(2,2,3)` atom | `3, 3` |

All six Segre products `u_i u'_j` lie in `Ann(P)_4` and the planted net space has dimension `5`,
both confirmed directly. So `{ q : tau(q) >= 1 }` is exactly `P(span u)` disjoint union
`P(span(u'_0, u'_1))`, that is `P^2` disjoint union `P^1`, inside `P(S_2) = P^{20}`. Recovering
one point of it hands the whole net space to the commutant split that Wave 3b already verified
closes the chain. The cubic anchor is one dimensional, the stale part `Ann(P)_3 . S_1` has
dimension `6`, the projected anchor has dimension `11`, and the full quadratic syzygy module of
the `17` dimensional anchor has dimension `96`.

### 7.2 Why the section 3 linearization does not transfer, quantitatively

The cone mechanism works because the rank one locus sits in a **small** space. Writing `k` for the
dimension of the space being searched and counting `2 x 2` minors against `Sym^2` unknowns:

| problem | space searched | equations | unknowns `k(k+1)/2` | verdict |
| :--- | :--- | ---: | ---: | :--- |
| `k122_k5` cone | `ker phi`, `dim 16` | `15 . 21 = 315` | `136` | overdetermined, solution space has dimension `1`, **closes** |
| `ciplusres` colon | `ker( S_2 (x) S_2 -> S_4 / Ann(P)_4 )`, `dim 332` | `210 . 210 = 44100` | `55278` | underdetermined by `11178`, fails |

The `332` is forced: multiplication `S_2 (x) S_2 -> S_4` is surjective with a `315` dimensional
kernel that has nothing to do with `Ann(P)_4`, so the kernel of the composite has dimension
`441 - 109 = 332` no matter what the annihilator is. Cutting it down with generic linear
conditions does not help either, because the rank one locus is a three dimensional family
`P(N_1) x P(N_2)`, so at most three hyperplanes can be imposed before the solutions are destroyed,
which leaves `329` and `329 . 330 / 2 = 54285` unknowns against the same `44100` equations. The
linearization needs the searched space to have dimension at most `296`, since
`296 . 297 / 2 = 43956` is below `44100` while `297 . 298 / 2 = 44253` is above it, and `329` is
the smallest reachable. This is a measured negative with an exact threshold, not a guess.

The same count explains the `mix3_222_222_122` failure of section 4.3 and the
original Wave 3b observation that random row reduction surfaces rank `5` members only by
accident. In all three cases the structured low rank object provably lies in the module and the
open question is surfacing, not existence.

### 7.3 What remains, precisely

Corank `1` of a `109 x 21` matrix pencil in `21` variables whose degeneracy locus is a `P^2`
disjoint union a `P^1`. The standard MinRank attacks all sit out of reach at this size: minors
modelling needs the `21 x 21` minors, degree `21` in `21` variables; Kipnis-Shamir gives `109`
bilinear equations in `21 + 21` unknowns whose bigraded Macaulay matrix only becomes
overdetermined around bidegree `(3,3)`, at roughly `3.1 x 10^6` columns. No claim is made that the
question is closed, and no wall is packaged: the progression and recurrence structure of the
linkage is untouched by anything measured here.

---

## 8. Frontier 2 item 2: exact characteristic zero recovery of three atoms (`[T1]`)

### 8.1 The fixtures over `Z`

`q3atom_222x3` and `q3atom2_222x3` draw three nets of quadrics with integer coefficients in
`[-2, 2]`, replace each net by the canonical reduced row echelon basis of its span with
denominators cleared, and take the sextic inside the `27` dimensional trilinear system
`span( u^{(1)}_i u^{(2)}_j u^{(3)}_k )` with a sparse small integer structure tensor. The partner
triple is the deterministic particular solution of `F = sum_i u_i g_i`, so a solver that recovers
a net **as a subspace** reproduces the same partner and the same Jacobian determinant, with no
residual gauge freedom. The blind target is built from the Wave 3b identity

```
P_KL( Koszul block of F = sum_i u_i g_i )  =  - det( d(u_0, u_1, u_2, g_0, g_1, g_2) / dx )   in  R(F)_12 ,
```

so `(F, P_target)` is an honest pair of integer polynomials with no modular normalization.

| fixture | trilinear terms | largest `|coefficient|` of `F` | largest `|coefficient|` of `P_target` | planted weights |
| :--- | ---: | ---: | ---: | :--- |
| `q3atom_222x3` | `23` | `516` | `6.03 x 10^{13}` | `(2, -3, 5)` |
| `q3atom2_222x3` | `16` | `187` | `2.72 x 10^{11}` | `(1, 4, -2)` |

Smoothness is checked by the Macaulay quotient tower at `p = 251` and `p = 1009`; at the `16` bit
solve primes it is established by the Hessian dump of the cascade itself, which refuses to proceed
where `X` is singular.

### 8.2 What had to change for the lift to be a reduction of one rational computation

The Wave 3b partner pencil draws its two pencil members with `rng.integers(1, p, ...)`, which is
prime dependent, so members surfaced at two primes are not reductions of one and the same rational
member and CRT of the recovered nets would be meaningless. `w3c.fixed_pencil_coeffs` draws the two
integer coefficient vectors once over `Z` and reduces them at each prime. Everything else in the
cascade already was plain row reduction with a fixed pivot order. The one non canonical output,
the order of the `k` nets, is fixed by the reduced row echelon pivot tuple of each net, which is
an invariant of the subspace.

### 8.3 Result

| Step | `q3atom_222x3` | `q3atom2_222x3` |
| :--- | :--- | :--- |
| blind cascade at `p = 65521, 65519, 65497` | `dim Ann(P)_d = 0,0,0,27,...`, Hessian rank `273` at every prime | same, Hessian rank `273` |
| pivot tuples of the three nets | `[0,1,2]`, `[0,1,4]`, `[0,2,4]`, identical at all three primes | `[0,1,3]`, `[0,2,4]`, `[1,2,7]`, identical at all three |
| generalized eigenvalues | three roots, each of multiplicity `3`, at every prime | same |
| CRT plus half modulus rational reconstruction | all three nets reconstruct | all three |
| independent check at `p = 65479` | the lift reduces to the cascade output at a prime that took no part in it | same |
| `F = sum_i u_i g_i` over `Q` | exact for all three atoms | exact |
| `zkoszul_block` over `Q` | `A B = B A = F I_4` **exactly**, three rank `4` blocks | exactly |
| exact rational weight fit | `(2, -3, 5)`, **equal to the planted weights** | `(4, -2, 1)`, equal as a multiset to the planted `(1, 4, -2)` |
| exact class identity `sum_a w_a (-J_a) = P_target` | exact polynomial identity over `Q` | exact |
| recovered nets against the planted nets over `Q` | equal as subspaces, by canonical echelon form | equal |
| total | `225.6 s` | `202.5 s` |

The weight multiset comes back permuted because the pivot tuple ordering of the nets is not the
order in which the fixture listed them. Both orders reproduce `P_target` exactly, which is the
point.

---

## 9. Frontier 2 item 1: the `(4,4,4,6)` commutant wiring, and what it uncovered (`[T1]`, `[T3]`)

`qlift.commutant_encoding` and `qlift.split_from_commutant` are wired through the cubic anchor
free rank `6` Eisenbud cascade as `w3c.quartic_split_mod` and `w3c.lift_quartic`. Four changes
were needed and all four are in place: the anchor re-coordinatization now comes from
`multi.fixed_bases`, integer matrices drawn once over `Z`, with the basis index scanned rather
than randomized; the unordered pair of support planes is replaced by the two dimensional commutant
algebra `span(I, e)` in `End` of the six dimensional net space, which the swap `e -> I - e` fixes;
primes at which the support rank drop scan returns no point are skipped rather than guessed; and
the Wave 3b colon certificate `{ q in S_2 : q F_1 in (w)_8 }` is required before a candidate is
accepted.

### 9.1 The commutant is required, and the measurement says so (`[T1]`)

At every good prime the two support planes have **the same** reduced row echelon pivot tuple
`[0, 1, 2]`. The pivot ordering that fixes the order of the nets in section 8 therefore cannot
distinguish them, and the commutant algebra is the only prime independent encoding of the
unordered pair that was found. The net space pivot tuple is `[0, 1, 2, 3, 4, 5]` and the Hessian
rank is `182` at all of `p = 251, 241, 229, 227, 223, 197, 193, 191`, matching the Wave 3b
`F_251` fingerprint; `p = 239, 233, 211, 199` are skipped because the scan returns no point
there.

### 9.2 The lift does not close, and the reason is not the encoding (`[T3]`)

Rational reconstruction of the net space fails, and it fails **identically at two primes and at
eleven**, which is the signature of an object that is not the reduction of one rational object
rather than of a height that needs more primes. Three measurements pin down what is happening.

1. **The certified net space is transverse to the planted one.** At basis index `2` the recovered
   six dimensional space meets the planted `span(u) + span(u')` in dimension zero: joint rank
   `12` out of `6` plus `6`, at all of `p = 251, 241, 229, 227, 223, 197`. Neither support plane
   equals `span(u)` or `span(u')`.

2. **It is nevertheless a valid blind solution.** For both of its support planes the degree `4`
   residual generators come back with degrees `[4, 4, 4]`, the colon certificate passes, the
   Eisenbud construction gives raw rank `7` reducing to rank `6` with entry degrees `{2, 4}`,
   `A B = B A = F_1 I_6` holds exactly modulo `p`, and **the independent C++20 kernel returns
   `PASS`, `total_rank 6`, `r12_mismatches 0`**, with `c_scale = 126` at `p = 251` and
   `c_scale = 121` at `p = 241`. Both of those are `1/2` modulo the prime, so the recovered block
   carries exactly half the target class as a constant rational multiple, against `c_scale = 1`
   for the planted block.

3. **The family is not a single extra solution.** Ten fixed integer bases at `p = 251` certify
   four **distinct** net spaces, every one of them transverse to the planted span, and none of
   them equal to it.

So the `(4,4,4,6)` blind problem as posed has a positive dimensional family of certified answers.
The blind pair `(F_1, P_target)` pins the class, and the rank `6` factorization that realizes it
is not pinned: row reduction lands on different members of that family at different primes, and no
amount of CRT can merge them. The commutant encoding does exactly what it was designed to do, it
makes the unordered pair of support planes prime independent for a fixed net space, and it cannot
repair a net space that the certificate chain does not determine.

**What this changes.** The Wave 3b plan for this family, recorded in its section 6.4, was to lift
the canonical intermediates and encode the pair as the commutant. That plan is now executed and the
measurement says the premise behind it is wrong: the degree `4` anchor, the syzygy module and the
linkage plane are canonical, and the rank `6` member inside the positive dimensional stratum is
not. Closing this family needs one more canonical condition that selects a single member of the
certified family, and nothing in Wave 3b or in this thread supplies one. No wall is packaged: the
exact hypothesis ruled out is that the Wave 3b certificate chain, namely a six dimensional linkage
plane plus two support planes plus the colon space, determines the net space uniquely. The
progression and recurrence structure of the linkage is untouched.

## 10. Negative controls (`[T1]`)

| Control | Scope | Behaviour |
| :--- | :--- | :--- |
| `N1` one coefficient of a recovered `A` incremented | `k122_k5` five atom | clean block satisfies `A B = B A = F I`, corrupted block does not, and the kernel refuses the solution |
| `N2` correct blocks against a random degree `12` target | `k122_k5` | no weight vector reproduces the target and the kernel returns `FAIL` |
| `N3` cone tensor on a random degree `5` subspace of the same dimension | `k122_k5` | the mechanism finds no cone, so the `16` dimensional kernel and the one dimensional solution space of section 3 are properties of the annihilator and not of the construction |
| `N4` one atom alone against the five atom target | `k122_k5` | kernel `FAIL` |
| `N5` the five fitted weights rotated | `k122_k5` | kernel `FAIL` |
| `N6` the degree 5 syzygy cascade on a random degree `12` target | `mix4_222_122x3` | the cascade refuses before any block is built |
| `Q6` corrupted rational coefficient of a lifted block | `Q` lift | `A B = B A = F I_4` fails over `Q` |

Positive controls are the fixtures themselves: every instance carries a `hidden` section that the
solvers never open, and every cascade is scored only after it finishes.

---

## 11. Open boundary after this thread

1. Surface a rank `5` member of the `26` dimensional projected syzygy module of
   `ciplusres_222_223`, equivalently find one point of the `P^2` disjoint union `P^1` of
   section 7.1, without an oracle. Section 7.2 gives the exact threshold that the quadratic
   linearization misses by, and section 7.3 sizes the three standard MinRank attacks.
2. Solve `mix3_222_222_122` at `rank(H_P) = 237`. Section 4.3 proves the structured rank `2`
   syzygy is in the module and measures the exact condition under which a reduced basis exposes
   it, namely `dim Ann(P)_5 <= 37`, which this instance misses at `43`.
3. Blind recovery of the sixteen plane configuration at `rank(H_P) = 304`. Section 6 shows the
   degree `5` annihilator is exactly `Jac(F)_5` and that the informative structure is a `14`
   dimensional subspace of a `158` dimensional degree `6` annihilator.
4. Push `rank(H_P)` past `313`. Section 5.3 caps every complete intersection atom family at about
   `0.679` times the codimension budget, so exceeding that needs atoms that are not complete
   intersections, where the contribution formula of section 5.3 has not been measured.
5. Find a canonical condition that selects one member of the certified `(4,4,4,6)` family of
   section 9.3, without which no characteristic zero lift of that family can exist. Everything
   else in the rational pipeline for it is wired and verified.
6. Lift the cone mechanism of section 3 to `Q`. Its only prime dependent step is the line used to
   split the recovered cone, and the splitting is certified by exact division, so the integer line
   treatment of section 8.2 applies verbatim; it was not run.
