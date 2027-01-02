# Lab notes: Wave 3b Thread 3b

Working notes for `w3b_t3_opus56_highrank_multiatom_and_qlift`. Chronological, with the dead ends
kept in, because most of the cost of this thread went into three wrong guesses about where the
information lives.

## 0. Layout

```
gen_highrank.py      k atom fixtures over F_251 (trilinear, k x (1,2,2), mixed profiles)
gen_linkage.py       the Wave 3 linkage families rebuilt from the same seeds, so nothing is read
                     out of the predecessor data directory
gen_qlift.py         small integer fixtures over Z for the characteristic zero lift
scripts/katom.py     planting, regular sequence tests, splitting totally factored forms,
                     dividing a space by a known factor, clustering subspaces
scripts/multi.py     the blind cascades: partner pencil, k x (1,2,2), mixed profiles, two atom,
                     ciplusres, generator completion
scripts/qq.py        exact polynomials over Z and Q, the Jacobian determinant, rational
                     reconstruction, certified exact solving
scripts/qlift.py     modular to rational lifting, the commutant encoding of an unordered pair
scripts/score.py     weight fitting, kernel acceptance, hidden section scoring
scripts/{hlib,w3lib,blind2,linkage,scan}.py   copied from Wave 3, unmodified except where noted
src/*.cpp            the two C++20 kernels, one output only addition, see note 9
verify_highrank_multiatom_and_qlift.py        standalone, exits 0
```

## 1. First estimate of the rank ladder, and why it was wrong

The plan was: `k` disjoint surfaces, `Ann(P)_d` contains the product ideal, so for three `(2,2,2)`
surfaces `dim Ann(P)_6 = 27 + 36 - 1 = 62` and `rank(H_P) = 400`. The dimension probe confirmed
every input to that estimate: per atom `dim I_6` is `316` for `(2,2,2)` and `377` for `(1,2,2)`, the
common degree `6` space is `27` for three `(2,2,2)` and `462 - 85 k` for `k` copies of `(1,2,2)`
through `k = 5`, and the first random member of each common system is smooth. Then the first built
fixture came back with `hessian_rank 273`, not `400`.

The estimate was wrong for one reason, and it is the single most useful thing learned here:
`Ann(sum_a c_a P_a)` is **much** larger than `intersection_a Ann(P_a)`. The intersection imposes
`k` independent sets of conditions; the annihilator of the sum imposes one. Concretely
`Ann(sum c_a P_a)_6 = ker(sum_a c_a H_{P_a})`, and three maps of rank at most `146` overlap enough
that the sum has rank `273` rather than `438`. The same phenomenon runs the other way in degree `4`,
where the product ideal contributes nothing but the annihilator is `9` dimensional, and that
surplus turned out to be the whole solution.

## 2. The degree `4` anchor of the trilinear fixture

Measured `0, 0, 0, 9, 54, 189`. The `9` is `3 x 3`. First guess: the partner triples
`A^{(a)}_i`, defined by `F = sum_i u^{(a)}_i A^{(a)}_i`. Scored against the hidden section: the
stored partner triples span `9` dimensions and meet the anchor in dimension `0`. That looked like a
refutation for about ten minutes. It is not: `solve_multipliers` returns an arbitrary particular
solution, while the partner triple that matters is the one chosen **inside the product of the other
ideals**, which exists exactly because `F` lies in the product ideal. The arbitrary one differs
from it by a Koszul syzygy and leaves the annihilator. Lesson recorded: when scoring against a
hidden section, check whether the stored object is canonical before concluding anything from it.

Why the canonical partner annihilates all `k` classes: it lies in the product of the other `k - 1`
ideals, hence annihilates those `k - 1` classes, and the transposed Koszul factorization of the same
expression carries minus the class of its own atom, whose ideal contains it.

## 3. The partner pencil

Once the anchor is the direct sum of the partner blocks the rest is forced. The `k` expressions
give a `(k - 1)` dimensional module of quadratic syzygies, the member with parameter `lambda` is
block diagonal with block `a` scaled by `lambda_a`, and its rank is `3` times the support size of
`lambda`. For `k = 3` that makes `P(Syz) = P^1` with exactly three rank `6` points, which is small
enough to enumerate; measured distribution over `P^1(F_251)` is `{9: 249, 6: 3}`, and the three
entry spans each contain exactly two of the three planted nets. Pairwise intersections then give
the nets.

The enumeration does not scale past `k = 3`, so the implementation uses the generalized eigenvalue
form instead: `M - t M'` for two generic members, roots of the interpolated determinant, left
kernel at each root gives the anchor block and the rows of `M` in that block give the net. Measured
on `tri3a_222x3`: three roots each of multiplicity `3`, cofactor degree `0`, rank `6` at each root,
left kernels of dimension `3`, and each net exactly equal to a planted one. This is the only part
of the thread that is both new and clean, so it is worth saying plainly what it replaces: a search
over triples of quadric nets, that is `Gr(3, 21)^3`.

## 4. The `(1,2,2)` families

Product ideal reasoning works here because the partner triples are **not** in the annihilator: for
`k = 5` the degree `4` part of the product of the other four ideals is one dimensional, so two
independent quartic partners cannot be chosen inside it, and measured `dim Ann(P)_4 = 0`. That
leaves the product ideal as the only anchor, and its lowest piece is the product of the `k` linear
forms. Measured: `dim a_3 = 1` at `k = 3`, `dim a_4 = 1` at `k = 4`, and `dim a_5 = 7` at `k = 5`.

Factoring the totally split form: restrict to a generic line, factor the resulting univariate
polynomial, and at each root read the factor off the gradient, since at a simple point of one
hyperplane the gradient of the product is a nonzero multiple of that factor. Every candidate is
accepted only after exact division. The two quadric generators of each atom then come from one
colon computation against the next graded piece: `{h in S_2 : (prod_{i != j} l_i) h in a_{k+1}}`,
measured as `8` dimensional every time, which is `l_j S_1` of dimension `6` plus the two generators.

`k = 5` is where it stops. The degree `5` annihilator is `7` dimensional and the totally split
quintic is one of the seven. Verified from the hidden section: the product of the five planted
linear forms is in `a_5`, and `dim(a_5 cap (l)_5) = 1` for each planted `l` and `0` for random `l`,
so the five hyperplanes are `5` isolated points of a codimension `120` determinantal locus in
`P(S_1) = P^5`, which is `10^{12}` points and out of reach of any scan here.

One genuinely nice idea was tried and measured to fail. The split quintic is a cone: the five
hyperplanes meet in a point `v` and `sum_i v_i partial_i g = sum_a l_a(v) prod_{b != a} l_b = 0`.
The condition "`h` in `a_5` is a cone with vertex `v`" is bilinear in `(h, v)`, so setting
`Z_{ij} = c_i v_j` linearizes it: `sum_{ij} Z_{ij} partial_j h_i = 0` is `126` linear equations on
`42` unknowns, and a rank one element of the kernel gives both `g` and `v`. Measured: the kernel has
dimension `16`, not `1`, because the `42` partial derivatives of a basis of `a_5` span only `26`
dimensions, and the reduced row echelon basis of a `16` dimensional space of `7 x 6` matrices has
ranks `2`, `4` and `6` with no rank one member surfaced. The rank one element is there; reading it
off is the same surfacing problem as in note 6.

## 5. The mixed profiles

`(2,2,2) + 2 x (1,2,2)` has `dim a_4 = 3`, and the theory says it is `l_2 l_3 . U_1`. Measured: the
quadratic syzygy module of that three dimensional anchor has dimension `3`, every member has rank
`2`, and the span of the coefficient entries over any basis is exactly the planted quadric net. That
is the clean case of a general fact worth stating: for a space of the shape `U_1 U_2 ... U_m` of
products of quadrics, every quadratic syzygy has its coefficients inside `U_1 + ... + U_m`, because
the only relations among the generators are Koszul relations inside one factor, so **no rank
condition is needed at all**, the span over any basis is the whole net space. The cofactor
`l_2 l_3` is then the unique quadric `h` with `h . U_1` inside the anchor, found by one colon
computation, and it factors into the two linear forms.

Two bugs cost time here, both of the same kind.

* `factor_rank2_quadric` restricted the quadratic form to a complementary coordinate subspace of
  its radical and factored the resulting binary form. That is wrong: both linear factors vanish on
  the radical, so they are pullbacks from the quotient, and forms built on a coordinate complement
  do not vanish on the radical. Reconstructing them from covectors annihilating the radical fixes
  it. Symptom: the discriminant was a square, the binary form factored, and the product of the
  reconstructed factors was simply not the input.
* The colon step had the wrong degrees, `span_rows(..., 4)` for a product of a linear form and a
  quadric. Symptom: a `KeyError` on a degree `3` monomial in a degree `4` index.

`2 x (2,2,2) + (1,2,2)` at `237` and `(2,2,2) + 3 x (1,2,2)` at `254` both have `dim a_4 = 0` with
anchors of dimension `43` and `21` in degree `5`, so neither cascade applies as written. Left
measured.

## 6. `ciplusres`, three wrong approaches and one bug fix

The Wave 3 report said the cascade stops because the degree `4` anchor carries the part generated
by the cubic anchor, that part contributes low rank syzygies of its own, and after projecting it
out the row reduced basis contains no low rank element. All of that reproduces exactly: anchor
`17 = 6 + 6 + 2 + 3`, projected module of dimension `26` out of a `96` dimensional raw module, and
over `25` prime independent randomized bases the projected ranks are `{8: 2, 10: 154, 11: 494}`.

The linkage syzygy does exist in the projected module with rank `5`, and its projected coefficient
span is exactly the planted net space; that was constructed explicitly from the hidden section to
make sure the target is real before hunting for it. Over `200` bases the search does surface two
rank `5` members, but neither has the net space as its coefficient span, and the commutant
certifies neither.

The reason row reduction is the wrong tool is a codimension count: rank at most `5` inside an
`11 x 21` matrix space has codimension `(11 - 5)(21 - 5) = 96`, far above the module dimension
`26`, so the rank `5` members exist only because of the planted structure and a reduced row echelon
basis hits them by accident. Three substitutes were designed and measured:

1. Clustering the rank `2` stratum. The Segre piece forces rank `2` Koszul syzygies whose
   coefficient spans are `2` dimensional subspaces of one hidden net, and transitive clustering of
   those spans rebuilds both nets with no commutant. Implemented, and it is what makes the two atom
   cascade work on the integral fixtures of note 8. On `ciplusres_222_223` the rank `2` members
   that surface are the stale ones, which die under the projection, measured as the pair
   `(2, 0)` appearing `22` times in the raw versus projected rank table.
2. Minimal support expressions of `F`. Modulo the stale part `F` is expressible from two anchor
   elements, the quartic part of `w`, and from three, namely `v`, so a minimal support solution
   would hand over each net directly. The functional test "is there a solution supported inside
   `ker phi`" is vacuous, measured: the homogeneous solution space has dimension `26`, above
   `dim S_2 = 21`, so contracting it with any functional covers `S_2` and every `phi` passes. A
   pair of functionals does discriminate, but the good pairs form `Gr(2, 9)` inside `Gr(2, 11)`,
   codimension `4`, and the cheapest family containing one is a `Gr(2, 4)` with about `4 x 10^9`
   points.
3. Projecting the Segre piece out as well, which would leave the five dimensional partner space
   with a one dimensional syzygy module. No blind characterization of the Segre piece was found;
   every ideal theoretic test on the anchor is vacuous because `Ann(P)` is an ideal.

The bug fix. Supplying the planted net space, the commutant returned `span(u)` and the two quadric
generators of `u'` exactly, the Segre certificate held, and the chain **still** failed, in
`complete_net_with_cubic`. That routine computes the space `Y` of candidate generators, strips the
part generated by the short net, and then tries the basis vectors of the complement one at a time.
Measured on this instance: `dim Y = 14`, `12` dimensions come from the short net, the complement has
dimension `2`, and the planted generator is the `47`th of the `252` projective classes, not either
basis vector. Since the ideal depends only on the class, enumerating the classes is both correct
and cheap. With that fix the chain closes: `PASS`, `total_rank 8`, `c_scale 1`,
`r12_mismatches 0`, and the two recovered ideals equal the planted pair. So the Wave 3 statement
"the certificate chain after that step is already implemented and verified" was itself optimistic.

## 7. The `(2,2,3) + (1,2,3)` cubic scan

The prompt asks for an `F_1` coupled cubic scan on `P(a_3) = P^3`. Before scanning `15,813,251`
points it is worth checking that the test separates. The natural one,
`theta(c) = dim {h in S_3 : F_1 - c h in a_4 S_2}`, gives `56` on both planted cubic generators and
on every random member of the anchor, and `4` on cubics outside it, so it separates membership in
`a_3` and nothing inside `a_3`. The reason is exact and kills the whole family of such tests:
`a_3 S_1` lies in `a_4`, so `c S_3` lies in `a_4 S_2` for every `c` in `a_3`, and `F_1` lies in
`a_4 S_2` as well. Two further measurements: the fresh part of `a_4` after projecting out
`a_3 S_1` has dimension `5`, so every projected quadratic syzygy is a `5 x 21` matrix of rank at
most `5` and the rank filter is empty of content on this profile; and the three degree `4` Segre
products do not lie in the anchor, as on the Wave 3 deformed quartic profile, so the Segre
mechanism is absent. The scan was therefore not run, and the reason is recorded instead.

## 8. The characteristic zero lift

The first design tried to CRT the Kapustin-Li normal form itself. That is hopeless: the normal form
is the output of Gaussian elimination on a `6188 x 4752` system over `Q` and its height is
uncontrollable. The fix came from asking what an **integral** representative of a Koszul class looks
like, and the answer is the Carlson-Griffiths Jacobian determinant of the six forms
`u_0, u_1, u_2, g_0, g_1, g_2`, whose degrees sum to `18`. Tested immediately against the kernel:
feeding it as `P_target` with the block at weight `1` returns `PASS` with `c_scale = 250 = -1` and
`r12_mismatches = 0`. So `P_KL = -det` in `R(F)_12`, exactly, and the blind input over `Q` becomes a
pair of polynomials with integer coefficients.

Two details make the lift exact rather than approximate.

* The fixture canonicalizes the planted generators to the reduced row echelon basis of their span
  and takes the partner triple as the deterministic particular solution of `F = sum_i u_i g_i`, so a
  solver that recovers the net **as a subspace** reproduces the same determinant. Without that the
  recovered and planted determinants differ by an element of `Jac(F)_12` and the class identity over
  `Q` is only true modulo the Jacobian ideal, which would need a rational membership certificate
  that nothing here can produce.
* The determinant is computed by expansion over subsets of columns, `192` polynomial products
  rather than `4320`, because the naive permutation expansion over exact integers is minutes per
  atom.

Three things had to be derandomized or reordered for CRT to mean anything.

* Wave 3 re-coordinatizes the anchor with `rng.integers(0, p, ...)`, which depends on `p`. Replaced
  by integer matrices drawn once over `Z` and reduced at each prime.
* The cascade returns the two nets in eigenvalue probe order, which is not prime independent. Fixed
  by sorting the pair on the reduced row echelon pivot columns of each net, which are an invariant
  of the subspace. Measured: identical pivot tuples at all three lift primes, `[0, 1, 2]` and
  `[2, 3, 4]` on the first fixture and `[0, 1, 2]` and `[0, 1, 4]` on the second.
* Bad primes are skipped rather than guessed through. On the `(4,4,4,6)` family `solve_N` raised
  "`w_0` is not in the ideal `(u)`" at one of the sixteen lift primes, which is exactly what a bad
  prime looks like, and the lift now drops such primes and requires at least four good ones.

The integral fixtures also exposed that the Wave 3 two atom cascade is fragile in a way the Wave 3
fixtures did not show. On a random `F_251` instance the syzygy rank profile is `{6: 1, 12: 20,
15: 15}` and the unique rank `6` member is the linkage syzygy. On the small integer instances the
profile in the same canonical coordinates is `{2: 2, 3: 2, 4: 7, 7: 6, 13: 5, 14: 60}` with no rank
`6` member at all, and the cascade picks a rank `2` member and fails. With the fixed integer bases
of note 3 the profile over `25` bases becomes `{2: 2, 3: 26, 4: 7, 6: 48, 7: 6, ...}`, the rank `6`
members appear, and the commutant route certifies one pair. Sparse fixtures are a different regime
from dense ones and it is worth keeping both.

## 9. The one kernel change

`src/blind_mf_eval_kernel.cpp` gained an output only field: with `"emit_raw": true` in the input,
`--compute-kl` also prints the unreduced weighted Kapustin-Li sum in `S_12`. That is needed only for
the `(4,4,4,6)` family, where there is no Jacobian determinant formula and the rational target has
to be CRT'd from the raw sum. No verification logic changed, `--eval` is untouched, and with the
flag absent the output is byte identical; the verifier checks that. The first version of the edit
dropped the `]` that closes `P_canonical_monomials`, which showed up as a JSON parse failure rather
than a wrong answer, because the Python wrapper json-decodes the whole output.

## 10. Timing

On a `16` core Apple silicon host. One Hessian dump plus the downward recursion is `30` to `55 s`
at `p = 251` and about `260 s` at `p = 65521`, and that dominates every cascade. Fixture
construction is `250` to `700 s` per instance, almost all of it the Macaulay quotient tower inside
`compute_kl` with `check_smooth_and_hessian`. The full two atom lift is `2342 s` for three lift
primes plus one check prime. The verifier re-runs the cascades rather than trusting the fixture
metadata, so its wall time is dominated by Hessian dumps.
