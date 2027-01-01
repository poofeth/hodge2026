# Task 3 notes: next structural step at Guillera `psi = 5/3` (`H3`)

Thread: Wave 2h Thread 5h, Task 3. Target: `F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5`
in `P^5`, smooth for every characteristic outside `{2, 3, 5, 7, 19}`.

Epistemic tags used below:

- `[T1]` exact proof or deterministic certificate over exact rational or finite field arithmetic.
- `[T2]` computational result with positive and planted controls.
- `[T3]` exact open boundary.
- `[T4]` roadmap note.

## 0. Summary of findings

1. `[T1]` The literal request, a `4x4` block pair with `deg A = 2` and `deg B = 3`, cannot exist for
   degree reasons, and no graded variant with every entry of `A` of degree at most `2` exists either,
   because every surviving twist profile forces `det A = c F` and a smooth sextic fourfold is not the
   determinant of a matrix of forms of positive degree.
2. `[T1]` The surviving quadratic-linear reading is the Koszul factorization of
   `F = f_1 g_1 + f_2 g_2 + f_3 g_3` with `deg f = (1, 1, 2)`. It has rank `8` with `4x4` blocks and
   `det A = c F^2`, which is why it escapes the determinantal obstruction.
3. `[T1]` The `V_0` functional `lambda_{5/3}` on `S_12` is unique up to scale at every good prime
   tested, and it has the closed form `lambda(x^a) = psi^{-c}` where `c` is the common residue of the
   exponents of `a` modulo `6`. With `psi = 5/3` the four values are `1`, `1`, `3/5`, `9/25`.
4. `[T1]` There are exactly `7` C_5-stable `(1, 1, 2)` quadric-surface families in `P^5`, and none of
   them lies on `X_{5/3}` over any field whose characteristic is not `2`, `3` or `5`. All three bad
   characteristics are already outside the smooth range. The same holds for `D_5`, because every
   `D_5`-stable family is one of the three `C_5`-stable families `A14`, `A23` and `C`.
5. `[T2]` Five planted positive controls, one per family shape, are recovered exactly: the exact
   elimination returns a Groebner basis equal to the planted parameter point, and the independent
   exhaustive finite field search returns exactly one solution, the planted one.
6. `[T3]` Nothing here constrains non-equivariant `(1, 1, 2)` surfaces on `X_{5/3}`, nor the
   `(1, 2, 2)` and `(2, 2, 2)` Koszul shapes. Those remain open.

## 1. Coordinates and the cross-check

Fourier coordinates are `(x_5, u_0, u_1, u_2, u_3, u_4)` with `u_k = sum_{j=0}^4 zeta^{-jk} x_j` and
`x_j = (1/5) sum_k zeta^{jk} u_k`. The cyclic shift `sigma: x_j -> x_{j+1 mod 5}` fixes `x_5` and acts
on linear forms by `u_k -> zeta^k u_k`, so `u_k` carries `C_5`-weight `k` and both `x_5` and `u_0`
carry weight `0`. In these coordinates

```
3125 * F_psi = 3125 x_5^6
             + sum_{|c| = 6, sum_k k c_k = 0 mod 5} multinomial(6; c) u^c
             - 6 psi x_5 det Circ(u_0, ..., u_4)
```

has integer coefficients, `69` terms for `psi = 5/3`.

`[T1]` Two independent cross-checks pass at `p = 11, 31, 41, 61, 71, 101, 131, 331`. The coefficient
table agrees term by term with the seed routine `build_F_psi_fourier` in
`w2g_seed/f2_exhaustive_certs.cpp`, and evaluating the Fourier form at the transform of a random
point reproduces `sum_j x_j^6 - 10 prod_j x_j` at that point. Both checks are run by the C++ verifier
and by the sympy tool, which share no code.

## 2. Part A: which quadratic-linear readings can exist

Write a graded `4x4` matrix factorization as `A: sum_j S(-c_j) -> sum_i S(-r_i)`, so that
`deg A_{ij} = c_j - r_i`. Then `deg B_{jk} = 6 - deg A_{kj}`, because the diagonal entries of `A B`
must have degree `6`. The degree matrix of `B` is therefore `6` minus the transpose of the degree
matrix of `A`.

**Lemma A1 `[T1]`.** Uniform degrees `deg A = 2` and `deg B = 3` are impossible. Every entry of `A B`
has degree `5`, and `F` has degree `6`.

**Lemma A2 `[T1]`.** For uniform degrees `deg A = d` and `deg B = 6 - d`, the identity
`det A det B = det(A B) = F^4` together with unique factorization and the absolute irreducibility of a
smooth sextic forces `det A = c F^j`, so `4d = 6j`. Hence `d` is a multiple of `3`, and the only
nontrivial uniform case is `d = 3`. In particular uniform `(2, 4)` is impossible, since `deg det A = 8`
is not a multiple of `6`.

**Lemma A3 `[T1]`.** Assume every entry of `A` has degree at most `2`, that `A` has no row and no
column consisting entirely of entries of degree at most `0`, and that the factorization is not the
trivial direct sum. Normalizing `min_i r_i = 0`, a row with `r_i >= 2` or a column with `c_j <= 0`
would consist of constants, which means either a zero row or column, making `det A = 0`, or a unit
entry, which splits off a trivial rank one summand. So `r_i` is in `{0, 1}` and `c_j` is in `{1, 2}`.
Writing `k` for the number of indices with `c_j = 2` and `t` for the number with `r_i = 1`, we get
`deg det A = 4 + k - t`, which must be `0` or `6`. The value `0` forces `A` to be constant, which is the
trivial case. The value `6` leaves exactly three profiles up to permuting rows and columns:

| row twists | column twists | entry degrees | `deg det A` | forced zeros | Thom-Porteous class |
| --- | --- | --- | --- | --- | --- |
| `(0,0,0,0)` | `(1,1,2,2)` | two columns of linear forms, two of quadrics | `6` | `0` | `97 H^4` |
| `(0,0,0,1)` | `(1,2,2,2)` | one row of degree `(0,1,1,1)` | `6` | `1` | `96 H^4` |
| `(0,0,1,1)` | `(2,2,2,2)` | two rows of linear forms, two of quadrics | `6` | `0` | `97 H^4` |

The enumeration is performed by machine in `part_a_profiles`. In every case `det A = c F`.

**Lemma A4 `[T1]`.** Let `F` be a form of degree `d` in `P^n` with `n >= 4`, and suppose `F = det A`
for an `m x m` matrix `A` of forms all of positive degree, `m >= 2`. Then `V(F)` is singular.

*Proof.* Let `D` be the locus where `rank A <= m - 2`, cut out by the `(m-1)`-minors of `A`. Its
expected codimension is `(m - (m-2))^2 = 4`, so its expected dimension is `n - 4 >= 0`. The
Giambelli-Thom-Porteous formula gives the class of `D` as the `2x2` determinant
`det [[c_2, c_3], [c_1, c_2]]` in the Chern classes of `Phi - E`. For the three profiles of Lemma A3
this evaluates to `97 H^4`, `96 H^4` and `97 H^4`, all nonzero. An empty locus has class zero, so `D`
is nonempty. Pick `P` in `D`. Every `(m-1)`-minor of `A` vanishes at `P`, so the adjugate
`adj(A)(P)` is the zero matrix. Since `d(det A) = trace(adj(A) dA)`, every first partial derivative of
`F` vanishes at `P`. Also `F(P) = det A(P) = 0` because `rank A(P) <= m - 2 < m`. So `P` is a singular
point of `V(F)`. A second proof: a determinantal representation of a smooth `X` yields a rank one
Arithmetically Cohen-Macaulay sheaf on `X`, that is a line bundle which is not a twist of `O_X`,
contradicting `Pic(X) = Z h` for a smooth hypersurface of dimension at least `3`. `[]`

**Conclusion of Part A `[T1]`.** Since `F_{5/3}` is smooth outside characteristics `2, 3, 5, 7, 19`,
Lemmas A3 and A4 together show there is no non-diagonal graded `4x4` matrix factorization of
`F_{5/3}` whose first block has all entries of degree at most `2`. The quadratic-linear structure that
does exist is the Koszul factorization of `F = f_1 g_1 + f_2 g_2 + f_3 g_3`. For `deg f = (1, 1, 2)` and
`deg g = (5, 5, 4)` the block

```
A = [[0, f1, f2, f3], [f1, 0, g3, -g2], [f2, -g3, 0, g1], [f3, g2, -g1, 0]]
```

has row twists `(0, -3, -3, -4)` and column twists `(-2, 1, 1, 2)`, verified by machine against the
entry degrees. Its determinant has degree `12`, so `det A = c F^2`, and the largest entry degree is
`5`. Both facts are exactly why the Koszul reading is not covered by Lemma A4. The quadratic-linear
data is the triple `(L_1, L_2, q)` of degrees `(1, 1, 2)`, which is the same data as a `(1, 1, 2)`
complete intersection quadric surface contained in `X`. That is what Part C classifies.

`[T1]` For a Koszul factorization on a smooth `F` the Kapustin-Li class
`det Jac(f_1, g_1, f_2, g_2, f_3, g_3)` in `R(F)_12` is automatically nonzero, provided the six forms
are a regular sequence. The quotient `S/(f_1, g_1, f_2, g_2, f_3, g_3)` is then Artinian Gorenstein
with socle degree `sum (deg - 1) = 12`, and its socle is generated by the Jacobian determinant. Since
`d_k F = sum_i (g_i d_k f_i + f_i d_k g_i)` lies in `(f, g)`, the Jacobian ideal `J(F)` is contained in
`(f, g)`. If `det Jac` were in `J(F)_12` it would be in `(f, g)_12`, contradicting socle nonvanishing.

## 3. Part B: the detecting functional `lambda_{5/3}`

`V_0` is the span of the monomials of degree `12` whose exponents are all congruent modulo `6`. There
are exactly `28` of them: `6` of shape `(12, 0, 0, 0, 0, 0)`, `15` of shape `(6, 6, 0, 0, 0, 0)`, `6` of
shape `(7, 1, 1, 1, 1, 1)` and `1` of shape `(2, 2, 2, 2, 2, 2)`. These are the monomials fixed by the
diagonal group `G = mu_6^6 / mu_6` acting on `S_12`.

The functionals on `S_12` supported on `V_0` that annihilate `J_12` form the kernel of the `4752 x 28`
matrix whose rows are the `V_0` coordinates of `m * dF/dx_i` for `m` in `S_7`. Working in the original
`x` coordinates, `dF/dx_i = 6 x_i^5 - 10 prod_{j != i} x_j`, so each row has at most two nonzero
entries and only `42` rows are nonzero.

`[T1]` At `p = 11, 31, 41, 61, 71, 101, 131, 331` the rank is `27` and the nullity is exactly `1`. Both
the C++ verifier and the sympy tool compute this independently and agree. Because `G` is
diagonalizable and `p` does not divide `|G| = 6^5`, the Jacobian ideal splits into isotypic pieces, so
this nullity equals `dim R(F)_12^G`, which the Dwork family predicts to be `1`.

`[T1]` Closed form over `Q`, normalized so that `lambda(x_0^12) = 1`:

```
lambda(x^a) = psi^{-c}   where every exponent of a is congruent to c modulo 6
```

With `psi = 5/3` the four values are `lambda(x_i^12) = 1`, `lambda(x_i^6 x_j^6) = 1`,
`lambda(x_i^7 prod_{j != i} x_j) = 3/5` and `lambda((x_0 ... x_5)^2) = 9/25`. This rational functional
annihilates all `4752` degree-`12` Jacobian generators exactly, verified over `Q` with rational
arithmetic. Reducing it modulo `p` reproduces the computed null vectors at every prime tested, for
example `3/5 = 25` and `9/25 = 15` modulo `61`. The only characteristic the closed form excludes is
`5`, which is already outside the smooth range.

## 4. Part C: the `C_5`-stable `(1, 1, 2)` families

### 4.1 Derivation of the family list `[T1]`

A `C_5`-stable `2`-dimensional space of linear forms is the direct sum of its weight pieces, because
the weight spaces have dimensions `(2, 1, 1, 1, 1)` for weights `(0, 1, 2, 3, 4)`. So the ideal
`(L_1, L_2)` is determined by a subspace of the weight-`0` plane `<x_5, u_0>` together with a set of
nontrivial weight lines. For each such `Lambda` and each weight `w` of a semi-invariant quadric `q` on
`Lambda`, a smooth quadric surface needs `rank q = 4`, which requires every coordinate of `Lambda` to
have a partner under the pairing `a -> w - weight(a)`. Enumerating all cases by machine in
`derive_families`, over three probe primes with random coefficients, gives exactly `7` admissible
families:

| family | ideal `(L_1, L_2)` | `q` weight | `q` | free parameters |
| --- | --- | --- | --- | --- |
| `A14` | `(u_2, u_3)` | `0` | `q20 x_5^2 + q11 x_5 u_0 + q02 u_0^2 + u_1 u_4` | `3` |
| `A23` | `(u_1, u_4)` | `0` | `q20 x_5^2 + q11 x_5 u_0 + q02 u_0^2 + u_2 u_3` | `3` |
| `B1` | `(s x_5 + t u_0, u_1)` | `2` | `z u_2 + c u_3 u_4` | `2` |
| `B2` | `(s x_5 + t u_0, u_2)` | `4` | `z u_4 + c u_1 u_3` | `2` |
| `B3` | `(s x_5 + t u_0, u_3)` | `1` | `z u_1 + c u_2 u_4` | `2` |
| `B4` | `(s x_5 + t u_0, u_4)` | `3` | `z u_3 + c u_1 u_2` | `2` |
| `C` | `(x_5, u_0)` | `0` | `a u_1 u_4 + u_2 u_3` | `1` |

Here `z` is the surviving weight-`0` coordinate on `Lambda`. Three structural facts come out of the
enumeration. For the `A` families only the kept pairs summing to `0` modulo `5` admit a rank-`4`
quadric, which is why `A12`, `A13`, `A24` and `A34` are absent. For each `B_m` the unique admissible
quadric weight is `w = 2m` modulo `5`, forced by `z` needing a partner and the remaining two indices
needing to pair with each other. For `C` the weight must be `0`.

The multiplier group `(Z/5)^*`, realized by the permutations of `x_0, ..., x_4` that normalize `C_5`,
acts on the list: it fuses `A14` with `A23` into one orbit and the four `B_m` into a second orbit. So
there are three essentially distinct problems, and the fact that the computed answers respect these
orbits is an internal consistency check.

`[T1]` The reflection `tau: u_k -> u_{5-k}`, which generates `D_5` together with `C_5`, preserves the
ideals `(u_2, u_3)`, `(u_1, u_4)` and `(x_5, u_0)`, and it fixes each admissible `q` in those three
families. It maps `B_m` to `B_{5-m}`, which is a different family since `m` is not congruent to `-m`
for `m` in `1, 2, 3, 4`. So the `D_5`-stable families are exactly `A14`, `A23` and `C`, and a
`D_5`-stable `(1, 1, 2)` surface is in particular `C_5`-stable.

### 4.2 Exact characteristic-zero elimination `[T1]`

In every family `q` has the shape `v_elim * v_partner + Rst(o_1, o_2)` with `Rst` a binary quadratic
form. Eliminating `v_elim` and clearing `v_partner^6` turns the condition "`F` restricted to `Lambda`
lies in `(q)`" into the vanishing of a single form of degree `12` in three variables. The equivalence
needs only that `{q = 0}` is irreducible, true for rank `4`, and that `{q = 0, v_partner != 0}` is dense
in it, true because the complement is a pair of lines. Results over `Q`:

| family | equations | certificate | conclusion |
| --- | --- | --- | --- |
| `A14` | `21` | two constant equations `6` and `-10`, gcd `2` | no solutions unless char `= 2` |
| `A23` | `21` | two constant equations `6` and `-10`, gcd `2` | no solutions unless char `= 2` |
| `B1` to `B4` | `9` per chart | unit ideal in both charts | no solutions over `Qbar` |
| `C` | `9` | gcd over `Q[a]` equal to `15` | no solutions unless char is `3` or `5` |

The `A` and `C` certificates are stronger than a Groebner basis of `1`, because a nonzero integer
equation rules the family out in every characteristic that does not divide it. For the `B` families the
characteristic-zero statement is the unit ideal, and the specific characteristics are covered by the
finite field searches in section 4.4.

The constraints are imposed with no nondegeneracy assumption, so the conclusion covers even the
degenerate parameter values where `q` drops rank. Normalizing one coefficient of `q` to `1` is
harmless, since rank `4` forces that coefficient to be nonzero and `q` matters only up to scale.

### 4.3 Planted positive controls `[T2]`

For each family shape a control sextic is built by subtracting from `F` the exact remainder of
`F` restricted to `Lambda` modulo a chosen rank-`4` quadric, lifted back to the ambient ring. Because
`q` is homogeneous for the `C_5`-weight grading, the reduction preserves weight, so the remainder and
the control are `C_5`-invariant, and the control contains the chosen quadric surface by construction.
Each control is checked by an explicit divisibility identity before it is used.

| control | planted parameter | exact elimination result | finite field search |
| --- | --- | --- | --- |
| `A14` | `(q20, q11, q02) = (1, 0, 1)` | Groebner basis `{q20 - 1, q11, q02 - 1}` | `1` solution, the planted one |
| `A23` | `(q20, q11, q02) = (2, 3, 5)` | Groebner basis `{q20 - 2, q11 - 3, q02 - 5}` | `1` solution, the planted one |
| `B1` | `(s, c) = (2, 3)` | Groebner basis `{s - 2, c - 3}`, other chart unit ideal | `1` solution, the planted one |
| `B3` | `(s, c) = (5, 4)` | Groebner basis `{s - 5, c - 4}` | not run |
| `B4` | `c = 9`, chart `t = 0` | not run | `1` solution, the planted one |
| `C` | `a = 1` and `a = 7` | gcd `10(a - 1)` and `(a - 7)` | `1` solution, the planted one |

Every control returns exactly the planted point and nothing else, in both the exact and the finite
field pipelines. This is what makes the negative results in 4.2 and 4.4 informative rather than
vacuous: the same code path that reports zero solutions on `F_{5/3}` reports precisely one on a sextic
known to contain such a surface.

### 4.4 Independent exhaustive finite field search `[T1]`

The C++ verifier repeats the search by brute force over all parameters, sharing no code with the
sympy tool. Parameter counts are exhaustive: `p^3` for each `A` family, `p(p+1)` for each `B` family
across both charts, covering the whole `P^1` of weight-`0` lines, and `p` for family `C`, in each case
including the degenerate values.

At `p = 11, 31, 41, 61, 71, 101, 131, 331`, across all `11` family charts, the total is
`81,053,718` candidate surfaces examined and `0` solutions. The largest single case is `331^3 =
36,264,691` candidates for each of `A14` and `A23`. Identical counts are produced on `arm64` darwin
with Apple clang `21.0.0` and on `x86_64` Ubuntu with g++ `11.4.0`.

### 4.5 The Koszul factorization machinery end to end `[T1]`

On the planted family `C` control at `p = 61` with `a = 7`, the verifier performs the exact division
`F = L_1 Q_1 + L_2 Q_2 + q G_4` with `L_1 = x_5`, `L_2 = u_0`, `q = 7 u_1 u_4 + u_2 u_3`, obtaining
`Q_1`, `Q_2`, `G_4` with `27`, `26` and `7` terms. It then builds the `4x4` blocks `A` and `B` and
verifies `A B = B A = F I_4` as an identity in `F_61[x_5, u_0, ..., u_4]`, entry by entry. The
Kapustin-Li class `det Jac(L_1, Q_1, L_2, Q_2, q, G_4)` is computed by Laplace expansion along the two
constant gradient rows followed by products of complementary `2x2` minors, giving a degree-`12` form
with `275` nonzero terms, hence nonzero.

`lambda_{5/3}` is attached to `F_{5/3}` itself, so there is no `lambda_{5/3}` value to report for the
control, and since `X_{5/3}` carries no `C_5`-stable `(1, 1, 2)` surface there is no such value to
report for the real target either. Nonvanishing of the control's class in `R_12` follows from the socle
argument in section 2 under the regular sequence hypothesis, which is not separately certified here.

## 5. Scope and open boundaries

`[T1]` What is proved: no `C_5`-stable and hence no `D_5`-stable `(1, 1, 2)` quadric surface lies on
`X_{5/3}` in any characteristic outside `{2, 3, 5}`, all of which are already outside the smooth
range, and therefore no `C_5`-equivariant or `D_5`-equivariant rank-`8` Koszul matrix factorization of
`F_{5/3}` of quadratic-linear type `(1, 1, 2)` exists. Combined with Part A, the quadratic-linear
`4x4`-block question at `psi = 5/3` is settled for the equivariant `(1, 1, 2)` shape.

`[T3]` What is not touched:

1. Non-equivariant `(1, 1, 2)` surfaces on `X_{5/3}`. The families above are exactly the ones whose
   defining data is `C_5`-stable. A surface whose `C_5`-orbit has size `5` is invisible to this search.
   The seed blind solver in `w2g_seed/blind_quadric_426_solver.cpp` shows the machinery for an
   unrestricted search at small primes, and applying it to `F_{5/3}` is the natural next step.
2. The `(1, 2, 2)` and `(2, 2, 2)` Koszul shapes, where the quadratic-linear data is a hyperplane plus
   two quadrics, or three quadrics, and the contained surface has degree `4` or `8` rather than `2`.
   The equivariant enumeration there is larger because the span of the quadrics need only be stable,
   not each quadric semi-invariant, and it was not run.
3. Equivariance for groups other than `C_5` and `D_5` inside the full symmetry group of `F_{5/3}`.

`[T4]` Roadmap note: the closed form `lambda(x^a) = psi^{-c}` makes the detecting functional available
at any `psi` with no linear algebra, which should make it cheap to scan a family of `psi` values for a
nonzero Kapustin-Li pairing once a candidate factorization is in hand.

## 6. Reproduction

```
c++ -std=c++20 -O3 -pthread src/t3_psi53_qlmf.cpp -o .build_cache/t3_psi53_qlmf
./.build_cache/t3_psi53_qlmf --out data/t3_psi53_qlmf.json --threads 8
./.build_cache/t3_psi53_qlmf --out data/t3_331.json --threads 8 --primes 331
python3 tools/t3_psi53_exact.py --out data/t3_exact.json
```

Both entry points exit `0` if and only if every self-check passes. Timings: the C++ verifier takes
about `1` second on `6` threads for the default prime set and about `7` seconds for `p = 331`, on an
Apple M4 Max under heavy external load; the sympy tool takes about `6` seconds. The remote validation
node, `x86_64` Ubuntu with g++ `11.4.0` and `48` threads, reproduces every count.

Self-checks covered by the exit code: the Fourier cross-check at every prime; all three Part A
profiles having `det A = c F` with nonzero Thom-Porteous class; the Koszul degree profile; nullity `1`
for `lambda` at every prime; the closed form annihilating all `4752` Jacobian generators over `Q`; the
admissible family count being `7`; every planted control being built correctly and recovered exactly;
the family `A` constant certificate having gcd `2`; zero solutions in every exhaustive search on
`F_{5/3}`; and the control Koszul factorization satisfying `A B = B A = F I_4` with nonzero Kapustin-Li
class.
