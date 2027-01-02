# Task 2_123 notes: `C_5` and `D_5` stable `(1,2,3)` complete intersections on `X_{5/3}`

Thread: Wave 2j Thread 5j, Task 2_123. Target
`F = F_{5/3} = sum_{j=0}^{5} x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5` in `P^5`, Guillera's member of the
Dwork pencil `sum x_j^6 - 6 psi prod x_j` at `psi = 5/3`, smooth in every characteristic outside
`{2, 3, 5, 7, 19}`. Groups: `C_5 = <sigma>` with `sigma: x_j -> x_{j+1 mod 5}` for `j < 5` and `x_5`
fixed, and `D_5 = <sigma, tau>` with `tau: x_j -> x_{-j mod 5}`.

Fourier coordinates are `(x_5, u_0, u_1, u_2, u_3, u_4)` with `u_k = sum_{j<5} zeta^{-jk} x_j`, so
`sigma` acts by `u_k -> zeta^k u_k` and `tau` by `u_k -> u_{-k}`. The six coordinates have `C_5`
weights `(0, 0, 1, 2, 3, 4)`. Everything happens over a field containing a primitive fifth root of
unity, which is why every finite field used satisfies `p = 1 mod 5`: then a `C_5`-stable subspace is
the direct sum of its weight pieces.

Epistemic tags: `[T1]` exact proof or deterministic certificate, `[T2]` computation with positive and
planted-fault controls, `[T3]` exact open boundary, `[T4]` roadmap note.

## 0. Summary

1. `[T1]` The classification is complete: `125` `C_5`-stable weight types of shape `(1,2,3)`, in `32`
   orbits under the multiplier group `(Z/5)^*`, with parameter dimensions in `{4, 6, 7, 8, 9}`, and
   exactly `1` of them `D_5`-stable. Section 1 has the tables and both the hand count and the machine
   enumeration, which agree.
2. `[T1]` **The answer is not zero.** `X_{5/3}` does carry `C_5`-stable `(1,2,3)` complete
   intersections, and the ones found are `D_5`-stable and in fact invariant under the full symmetric
   group of `x_0, ..., x_4`. Writing `e_i` for the elementary symmetric polynomials in
   `x_0, ..., x_4`, the ideal

   ```
   I_lambda = ( 3 e_1 - 5 x_5,  e_2 - e_1^2,  e_3 - lambda e_1^3 )
   ```

   contains `F_{5/3}` exactly when `3 lambda^2 - 6 lambda + 2 + psi^{-6} = 0` at `psi = 5/3`, that is

   ```
   46875 lambda^2 - 93750 lambda + 31979 = 0,    lambda = 1 +- (28/375) sqrt(57).
   ```

   So there are exactly two such surfaces, conjugate over `Q(sqrt 57)` with `57 = 3 * 19`. Section 4
   gives the certificate, which is an exact reduction in the ring of symmetric functions and needs no
   genericity and no regular sequence hypothesis.
3. `[T1]` The discriminant of that quadratic is
   `2793000000 = 2^6 * 3 * 5^6 * 7^2 * 19`, whose prime support `{2, 3, 5, 7, 19}` is exactly the set
   of bad characteristics of the Dwork pencil. Consequently, in every characteristic in which
   `X_{5/3}` is smooth the quadratic is separable and there are exactly two members over `Fbar_p`,
   `F_p`-rational precisely when `57` is a square modulo `p`.
4. `[T1]` The shape of `L` is forced and `L = u_m` is impossible. The four plane restrictions
   `P(W_0 + W_k)` leave no weight type at all when `L` has weight `0` and `L` is not proportional to
   `l = 3 u_0 - 5 x_5`; the only integer consumed is the `2` in `2 l u_k^5`. For `L = u_m` the same
   planes force `w_Q != 0` and `w_C != 0`, and then the line `P(W_0)` forces `f = 0`, impossible since
   the `u_0^6` coefficient of `f` is `1` in every characteristic. Section 3 has both arguments.
5. `[T1]` With `L = l` the six coordinate lines cut the `25` remaining weight types down to `9`, in
   three multiplier orbits, the obstructions being the integers `15` and `20`. The point
   `P(W_0) cap V(l)` then kills the `8` types with `w_Q != 0 != w_C` whenever the integer
   `Phi = 2200000 = 2^6 * 5^5 * 11` is nonzero, leaving only the `D_5`-stable type `(w_Q, w_C) = (0,0)`
   outside characteristics `2, 5, 11`.
6. `[T1]` Exhaustive `F_p`-rational searches over all `125` weight types, all `p+1` weight-zero linear
   forms `L` and all four `L = u_m`, at `p = 11, 31, 41, 61` (default) and `p = 101, 131` as well
   (full), return exactly the two `I_lambda` ideals at the primes where `sqrt 57` lies in `F_p`, and
   nothing else anywhere. At `p = 131`, where the open quartic of item 9 splits completely, the core
   analysis reports nine passing configurations and none of the eight non-symmetric ones lifts.
   Section 5 has the node counts.
7. `[T2]` Two planted positive controls are recovered by the identical pipeline and one planted-fault
   control returns `0` solutions after exactly the same number of filter nodes and exact tests.
8. `[T1]` The rank-`8` Koszul matrix factorization of `F_{5/3}` attached to `I_lambda` is verified
   entry by entry and graded block by graded block, `det Jac` is nonzero with `198` terms in the
   Fourier monomial basis of `S_12`, and `det Jac` is not in the degree-`12` part of the Jacobian
   ideal of `F`. Section 6.
9. `[T3]` Open: whether the two `I_lambda` are the only `C_5`-stable `(1,2,3)` ideals containing
   `F_{5/3}` over `Qbar`. Section 7 states the exact remaining branch, which is a single irreducible
   quartic `11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176` arising inside weight type `(0,0)` together with
   the two non-`D_5` orbits `(w,w)` and `(w,4w)`.

## 1. Classification

### 1.1 Weight spaces of `S_d(H)` `[T1]`

`I_1 = <L>` forces `L` to be a weight vector, so either `L = s x_5 + t u_0` with `[s:t]` in `P^1`
(weight `0`, a one-parameter family of linear forms, counted as one `L`-type) or `L = u_m` with `m` in
`{1,2,3,4}`. Write `H = V(L)`, a `P^4`. Because `L` restricts to zero on `H`, membership
`F` in `(L, Q, C)` is exactly `F|_H` in `(Q|_H, C|_H)`, so the whole problem lives on `H`, and `H`
has a basis of `C_5`-weight vectors:

| `L` | coordinates of `H` | weights |
| --- | --- | --- |
| `s x_5 + t u_0` | `v = (t, -s)` in `W_0`, then `u_1, u_2, u_3, u_4` | `(0,1,2,3,4)` |
| `u_m` | `x_5, u_0`, then `u_k` for `k != m` | `(0,0, ...)` with `m` missing |

The weight dimensions, recomputed by machine and matching by hand, are

| `L` | `dim S_1(H)_w` | `dim S_2(H)_w` | `dim S_3(H)_w` |
| --- | --- | --- | --- |
| weight `0` | `(1,1,1,1,1)` | `(3,3,3,3,3)` | `(7,7,7,7,7)` |
| `u_m` | `2` at `w=0`, `0` at `w=m`, `1` else | `4` at `w=0`, `2` at `w=m`, `3` else | `8` at `w=0`, `6` at `w=m`, `7` else |

`Q` must be a weight vector modulo `L S_1`, which in these coordinates just means a weight-`w_Q`
quadric of `H`. `C` must be a weight vector modulo `L S_2 + Q S_1`, and since `S(H)` is a domain
multiplication by `Q != 0` is injective, so

```
dim N^{(w_C)} = dim S_3(H)_{w_C} - dim S_1(H)_{w_C - w_Q},     N = S_3(H) / Q S_1(H).
```

This is positive for every pair, so every `(w_Q, w_C)` in `(Z/5)^2` is admissible for every `L`.

### 1.2 `125` weight types, `32` orbits, `1` `D_5`-stable type `[T1]`

The count is `5` choices of `L`-type times `5` choices of `w_Q` times `5` choices of `w_C`, which is
`125`. The parameter dimension of a type is

```
pdim = [L has weight 0] + (dim S_2(H)_{w_Q} - 1) + (dim N^{(w_C)} - 1).
```

The multiplier group `(Z/5)^*`, realized by `x_j -> x_{mj}` with `x_5` fixed, normalizes `C_5`,
preserves `F`, fixes `x_5` and `u_0`, permutes `u_1, ..., u_4` and acts on types by
`(m_L, w_Q, w_C) -> (m m_L, m w_Q, m w_C)`. Orbits:

| `L`-type | orbit structure | orbits |
| --- | --- | --- |
| weight `0` | diagonal action on `(w_Q,w_C)`: the fixed point `(0,0)`, the rows `(0,c)` and `(b,0)`, and the four ratio classes `c/b` in `(Z/5)^*` | `7` |
| `u_m` | the action on `m` is simply transitive, so each of the `25` pairs at `m = 1` is its own orbit representative | `25` |

which totals `32`. The parameter dimensions:

| `L`-type | `(w_Q, w_C)` | `pdim` | count |
| --- | --- | --- | --- |
| weight `0` | all `25` | `8` | `25` |
| `u_m` | `w_Q = 0`, any `w_C` | `8` | `5` per `m` |
| `u_m` | `(2,0), (2,3), (3,0), (3,4)` (at `m=1`) | `8` | `4` per `m` |
| `u_m` | `(4,0)` (at `m=1`) | `9` | `1` per `m` |
| `u_m` | `(1,0), (1,2), (2,4), (3,2), (4,2), (4,3)` (at `m=1`) | `7` | `6` per `m` |
| `u_m` | `(1,3), (1,4), (2,1), (2,2), (3,1), (3,3), (4,1), (4,4)` (at `m=1`) | `6` | `8` per `m` |
| `u_m` | `(1,1)` (at `m=1`) | `4` | `1` per `m` |

So the histogram is `pdim 4: 4`, `pdim 6: 32`, `pdim 7: 24`, `pdim 8: 61`, `pdim 9: 4`, total `125`,
and the range is `4` to `9`.

`D_5`-stability requires `L` fixed by `tau`, which rules out `L = u_m` since `tau(u_m) = u_{-m}`, and
requires the weight data fixed by `w -> -w`, which forces `w_Q = 0` and `w_C = 0`. Hence exactly one
`D_5`-stable weight type:

| `L` | `w_Q` | `w_C` | `pdim` | `D_5` sublocus |
| --- | --- | --- | --- | --- |
| `s x_5 + t u_0` | `0` | `0` | `8` | `tau` acts as the identity on `S_2(H)_0`, so every weight-zero `Q` is `tau`-stable; on `N^{(0)}` it acts with eigenvalues `+1` (multiplicity `4`) and `-1` (multiplicity `2`), so the `D_5` sublocus has two components of projective dimensions `1 + 2 + 3 = 6` and `1 + 2 + 1 = 4` |

The machine enumeration in `src/t2_c5_123.cpp` recomputes the weight dimensions from the monomial
tables, enumerates the `125` types, closes them under the multiplier group, and asserts
`125` types, `32` orbits, `1` `D_5`-stable type, `pdim` range `4` to `9` and `61` types of
`pdim = 8`. The surviving family of section 4 sits in the unique `D_5`-stable type, which is a useful
consistency signal.

## 2. The restrictions of `F` that drive every reduction `[T1]`

All of these are recomputed from scratch, in exact integer arithmetic, by `build_3125F_int()` in
`src/t2_c5_123.cpp`, which builds

```
3125 F = 3125 x_5^6 + sum_{|c| = 6, weight(c) = 0} multinomial(6;c) u^c - 10 x_5 det Circ(u_0,...,u_4)
```

and then reads off each restriction as a coefficient comparison. They agree with the table in section
2 of the prior wave `task2_notes.md`. Write `f = 3125 x_5^6 - 10 x_5 u_0^5 + u_0^6` and
`l = 3 u_0 - 5 x_5`.

| subspace | `3125 F` restricted | check |
| --- | --- | --- |
| `P(W_0)` | `f` | three coefficients `3125, -10, 1`, all other binary terms zero |
| `P(W_0 + W_k)`, `k = 1..4` | `f + 2 l u_k^5` | `6` and `-10` on `u_0 u_k^5` and `x_5 u_k^5`, everything else zero |
| `P(<u_1,u_4>)`, `P(<u_2,u_3>)` | `20 u_k^3 u_l^3` | single monomial |
| `P(<u_1,u_2>)`, `P(<u_2,u_4>)` | `15 u_k^2 u_l^4` | single monomial |
| `P(<u_1,u_3>)`, `P(<u_3,u_4>)` | `15 u_k^4 u_l^2` | single monomial |
| `P(<u_1,u_2,u_3,u_4>)` | `16` monomials, coefficient sum `820` | see below |

The `16`-term weight-zero restriction to the coordinate `3`-space `P(<u_1,u_2,u_3,u_4>)` is the
decisive one for the surviving weight type:

```
G = 30 u_1^4u_2u_4 + 15 u_1^4u_3^2 + 60 u_1^3u_2^2u_3 + 15 u_1^2u_2^4 + 20 u_1^3u_4^3
  + 180 u_1^2u_2u_3u_4^2 + 60 u_1u_2^3u_4^2 + 60 u_1^2u_3^3u_4 + 180 u_1u_2^2u_3^2u_4
  + 30 u_2^4u_3u_4 + 30 u_1u_2u_3^4 + 20 u_2^3u_3^3 + 30 u_1u_3u_4^4 + 15 u_2^2u_4^4
  + 60 u_2u_3^2u_4^3 + 15 u_3^4u_4^2.
```

Setting any two of `u_1, ..., u_4` to zero recovers the six coordinate-line entries above, which is an
independent consistency check on `G`.

Substituting `r = 5 x_5 / u_0` turns `f` into `(u_0^6/5)(r^6 - 10 r + 5)`. The sextic `r^6 - 10 r + 5`
is Eisenstein at `5`, hence irreducible over `Q`, and has discriminant
`2979200000 = 2^10 * 5^5 * 7^2 * 19`, so it is separable outside `{2, 5, 7, 19}`. At the zero of `l`,
where `(x_5, u_0) = (3, 5) n`, one has

```
Phi := f(3, 5) = 2200000 = 2^6 * 5^5 * 11,
```

the `11` in that factorization being exactly the characteristic in which the point restriction below
loses its force.

Two structural facts are used constantly. A form of nonzero weight vanishes on `P(W_0)`, because every
weight-`w` monomial with `w != 0` contains some `u_k` with `k != 0`. And on `P(W_0 + W_k)` the image of
a weight-`w` form of degree `d` is supported on the single `u_k`-degree `c = w k^{-1} mod 5` when
`c <= d`, and is zero otherwise.

## 3. `L` is forced, and `L = u_m` is impossible `[T1]`

### 3.1 The plane restrictions `P(W_0 + W_k)`

Fix `k` and write `R = k[x_5, u_0]`. On `P(W_0 + W_k)` every generator has pure `u_k`-degree, namely
`0` for `L` of weight `0`, `c_Q = w_Q k^{-1}` for `Q` and `c_C = w_C k^{-1}` for `C`, so the restricted
ideal is `u_k`-graded and membership splits by `u_k`-degree. The target is
`f + 2 l u_k^5`, which has `u_k`-degrees `0` and `5` only. The `u_k`-degree-`5` part of the degree-`6`
piece of the ideal is

```
< L u_k^5 >  +  u_k^5 q R_{c_Q - 1}   (only if c_Q >= 1)  +  u_k^5 c R_{c_C - 2}   (only if c_C >= 2),
```

where `Q| = u_k^{c_Q} q` and `C| = u_k^{c_C} c`, and it sits inside the two-dimensional space `u_k^5 R_1`.
So for every `k` in `{1,2,3,4}` at least one of the following holds, in characteristic other than `2`:

- `L` is proportional to `l` (the case `2 l` in `<L>`, which needs `L` of weight `0`),
- `w_Q` in `{k, 2k}`, that is `k` in `{w_Q, 3 w_Q}`,
- `w_C` in `{2k, 3k}`, that is `k` in `{3 w_C, 2 w_C}`.

**`L` of weight `0`.** If `L` is not proportional to `l` then `{w_Q, 3 w_Q} union {3 w_C, 2 w_C}` must
be all of `{1,2,3,4}`. Each of the two sets has size `2` when its weight is nonzero and size `0`
otherwise, so they must be disjoint with union everything. Running over all `25` pairs:

| `w_Q` | `{w_Q, 3w_Q}` | complement | is the complement of the form `{3w_C, 2w_C}`? |
| --- | --- | --- | --- |
| `1` | `{1,3}` | `{2,4}` | no, the only options are `{3,2}, {1,4}, {4,1}, {2,3}` |
| `2` | `{1,2}` | `{3,4}` | no |
| `3` | `{3,4}` | `{1,2}` | no |
| `4` | `{2,4}` | `{1,3}` | no |

so no weight type survives, and `L` must be proportional to `l`. The only integer consumed is `2`.

**`L = u_m`.** Now `L` restricts to zero on `P(W_0 + W_k)` for the three `k != m`, which are contained
in `H`, so the first alternative is unavailable and
`{3,4,2} \ {m} subset {w_Q, 3w_Q} union {3w_C, 2w_C}`. Enumerating, exactly `16` of the `100` types
survive, namely four per `m`, and every one of them has `w_Q != 0` and `w_C != 0`. But then `Q` and `C`
both restrict to zero on the line `P(W_0)`, which is contained in `H`, and `L = u_m` restricts to zero
there too, so membership forces `f = 0`. The `u_0^6` coefficient of `f` is `1`, so this is false in
every characteristic. **Shape `(1,2,3)` has no `C_5`-stable member with `L = u_m` in any
characteristic other than `2`.**

The machine version of both arguments is the `prepass_dead` routine, which kills a weight type at zero
cost whenever some `C_5`-stable coordinate subspace of `H` sees no monomial of `Q` and none of `C` while
`F` restricts there to something nonzero. At `p = 31, 41, 61, 101, 131` it kills `22` of the `25` types
for every `L = u_m`, and the remaining three die in the enumeration; see section 5.

### 3.2 `L = l`: the six coordinate lines cut `25` types down to `9`

With `L = l` the coordinate lines `P(<u_k,u_l>)` have `L| = 0`, and both `Q|` and `C|` are single
monomials there, because the three weights `2k, k+l, 2l` of the available quadratic monomials are
pairwise distinct modulo `5`, as are the four weights `3k, 2k+l, k+2l, 3l` of the cubic ones.
Membership of the single target monomial therefore reads: the `Q` monomial of weight `w_Q`, or the `C`
monomial of weight `w_C`, divides the target.

| line | target | `w_Q` that works | `w_C` that works |
| --- | --- | --- | --- |
| `(1,4)` | `20 u_1^3u_4^3` | `{0,2,3}` | `{1,2,3,4}` |
| `(2,3)` | `20 u_2^3u_3^3` | `{0,1,4}` | `{1,2,3,4}` |
| `(1,2)` | `15 u_1^2u_2^4` | `{2,3,4}` | `{0,1,4}` |
| `(2,4)` | `15 u_2^2u_4^4` | `{1,3,4}` | `{0,2,3}` |
| `(1,3)` | `15 u_1^4u_3^2` | `{1,2,4}` | `{0,2,3}` |
| `(3,4)` | `15 u_3^4u_4^2` | `{1,2,3}` | `{0,1,4}` |

Intersecting the six disjunctions leaves exactly

```
(w_Q, w_C) in { (0,0) } u { (w,w) : w != 0 } u { (w,4w) : w != 0 },
```

nine types in three multiplier orbits, the obstructions being `15` and `20`, so the reduction is valid
outside characteristics `2, 3, 5`. The machine enumeration of the same `25` disjunctions agrees.

### 3.3 The point `P(W_0) cap V(l)` removes the eight non-`D_5` types `[T1]`

Inside `H` the subspace `W_0 cap H` is a single point, and a degree-`6` form restricts there to its
`v^6` coefficient, which for `L = l` is `Phi = 2200000` up to the chosen scaling of `v`. When
`w_Q != 0` and `w_C != 0` neither generator has a weight-zero monomial, so the restricted ideal is zero
and membership forces `Phi = 0`. Since `Phi = 2^6 * 5^5 * 11` this removes the eight types `(w,w)` and
`(w,4w)` with `w != 0` in every characteristic outside `{2, 5, 11}`, and leaves only the `D_5`-stable
type `(0,0)`.

This is visible in the search output as a sharp signal: at `p = 31, 41, 61, 101, 131` those eight types
have `L_alive = 0`, meaning they die for every one of the `p+1` weight-zero linear forms at zero cost,
while at `p = 11` each of them stays alive for exactly one `L`, namely `L = l`, which is precisely where
`Phi == 0 mod 11`.

### 3.4 One more plane obstruction: the coefficient `2250` `[T1]`

Inside type `(0,0)` with `L = l`, write `Q = a v^2 + beta_1 u_1u_4 + beta_2 u_2u_3` and
`C = c_0 v^3 + c_1 v u_1u_4 + c_2 v u_2u_3 + gamma_1 u_1^2u_3 + gamma_2 u_1u_2^2 + gamma_3 u_2u_4^2 + gamma_4 u_3^2u_4`
in the coordinates of `H`. On the plane `P(<v, u_1, u_2>)` the restriction of `3125 F` is

```
2200000 v^6 + 3750 v^3 u_1u_2^2 + 2250 v^2 u_1^3u_2 + 15 u_1^2u_2^4
```

and the ideal there is generated by `a v^2` and `c_0 v^3 + gamma_2 u_1u_2^2`. If `a = 0` the span misses
`v^2 u_1^3 u_2` and the condition is `2250 = 0`, so **`a != 0` outside characteristics `2, 3, 5`**, and
the weight-zero coefficient of `Q` may be normalized to `1`. This is what makes the surviving family
rigid in the `x_5` direction.

## 4. The certificate: `X_{5/3}` does carry `C_5`-stable `(1,2,3)` surfaces `[T1]`

### 4.1 Reduction to symmetric functions

With `L = l` proportional to `3 e_1 - 5 x_5`, where `e_i` are the elementary symmetric polynomials in
`x_0, ..., x_4` and `e_1 = u_0`, the hyperplane `H = V(L)` is `P^4` with coordinate ring
`k[x_0, ..., x_4]` and `x_5 = (3/5) e_1`. Take the `S_5`-symmetric ansatz

```
Q = e_2 - e_1^2,        C = e_3 - lambda e_1^3,
```

both weight-zero in the `C_5` grading, both `tau`-invariant, so the ideal is `D_5`-stable. In Fourier
coordinates they are, up to scaling,

```
Q = 3 u_0^2 + u_1u_4 + u_2u_3,
C = (2 - 25 lambda) u_0^3 - 3 u_0 (u_1u_4 + u_2u_3) + u_1^2u_3 + u_1u_2^2 + u_2u_4^2 + u_3^2u_4,
```

which in the notation of section 3.4 is `a = 3`, `beta_1 = beta_2 = 1`, `gamma_1 = gamma_2 = gamma_3 =
gamma_4 = 1`, and `c_1 = c_2 = -3`.

`F`, `Q` and `C` are all symmetric in `x_0, ..., x_4`, and `k[x_0, ..., x_4]` is free over its
symmetric subring, so it suffices to reduce inside `k[e_1, ..., e_5]`, where `(Q, C)` is a regular
sequence in the trivial sense that the quotient is `k[e_1, e_4, e_5]`. Substituting `e_2 -> e_1^2` and
`e_3 -> lambda e_1^3` in

```
F|_{V(L)} = sum_{j<5} x_j^6 + ((3/5) e_1)^6 - 10 ((3/5) e_1) e_5
```

gives, exactly,

```
F|_{V(L)}  ==  ( 3 lambda^2 - 6 lambda + 2 + psi^{-6} ) e_1^6    mod ( e_2 - e_1^2, e_3 - lambda e_1^3 )
```

for the general Dwork member at parameter `psi` with `x_5 = e_1 / psi`. The `e_4` and `e_5` directions
cancel identically, and the `e_5` cancellation is what forces `x_5 = e_1 / psi`, hence
`L` proportional to `e_1 - x_5/psi`, which at `psi = 5/3` is `l = 3 u_0 - 5 x_5`. The hand derivation
runs through Newton's identities and the characteristic equation `x^5 = e_1x^4 - e_2x^3 + e_3x^2 -
e_4x + e_5`; the machine derivation in `tools/t2_123_exact.py` applies `sympy`'s `symmetrize` to the
degree-`6` form in five variables and then substitutes, returning

```
s1^6 * (46875 lambda^2 - 93750 lambda + 31979) / 15625
```

as the residue at `psi = 5/3`. The two derivations were carried out independently and agree.

### 4.2 The quadratic and its characteristics

```
3 lambda^2 - 6 lambda + 2 + (3/5)^6 = 0,       46875 lambda^2 - 93750 lambda + 31979 = 0,
lambda = 1 +- (28/375) sqrt(57),               57 = 3 * 19.
```

The discriminant is

```
disc = 12 (1 - psi^{-6}) = 12 (5^6 - 3^6)/5^6 = 2^6 * 3 * 7^2 * 19 / 5^6,
```

and the integral model `46875 lambda^2 - 93750 lambda + 31979` has discriminant
`2793000000 = 2^6 * 3 * 5^6 * 7^2 * 19`. Its prime support is `{2, 3, 5, 7, 19}`, which is exactly the
bad-characteristic set of the Dwork pencil. This is not a coincidence: `5^6 - 3^6 = 98 * 152 =
2^4 * 7^2 * 19`, and `3`, `5` enter through `psi = 5/3` itself. The consequences are clean:

| characteristic | `46875 L^2 - 93750 L + 31979` mod `p` | members over `Fbar_p` | status |
| --- | --- | --- | --- |
| `2` | `(L+1)^2`, a double root `L = 1` | `1` | outside the smooth range |
| `3` | degenerates to the nonzero constant `31979 = 2 mod 3` | `0` | outside the smooth range, and `psi = 5/3` is undefined |
| `5` | degenerates to the nonzero constant `31979 = 4 mod 5` | `0` | outside the smooth range, and `psi^{-6}` is undefined |
| `7` | `3 (L-1)^2`, a double root `L = 1` | `1` | outside the smooth range |
| `19` | `2 (L-1)^2`, a double root `L = 1` | `1` | outside the smooth range |
| any other `p = 1 mod 5` | separable | `2`, conjugate over `F_p(sqrt 57)` | `F_p`-rational exactly when `57` is a square mod `p` |

So **in every characteristic in which `X_{5/3}` is smooth there are exactly two members of this family
over `Fbar_p`**, and they are `F_p`-rational exactly when `p` splits in `Q(sqrt 57)`. Among the test
primes, `57` is a square modulo `41` and `61` and a non-square modulo `11`, `31`, `101`, `131`.

### 4.3 Verification in the full polynomial ring `[T1]`

The symmetric-function reduction is itself a complete proof, since the symmetric subring sits inside
`k[x_0, ..., x_4]`, so an identity there is an identity in `P^5`. Two independent machine
verifications back it up:

1. Over `Q(sqrt 57)`, `tools/t2_123_exact.py` substitutes each of the two exact roots into the residue
   and gets `0`, after checking that the restriction of `F` to `V(L)` really is symmetric (the
   non-symmetric remainder of `symmetrize` is `0`).
2. Over `F_p` for `p = 41` and `p = 61`, where `sqrt 57` exists, `src/t2_c5_123.cpp` builds the three
   generators from the integer formulas above, checks that each is a `C_5`-weight-`0` vector, hence
   that the ideal is `C_5`-stable and `D_5`-stable, solves for the cofactors by exact weight-graded
   linear algebra in degree `6`, and then **re-expands `A L + B Q + D C` and compares all `462`
   coefficients of the degree-`6` monomial basis against `F`**, finding `0` mismatches for each of the
   two roots. The primes `41` and `61` are outside `{2,3,5,7,19}`, so `X_{5/3}` is smooth there.

The integral model is `mu = 375 lambda` with `mu^2 - 750 mu + 95937 = 0`, so the ideal has an integral
presentation `( 3 e_1 - 5 x_5, e_2 - e_1^2, 375 e_3 - mu e_1^3 )` over `Z[mu]`.

### 4.4 What the surface is

`V(L, Q, C)` is a sextic surface in `P^5`, because the three forms are a regular sequence. Use `L` to
identify `V(L)` with `P^4 = Proj k[x_0, ..., x_4]`. In the symmetric subring `k[e_1, ..., e_5]` the pair
`(e_2 - e_1^2, e_3 - lambda e_1^3)` is monic in `e_2` and in `e_3` respectively, so the quotient is the
polynomial ring `k[e_1, e_4, e_5]` and the pair is a regular sequence there. Since `k[x_0, ..., x_4]` is
a free module of rank `120` over `k[e_1, ..., e_5]`, hence faithfully flat over it, the pair stays a
regular sequence upstairs, and `V(L, Q, C)` has codimension `3` in `P^5` and degree
`1 * 2 * 3 = 6`. The surface is cut out
by equations that are symmetric in `x_0, ..., x_4`, so its stabilizer in the symmetry group of
`F_{5/3}` contains `S_5`, hence contains `D_5` and the multiplier extension `F_20`. The two members are
exchanged by `Gal(Q(sqrt 57)/Q)`, and `lambda_1 + lambda_2 = 2`.

The corresponding remark for the general pencil member is worth recording as `[T4]`: the same family
exists for every `psi`, with `3 lambda^2 - 6 lambda + 2 + psi^{-6} = 0`, it degenerates to a double
root exactly when `psi^6 = 1`, and at `psi = -1` the double root is `lambda = 1`, where the pencil also
contains the fully symmetric complete intersection `V(e_1, e_2, e_3)` of the six variables.

## 5. Exhaustive finite field searches `[T1]` for the `F_p`-rational statement, `[T2]` overall

### 5.1 What the search does

Everything happens inside `H = V(L)`, a `P^4` with a basis of `C_5`-weight vectors, so the `C_5`-stable
coordinate subspaces of `H` are exactly the `31` coordinate subspaces spanned by subsets of the five
coordinates. For each `L`, each `(w_Q, w_C)` and each coordinate subset `S` the tool precomputes the
target monomials (degree `6`, weight `0`, supported in `S`) and the multiplier monomials (degree `4` of
weight `-w_Q` and degree `3` of weight `-w_C`, supported in `S`), so a restriction test is a single
weight-graded linear solve over `F_p`.

The enumeration is exhaustive, not a heuristic: `Q` ranges over all projective classes of the
weight-`w_Q` quadrics of `H` and `C` over all projective classes of the weight-`w_C` cubics, and the
last filter is `H` itself, where `L` restricts to zero, so the test there is exactly `F` in `(L,Q,C)`.
Nothing assumes a regular sequence, nothing assumes `Q` is independent modulo `L S_1`, and degenerate
members are simply points of the same parameter space. A member with `Q` inside `L S_1` or `C` inside
`L S_2 + Q S_1` generates a smaller ideal that is contained in a non-degenerate one of an enumerated
type, so excluding all non-degenerate types excludes those too.

Three devices keep it affordable.

- **Pre-pass.** If a coordinate subspace sees no monomial of `Q` and none of `C`, the condition is
  `F|_S = 0` independently of every coefficient, so the whole weight type dies for that `L` at zero
  cost. This is the machine form of sections 3.1 to 3.3.
- **Core and lift split.** The subspace `P(<u_1,u_2,u_3,u_4>)` and all of its coordinate subspaces see
  only the coefficients on monomials free of the `W_0` coordinate, and those restrictions of `F` do not
  depend on which weight-zero `L` was chosen. So the core analysis runs once and is shared by all
  `p+1` weight-zero linear forms, and only the lift, which fixes the remaining coefficients and ends
  with the exact test on `H`, is repeated per `L`.
- **Dropping implied filters.** A candidate that passes the test on a subspace automatically passes it
  on every coordinate subspace of that subspace, so the intermediate `3`-element core subsets are
  omitted as pruning devices. This changes speed only.

### 5.2 Counts

`2` distinct ideals at every prime where `sqrt 57` is in `F_p`, `0` everywhere else, and the two
recovered ideals are the two `I_lambda` of section 4 in every case. The raw solution count is `2 p`
because `C` may be replaced by `C + t Q v` for any `t` in `F_p` without changing the ideal; the tool
reports both the raw count and the count after reducing `C` modulo `Q S_1(H)`.

| `p` | roots of `r^6-10r+5` in `F_p` | `sqrt 57` in `F_p` | search nodes | passing cores in type `(0,0)` | exact tests on `H` | raw solutions | distinct ideals |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `11` | `1` | no | `1483174` | `1` | `0` | `0` | `0` |
| `31` | `3` | no | `36331369` | `1` | `0` | `0` | `0` |
| `41` | `4` | yes | `109567017` | `1` | `164` | `82` | `2` |
| `61` | `0` | yes | `528676739` | `1` | `244` | `122` | `2` |
| `101` | `2` | no | `3923861261` | `1` | `0` | `0` | `0` |
| `131` | `1` | no | `11290025548` | `9` | `0` | `0` | `0` |

The first four rows are the default prime set, all six the full set. Each row covers all `125` weight
types, all `p+1` weight-zero linear forms `L` and all four `L = u_m`. The `L = u_m` branch contributes
`22` pre-pass kills out of `25` types for every `m` at every prime, and zero solutions everywhere.

The `p = 131` row is the one that tests the open branch of section 7, and it is the reason the full set
matters. The quartic `11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176` splits completely modulo `131`, with
roots `s in {65, 98, 115, 123}`, and each root admits two consistent sign choices for the pair
`(g, h)`. The search duly reports `9 = 1 + 8` passing core configurations there, the symmetric one plus
the eight coming from the quartic, against exactly `1` at every other prime tested. **None of the eight
lifts:** the full run returns `0` solutions at `p = 131`. So over `F_131` the quartic branch is empty,
which is a direct test of the branch rather than an extrapolation from primes where it is invisible.

Where the types die, at `p = 41` for example:

```
L = u_m, every m : 22 of the 25 types killed by the pre-pass on P(W_0), the other 3 in the enumeration
L of weight 0    : 24 of the 25 types killed by the pre-pass, for every one of the 42 linear forms
                   (the 8 types (w,w) and (w,4w) by the point Phi != 0, the other 16 by a coordinate line)
L of weight 0,
(w_Q,w_C) = (0,0): 42 linear forms alive, 19523098 core nodes, exactly 1 core configuration passing,
                   928403 lift nodes, 164 exact tests on H, 82 raw solutions = 2 ideals
```

The single passing core configuration is the symmetric one, `beta_1 = beta_2` and
`gamma_1 = gamma_2 = gamma_3 = gamma_4`, at `p = 11, 31, 41, 61, 101`, and it fails to lift at the three
primes where `sqrt 57` is not in `F_p`. That is the computational shadow of the `S_5` symmetry of the
answer. Only at `p = 131` are there more, and they are accounted for exactly by the quartic.

The `p = 11` row deserves a separate remark. There the point obstruction `Phi = 2200000` vanishes, so
the eight types `(w,w)` and `(w,4w)` survive the pre-pass for `L = l` and are killed later, on the core
`3`-space `P(<u_1,u_2,u_3,u_4>)`, with `0` passing configurations. Characteristic `11` is therefore the
one place in the default set where the cheap argument of section 3.3 is replaced by an honest
enumeration, and the enumeration agrees.

### 5.3 Scope of the finite field statement `[T3]`

The searches enumerate `F_p`-rational data only. At `p = 11, 31, 101, 131` the two `I_lambda` are
defined over `F_{p^2}` and not over `F_p`, so the reported `0` is the correct `F_p`-rational answer and
is not a statement about `Fbar_p`; the exact statement over `Fbar_p` is the one in section 4.2, namely
two members in every smooth characteristic. What the searches do establish over `F_p` is that there is
no other `F_p`-rational `C_5`-stable `(1,2,3)` ideal containing `F`, of any weight type and for any
`L`, at the six primes tested.

### 5.4 Controls `[T2]`

A control plants a specific `C_5`-stable `(1,2,3)` ideal `I_0`, projects `F` onto the degree-`6`
weight-`0` part of `I_0` along the complement of the reduced row echelon basis, and reruns the
identical pipeline on the projected sextic `F_ctrl`. The projection preserves the weight grading, so
`F_ctrl` is `C_5`-invariant, and the division identity `F_ctrl = A L + B Q + D C` is recomputed and
compared term by term. The planted ideal is then looked for in the solution list by an exact ideal
equality test: `Q` proportional, and `C` proportional after reduction modulo `Q S_1(H)`.

| control | `L`, `(w_Q,w_C)` | terms of `F_ctrl` | division identity | core nodes | lift nodes | exact tests on `H` | raw solutions | distinct ideals | planted ideal recovered |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `ctrl123_w0_00` | `x_5 + 4u_0`, `(0,0)` | `67` | yes | `101798` | `31208` | `22` | `22` | `2` | yes |
| `fault123_w0_00` | same data plus one monomial | `67` | no, by construction | `101798` | `31208` | `22` | `0` | `0` | no, as required |
| `ctrl123_u1_31` | `u_1`, `(3,1)` | `59` | yes | `133922` | `217206` | `11` | `11` | `1` | yes |

All counts are at `p = 11`. The second positive control deliberately lives in the `L = u_m` branch and
at a weight type with `w_Q != 0 != w_C`, so it exercises exactly the code path that the real target
kills for free, which is what a positive control on that path is for.

The fault control is the sharp one. Its sextic is `F_ctrl` plus the single monomial
`x_5 u_0 u_1 u_2 u_3 u_4`, the unique weight-zero degree-`6` monomial with full support, so it
restricts to zero on every proper `C_5`-stable coordinate subspace of `P^5` and on every proper
coordinate subspace of `H`. The pipeline therefore visits exactly the same `101798` core nodes, the same
`31208` lift nodes and the same `22` exact tests on `H` as the positive control, and returns `0`
solutions. That rules out a pipeline that accepts everything, while the two positive controls rule out
one that rejects everything. The filter chain alone is not a decision procedure; the exact test at the
leaves is what separates the two.

## 6. Koszul matrix factorization and `det Jac` for the survivor `[T1]`

Because a survivor exists, the rank-`8` machinery is exercised on it rather than on a control. At
`p = 41` with `lambda = 6`, the cofactors of `F = f_1 g_1 + f_2 g_2 + f_3 g_3` with
`deg f = (1,2,3)` and `deg g = (5,4,3)` have `45`, `12` and `5` terms, and

```
A = [[0, f1, f2, f3], [f1, 0, g3, -g2], [f2, -g3, 0, g1], [f3, g2, -g1, 0]]
B = [[0, g1, g2, g3], [g1, 0, -f3, f2], [g2, f3, 0, -f1], [g3, -f2, f1, 0]]
```

satisfies `A B = B A = F I_4`. Unlike the `(2,2,2)` case the entries of `A B` are not all of degree
`6`: off the diagonal the products land in degrees `4, 5, 7, 8, 9`, and each graded block must vanish
separately. The verifier groups the products of each entry by total degree and checks every block, `32`
blocks in all across both products, finding the diagonal degree-`6` blocks equal to `F` coefficient by
coefficient and all other blocks identically zero.

The Kapustin-Li class `det Jac(f_1, g_1, f_2, g_2, f_3, g_3)` has degree
`sum (deg - 1) = 0 + 4 + 1 + 3 + 2 + 2 = 12`, the socle degree of the Artinian Gorenstein quotient
`S/(f,g)`. It is computed by a subset-indexed Laplace expansion over the six columns and is nonzero,
with `198` terms in the Fourier monomial basis of `S_12`. It is not in the degree-`12` part of the
Jacobian ideal `J(F)`: since `F` is `C_5`-invariant the Jacobian ideal is weight graded, so the test is
a rank computation on the weight-`0` piece, and `det Jac` lies outside the span of the six partial
derivatives of `F` times the degree-`7` monomials of the matching weight.

## 7. Scope and open boundaries

`[T1]` Proved:

1. The complete classification of `C_5`-stable and `D_5`-stable `(1,2,3)` ideals in `P^5` by weight
   type: `125` types, `32` multiplier orbits, parameter dimensions `4` to `9`, exactly one
   `D_5`-stable type, with the weight dimensions of `S_1(H)`, `S_2(H)` and `S_3(H)` tabulated.
2. `L = u_m` is impossible in every characteristic other than `2`, and for `L` of weight `0` the plane
   restrictions force `L` proportional to `l = 3u_0 - 5x_5`, again outside characteristic `2`.
3. With `L = l`, the six coordinate lines leave exactly nine weight types outside characteristics
   `2, 3, 5`, and the point obstruction `Phi = 2^6 * 5^5 * 11` leaves only the `D_5`-stable type
   `(0,0)` outside characteristics `2, 5, 11`.
4. Inside type `(0,0)` the `S_5`-symmetric family `I_lambda` contains `F_{5/3}` exactly for the two
   roots of `3 lambda^2 - 6 lambda + 2 + (3/5)^6 = 0`, so `X_{5/3}` carries at least two
   `C_5`-stable, indeed `D_5`-stable and `S_5`-stable, `(1,2,3)` complete intersections, conjugate over
   `Q(sqrt 57)`. Equivalently `F_{5/3}` admits `C_5`-equivariant and `D_5`-equivariant rank-`8`
   Koszul matrix factorizations of type `(1,2,3)` over `Q(sqrt 57)`, in contrast with the shapes
   `(1,1,2)`, `(1,2,2)` and `(2,2,2)`, which admit none.
5. The characteristic behaviour of that family is completely determined: two members over `Fbar_p` in
   every characteristic in which `X_{5/3}` is smooth, `F_p`-rational exactly when `57` is a square.
6. No other `F_p`-rational `C_5`-stable `(1,2,3)` ideal contains `F` at `p = 11, 31, 41, 61, 101, 131`,
   over all `125` weight types and all linear forms.

`[T3]` Not settled, with the boundary stated exactly:

1. **Completeness over `Qbar`.** The eight non-`D_5` types `(w,w)` and `(w,4w)` are excluded outside
   characteristics `2, 5, 11` by section 3.3, so they are closed in characteristic zero. Inside type
   `(0,0)` the `16` monomial equations of the core `3`-space `P(<u_1,u_2,u_3,u_4>)` reduce, after
   solving the `10` single-generator ones, to five conditions in the four ratios
   `B = beta_2/beta_1`, `g = gamma_2/gamma_1`, `h = gamma_3/gamma_2`, `i = gamma_4/gamma_3`:

   ```
   2B + g + 1/g = 4,      2/B + h + 1/h = 4,      2B + i + 1/i = 4,
   2/B + ghi + 1/(ghi) = 4,
   180B - 20B^2 - 15B(gh + 1/(gh)) + 20/B + 15(hi + 1/(hi)) = 180.
   ```

   The branch `i = g`, `h = 1/g` gives exactly the symmetric point `(1,1,1,1)`, which is the family of
   section 4. The branch `i = g`, `h = -1/g` is empty: it needs both `B^2 - 4B + 1 = 0` and
   `2B^3 - 21B^2 + 21B - 2 = 0`, whose resultant is `-242 = -2 * 11^2`, so it is empty outside
   characteristics `2` and `11`. The remaining branch `i = 1/g` eliminates to the single quartic

   ```
   11 s^4 - 88 s^3 - 636 s^2 - 352 s + 176 = 0,      s = 2B,
   ```

   which is irreducible over `Q` with discriminant `2^16 * 3^6 * 5^6 * 7^2 * 11^2`. **Whether any root
   of that quartic lifts from the core `3`-space to all of `P^4` is the exact open question.** It is
   not a genericity gap and not a method-class gap: it is four explicit algebraic numbers, each of
   which either does or does not extend, and deciding it needs the four-parameter lift
   `(a, c_0, c_1, c_2)` over the quartic field rather than over `F_p`.
2. The quartic has no roots in `F_11, F_31, F_41, F_61, F_101` (at `p = 11` the only root is `s = 0`,
   which is excluded because `B != 0`), but it splits completely in `F_131` with roots
   `s in {65, 98, 115, 123}`. The full-mode run at `p = 131` therefore exercises the branch directly:
   the core `3`-space admits `9` passing configurations there, the symmetric one plus the eight coming
   from the quartic, and none of the eight lifts to `P^4`, so the branch is **empty over `F_131`**.
   `[T2]` That is evidence, not proof, for `Qbar`: a solution could in principle exist over the quartic
   field and reduce badly at `131`. The gap is four explicit algebraic numbers wide.
3. Non-equivariant `(1,2,3)` surfaces on `X_{5/3}`. A surface whose `C_5`-orbit has size `5` is
   invisible to this search, exactly as in the earlier shapes.
4. Equivariance for subgroups other than `C_5`, `D_5`, `S_5` and the multiplier extension `F_20`.
5. The value of `lambda_{5/3}` on the class of `det Jac` of the survivor, transported to the original
   `x` coordinates. The rank-`8` factorization, the nonvanishing of `det Jac` and its position outside
   `J(F)_12` are all verified; the functional evaluation is not, and is deliberately not asserted.

`[T4]` Roadmap:

1. Closing item 1 above means running the lift over `Q[s]/(11s^4 - 88s^3 - 636s^2 - 352s + 176)`: fix a
   root, solve the four linear conditions coming from the three-element coordinate subsets containing
   the `W_0` coordinate, and test membership on `P^4`. The search engine already contains every filter
   needed; only the coefficient field has to change from `F_p` to a quartic number field.
2. The discovery generalizes: for the whole Dwork pencil the condition is
   `3 lambda^2 - 6 lambda + 2 + psi^{-6} = 0` with `L` proportional to `e_1 - x_5/psi`. The locus in
   the `psi` line where the two members collide is `psi^6 = 1`, and the locus where the family fails to
   be defined is `psi = 0`. Tracking the two conjugate surfaces as `psi` varies, and their classes in
   the middle cohomology of `X_psi`, is the natural next step.
3. The engine handles arbitrary `(d_1, d_2, d_3)` with one generator of each degree once the degree
   triple is supplied, so `(1,2,4)`, `(1,3,3)` and `(2,2,3)` need only the shape description.

## 8. Reproduction

```
c++ -std=c++20 -O3 -pthread -Isrc src/t2_c5_123.cpp -o .build_cache/t2_c5_123
./.build_cache/t2_c5_123 --mode quick   --threads 6 --json data/t2_123_quick.json
./.build_cache/t2_c5_123 --mode default --threads 6 --json data/t2_123_default.json
./.build_cache/t2_c5_123 --mode full    --threads 6 --json data/t2_123_full.json
python3 tools/t2_123_exact.py --json data/t2_123_exact.json
```

Every entry point exits `0` if and only if every self-check passes, and each JSON carries a top-level
boolean `all_checks_pass`. The sympy tool is skippable and records `skipped: true` with a reason when
sympy is absent; it was present here, version `1.14.0`.

Measured wall clock on the shared sixteen-core Mac under load, six threads: quick `0.5 s`, default
`42 s` to `61 s` depending on the machine load, full `3375 s` (`56.2` minutes, dominated by `p = 131`, whose `11.3` billion filter nodes are
five sixths of the whole run), sympy tool `9 s`. The compile takes about `4 s` at `-O3`. The
`entry.json` timeout for the full check is set to `4200 s` accordingly.

Self-checks covered by the exit code of the C++ tool: the exact integer restriction table of section 2,
including the `16`-term core restriction, the coefficient sum `820`, the line obstructions `15` and
`20`, the plane obstruction `2250` and `Phi = 2200000`; the weight dimensions of `S_1(H)`, `S_2(H)` and
`S_3(H)`; the counts `125`, `32`, `1` and the parameter dimension range and histogram; the Fourier
cross-check at twelve random points at every prime; for every prime where `sqrt 57` exists, that each
`lambda` solves the quadratic, that all three generators are weight-`0` vectors, that `F` is in the
ideal, and that the re-expanded identity matches all `462` degree-`6` coefficients; the exhaustive
search result at every prime, compared against the predicted `2p` raw solutions and `2` distinct
ideals when `sqrt 57` is in `F_p` and `0` otherwise; both planted controls with their division
identities and their recovery of the planted ideal; the fault control being rejected with the same node
counts; and, for the survivor, `A B = B A = F I_4` block by block, `det Jac` nonzero, and `det Jac`
outside `J(F)_12`.

Self-checks covered by the exit code of the sympy tool: the symmetry of `F|_{V(L)}`; the closed form
`3 lambda^2 - 6 lambda + 2 + psi^{-6}` of the residue for general `psi` and the forcing of
`x_5 = e_1/psi`; the coefficients, discriminant, factorization and roots of the quadratic at
`psi = 5/3`, and the vanishing of the residue at each root in the polynomial ring; the integral model
`mu^2 - 750 mu + 95937`; irreducibility and discriminant of `r^6 - 10r + 5` and the identity
`f = (u_0^6/5)(r^6 - 10r + 5)`; `Phi = 2200000` and its factorization; the plane-covering enumeration
that forces `L`, the `16` `L = u_m` survivors and the fact that they all have `w_Q != 0 != w_C`; the
nine line survivors for `L = l`; the three branches of the core system with the resultant `-242`
for the empty branch and the derivation and irreducibility of the quartic; and the roots of that
quartic modulo each test prime.
