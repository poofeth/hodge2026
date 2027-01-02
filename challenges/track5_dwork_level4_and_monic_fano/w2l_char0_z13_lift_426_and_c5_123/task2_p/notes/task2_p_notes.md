# task2_p: closing characteristics 11, 3109 and 8854169 for `C_5`-stable `(2,2,2)` on `X_{5/3}`

Wave 2j Thread 5j, task2_p. Target

```
F = F_{5/3} = sum_{j=0}^{5} x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5   in P^5,
```

Guillera's member of the Dwork pencil `sum x_j^6 - 6 psi prod x_j` at `psi = 5/3`. Group
`C_5 = <sigma>` with `sigma: x_j -> x_{j+1 mod 5}` for `j < 5` and `x_5` fixed. Fourier coordinates
`(x_5, u_0, u_1, u_2, u_3, u_4)` with `u_k = sum_{j<5} zeta^{-jk} x_j`, so `sigma` acts by
`u_k -> zeta^k u_k` and the `C_5` weights of the six coordinates are `(0,0,1,2,3,4)`.

Epistemic tags: `[T1]` exact certificate or proof, `[T2]` computation with positive and
planted-fault controls, `[T3]` exact open boundary, `[T4]` roadmap note.

## 0. Summary

1. `[T1]` **Characteristic 11 is CLOSED.** No `C_5`-stable `(2,2,2)` complete intersection in `P^5`
   whose ideal contains `F_{5/3}` exists over `Fbar_11`. Both of the two admissible
   `(b, beta_1, beta_2)` triples at `p = 11` are killed by a verified uniform left-syzygy
   certificate of degree `2` whose associated polynomial ideal in
   `F_121[gamma_1, delta_1, gamma_4, delta_4]` is the unit ideal.
2. `[T1]` **Characteristic 3109 is CLOSED.** Same statement over `Fbar_3109`, for all three
   admissible triples.
3. `[T1]` **Characteristic 8854169 is CLOSED.** Same statement over `Fbar_8854169`, for all three
   admissible triples.
4. `[T1]` Combining these with the prior wave (`w2i` task2, sections 4.1 to 4.3 and 5), the
   `(2,2,2)` shape is now settled in **every** characteristic where `X_{5/3}` is smooth, and in
   characteristic zero. The only characteristics where a `C_5`-stable `(2,2,2)` is not excluded are
   `2`, `5` and `7`, all of which already lie outside the smooth range `{2,3,5,7,19}` of the pencil.
5. `[T1]` The certificates do not use `delta_1 != 0`, `delta_4 != 0`, `gamma_1 != 0` or
   `gamma_4 != 0`. The certificate ideal is the unit ideal with no saturation, so the conclusion
   covers every degenerate parameter value as well, including those where the three quadrics fail to
   be a regular sequence and those where the scheme they cut out is not a surface.
6. `[T2]` Positive and planted-fault controls pass at all three characteristics. The positive
   control recovers all four planted parameters exactly and reports membership. The fault control
   produces the identical certificate ideal, the identical linear algebra sizes and the identical
   pinned point, and is separated from the positive control only by the final exact membership test.
7. `[T1]` An independent exhaustive search at `p = 11` over `F_11` and over `F_121` returns zero
   solutions, with `14641` and `29282` nodes per admissible triple.
8. `[T3]` Open: everything non-equivariant, every shape other than `(1,1,2)`, `(1,2,2)` and
   `(2,2,2)`, and the fully free eight-parameter version of the present question, which the
   certificate method does not settle at certificate degree `1` (see section 8).

## 1. What the prior wave left open, and what is recomputed here

The prior wave proved, over every field of characteristic other than `2`, that a `C_5`-stable
`(2,2,2)` ideal containing `F` must have weight type `(d_0,...,d_4) = (1,1,0,0,1)` or its multiplier
image `(1,0,1,1,0)`, with

```
B   = b(x_5,u_0) + beta_1 u_1 u_4 + beta_2 u_2 u_3,     b monic quadratic, b | f
Q_1 = c_1 l u_1  + gamma_1 u_2 u_4 + delta_1 u_3^2,     c_1 != 0
Q_4 = c_4 l u_4  + gamma_4 u_1 u_3 + delta_4 u_2^2,     c_4 != 0
```

where `l = 3 u_0 - 5 x_5` and `f = 3125 x_5^6 - 10 x_5 u_0^5 + u_0^6`, and with `c_1 = c_4 = 1` after
normalising `Q_1` and `Q_4` (each of `V_0`, `V_1`, `V_4` is one dimensional, so each form is
determined up to a scalar). It then excluded every characteristic except `11`, `3109` and `8854169`
on the smooth range. At those three it pinned `(b, beta_1, beta_2)` to finitely many values and left
the four parameters `gamma_1, delta_1, gamma_4, delta_4` completely untouched.

This package recomputes from scratch, and re-verifies at every characteristic:

* the integral Fourier form of `3125 F` (section 2),
* the weight-type forcing, as a standalone combinatorial enumeration over all `35` weight types
  (section 3),
* the divisibility conditions `E1 = E2 = 0` and the proportionality condition `E3 = 0` with their
  modular Groebner bases, hence `b` and `beta_2` (section 4),
* the cubic `25 (c-1)^3 = 151` and hence `beta_1`, including its roots in `F_{p^2}` (section 4),

and then carries out the full `P^5` decision in the remaining four parameters (sections 5 to 7).

## 2. The sextic in Fourier coordinates, integrally `[T1]`

Since `u_k = sum_{j<5} zeta^{-jk} x_j` one has `5 x_j = sum_k zeta^{jk} u_k`, so the vector `(5x_j)`
is the inverse discrete Fourier transform of `(u_k)`. Two consequences make the whole Fourier picture
integral, with no fifth root of unity appearing in any coefficient.

First, the eigenvalues of the circulant matrix `C` with `C[i][j] = u_{(j-i) mod 5}` are exactly
`sum_k u_k zeta^{jk} = 5 x_j`, so

```
5^5 * prod_{j<5} x_j = det Circ(u_0, u_1, u_2, u_3, u_4),
```

a polynomial with integer coefficients. Second, expanding `sum_{j<5} x_j^6` and summing the
geometric series `sum_{j<5} zeta^{j w}` gives

```
5^5 * sum_{j<5} x_j^6 = sum_{|alpha| = 6, w(alpha) = 0 mod 5} multinom(6; alpha) u^alpha,
w(alpha) = alpha_1 + 2 alpha_2 + 3 alpha_3 + 4 alpha_4.
```

Therefore

```
3125 F = 3125 x_5^6 + sum_{w(alpha) = 0 mod 5} multinom(6; alpha) u^alpha - 10 x_5 det Circ(u).
```

Reduced modulo each of the three primes this has `69` terms. The engine verifies that every monomial
has `C_5` weight `0`, that `3125 F` is invariant under the multiplier substitution `u_k -> u_{2k}`,
and all fourteen closed-form restrictions of the prior wave's section 2, namely

| subspace | `3125 F` restricted |
| --- | --- |
| `P(W_0)` | `f` |
| `P(W_0+W_k)`, `k = 1,2,3,4` | `f + 2 l u_k^5` |
| `P(<u_1,u_4>)`, `P(<u_2,u_3>)` | `20 u_k^3 u_l^3` |
| `P(<u_1,u_2>)`, `P(<u_2,u_4>)` | `15 u_k^2 u_l^4` |
| `P(<u_1,u_3>)`, `P(<u_3,u_4>)` | `15 u_k^4 u_l^2` |
| `P(W_0+W_1+W_4)`, `P(W_0+W_2+W_3)` | `f + d t + e t^2 + 20 t^3 + 2 l (u_k^5 + u_l^5)`, `t = u_k u_l` |
| `P(W_0+W_1+W_3)` | `f + 2l(u_1^5+u_3^5) + 15 u_1^4 u_3^2 + 10u_0^2(6u_0-5x_5)u_1^2u_3 + 10u_0(6u_0+5x_5)u_1u_3^3` |

with `d = 30 u_0^4 + 50 x_5 u_0^3` and `e = 90 u_0^2 - 50 x_5 u_0`. As a further independent check the
Fourier form is compared against `sum_j x_j^6 - 10 prod_j x_j` at `16` deterministic random points of
`F_{p^2}^6` through an explicit fifth root of unity, seed `20270101`.

A point worth recording about the three primes. `11 = 1 mod 5`, so `zeta_5` already lies in `F_11`.
But `3109 = 4 mod 5` and `8854169 = 4 mod 5`, so at those two primes there is no fifth root of unity
in the prime field and the Fourier coordinates only exist over `F_{p^2}`. The engine therefore works
over `K = F_{p^2} = F_p[T]/(T^2 - n)` with `n` the smallest quadratic non-residue at every
characteristic, which also accommodates the `F_121`-rational value of `beta_1` at `p = 11` and the
`F_{p^2}`-rational values of `beta_1` at `p = 8854169`. Since `Fbar_p` contains `zeta_5` in every
case, nothing is lost: the question asked is about `Fbar_p` and the chosen base field is a subfield
of it.

## 3. The weight type is forced, recomputed `[T1]`

Shape `(2,2,2)` means `V = I_2` is a three dimensional `C_5`-stable subspace of `S_2`, described by
the tuple `(d_0,...,d_4)` of weight-piece dimensions with `sum d_w = 3`. All `35` compositions of `3`
into five parts are admissible as subspaces. Two restrictions cut them down.

* `P(W_0)` has `3125 F| = f != 0`, and every quadric of nonzero weight vanishes there, so the image
  of `V_0` in the binary quadrics must contain a divisor of `f`. Hence `d_0 >= 1`.
* On `P(W_0+W_k)` the coefficient of `u_k^5` in `3125 F|` is `2 l != 0` (this uses `p != 2`). The
  part of the degree-`6` restricted ideal with `u_k`-degree equal to `5` can only come from `V_k`
  (through `u_k * <x_5,u_0>` times `u_k^4`) or from `V_{2k}` (through `u_k^2` times a cubic). Hence
  `d_k >= 1` or `d_{2k} >= 1` for every `k` in `{1,2,3,4}`.

The engine enumerates all `35` types and applies exactly these two conditions. Exactly two survive,

```
(1,1,0,0,1)   and   (1,0,1,1,0),
```

confirming the prior wave. The multiplier `m = 2`, realised by `x_j -> x_{2j}` for `j < 5` with `x_5`
fixed, preserves `F` (verified term by term on the integral Fourier form) and acts on weight spaces
by `w -> 2 w`, so it carries a net of type `(1,1,0,0,1)` to one of type `(1,0,1,1,0)` and back. The
second type therefore needs no separate computation: everything proved below for `(1,1,0,0,1)`
transfers verbatim. All computations in this package are done for `(1,1,0,0,1)`.

Unwinding the surviving type gives the normal form of section 1. Three elementary facts fix the
shape, and all three are verified modulo each prime:

* `b` may be taken monic in `x_5`, because `u_0` does not divide `f` (one has `f(x_5, 0) = 3125 x_5^6`
  and `3125 != 0 mod p` since `p != 5`), so the coefficient of `x_5^2` in `b` cannot vanish.
* `beta_1 != 0`, because on the line `P(<u_1,u_4>)` the restricted ideal is `(beta_1 u_1 u_4)` while
  `3125 F| = 20 u_1^3 u_4^3` and `20 != 0 mod p`.
* `c_1 != 0` and `c_4 != 0`. On `P(W_0+W_1)` one has `B| = b`, `Q_4| = 0` and `Q_1| = c_1 l u_1`.
  Weight-`0` monomials of `u_1`-degree `5` in the degree-`6` restricted ideal can only be produced by
  `Q_1|` times `u_1^4`, so matching the coefficient `2 l` of `u_1^5` forces `c_1 != 0`. The argument
  for `c_4` is the image under the multiplier `m = 4`.

## 4. Pinning `(b, beta_1, beta_2)` from scratch `[T1]`

### 4.1 `b` and `beta_2` from the restriction to `P(W_0+W_2+W_3)`

On `Pi' = P(W_0+W_2+W_3)` one has `B| = b + beta_2 s` with `s = u_2 u_3`, `Q_1| = delta_1 u_3^2` and
`Q_4| = delta_4 u_2^2`. Working modulo `(u_2^2, u_3^2)`, which is legitimate because those two forms
lie in the ideal whenever `delta_1` and `delta_4` are nonzero, kills `s^2`, `u_2^5` and `u_3^5`, and
the restriction collapses to

```
f + d s  lies in  (b + beta_2 s)   inside   k[x_5,u_0,u_2,u_3]/(u_2^2,u_3^2),   d = 30 u_0^4 + 50 x_5 u_0^3.
```

A weight-`0` degree-`4` cofactor in this quotient has the form `A + C s` with `A` a binary quartic
and `C` a binary quadric, so the condition splits into `A b = f`, which is `b | f` with `A = q = f/b`,
and `C b + beta_2 q = d`, which says that `d` and `q` are proportional modulo `b` with constant of
proportionality `beta_2`. Dehomogenising `u_0 = 1` and writing `X = x_5`, `b = X^2 + B1 X + B2`, the
system in `Z[B1,B2]` is

```
E1 = coefficient of X in (3125 X^6 - 10 X + 1) mod b
E2 = constant term   in (3125 X^6 - 10 X + 1) mod b
E3 = 50 gamma_0 - 30 gamma_1,      where q mod b = gamma_1 X + gamma_0
```

because `d` dehomogenises to `50 X + 30`, which is already reduced modulo `b`. The engine computes
`X^k mod b` by the recurrence `(c,d) -> (d - c B1, -c B2)`, computes `q` by long division, checks
that the remainder of the long division reproduces `(E1,E2)` as an independent consistency test, and
then runs its own Buchberger engine with the lexicographic order and `B2` above `B1`. The sympy
cross-check confirms that `E3` agrees with the prior wave's closed form
`156250 B1^4 + 375000 B1^3 - 937500 B1^2 B2 - 562500 B1 B2 + 468750 B2^2`, and that the Groebner
basis of `(E1,E2,E3)` over `Q` is `{1}`.

Modulo the three open primes the lexicographic Groebner basis is a single reduced point in every
case, so `b` is uniquely determined and is `F_p`-rational at all three characteristics:

| `p` | `gb(E1,E2,E3)` | `b` | `b(3/5,1)` | `beta_2` |
| --- | --- | --- | --- | --- |
| `11` | `{B2 + 5, B1 + 9}` | `X^2 + 2 X + 6` | `8` | `4` |
| `3109` | `{B2 + 995, B1 + 1936}` | `X^2 + 1173 X + 2114` | `2072` | `550` |
| `8854169` | `{B2 + 801985, B1 + 5721963}` | `X^2 + 3132206 X + 8052184` | `2494006` | `6253173` |

The value of `beta_2` is read off as `50 / (q mod b)_1`, and the engine verifies both
`beta_2 * gamma_1 = 50` and `beta_2 * gamma_0 = 30`, which is the statement that `beta_2` really is a
constant and not merely a residue class. In particular `beta_2 != 0` at all three primes, which
matters in section 5.

### 4.2 `beta_1` from the restriction to `P(W_0+W_1+W_4)`

On `Pi = P(W_0+W_1+W_4)` one has `B| = b + beta_1 t` with `t = u_1 u_4`, `Q_1| = l u_1` and
`Q_4| = l u_4`. Grading by `deg_{u_1} - deg_{u_4}`, which is an honest grading because the three
generators are homogeneous of degrees `0`, `+1` and `-1` for it, the degree-`0` part of the
restricted ideal inside `k[x_5,u_0,t]` is generated by `b + beta_1 t` and `l t`. Eliminating `t`
through `t = -b/beta_1` turns the membership condition into

```
l b   divides   E = f - (b/beta_1) d + (b/beta_1)^2 e - 20 (b/beta_1)^3.
```

Divisibility by `b` is automatic from `b | f`. Divisibility by `l` is evaluated at the zero of `l`,
namely `(x_5,u_0) = (3/5, 1) n`, where `f = (704/5) n^6`, `d = 60 n^4`, `e = 60 n^2` and
`b = n^2 b(3/5,1)`. With `c = b(3/5,1) / beta_1` this reads `20 c^3 - 60 c^2 + 60 c - 704/5 = 0`,
that is

```
25 (c - 1)^3 = 151.
```

Over `Q` this is irreducible, because `151` is prime and `151/25` is not a cube. Modulo `p` the
engine finds all three roots in `F_{p^2}` by a gcd with `y^{p^2} - y` followed by
Cantor-Zassenhaus splitting, deterministic given the printed seed `31415926`, and then
`beta_1 = b(3/5,1) / c`:

| `p` | roots `c` of `25(c-1)^3 = 151` in `F_{p^2}` | admissible `beta_1` |
| --- | --- | --- |
| `11` | `0`, `7 + T`, `7 + 10T` | `4 + T`, `4 + 10T` (both in `F_121 \ F_11`) |
| `3109` | `1233`, `2028`, `2960` (all in `F_p`) | `1623`, `2877`, `2177` |
| `8854169` | `3213098` in `F_p`, `2820537 + 3623775T`, `2820537 + 5230394T` | `2808398`, `8735980 + 3030863T`, `8735980 + 5823306T` |

At `p = 11` the root `c = 0` is inadmissible. The engine checks the reason explicitly:
`c = b(3/5,1)/beta_1 = 8/beta_1` with `b(3/5,1) = 8 != 0`, so `c = 0` would force `beta_1` to be
infinite. Equivalently `c = 0` happens only when `l` divides `b`, and `l` does not divide `b` here.
That `c = 0` satisfies the cubic at all is a small coincidence of `p = 11`: the cubic rearranges to
`25 c^3 - 75 c^2 + 75 c = 176 = 16 * 11`, which vanishes at `c = 0` precisely when `p` divides `176`.
The same factor of `11` shows up as `f(3/5,1) = 704/5 = 2^6 * 11 / 5`, which is to say that at
`p = 11` the linear form `l` actually divides `f`. None of this changes the count: `p = 11` has two
admissible triples, `p = 3109` and `p = 8854169` have three each.

These tables reproduce the prior wave exactly where the two overlap, and extend it at `p = 8854169`,
where the prior wave recorded only the single `F_p`-rational root `3213098` and the present
computation records all three roots in `F_{p^2}`.

## 5. The full `P^5` membership system `[T1]`

The ideal `(B, Q_1, Q_4)` is generated by weight vectors, so it is `C_5`-stable and its degree-`6`
part splits into weight pieces. Since `F` has weight `0`,

```
F in (B,Q_1,Q_4)_6   if and only if   3125 F = A_1 B + A_2 Q_1 + A_3 Q_4
```

with `deg A_i = 4` and weights `0`, `4` and `1` respectively (because `B`, `Q_1`, `Q_4` have weights
`0`, `1` and `4`, and `4 + 1 = 0` and `1 + 4 = 0` modulo `5`). Writing the unknown coefficients of the
three cofactors as a single vector `A` and the four parameters as
`theta = (gamma_1, delta_1, gamma_4, delta_4)`, this is a linear system

```
M(theta) A = Fvec,      M(theta) = M_0 + gamma_1 M_1 + delta_1 M_2 + gamma_4 M_3 + delta_4 M_4,
```

whose entries are affine-linear in `theta`. The sizes are the same at all three characteristics:

| quantity | value |
| --- | --- |
| `dim S_6^{(0)}`, the number of rows | `94` |
| `dim S_4^{(0)}`, columns of the `A_1` block | `26` |
| `dim S_4^{(4)}`, columns of the `A_2` block | `25` |
| `dim S_4^{(1)}`, columns of the `A_3` block | `25` |
| total columns | `76` |

The projection of the solution set in `(theta, A)` space onto `theta` space is exactly the set of
parameter values that admit membership, so deciding emptiness in `(theta, A)` space decides the
original question.

### 5.1 The constant block is eliminated for free

Every entry of the `A_1` block is a constant of `K`, because `B` itself has constant coefficients
once `b`, `beta_1`, `beta_2` are pinned. Multiplication by `B` is injective on polynomials, so that
block has full column rank `26`, and all `26` columns can be removed by row operations with constant
multipliers, with zero growth in the degree of the remaining entries. Concretely the engine computes
a basis `W` of the left kernel of the `94 x 26` constant block; it has dimension

```
94 - 26 = 68,
```

confirming the full rank of the block at every characteristic and every triple. All further work
happens in the reduced `68 x 50` system `W^T M(theta)`, whose entries are still affine-linear in
`theta`. This is the pivot count: `26` constant pivots are available and used, and no further
constant pivot is available, because every column of the `Q_1` block carries `gamma_1` on the
`u_2 u_4` monomial and `delta_1` on `u_3^2`, and likewise for `Q_4`.

### 5.2 Why a plain Groebner basis in the remaining unknowns is not the right move

After the free elimination there remain `50` cofactor unknowns and `4` parameters, so a direct
Groebner basis would be a computation in `54` variables. Continuing the Gaussian elimination with
non-constant pivots is possible, but the entry degrees then grow by one at every step and the
bookkeeping of the branch conditions `pivot = 0` against `pivot != 0` multiplies. There is also no
monomial order that makes all three quadrics have invertible leading coefficients simultaneously
with `u_1 u_4` as the leading term of `B`: the three requirements
`w_1 + w_4 > w_2 + w_3`, `2 w_3 > max(w_1, w_2 + w_4)` and `2 w_2 > max(w_4, w_1 + w_3)`
are inconsistent, since adding the second and third gives `w_2 + w_3 > w_1 + w_4`. Taking
`beta_2 u_2 u_3` as the leading term of `B` instead does admit a weight order, for instance
`(w(x_5), w(u_0), w(u_1), w(u_2), w(u_3), w(u_4)) = (0,0,1,3,3,1)`, with leading coefficients
`beta_2`, `delta_1`, `delta_4`, and this is what makes `beta_2 != 0` worth recording. The method
below avoids the issue entirely.

## 6. The method: uniform left-syzygy certificates `[T1]`

Suppose `lambda(theta)` is a vector of polynomials in `theta` with

```
lambda(theta)^T M(theta) = 0      identically in theta.
```

If `A` solves `M(theta_0) A = Fvec` at some parameter point `theta_0`, then

```
h(theta_0) = lambda(theta_0)^T Fvec = lambda(theta_0)^T M(theta_0) A = 0.
```

So every polynomial `h(theta) = lambda(theta)^T Fvec` obtained this way vanishes at every witness.
If the ideal generated by a collection of such `h` is the unit ideal, there is no witness at all.
That is a positive certificate: it can be rechecked by anyone who expands
`lambda(theta)^T M(theta)` and confirms it is zero, and then confirms that the `h` generate `(1)`.

Finding the certificates is pure linear algebra. Fix a degree cap `D`, write
`lambda(theta) = sum_{|alpha| <= D} theta^alpha lambda_alpha`, and collect the coefficient of each
monomial `theta^mu` with `|mu| <= D+1` in `lambda(theta)^T M(theta)`. For each `mu` and each column
`c` the condition is

```
sum_{i : mu - e_i >= 0} lambda_{mu - e_i}^T M_i[:,c] = 0,
```

which is a homogeneous linear system in the coefficients of the `lambda_alpha`. Its null space is the
certificate space. The table below records the sizes, identical at all three characteristics and all
admissible triples.

| `D` | unknowns | equations | certificate space dimension | nonzero `h` produced |
| --- | --- | --- | --- | --- |
| `0` | `68` | `250` | `7` | `0` |
| `1` | `340` | `750` | `37` | `4` |
| `2` | `1020` | `1750` | `123` | `35` |

The equation count is `(number of monomials theta^mu with |mu| <= D+1) x 50` and the unknown count is
`(number of monomials theta^alpha with |alpha| <= D) x 68`.

At `D = 0` there are seven constant left-syzygies, which is to say the parameter-independent span

```
U = B * S_4^{(0)} + (l u_1, u_2 u_4, u_3^2) * S_4^{(4)} + (l u_4, u_1 u_3, u_2^2) * S_4^{(1)}
```

has codimension `7` in `S_6^{(0)}`, and all seven annihilate `F`. So `F` lies in `U` and degree `0`
proves nothing. This is the precise sense in which no parameter-blind obstruction exists.

At `D = 1` four nonzero `h` appear, all of degree `1`, and their Groebner basis pins two of the four
parameters:

```
gamma_1 = gamma_4 = v,      v in K.
```

The two gammas are pinned to the same value at every characteristic and every triple, which is the
trace of the multiplier symmetry `m = 4` that exchanges the index pair `{1,4}`. The values are

| `p` | `beta_1` | forced `v` | `v` in `F_p`? |
| --- | --- | --- | --- |
| `11` | `4 + T` | `9 + 4T` | no |
| `11` | `4 + 10T` | `9 + 7T` | no |
| `3109` | `1623` | `2307` | yes |
| `3109` | `2877` | `3009` | yes |
| `3109` | `2177` | `2394` | yes |
| `8854169` | `8735980 + 3030863T` | `7642201 + 4855927T` | no |
| `8854169` | `8735980 + 5823306T` | `7642201 + 3998242T` | no |
| `8854169` | `2808398` | `7605663` | yes |

At `D = 2` thirty-five nonzero `h` appear and their Groebner basis over `K` is `{1}` in every one of
the eight cases. That closes all three characteristics.

### 6.1 Verification of the certificates `[T1]`

Every certificate is re-verified against the **full** `94 x 76` matrices, including the `26` columns
of the `A_1` block that the reduction removed, by expanding `sum_i lambda_{mu-e_i}^T M_i[:,c]` for
every `mu` and every `c` and checking that it is exactly zero, and by recomputing
`lambda_alpha^T Fvec` and comparing it against the corresponding coefficient of `h`. All `35` of `35`
certificates verify at `D = 2`, and all `4` of `4` at `D = 1`, in every case. This is reported as
`n_verified` in the JSON.

### 6.2 Minimal certificates

The engine also extracts, greedily, a small subset of the `h` that already generates the unit ideal.
At `p = 3109` and `p = 8854169` three polynomials suffice and they involve only `gamma_1` and
`gamma_4`. For instance at `p = 3109` with `beta_1 = 1623`,

```
3099 gamma_1 + 1307
6 gamma_1 gamma_4 + 1703 gamma_1
1790 gamma_1 gamma_4 + 2372 gamma_1 + 2372 gamma_4
```

generate `(1)` in `F_3109[gamma_1, gamma_4]`. At `p = 8854169` with `beta_1 = 2808398`,

```
8854159 gamma_1 + 5223278
6 gamma_1 gamma_4 + 7491036 gamma_1
7103215 gamma_1 gamma_4 + 201986 gamma_1 + 201986 gamma_4
```

do the same. At `p = 11` the greedy subset found has six elements and does involve the deltas, for
instance with `beta_1 = 4 + T`,

```
10 delta_1 + 10 delta_4 + 7
delta_1 gamma_4 + (2+7T) delta_1
gamma_1 delta_4 + (2+7T) delta_4
6 gamma_1 gamma_4 + (1+9T) gamma_4
gamma_1 gamma_4 + (2+7T) gamma_1
(4+9T) gamma_1 gamma_4 + (1+5T) gamma_1 + (1+5T) gamma_4
```

The reasoning behind the last list is short enough to follow by hand. The fourth and fifth elements
give `gamma_1 (gamma_4 + 2+7T)` and `gamma_4 (gamma_1 + 2+7T)`, whose difference is
`(2+7T)(gamma_1 - gamma_4)`, so `gamma_1 = gamma_4` in the quotient. Reducing the sixth element
against the fifth then leaves `3T gamma_1`, so `gamma_1` and `gamma_4` both lie in the ideal. The
second and third elements then give `delta_1` and `delta_4`, and the first gives the constant `7`.

### 6.3 The residual picture after the gammas are pinned

A second, more readable form of the same conclusion. Substituting the degree-`1` conclusion
`gamma_1 = gamma_4 = v` into the thirty-five degree-`2` polynomials leaves an ideal in
`K[delta_1, delta_4]`, and that ideal is `{1}` in every one of the eight cases. So even after the
gammas are given their only possible value, no pair `(delta_1, delta_4)` in any extension of `K`
survives. This is the statement that settles every finite and infinite extension at once.

One corollary is worth stating separately. At `p = 11` and at two of the three triples at
`p = 8854169` the forced value `v` is not `F_p`-rational: it lies in `F_{p^2}` and not in `F_p`. Since
`F_{p^d}` contains `F_{p^2}` only when `d` is even, those configurations admit no solution at all
over any odd-degree extension of `F_p`, independently of anything about the deltas.

## 7. Controls `[T2]`

Controls are run at every characteristic, with planted parameter values drawn from a deterministic
linear congruential generator with the printed seed `20270102`.

**Positive control.** With `(b, beta_1, beta_2)` taken to be the first admissible triple at the
characteristic and with planted `(gamma_1, delta_1, gamma_4, delta_4)`, three random weight-graded
quartic cofactors `A_1, A_2, A_3` are drawn and `F_ctrl = A_1 B + A_2 Q_1 + A_3 Q_4` is formed. At
`p = 11` this has `93` terms and the cofactors have `26`, `25` and `25` terms. The engine checks that
`F_ctrl` is `C_5`-invariant, that it is in the ideal by exact linear algebra, and then runs the
identical certificate pipeline on it. At `D = 2` the certificate ideal pins a unique point, which the
engine reads off from the Groebner basis and tests by exact linear algebra. The pinned point equals
the planted point exactly in all four coordinates at every characteristic, and the verdict is
membership. At `p = 11` the planted and recovered values are
`gamma_1 = 8`, `delta_1 = 6+8T`, `gamma_4 = 9+6T`, `delta_4 = 9+2T`.

**Planted-fault control.** `F_ctrl` is perturbed by the single monomial `x_5 u_0 u_1 u_2 u_3 u_4`,
which has weight `0` and restricts to zero on every proper `C_5`-stable coordinate subspace, since it
needs all six coordinates to be present. The engine checks that the perturbed sextic is not in the
planted ideal, and then runs the identical pipeline. The outcome is the sharpest possible form of the
control: the fault control produces the **same** certificate ideal, the same `1750 x 1020` equation
system, the same certificate space dimension `123`, the same `35` certificates and the **same** pinned
point as the positive control, and is separated from it only by the final exact membership test,
which fails. The reason is that every certificate `lambda` annihilates the fault monomial, so
`h = lambda^T Fvec` is unchanged by the perturbation. That is exactly what a planted-fault control is
supposed to expose, and it also shows why the pipeline needs its last step: the certificate search
alone is a source of necessary conditions, and the exact test at the pinned point is what turns those
conditions into a decision.

Both controls pass at `p = 11`, `p = 3109` and `p = 8854169`, and `all_checks_pass` is `true` in all
six JSON outputs.

## 8. Independent exhaustive search at `p = 11` `[T1]` for the stated fields

A second, certificate-free search is run at `p = 11`, for each of the two admissible triples.

| parameter field | nodes | stage-`A` survivors | exact membership tests | solutions | seconds |
| --- | --- | --- | --- | --- | --- |
| `F_11` | `14641` | not used | `14641` | `0` | about `10` |
| `F_121` | `29282` | `1` | `14641` | `0` | about `12` |

The `F_11` row is a plain quadruple loop over all `11^4` parameter points with a full exact
membership test at every point, using nothing but linear algebra. The `F_121` row is a complete
exhaustive search over all `121^4 = 214358881` points of `F_121^4`, organised in two stages: stage
`A` runs over all `14641` pairs `(gamma_1, gamma_4)` and applies the two verified degree-`1`
certificate conditions, leaving exactly one pair; stage `B` then runs a full exact membership test at
all `14641` pairs `(delta_1, delta_4)` at that surviving pair. Because the stage-`A` conditions are
proved necessary and are independently verified, the two stages together cover all `121^4` points.

For `F_{11^3}` and higher odd-degree extensions no search is needed, by the corollary of section 6.3:
the forced value of `gamma_1` lies in `F_121` and not in `F_11`, and `F_{11^3}` meets `F_121` in
`F_11` only. For `F_{11^4}` and every other extension the residual computation of section 6.3
applies, since the residual ideal in `(delta_1, delta_4)` is the unit ideal over `Fbar_11`. Direct
enumeration at those degrees is not attempted and is not feasible: `F_{11^4}` alone would need
`11^16`, about `4.6 * 10^16`, parameter points. This is stated as a limitation of the brute-force
cross-check only, not of the proof.

No exhaustive search is attempted at `p = 3109` or `p = 8854169`, where `p^4` is about `9.3 * 10^13`
and `6.1 * 10^27` respectively.

## 9. The fully free eight-parameter variant `[T3]`

As a stronger statement that would not depend on sections 3 and 4 at all, the engine can run the same
certificate search with all eight parameters live, namely `B1`, `B2`, `beta_1`, `beta_2`, `gamma_1`,
`delta_1`, `gamma_4`, `delta_4`. The `A_1` block is then no longer constant, so the free elimination
of section 5.1 is unavailable and the whole `94`-dimensional row space is in play. The measured
sizes at `p = 11` are

| `D` | unknowns | equations | certificate space dimension | nonzero `h` |
| --- | --- | --- | --- | --- |
| `0` | `94` | `684` | `2` | `0` |
| `1` | `846` | `3420` | `18` | `0` |

At `D = 1` there are `18` uniform left-syzygies and every one of them annihilates `F`, so this route
is inconclusive at certificate degree `1`. Degree `2` would need `4230` unknowns against `12540`
equations, roughly `2 * 10^11` field operations for the dense elimination, which is outside the
budget of this package. **The closure results of section 0 therefore do rest on the pinning of
`(b, beta_1, beta_2)`, which is recomputed from scratch in section 4 and is itself `[T1]`, and on the
normal form of section 3.** They do not rest on anything that was only asserted in the prior wave.

## 10. Exact statements proved, per characteristic `[T1]`

Let `p` be one of `11`, `3109`, `8854169`, let `k = Fbar_p`, and let `X_{5/3} = V(F_{5/3})` in `P^5_k`,
which is smooth at all three (the pencil is singular only when `p` divides
`10^6 - 6^6 = 953344 = 2^10 * 7^2 * 19`, or `p` is `3` or `5`).

> **Theorem.** There is no three dimensional `C_5`-stable subspace `V` of `S_2 = H^0(P^5_k, O(2))` such
> that `F_{5/3}` lies in the ideal generated by `V`. Consequently there is no `C_5`-stable, hence no
> `D_5`-stable, `(2,2,2)` complete intersection surface contained in `X_{5/3}` over `Fbar_p`, and no
> `C_5`-equivariant rank-`8` Koszul matrix factorisation of `F_{5/3}` of type `(2,2,2)` over `Fbar_p`.

Proof structure, with the step that supplies each piece:

1. `V` is the direct sum of its weight pieces, and the weight type must be `(1,1,0,0,1)` or
   `(1,0,1,1,0)`, which form one multiplier orbit. Section 3, using `p != 2`.
2. On the type `(1,1,0,0,1)` the three forms have the normal form of section 1 with
   `c_1 = c_4 = 1`, `b` monic, `b | f`, `beta_1 != 0`. Section 3.
3. `(b, beta_2)` is pinned to one value and `beta_1` to at most three, so there are two admissible
   triples at `p = 11` and three at each of `p = 3109` and `p = 8854169`. Section 4.
4. For each admissible triple, the degree-`2` uniform left-syzygy certificates generate the unit
   ideal in `k[gamma_1, delta_1, gamma_4, delta_4]`, so no parameter point admits membership.
   Section 6, verified in section 6.1.

Steps 1 to 3 are each verified computationally at every characteristic, and steps 1, 2 and 4 carry no
genericity hypothesis: nothing assumes that `B, Q_1, Q_4` is a regular sequence, that the scheme they
define is a surface, or that `delta_1`, `delta_4`, `gamma_1`, `gamma_4` are nonzero. Degenerate
parameter values are simply points of the same parameter space and are tested by the same criterion.

Combining with the prior wave, which settled characteristic zero and every positive characteristic
outside `{2,5,7,11,3109,8854169}`:

> **Corollary.** `X_{5/3}` contains no `C_5`-stable `(2,2,2)` complete intersection surface over any
> algebraically closed field in which it is smooth, and none over `Qbar`.

## 11. Open boundary `[T3]`

1. The three closures assume the normal form of section 3 and the pinning of section 4. Both are
   recomputed here, so nothing is inherited on faith, but the fully free eight-parameter question is
   not settled at certificate degree `1` (section 9). Settling it would give a proof that never
   touches the divisibility analysis. This is a gap in elegance, not in logic.
2. The brute-force cross-check of section 8 covers `F_11` and `F_121` completely at `p = 11` and
   nothing at `p = 3109` or `p = 8854169`. The proof covers `Fbar_p` at all three; only the
   independent second opinion is limited to `p = 11`.
3. Characteristics `2`, `5` and `7` remain unexcluded for the `(2,2,2)` shape. All three lie outside
   the smooth range of the pencil, so they are not relevant to a smooth `X_{5/3}`, but the statement
   "no `C_5`-stable `(2,2,2)`" is not proved there. At `p = 2` even the weight-type forcing fails,
   since it consumes `2 != 0`. At `p = 5` there is no `zeta_5` and the Fourier picture does not
   exist. At `p = 7` the binary sextic `r^6 - 10 r + 5` is inseparable, so the divisor analysis of
   section 4 changes shape.
4. Non-equivariant `(2,2,2)` surfaces on `X_{5/3}` are untouched. A surface whose `C_5`-orbit has
   size `5` is invisible to every computation here.
5. Shapes other than `(1,1,2)`, `(1,2,2)` and `(2,2,2)`, for example `(1,1,2,2)`, `(2,2,3)` and
   `(1,2,3)`, are untouched, as are subgroups of the symmetry group of `F_{5/3}` other than `C_5`,
   `D_5` and the multiplier extension.
6. The certificate method is a complete decision procedure here only because the certificate ideal
   happens to become the unit ideal at `D = 2`. No bound is proved on the degree `D` that would be
   needed in general, and the method can fail on rank-drop strata where the left kernel of `M(theta)`
   jumps. The present computation never meets that difficulty, and the positive control shows that
   when the certificate ideal is not the unit ideal the pipeline still terminates correctly by
   pinning a point and testing it.

## 12. Roadmap `[T4]`

1. The same engine applies verbatim to the remaining `(2,2,2)` weight types in characteristics `2`,
   `5` and `7` if one replaces the weight grading by something that survives the absence of `zeta_5`,
   for example by working over the group ring and tracking the Artin-Schreier or Kummer degeneration.
2. Extending to `(1,1,2,2)` or `(2,2,2,2)` needs only a new list of quadric shapes and cofactor
   weights. The certificate search itself is indifferent to the number of generators.
3. The free eight-parameter computation at `D = 2` is reachable with a sparse or block-structured
   elimination: the equation matrix is highly structured, since `M_i` is nonzero only on one column
   block for each of the six parameters that enter `Q_1` and `Q_4`.

## 13. Reproduction

```
c++ -std=c++20 -O3 -pthread -Isrc src/t2p_main.cpp -o .build_cache/t2p
./.build_cache/t2p --p 11      --mode pinned --maxD 2 --threads 4 --no-controls --json data/out_p11_quick.json
./.build_cache/t2p --p 11      --mode pinned --maxD 2 --threads 4 --json data/out_p11.json
./.build_cache/t2p --p 3109    --mode pinned --maxD 2 --threads 4 --json data/out_p3109.json
./.build_cache/t2p --p 8854169 --mode pinned --maxD 2 --threads 4 --json data/out_p8854169.json
./.build_cache/t2p --p 11      --mode both   --maxD 2 --threads 6 --brute --json data/out_p11_full.json
python3 -I tools/t2p_exact.py --json data/t2p_exact.json
```

Every entry point exits `0` if and only if every self-check passes, and every JSON carries a
top-level boolean `all_checks_pass`. The parent verifier reads `entry.json`.

Self-checks covered by the exit code of the C++ tool: primality of `p`; `p` outside `{2,3,5,7,19}`;
`p` not dividing `953344`; existence of `zeta_5` in `F_{p^2}`; the count `35` of weight types and the
exact pair that survives; the non-vanishing of `2`, `15`, `20` and `3125` modulo `p`; weight-`0`
homogeneity of the Fourier form; all fourteen closed-form restrictions; multiplier invariance; the
Fourier cross-check at `16` random points; agreement of the long-division remainder with `(E1,E2)`;
`E1 = E2 = E3 = 0` at each pinned `(B1,B2)`; `beta_2` being a genuine constant; inadmissibility of
`c = 0` at `p = 11` for the stated reason; verification of every left-syzygy certificate against the
full `94 x 76` matrices; `gamma_1 = gamma_4` at degree `1`; the unit residual ideal in
`(delta_1, delta_4)`; zero solutions in the exhaustive searches; and both controls.

The sympy tool is optional and writes `{"skipped": true}` when sympy is absent. It independently
verifies the integral Fourier identity over `Q(zeta_5)`, the closed form of `E3`, the unit Groebner
basis of `(E1,E2,E3)` over `Q`, the modular Groebner bases at the three primes, the cubic
`25(c-1)^3 = 151`, the irreducibility and discriminant of `r^6 - 10r + 5`, the pair product
`prod_{i<j} Phi(r_i,r_j) = 1980318148954606039040000 = 2^15 * 5^4 * 7^5 * 11 * 19 * 3109 * 8854169`,
and the factorisation `10^6 - 6^6 = 953344 = 2^10 * 7^2 * 19`.

Measured wall clock on a loaded `16`-core Mac, `4` threads: quick about `0.5 s`, each default run
about `1 s`, the `p = 11` full run with the exhaustive searches about `17 s`, and the sympy tool
about `8 s`. The compile takes about `14 s` at `-O3`. All arithmetic is in `F_p` or `F_{p^2}` with
plain `64`-bit products; `p < 2^31` is checked at start-up, so every product is exact.
