# Task 2 notes: `C_5` and `D_5` stable `(1,2,2)` and `(2,2,2)` complete intersections on `X_{5/3}`

Thread: Wave 2i Thread 5i, Task 2. Target
`F = F_{5/3} = sum_{j=0}^5 x_j^6 - 10 x_0 x_1 x_2 x_3 x_4 x_5` in `P^5`, the Dwork pencil
`sum x_j^6 - 6 psi prod x_j` at `psi = 5/3`, smooth in every characteristic outside
`{2, 3, 5, 7, 19}`. Groups: `C_5 = <sigma>` with `sigma: x_j -> x_{j+1 mod 5}` for `j < 5` and
`x_5` fixed, and `D_5 = <sigma, tau>` with `tau: x_j -> x_{-j mod 5}`.

Fourier coordinates are `(x_5, u_0, u_1, u_2, u_3, u_4)` with `u_k = sum_{j=0}^4 zeta^{-jk} x_j`, so
`sigma` acts by `u_k -> zeta^k u_k` and `tau` by `u_k -> u_{-k}`. Weights of the six coordinates are
`(0, 0, 1, 2, 3, 4)`. Everything is done over a field containing a primitive fifth root of unity,
which is why every finite field used satisfies `p = 1 mod 5`: then a `C_5`-stable subspace is the
direct sum of its weight pieces.

Epistemic tags:

- `[T1]` exact proof or deterministic certificate over `Q`, `Q(zeta_5)` or a finite field.
- `[T2]` computational result with positive, fault and planted controls.
- `[T3]` exact open boundary.
- `[T4]` roadmap note.

## 0. Summary

1. `[T1]` The classification is complete: `75` `C_5`-stable weight types of shape `(1,2,2)` in `20`
   orbits under the multiplier group `(Z/5)^*`, and `35` of shape `(2,2,2)` in `10` orbits. Exactly
   `3` weight types of each shape are `D_5`-stable. Parameter dimensions run from `0` to `5` for
   `(1,2,2)` and from `3` to `10` for `(2,2,2)`. Section 1 has the tables.
2. `[T1]` No `C_5`-stable `(1,2,2)` ideal contains `F_{5/3}` in any characteristic outside
   `{2, 3, 5}`, all three of which are already outside the smooth range of the pencil. The shape is
   therefore settled wherever `X_{5/3}` is smooth. The proof is a two-line-restriction dichotomy
   followed by one plane restriction, and the only numbers it consumes are the integers `15` and `20`
   appearing in the restrictions of `F` to the lines `P(<u_k,u_l>)`.
3. `[T1]` For `(2,2,2)` the weight type is forced: restricting to the four planes
   `P(W_0 + W_k)` leaves only `(d_0,...,d_4) = (1,1,0,0,1)` and `(1,0,1,1,0)`, which form a single
   `(Z/5)^*` orbit and are two of the three `D_5`-stable types. Both are then excluded over `Qbar` by
   a Groebner certificate: the three equations "`b` divides the binary sextic `f`" and "the
   restriction to `P(W_0+W_2+W_3)` is consistent" generate the unit ideal in `Q[B1,B2]`.
4. `[T1]` The same exclusion holds in every positive characteristic except
   `{2, 5, 7, 11, 3109, 8854169}`. The certificate is the nonzero integer
   `prod_{i<j} Phi(r_i,r_j) = 1980318148954606039040000 = 2^15 * 5^4 * 7^5 * 11 * 19 * 3109 * 8854169`,
   where `r_i` are the roots of `r^6 - 10 r + 5` and `Phi(S,P) = 5PS - 3S^2 + 36P - 9S`, refined by
   a modular Groebner basis per exceptional characteristic (which removes `19`). Characteristics
   `2, 5, 7` are outside the smooth range, so the only open characteristics on a smooth `X_{5/3}` are
   `11`, `3109` and `8854169`.
5. `[T1]` Exhaustive `F_p`-rational searches at `p = 11, 31, 41, 61` (default) and
   `p = 11, 31, 41, 61, 101, 131, 311` (full) return `0` solutions for all `35 + 75` weight types,
   with the `(1,2,2)` search ranging over every one of the `p+1` weight-zero linear forms `L` and all
   four `L = u_m`. At `p = 11` the exact reason is recorded independently: the unique `b` passing the
   characteristic-`11` version of the condition has `b(3/5,1) = 8`, and the cubic `25(c-1)^3 = 151`
   has only the root `c = 0` in `F_11`, so `beta_1 = b(3/5,1)/c` is not `F_11`-rational.
6. `[T2]` Four planted positive controls (two per shape) are recovered exactly by the identical
   pipeline, and one planted-fault control built from the same data returns `0` solutions after
   visiting the same number of nodes and running the same single exact test.
7. `[T1]` The rank-`8` Koszul matrix factorization machinery runs end to end on the
   `(1,1,0,0,1)` control: `A B = B A = F_ctrl I_4` verified entry by entry and degree by degree,
   `det Jac(f_1,g_1,f_2,g_2,f_3,g_3)` nonzero with `1100` terms in Fourier coordinates and `5507`
   terms in the original `x` coordinates, `det Jac` not in `J(F_ctrl)_12` by a weight-graded rank
   computation, and `lambda_{5/3}(det Jac) = 3` in `F_11`.
8. `[T3]` Open: characteristics `11`, `3109`, `8854169` for `(2,2,2)` over `Fbar_p`; everything
   non-equivariant; and `C_5`-stable shapes other than `(1,1,2)` (Wave 2h), `(1,2,2)` and `(2,2,2)`.

## 1. Classification

### 1.1 Weight spaces `[T1]`

`S_1` has weight dimensions `(2,1,1,1,1)` with `W_0 = <x_5, u_0>` and `W_k = <u_k>`. `S_2` has weight
dimensions `(5,4,4,4,4)`:

| weight | basis of `S_2^{(w)}` |
| --- | --- |
| `0` | `x_5^2, x_5 u_0, u_0^2, u_1 u_4, u_2 u_3` |
| `1` | `x_5 u_1, u_0 u_1, u_2 u_4, u_3^2` |
| `2` | `x_5 u_2, u_0 u_2, u_1^2, u_3 u_4` |
| `3` | `x_5 u_3, u_0 u_3, u_1 u_2, u_4^2` |
| `4` | `x_5 u_4, u_0 u_4, u_1 u_3, u_2^2` |

A `C_5`-stable subspace of `S_1` or `S_2` is the direct sum of its weight pieces, so every stable
ideal is described by the tuple of dimensions `d_w` of its weight pieces.

The multiplier group `(Z/5)^*`, realized by the permutations `x_j -> x_{mj}` (`j` mod `5`, `x_5`
fixed), normalizes `C_5`, preserves `F` (which is symmetric in all six variables), fixes `x_5` and
`u_0`, and permutes `u_1, ..., u_4` by multiplication. It acts on weight types by `w -> m w`. The
reflection `tau` is the multiplier `m = 4 = -1`, so `D_5 = C_5 . <tau>` and `D_5`-stability means
`C_5`-stability plus invariance under the multiplier `-1`. On `S_2^{(0)}` the reflection `tau` acts
as the identity (it fixes `x_5`, `u_0` and swaps the two factors of `u_1 u_4` and of `u_2 u_3`), so
every weight-zero subspace is automatically `tau`-stable.

### 1.2 Shape `(2,2,2)`: `35` weight types, `10` orbits `[T1]`

`I_2 = V = sum_w V_w` with `sum_w d_w = 3` and `d_w <= dim S_2^{(w)}`. All `35` compositions of `3`
into five nonnegative parts are admissible. The parameter dimension is
`sum_w d_w (dim S_2^{(w)} - d_w)`. A type is `D_5`-stable when `d_1 = d_4` and `d_2 = d_3`, and then
the `D_5`-stable sublocus has dimension `dim Gr(d_0,5) + dim Gr(d_1,4) + dim Gr(d_2,4)` because
`V_{-w} = tau(V_w)` is determined by `V_w`.

| orbit | representatives | param dim | `D_5` | `D_5` dim |
| --- | --- | --- | --- | --- |
| `0` | `(0,3,0,0,0)` and the three other pure weights | `3` | no | |
| `1` | `(0,0,0,1,2)`, `(0,0,2,0,1)`, `(0,1,0,2,0)`, `(0,2,1,0,0)` | `7` | no | |
| `2` | `(0,0,0,2,1)`, `(0,0,1,0,2)`, `(0,1,2,0,0)`, `(0,2,0,1,0)` | `7` | no | |
| `3` | `(0,0,1,1,1)`, `(0,1,0,1,1)`, `(0,1,1,0,1)`, `(0,1,1,1,0)` | `9` | no | |
| `4` | `(0,0,1,2,0)`, `(0,0,2,1,0)`, `(0,1,0,0,2)`, `(0,2,0,0,1)` | `7` | no | |
| `5` | `(1,0,0,0,2)`, `(1,0,0,2,0)`, `(1,0,2,0,0)`, `(1,2,0,0,0)` | `8` | no | |
| `6` | `(1,0,0,1,1)`, `(1,0,1,0,1)`, `(1,1,0,1,0)`, `(1,1,1,0,0)` | `10` | no | |
| `7` | `(1,1,0,0,1)`, `(1,0,1,1,0)` | `10` | yes | `7` |
| `8` | `(2,0,0,0,1)`, `(2,0,0,1,0)`, `(2,0,1,0,0)`, `(2,1,0,0,0)` | `9` | no | |
| `9` | `(3,0,0,0,0)` | `6` | yes | `6` |

So the `D_5`-stable types are exactly `(3,0,0,0,0)`, `(1,1,0,0,1)` and `(1,0,1,1,0)`, the last two
forming one multiplier orbit.

### 1.3 Shape `(1,2,2)`: `75` weight types, `20` orbits `[T1]`

`I_1 = <L>` forces `L` to be a weight vector, so either `L = s x_5 + t u_0` with `[s:t]` in `P^1`
(weight `0`, `15` types, a one-parameter family of `L`), or `L = u_m` with `m` in `{1,2,3,4}`
(`15` types each, no parameter). With `H = V(L)` the weight dimensions of `S_2(H) = S_2/(L S_1)` are

| `L` | `dim S_2(H)_w` |
| --- | --- |
| weight `0` | `(3,3,3,3,3)` |
| `u_m` | `4` at `w = 0`, `2` at `w = m`, `3` otherwise |

and the pencil is a two-dimensional `sigma`-stable subspace of `S_2(H)`: either two weight lines of
distinct weights `{w_1,w_2}` (ten choices) or a `2`-plane inside one weight space (five choices, when
that space has dimension at least `2`). This gives `15` types per choice of `L` and `15 + 4*15 = 75`
in total. Parameter dimensions are `1 + sum_w dim Gr(d_w, dim S_2(H)_w)` for weight-zero `L` and
`sum_w dim Gr(d_w, dim S_2(H)_w)` for `L = u_m`; they range over `{0,2,3,4,5}`.

`D_5`-stability needs `L` fixed by `tau`, which rules out `L = u_m` (`tau(u_m) = u_{-m}`) and allows
every weight-zero `L`, and it needs the pencil weight data fixed by `w -> -w`, which leaves the
`2`-plane at `w = 0` and the weight pairs `{1,4}` and `{2,3}`. The three `D_5`-stable types are

| `L` | pencil | param dim | `D_5` sublocus dim |
| --- | --- | --- | --- |
| `s x_5 + t u_0` | `2`-plane in `S_2(H)_0` | `3` | `3` |
| `s x_5 + t u_0` | weight lines `{1,4}` | `5` | `3` |
| `s x_5 + t u_0` | weight lines `{2,3}` | `5` | `3` |

The `2`-plane case has full `D_5` sublocus because `tau` acts trivially on `S_2(H)_0`; in the two
line cases the weight-`(-w)` line is `tau` of the weight-`w` line, which halves the pencil parameters.

The multiplier orbits are `5` for weight-zero `L` (the `2`-plane at `w=0`; the four `2`-planes at
`w != 0`; the pairs `{0,w}`; the pairs `{1,2},{2,4},{4,3},{3,1}`; the pairs `{1,4},{2,3}`) and `15`
for `L = u_m` (the multiplier group acts simply transitively on `m`, so each of the `15` pencil types
at `m = 1` is its own orbit representative). Total `20`.

## 2. The restrictions of `F` that drive every reduction `[T1]`

All of the following are verified symbolically over `Q(zeta_5)` by `tools/t2_exact.py`; the first
seven are recomputed from the integer Fourier form mod `p` by the C++ verifier, which compares them
against the same closed forms.

Write `f = 3125 x_5^6 - 10 x_5 u_0^5 + u_0^6` (this is `3125` times `F` restricted to the line
`P(W_0)`) and `l = 3 u_0 - 5 x_5`.

| subspace | `3125 * F` restricted |
| --- | --- |
| `P(W_0) = {u_1 = ... = u_4 = 0}` | `f` |
| `P(W_0 + W_k)`, `k = 1..4` | `f + 2 l u_k^5` (independent of `k`) |
| `P(<u_1,u_4>)`, `P(<u_2,u_3>)` | `20 u_k^3 u_l^3` |
| `P(<u_1,u_2>)`, `P(<u_2,u_4>)` | `15 u_k^2 u_l^4` |
| `P(<u_1,u_3>)`, `P(<u_3,u_4>)` | `15 u_k^4 u_l^2` |
| `P(W_0+W_1+W_4)`, `P(W_0+W_2+W_3)` | `f + (30u_0^4 + 50x_5u_0^3) t + (90u_0^2 - 50x_5u_0) t^2 + 20 t^3 + 2l(u_k^5+u_l^5)`, `t = u_k u_l` |
| `P(W_0+W_1+W_3)` | `f + 2l(u_1^5+u_3^5) + 15 u_1^4 u_3^2 + 10u_0^2(6u_0-5x_5) u_1^2 u_3 + 10u_0(6u_0+5x_5) u_1 u_3^3` |
| `P(W_0+W_2+W_4)` | `f + 2l(u_2^5+u_4^5) + 15 u_2^2 u_4^4 + 10u_0^2(6u_0-5x_5) u_2 u_4^2 + 10u_0(6u_0+5x_5) u_2^3 u_4` |

Substituting `r = 5 x_5 / u_0` turns `f` into `r^6 - 10 r + 5`, which is Eisenstein at `5`, hence
irreducible over `Q`, and has discriminant `2979200000 = 2^10 * 5^5 * 7^2 * 19`, so it is separable
in every characteristic outside `{2,5,7,19}`. Its `15` quadratic factors over `Qbar` are the products
of pairs of the six distinct roots.

Two structural facts follow immediately. A quadric of nonzero weight vanishes on `P(W_0)`, because
every weight-`w` monomial with `w != 0` contains some `u_k` with `k != 0`. And on `P(W_0+W_k)` only
the weights `0`, `k`, `2k` have a nonzero image, namely the binary quadrics in `(x_5,u_0)`,
`u_k * <x_5,u_0>` and `<u_k^2>`.

## 3. Shape `(1,2,2)`: no member contains `F` `[T1]`

### 3.1 `L` of weight `0`

Write `L = a x_5 + b u_0`. The point `P_L = V(L) cap P(W_0)` is `sigma`-fixed. Parametrize the line
`L = 0` inside `P(W_0)` by `(x_5,u_0) = lambda (b, -a)` and let
`mu_k = P(<v, u_k>)` be the line through `P_L` and the `sigma`-fixed point `e_k = [u_k]` inside
`H = V(L)`. Then

```
3125 F|_{mu_k} = Phi * lambda^6 + Psi * lambda * u_k^5,
Phi = 3125 b^6 + a^6 + 10 a^5 b,   Psi = -2 (3a + 5b).
```

The restricted ideal on `mu_k` is the monomial ideal generated by `lambda^2` when `d_0 >= 1`,
`lambda u_k` when `d_k >= 1`, and `u_k^2` when `d_{2k} >= 1` (taking the maximal admissible image,
which is the correct quantifier for a necessary condition). Membership term by term gives, for every
`k` in `{1,2,3,4}`,

- `Phi = 0` or `d_0 >= 1`, and
- `Psi = 0` or (`d_k >= 1` or `d_{2k} >= 1`).

`Psi = 0` exactly when `[a:b] = [5:-3]`, that is `L` proportional to `l`. Since `dim V = 2` this
splits into two branches.

**Branch I, `L = l`.** Here `Phi = 2200000 != 0` (the value at `(a,b) = (5,-3)`, with prime
factorization `2^6 * 5^5 * 11`), so `d_0 >= 1` and the only possibilities are `V = V_0` of dimension
`2` or `V = V_0 + V_w` with one nonzero weight `w`. Each of the five cases dies on one of the lines
`P(<u_k,u_l>)`, where the restricted ideal is generated by at most one monomial and that monomial
does not divide the single monomial of `3125 F|`:

| `V` | line that kills it |
| --- | --- |
| `V_0` of dimension `2` | `P(<u_1,u_2>)` |
| `V_0 + V_1` | `P(<u_1,u_2>)` |
| `V_0 + V_2` | `P(<u_2,u_3>)` |
| `V_0 + V_3` | `P(<u_1,u_3>)` |
| `V_0 + V_4` | `P(<u_1,u_4>)` |

The obstruction is the integer `15` or `20`, so Branch I is dead outside characteristics `2, 3, 5`.

**Branch II, `Psi != 0`.** Then for every `k` either `d_k >= 1` or `d_{2k} >= 1`. Because `k -> 2k`
is the four-cycle `(1 2 4 3)` of `{1,2,3,4}`, the set `S` of nonzero weights in the support must
satisfy `S union 3S = {1,2,3,4}`, which with `|S| <= 2` forces `S = {1,4}` or `S = {2,3}` and
therefore `d_0 = 0`. Then `Phi = 0`, so `L` divides `f`. Take `S = {1,4}`, the other case being the
multiplier image. On the plane `pi_{14} = P(<v,u_1,u_4>)` the restricted ideal is
`(lambda u_1, lambda u_4)` and

```
3125 F|_{pi_{14}} = 10 a^3 (3a-5b) lambda^4 t + 10 a (9a+5b) lambda^2 t^2 + 20 t^3
                    + Psi lambda (u_1^5 + u_4^5),    t = u_1 u_4,
```

because `Phi = 0`. Every term except `20 t^3 = 20 u_1^3 u_4^3` is divisible by `lambda u_1` or
`lambda u_4`, and `u_1^3 u_4^3` is divisible by neither. So the condition is `20 = 0`, and Branch II
is dead outside characteristics `2, 5`.

### 3.2 `L = u_m`

Now `P(W_0)` lies in `H`, so the restriction to `P(W_0)` gives `f` in the ideal generated by the
binary-quadric image of `V_0`, which forces `d_0 >= 1`. The planes `P(W_0+W_k)` for the three
`k != m` are also contained in `H`, and the coefficient of `u_k^5` in `3125 F|` is `2l != 0`, so for
each such `k` we need `d_k >= 1` or `d_{2k} >= 1`. With `dim V = 2` and `d_0 >= 1` at most one
nonzero weight `j` is available, which covers only `k` in `{j, 3j}`, two values out of three.
Impossible. Machine enumeration of all `4 * 15` cases confirms that no weight type survives.

### 3.3 Conclusion for `(1,2,2)` `[T1]`

No `C_5`-stable, hence no `D_5`-stable, `(1,2,2)` ideal in `P^5` contains `F_{5/3}` in any
characteristic outside `{2,3,5}`, which is contained in the set of characteristics where the pencil is
already singular. The argument covers degenerate parameter values, since it never assumes the three
forms are a regular sequence or that the quadrics are independent modulo `L S_1`: it only uses
`F` in `I` implies `F|_Lambda` in `I|_Lambda`.

## 4. Shape `(2,2,2)`

### 4.1 The weight type is forced `[T1]`

Restricting to `P(W_0)` gives `f` in the ideal generated by the binary-quadric image of `V_0`, so
`d_0 >= 1` (and that image is spanned by quadratic divisors of `f`). Restricting to `P(W_0+W_k)` and
splitting by the degree in `u_k`, the degree-`5` part of the degree-`6` piece of the restricted ideal
is `u_k^5 * (L_k + <x_5,u_0> if u_k^2 is present)`, where `L_k` is the image of `V_k` in
`<x_5 u_k, u_0 u_k>` divided by `u_k`. Since the coefficient of `u_k^5` in `3125 F|` is `2l != 0`,
for every `k` in `{1,2,3,4}` we need `d_k >= 1` or `d_{2k} >= 1`. With `sum d_w = 3` and `d_0 >= 1`
the same four-cycle argument as above leaves exactly

```
(d_0,...,d_4) = (1,1,0,0,1)   and   (1,0,1,1,0),
```

one multiplier orbit, both `D_5`-stable types. In particular `(3,0,0,0,0)`, the third `D_5`-stable
type, is excluded. This step uses only `2l != 0`, so it is valid in every characteristic other
than `2`.

Unwinding the surviving type `(1,1,0,0,1)`: `V_0 = <B>` with

```
B  = b(x_5,u_0) + beta_1 u_1 u_4 + beta_2 u_2 u_3,     b nonzero and b | f,
Q_1 = c_1 l u_1 + gamma_1 u_2 u_4 + delta_1 u_3^2,     c_1 != 0 (from P(W_0+W_1)),
                                                        delta_1 != 0 (from P(W_0+W_3)),
Q_4 = c_4 l u_4 + gamma_4 u_1 u_3 + delta_4 u_2^2,     c_4 != 0 (from P(W_0+W_4)),
                                                        delta_4 != 0 (from P(W_0+W_2)),
```

and `beta_1 != 0` from the line `P(<u_1,u_4>)`, where the restricted ideal is `(beta_1 u_1 u_4)` and
`3125 F| = 20 u_1^3 u_4^3`.

### 4.2 The exact exclusion over `Qbar` `[T1]`

The decisive restriction is to `Pi' = P(W_0+W_2+W_3)`, where `B| = b + beta_2 s` with `s = u_2 u_3`,
`Q_1| = delta_1 u_3^2` and `Q_4| = delta_4 u_2^2`. Modulo `(u_2^2, u_3^2)` one has `s^2 = 0` and
`u_2^5 = u_3^5 = 0`, so the condition collapses to

```
f + d * s   lies in   (b + beta_2 s)   inside   k[x_5,u_0,u_2,u_3]/(u_2^2,u_3^2),
d = 30 u_0^4 + 50 x_5 u_0^3 = 10 u_0^3 (3 u_0 + 5 x_5).
```

Writing `q = f / b` (a quartic, which is a unit modulo `b` because `f` is separable) the condition is
`b | f` together with `d` and `q` being proportional modulo `b`, the proportionality constant being
`beta_2`. Dehomogenizing `u_0 = 1` and writing `b = X^2 + B1 X + B2`, this is the system

```
E1 = coefficient of X   in  (3125 X^6 - 10 X + 1) mod b
E2 = constant term      in  (3125 X^6 - 10 X + 1) mod b
E3 = alpha_1 gamma_0 - alpha_0 gamma_1,  where  d mod b = alpha_1 X + alpha_0,  q mod b = gamma_1 X + gamma_0
   = 156250 B1^4 + 375000 B1^3 - 937500 B1^2 B2 - 562500 B1 B2 + 468750 B2^2
```

in `Q[B1,B2]`. Its Groebner basis is `{1}`. Hence there is no `C_5`-stable net of quadrics whose ideal
contains `F_{5/3}` over `Q(zeta_5)` or over `Qbar`, and the same holds for `D_5`-stable nets.

In terms of the roots, `B1 = -(r_i + r_j)/5` and `B2 = r_i r_j / 25` where `r_i, r_j` are the two
roots of `r^6 - 10 r + 5` cut out by `b`, and the condition reads
`psi(r_i) + psi(r_j) = 0` with `psi(r) = r(r+3) / (10 (5r-3))`, equivalently

```
Phi(S,P) = 5 P S - 3 S^2 + 36 P - 9 S = 0,   S = r_i + r_j,  P = r_i r_j.
```

The Groebner basis of `(E1, E2, Phi)` is also `{1}`, which is an independent confirmation, and the
resultant over all `15` unordered pairs is the nonzero integer

```
prod_{i<j} Phi(r_i, r_j) = 1980318148954606039040000 = 2^15 * 5^4 * 7^5 * 11 * 19 * 3109 * 8854169.
```

Every characteristic not dividing this integer is therefore excluded, and the modular Groebner basis
of `(E1,E2,E3)` settles the divisors one by one:

| characteristic | modular Groebner basis of `(E1,E2,E3)` | status |
| --- | --- | --- |
| `2`, `5` | (pencil singular, no `zeta_5`) | outside the smooth range |
| `7` | `{B1 - B2^2 - 3B2 + 2, B2^3 + B2^2 + 3B2 + 2}` | not excluded, outside the smooth range |
| `11` | `{B1 - 2, B2 + 5}` | not excluded by this step |
| `19` | `{1}` | excluded |
| `3109` | `{B1 - 1173, B2 + 995}` | not excluded |
| `8854169` | `{B1 - 3132206, B2 + 801985}` | not excluded |

The factors `7` and `19` enter the resultant through the degeneration of `r^6 - 10r + 5` (its
discriminant is divisible by `7^2` and `19`), and for `19` the modular Groebner basis shows there is
no genuine solution. The remaining exact boundary is characteristics `11`, `3109`, `8854169`, which
are the only ones where `X_{5/3}` is smooth and the argument stops.

### 4.3 One further exact condition `[T1]`

The restriction to `Pi = P(W_0+W_1+W_4)` gives a second condition. There `B| = b + beta_1 t`,
`Q_1| = c_1 l u_1`, `Q_4| = c_4 l u_4` with `t = u_1 u_4`. Grading by the bidegree in `(u_1,u_4)`,
the part of the restricted ideal lying in `k[x_5,u_0,t]` is generated by `b + beta_1 t` and `l t`, so
after eliminating `t` the condition is that `l b` divides

```
E = f - (b/beta_1) (30u_0^4 + 50x_5u_0^3) + (b/beta_1)^2 (90u_0^2 - 50x_5u_0) - 20 (b/beta_1)^3.
```

Divisibility by `b` is automatic. Vanishing at the zero of `l`, where `(x_5,u_0) = (3/5, 1) n`, reads

```
3125 F|_{Pi, l = 0} = (704/5) n^6 + 60 n^4 t + 60 n^2 t^2 + 20 t^3,   t = -c n^2,
```

hence `20 c^3 - 60 c^2 + 60 c - 704/5 = 0`, that is

```
25 (c - 1)^3 = 151,     c = b(3/5,1) / beta_1,
```

which is irreducible over `Q` because `151` is prime and `151/25` is not a cube. At the exceptional
characteristics this condition is what removes the `F_p`-rational solutions:

| `p` | unique `b` with `E3 = 0` | `b(3/5,1)` | roots of the cubic in `F_p` | `beta_1` in `F_p`? |
| --- | --- | --- | --- | --- |
| `11` | `X^2 + 2X + 6` | `8` | `{0}` | no |
| `3109` | `X^2 + 1173X + 2114` | `2072` | `{1233, 2028, 2960}` | yes |
| `8854169` | `X^2 + 3132206X + 8052184` | `2494006` | `{3213098}` | yes |

At `p = 11` this is an exact `[T1]` statement that no `F_11`-rational `C_5`-stable `(2,2,2)` ideal
contains `F`, independent of the finite field search of section 5. At `3109` and `8854169` the
condition is satisfiable and the argument stops there.

## 5. Exhaustive finite field searches `[T1]` for the `F_p`-rational statement, `[T2]` overall

### 5.1 What the search does

The C++ tool builds `F` in Fourier coordinates modulo `p`, cross-checks it against
`sum x_j^6 - 10 prod x_j` at twelve random points through an explicit fifth root of unity, verifies
the seven closed forms of section 2 term by term, and then, for each weight type of each shape, runs
a chain of restriction filters over a fixed list of `C_5`-stable linear subspaces.

The filters are generic in the input sextic: for each subspace `Lambda` the tool computes
`G|_Lambda` and the images `Im_w(Lambda)` of the weight spaces by explicit substitution, enumerates
every subspace `U_w` of `Im_w(Lambda)` of the maximal admissible dimension `min(d_w, dim Im_w)` by
reduced row echelon form, and tests `G|_Lambda` in `(U_0,...,U_4)` by weight-graded linear algebra.
Enlarging a generating set can only make membership easier, so quantifying over the maximal
dimensions is the correct form of a necessary condition, and a type with no passing configuration is
exhaustively excluded. Filters are chained: after each filter the set of core images (the image of
`V_w` on `P(W_0)` for `w = 0` and on `P(W_0+W_w)` for `w != 0`) that occur in some passing
configuration is recorded and reused, which is correct because every candidate is generated from a
core candidate that contains the core image of the true `V_w`.

Subspaces used for `(2,2,2)`: the line `P(W_0)`, the six lines `P(<u_k,u_l>)`, the four planes
`P(W_0+W_k)`, the four planes `P(<u_k,u_l,u_m>)`, the six `3`-spaces `P(W_0+W_k+W_l)`, the `3`-space
`P(<u_1,u_2,u_3,u_4>)`, the four `4`-spaces `P(W_0+W_k+W_l+W_m)`, and `P^5` itself, the last being
the exact test. For `(1,2,2)` the analogous list inside `H = V(L)` is used, with the coordinate `v`
spanning `W_0 cap H` when `L` has weight `0`; the last filter is `H`, and since `L` restricts to zero
there, membership on `H` is exactly `F` in `(L, Q_1, Q_2)`.

Any type that survives every filter enters a nested enumeration: for each weight with `d_w > 0` the
tool enumerates every `d_w`-dimensional subspace of the preimage of an allowed core subspace inside
`S_2^{(w)}`, reruns the filter chain after each level, and applies the exact test at the leaves. The
search therefore covers the entire parameter space, degenerate values included: nothing assumes the
forms are a regular sequence, that the quadrics are independent modulo `L S_1`, or that the surface
is a quartic del Pezzo or a degree-`8` K3. Degenerate members are simply points of the same
parameter space at which the ideal happens to be smaller, and they are tested by the same criterion
`F` in `I`.

### 5.2 Counts

`0` solutions in every case. No type of either shape ever reaches the nested enumeration on `F`
itself, so the number of exact tests on `F` is `0` and the node counts below are filter tests.

| `p` | quadratic factors of `f` over `F_p` | `(2,2,2)` nodes | `(1,2,2)` nodes | solutions |
| --- | --- | --- | --- | --- |
| `11` | `1` | `7932` | `4172` | `0` |
| `31` | `3` | `105264` | `22477` | `0` |
| `41` | `7` | `248448` | `39190` | `0` |
| `61` | `0` | `522206` | `80568` | `0` |
| `101` | `3` | `424532` | `221044` | `0` |
| `131` | `1` | `561204` | `367771` | `0` |
| `311` | `7` | `2784786` | `2057980` | `0` |

The first four rows are the default prime set, all seven the full set. The `(1,2,2)` figure is the
total over all `p+1` weight-zero linear forms `L`, all four `L = u_m`, and all `15` pencil types for
each, so `15(p+5)` type runs per prime.

The filter at which each `(2,2,2)` type dies is recorded per prime. At `p = 11` the histogram is

```
P(W_0)            : 20 types (all with d_0 = 0)
P(<u_k,u_l>)      :  9 types (the lines kill them before the planes do)
P(W_0+W_k)        :  4 types
P(W_0+W_1+W_4)    :  1 type, namely (1,1,0,0,1)
P(W_0+W_2+W_3)    :  1 type, namely (1,0,1,1,0)
```

The two surviving weight types of section 4.1 die on the mixed `3`-spaces, matching the exact
conditions of sections 4.2 and 4.3 and respecting the multiplier symmetry that exchanges the pair
`{1,4}` with `{2,3}`. The filter list is traversed in a fixed order, so at `p = 31` both surviving
types happen to die already on `P(W_0+W_1+W_4)`, which precedes `P(W_0+W_2+W_3)`; the type that dies
on which of the two is an artifact of the traversal order and not of the mathematics. At `p = 61` the
line `P(W_0)` kills `30` types rather than `20`, because `f` has no quadratic factor over `F_61` at
all and so no one-dimensional `V_0` can work; the number of quadratic factors is reported per prime
for exactly this reason, and the two primes with seven quadratic factors, `41` and `311`, are the
most informative ones in the list.

### 5.3 Scope of the finite field statement `[T3]`

The searches enumerate `F_p`-rational data only. They prove that no `C_5`-stable ideal of either
shape with `F_p`-rational generators contains `F` over `F_p`; they do not prove nonexistence over
`Fbar_p`. At `p = 11` the gap is explicit and is closed by section 4.3 only for `F_11`-rational
members: the needed `c` lies in `F_121` and not in `F_11`, so over `Fbar_11` the first three
conditions are satisfiable and the question is open. The characteristic-zero statement of section 4.2
is not affected by this.

### 5.4 Controls `[T2]`

A control is built by taking a specific `C_5`-stable ideal `I_0` of a given shape and weight type,
projecting `F` onto the degree-`6` weight-`0` part of `I_0` along the complement of the reduced row
echelon basis, and using the result `F_ctrl` as the input sextic. The projection preserves the weight
grading, so `F_ctrl` is `C_5`-invariant, and membership is certified by an explicit division identity
`F_ctrl = sum_i A_i g_i` recomputed and compared term by term. The identical search pipeline is then
run on `F_ctrl`.

| control | shape, weight type | terms of `F_ctrl` | division identity | nodes | exact tests | solutions | planted point recovered |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `ctrl222_11001` | `(2,2,2)`, `(1,1,0,0,1)` | `65` | yes | `96629` | `1` | `1` | yes |
| `fault222_11001` | same data, one monomial added | `65` | no, by construction | `96629` | `1` | `0` | no, as required |
| `ctrl222_03000` | `(2,2,2)`, `(0,3,0,0,0)` | `54` | yes | `37993` | `1200` | `1` | yes |
| `ctrl122_w0_lines14` | `(1,2,2)`, `L = x_5+u_0`, lines `{1,4}` | `67` | yes | `363588` | `121` | `121` | yes |
| `ctrl122_u1_lines02` | `(1,2,2)`, `L = u_1`, lines `{0,2}` | `64` | yes | `47333` | `3630` | `121` | yes |

All counts are at `p = 11`. The `121` solutions reported for the two `(1,2,2)` controls are the
`p^2` lifts of the same pencil modulo `L S_1`, which define the same ideal; the planted lift is among
them.

The fault control is the sharpest of these. Its sextic is `F_ctrl` plus the single monomial
`x_5 u_0 u_1 u_2 u_3 u_4`, which has weight `0`, is not in the planted ideal, and restricts to zero on
every proper `C_5`-stable coordinate subspace. The pipeline therefore visits exactly the same
`96629` filter nodes and runs exactly the same single exact test as the positive control, and returns
`0` solutions. That is what rules out a pipeline that accepts everything, while the four positive
controls rule out one that rejects everything. The filter chain alone is not a decision procedure,
and the exact test at the leaves is what separates the two.

## 6. Koszul matrix factorization, `det Jac` and `lambda_{5/3}` `[T1]`

There is no survivor, so there is no `lambda_{5/3}` value attached to a genuine `(1,2,2)` or
`(2,2,2)` surface on `X_{5/3}`. The machinery is instead exercised end to end on the
`ctrl222_11001` control at `p = 11`, where `F_ctrl = f_1 g_1 + f_2 g_2 + f_3 g_3` with
`deg f = (2,2,2)` and `deg g = (4,4,4)`, the cofactors having `24`, `20` and `15` terms.

The rank-`8` factorization is

```
A = [[0, f1, f2, f3], [f1, 0, g3, -g2], [f2, -g3, 0, g1], [f3, g2, -g1, 0]]
B = [[0, g1, g2, g3], [g1, 0, -f3, f2], [g2, f3, 0, -f1], [g3, -f2, f1, 0]]
```

and `A B = B A = F_ctrl I_4` is verified as a polynomial identity entry by entry and degree by
degree: off the diagonal the degree-`4`, degree-`6` and degree-`8` parts all cancel identically, and
on the diagonal the degree-`6` part equals `F_ctrl` coefficient by coefficient while the other parts
vanish.

The Kapustin-Li class `det Jac(f_1,g_1,f_2,g_2,f_3,g_3)` is computed by the generalized Laplace
expansion along the three quadric gradient rows, as a sum over the `20` three-element column subsets
of a `3 x 3` minor of degree `3` times the complementary `3 x 3` minor of degree `9`. It is nonzero,
with `1100` terms in the Fourier monomial basis of `S_12` and `5507` terms after transforming the six
forms to the original `x` coordinates.

Two further checks:

- `det Jac` is not in `J(F_ctrl)_12`. The Jacobian ideal is weight-graded because `F_ctrl` is
  `C_5`-invariant, so the test is a rank computation on the weight-`0` piece: the `6` partial
  derivatives `dF_ctrl/dy_i` of degree `5`, each multiplied by the degree-`7` monomials of the
  matching weight, span a subspace of the weight-`0` part of `S_12`, and `det Jac` is not in it.
  This is the rank form of the socle argument: `S/(f,g)` is Artinian Gorenstein of socle degree
  `sum (deg - 1) = 12` with socle generated by the Jacobian determinant, and `J(F_ctrl)` is
  contained in `(f,g)`.
- `lambda_{5/3}(det Jac) = 3` in `F_11`. The functional is the `V_0` functional of Wave 2h,
  `lambda(x^a) = psi^{-c}` when every exponent of `a` is congruent to `c` modulo `6` and `0`
  otherwise, which at `psi = 5/3` takes the four values `1, 1, 3/5, 9/25`. The `V_0` coordinates of
  `det Jac` in `x` coordinates are `(30, 90, 28, 6)` on the four shapes
  `(12,0,0,0,0,0)`, `(6,6,0,0,0,0)`, `(7,1,1,1,1,1)`, `(2,2,2,2,2,2)`, and
  `30 + 90 + (3/5) 28 + (9/25) 6 = 3` modulo `11`. The verifier also re-derives, at every prime, that
  this closed form annihilates all `4752` degree-`12` generators of `J(F)` for the real target `F`,
  reproducing the Wave 2h result. `lambda_{5/3}` is attached to `F_{5/3}`, so its value on a control
  class is a machinery check and not an invariant of `X_{5/3}`.

## 7. Scope and open boundaries

`[T1]` Proved:

1. The complete classification of `C_5`-stable and `D_5`-stable `(1,2,2)` and `(2,2,2)` ideals in
   `P^5` by weight type, with parameter dimensions, `D_5`-stable sublocus dimensions and multiplier
   orbits.
2. No `C_5`-stable or `D_5`-stable `(1,2,2)` ideal contains `F_{5/3}` in any characteristic outside
   `{2,3,5}`, hence none wherever `X_{5/3}` is smooth.
3. No `C_5`-stable or `D_5`-stable `(2,2,2)` ideal contains `F_{5/3}` over `Qbar`, and none in any
   positive characteristic outside `{2,5,7,11,3109,8854169}`.
4. Consequently there is no `C_5`-equivariant or `D_5`-equivariant rank-`8` Koszul matrix
   factorization of `F_{5/3}` of type `(1,2,2)` in characteristic zero, and none of type `(2,2,2)`
   either, since such a factorization is the same data as a stable complete intersection of that
   shape contained in `X`.

`[T3]` Not settled:

1. Characteristics `11`, `3109` and `8854169` for the `(2,2,2)` shape over `Fbar_p`. At `p = 11` the
   `F_11`-rational case is closed twice over (exactly in section 4.3 and computationally in section
   5), but a solution defined over `F_121` is not excluded. At `3109` and `8854169` the first three
   exact conditions are satisfiable over `F_p` itself and the remaining four parameters
   `gamma_1, delta_1, gamma_4, delta_4` are untouched by this argument.
2. Non-equivariant `(1,2,2)` and `(2,2,2)` surfaces on `X_{5/3}`. A surface whose `C_5`-orbit has
   size `5` is invisible to this search, exactly as in the Wave 2h `(1,1,2)` analysis.
3. Equivariance for subgroups of the full symmetry group of `F_{5/3}` other than `C_5`, `D_5` and the
   multiplier extension `F_20`. The multiplier group is used here only as a bookkeeping symmetry.
4. Shapes with more generators or higher degrees, for example `(1,1,2,2)`, `(2,2,3)` or `(1,2,3)`.

`[T4]` Roadmap:

1. Closing `3109` and `8854169` needs a restriction of dimension at least `4`. The two mixed
   `3`-spaces `P(W_0+W_1+W_3)` and `P(W_0+W_2+W_4)`, where the restricted ideals are
   `(b, c_1 l u_1 + delta_1 u_3^2, gamma_4 u_1 u_3)` and
   `(b, gamma_1 u_2 u_4, c_4 l u_4 + delta_4 u_2^2)`, were worked out by hand and impose no new
   condition when `gamma_4 != 0` and `gamma_1 != 0`: grading `P(W_0+W_1+W_3)` by
   `w(u_1) = 2, w(u_3) = 1` splits the membership into the weight-`10` part, which reads
   `15 = 2 delta_1 + beta gamma_4` with `beta` free, and the weight-`5` part, whose four equations
   in `R_2 + R_2 + R_3` (with `R = k[x_5,u_0]/(b)`) have two free `gamma_4`-multiples. Both are
   solvable whenever `gamma_4 != 0`, so only the locus `gamma_4 = 0` (respectively `gamma_1 = 0`)
   is cut. The decisive step must therefore be one of the four `4`-spaces `P(W_0+W_k+W_l+W_m)` or
   `P^5` itself; the search engine already includes all of them as filters, but at `p = 11` the chain
   terminates earlier, so those filters have never been exercised against a surviving candidate.
2. To close `Fbar_11`, run the same four-parameter elimination over `F_121`, or run the existing
   search engine over `F_{p^2}` by replacing the prime field arithmetic with a quadratic extension.
3. The `(2,2,2)` engine already handles arbitrary weight types, so extending to `(1,1,2,2)` or
   `(2,2,2,2)` is a matter of adding the shape description, not new mathematics.

## 8. Reproduction

```
c++ -std=c++20 -O3 -pthread -Isrc src/t2_c5_122_222.cpp -o .build_cache/t2_c5_122_222
./.build_cache/t2_c5_122_222 --quick   --threads 4 --out data/t2_quick.json
./.build_cache/t2_c5_122_222           --threads 4 --out data/t2_default.json
./.build_cache/t2_c5_122_222 --full    --threads 4 --out data/t2_full.json
python3 tools/t2_exact.py --out data/t2_exact.json
```

Both entry points exit `0` if and only if every self-check passes, and each JSON carries a top-level
boolean `all_checks_pass`. The parent verifier reads `task2_entry.json`.

Measured wall clock on the loaded shared Mac (load average around `160` on `16` cores), `4` threads:
quick `12.2 s` (`1.0 s` of user time), default `65.3 s`, full `224 s`, sympy tool `12.4 s`. The
compile takes about `30 s` at `-O3` under the same load.

Self-checks covered by the exit code of the C++ tool: the `S_2` weight dimensions; the type counts
`35` and `75`, the orbit counts `10` and `20` and the `D_5` counts `3` and `3`; the Fourier
cross-check at every prime; the seven closed-form restrictions at every prime; zero solutions for
every weight type of both shapes at every prime; the closed form of `lambda_{5/3}` annihilating all
`4752` degree-`12` Jacobian generators at every prime; each planted control being built with a
verified division identity and recovered exactly; the fault control being rejected; and, for the
`(1,1,0,0,1)` control, `A B = B A = F_ctrl I_4`, `det Jac` nonzero, and `det Jac` outside
`J(F_ctrl)_12`.

Self-checks covered by the exit code of the sympy tool: all seven restriction closed forms over
`Q(zeta_5)` including the two mixed `3`-spaces; irreducibility and the discriminant of
`r^6 - 10r + 5`; the values of `Phi` and `Psi`;
both `(1,2,2)` branch kills and both combinatorial impossibility statements; the reduction of the
`(2,2,2)` weight type to two possibilities and their multiplier equivalence; the unit Groebner basis
of the `Pi'` system in both the `E3` and the `Phi(S,P)` presentations; the nonvanishing of `E3` at all
`15` pairs; the pair resultant and its factorization; and the `Pi` cubic together with its
irreducibility.
