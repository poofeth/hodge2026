# Task 1 notes: the incidence scheme, the implication lemma, and the arithmetic of the lift

Supporting derivations for sections 2 to 4 of `REPORT.md`. Everything here is implemented in
`src/zlift.hpp`, `src/incdata.hpp`, `src/incextract.hpp`, `src/select.hpp`, `src/gauge.hpp` and
`src/kl_lift.hpp`.

## 1. Coordinates on a split `(1,1,2)` quadric surface

A surface is the image of the Segre quadric `z_0 z_3 = z_1 z_2` in `P^3` under `z -> sum_r z_r V_r`
for a `4 x 6` matrix `V` of rank `4`. Writing `z = (su, sv, tu, tv)` with `r = 2 alpha + beta`,
`alpha` indexing `(s,t)` and `beta` indexing `(u,v)`, the parametrisation is

```
p(s,t,u,v) = su V_0 + sv V_1 + tu V_2 + tv V_3.
```

Two matrices give the same surface exactly when they differ by an element of the subgroup
`H subset GL_4` preserving the Segre quadric projectively, whose identity component is the image of
`GL_2 x GL_2` acting by `(g,h) -> g tensor h`, of dimension `8 - 1 = 7`. So a surface carries
`24 - 7 = 17` parameters.

Ruling lines. Family `0` fixes `(s:t) = (p:q)` and gives the line spanned by `p V_0 + q V_2` and
`p V_1 + q V_3`. Family `1` fixes `(u:v) = (p:q)` and gives the line spanned by `p V_0 + q V_1` and
`p V_2 + q V_3`.

Dual coordinates. Row reducing `[V | I_4]` produces functionals `z_r` with `z_r(V_{r'}) = delta`,
supported on the pivot columns. For a point `x` of `Lambda` this recovers the parameters:
`(s:t) = (z_0(x) : z_2(x))` or `(z_1(x) : z_3(x))`, and `(u:v) = (z_0(x) : z_1(x))` or
`(z_2(x) : z_3(x))`, whichever pair is nonzero.

## 2. The gauge action, infinitesimally

Let `g'` and `h'` be elements of `gl_2` acting on `(s,t)` and on `(u,v)` by
`(s,t) -> (s,t)(I + eps g')` and `(u,v) -> (u,v)(I + eps h')`. For the surface to be unchanged the
matrix must move by `V -> T^{-1} V` with
`T_{(2 alpha + beta),(2 alpha' + beta')} = (I + eps g')_{alpha alpha'} (I + eps h')_{beta beta'}`,
so

```
delta V_r = - sum_{r'} Delta_{r r'} V_{r'},    Delta_{r r'} = g'_{alpha alpha'} delta_{beta beta'} + delta_{alpha alpha'} h'_{beta beta'}.
```

In the chart `(s,t) = (w,1)` the parameter moves by

```
delta w = w g'_{00} + g'_{10} - w^2 g'_{01} - w g'_{11},
```

and in the chart `(s,t) = (1,w)` by

```
delta w = g'_{01} + w g'_{11} - w g'_{00} - w^2 g'_{10},
```

both obtained by expanding `(s,t)(I + eps g')` and renormalising the chart. Family-`0` ruling
parameters and the `(s:t)` parameters of points move under `g'`, family-`1` ruling parameters and the
`(u:v)` parameters move under `h'`. The combination `g' = lambda I`, `h' = -lambda I` fixes every
chart coordinate and every matrix, so each surface contributes `7` independent directions.

For `A` in `gl_6` acting on `P^5` by `x -> (I + eps A) x` the matrix moves by
`delta V_{r,c} = sum_d A_{cd} V_{r,d}`, every chart coordinate is fixed, and the sextic moves by
`delta F = - sum_{c,d} A_{cd} x_d (d F / d x_c)`, to which a multiple of `F` is added so that the
normalised coefficient does not move. The scalar direction `A = I` acts on `V` by `V -> V` and on `F`
by `0` after that correction, which is the per-surface direction `(g',h') = (-I/2, -I/2)` applied to
all surfaces at once, so the rank of the `36 + 14 * 8 = 148` generators is `14 * 7 + 36 - 1 = 133`.
The code does not assume any of this: it builds the `148` vectors, checks that the exact Jacobian
annihilates every one of them, and measures the rank.

## 3. Why eight minors per line and five per point

For a shared line, let `A_0, A_1` span the ruling line on one side and `B_0, B_1` on the other, and
pick columns `(c_1, c_2)` where the `2 x 2` minor of `[A_0; A_1]` is a unit. The vanishing of the
four `3 x 3` minors `det [A_0; A_1; B_r]` on the triples `(c_1, c_2, c)`, `c` outside `{c_1,c_2}`,
says exactly that `B_r` lies in the span of `A_0, A_1`. Imposing it for `r = 0, 1` forces the two
spans to agree, since both are two dimensional near the witness. That is `8` equations, against `8`
parameters of `Gr(2,6)` minus the two ruling positions, hence `6` conditions.

For an intersection point, pick a column `c_0` where the point is a unit. The five minors
`det [[P_a[c_0], P_a[c]], [P_b[c_0], P_b[c]]]` say that the two points agree in `P^5`, which is `5`
conditions against the `4` point parameters, hence `1` condition. A conjugate pair of points over
`F_169` is carried as one point with coordinates in `Z2 = (Z/13^K)[u]/(u^2 - 2)` and Weil restricted,
giving `8` variables and `10` equations, hence the same `2` conditions as two rational points.

## 4. The implication lemma

Order the surfaces by the build order. For surface `i`, call overlap functionals on
`H^0(O_{S_i}(6))`, identified with the `49` coefficients of a bidegree `(6,6)` form `G(s,t;u,v)`:

* for each ruling line shared with an earlier surface, with family `0` and parameter `(p:q)`, the
  seven functionals `G -> sum_e G_{e,t} p^e q^{6-e}` for `t = 0..6` (and the transpose for family `1`);
* for each intersection point with an earlier surface, with parameters `((s:t),(u:v))`, the value
  `G -> sum_{i,j} G_{ij} s^i t^{6-i} u^j v^{6-j}`, which for a conjugate pair is a `Z2`-valued
  functional and contributes its two `F_13`-components.

Choose coefficient functionals `G -> G_{ij}` completing these to a basis of the dual of the `49`
dimensional space. At the witness the completion needs `49 - r_i` of them, where `r_i` is the rank of
the overlap functionals, and the `49 x 49` change of basis matrix is invertible over `F_13`, hence
over `Z / 13^k` and over any local ring with residue field `F_13`.

Lemma. On the scheme where the incidence equations hold, if `F` vanishes on `S_1, ..., S_{i-1}` then
the chosen coefficient equations of surface `i` imply `F|_{S_i} = 0`.

Proof. The incidence equations place the shared lines and the intersection points of `S_i` with
earlier surfaces inside those earlier surfaces, so `F` vanishes there, so all overlap functionals
annihilate `G = F|_{S_i}`. The chosen coefficient functionals annihilate `G` by hypothesis. Together
they span the dual of a `49` dimensional free module, so `G = 0`. `qed`

Measured here: `r = (0, 7, 14, 15, 16, 19, 20, 19, 20, 21, 20, 18, 18, 18)`, total `225`, and
`sum_i (49 - r_i) = 461`. The `531 + 461 = 992` selected equations therefore imply all `1217`, and
their Jacobian has full row rank `992`, which is what makes the gauge slice and the Newton iteration
well posed. The lemma is also checked numerically: after the lift, all `686` sextic equations vanish
modulo `13^k`, not only the `461` selected ones.

## 5. Arithmetic over `Z / 13^k`

Products use `unsigned __int128`, so `k <= 16` is safe (`13^16 < 2^60`). The inverse of a unit comes
from the `F_13` table refined by `x -> x (2 - a x)`, which doubles the precision each step, five
steps covering `k = 16`. A pivot is chosen only at an entry that is a unit, which makes every pivot
pattern agree with the pattern modulo `13`. The unramified quadratic extension is
`Z2 = (Z/13^K)[u]/(u^2 - 2)`, with `2` a non-square modulo `13`; a unit of `Z2` has unit norm, so
normalising a point of `P^1(Z2)` is division by a unit.

Jets. Every incidence equation is assembled as a value together with a sparse gradient over `Z2`, and
the gradient of a product is `x v_y + y v_x`, so the Jacobian is exact and no finite differences
appear. A `Z2`-valued equation is split into its two `Z_13`-components, and a `Z2` variable
`w = w_a + w_b u` enters the jet with gradient `{(var_a, 1), (var_b, u)}`, which is exactly the Weil
restriction.

Newton. With the Jacobian frozen at the constant lift `x_0`, one step gives
`F(x_{n+1}) = (J_0 - J(x_n)) J_0^{-1} F(x_n) + O(F(x_n)^2)`, and `J(x_n) = J_0` modulo `13^{v_0}`
where `v_0` is the valuation of `F(x_0)`, so the valuation grows by at least `v_0 >= 1` per step. The
measured history reaches `k` in `k` steps at both `k = 8` and `k = 16`.

## 6. The division by the quadric over a ring

The peeling of the two pivot variables of the reduced linear forms works verbatim over `Z / 13^k`
because the RREF pivots are `1`. The division by the quadric does not: after reducing `q` modulo
`(L_1, L_2)`, the lexicographically first nonzero coefficient can be a nonzero non-unit at precision
`13^k` while vanishing modulo `13`, and then rewriting by the leading monomial would create
lexicographically larger monomials and fail to terminate. Two surfaces of the witness, numbers `5`
and `12`, have exactly this shape at `k >= 2`.

The fix is linear algebra. Both the remainder `R` and the reduced `q` are polynomials in the four
non-pivot variables, so `R = q G` is `84` equations in the `35` coefficients of a quartic in four
variables. Multiplication by `q` is injective modulo `13` because `q` has a unit coefficient, so the
`84 x 35` matrix has rank `35` modulo `13`, a `35 x 35` minor is a unit, and one solve over
`Z / 13^k` gives `G` with `R - q G = 0` verified afterwards coefficient by coefficient.

## 7. The Koszul operator and a bookkeeping trap

With `(f_1,f_2,f_3) = (L_1,L_2,q)` of degrees `(1,1,2)` and `(g_1,g_2,g_3) = (Q_1,Q_2,G_4)` of
degrees `(5,5,4)`, the `4 x 4` pair is

```
A = [[0, f1, f2, f3], [f1, 0, g3, -g2], [f2, -g3, 0, g1], [f3, g2, -g1, 0]]
B = [[0, g1, g2, g3], [g1, 0, -f3, f2], [g2, f3, 0, -f1], [g3, -f2, f1, 0]]
```

and `Q = [[0, A], [B, 0]]` satisfies `Q^2 = F I_8`. Checking `A B` entry by entry has one trap worth
recording: a single entry mixes products of different total degree. The entry `(1,0)` of `A B` is
`f1 * 0 + 0 * g1 + g3 g2 + (-g2) g3`, whose two nonzero terms have degree `4 + 5 = 9`, and they
cancel. An accumulator sized for degree `6` writes out of bounds on those terms. The first version of
`verify_mf8` here had exactly that defect and aborted intermittently through heap corruption rather
than reporting a mismatch, which is the worst possible failure mode for a verifier; the accumulator
now runs to degree `12` and every degree is checked separately, with the diagonal required to be `F`
in degree `6` and zero in every other degree.
