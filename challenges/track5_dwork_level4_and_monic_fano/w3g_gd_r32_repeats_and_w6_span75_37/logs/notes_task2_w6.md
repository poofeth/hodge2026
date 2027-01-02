# Wave 3g Task 2 notes: a second complete grid on a fourth quadric (span 75), and the same grid on the rows of the determinantal member (worker record)

Scope: Task 2 of the Wave 3g brief (`H3.1` on smooth integer `x_5`-even sextics `X -> W_6`). Everything here was produced by
the forked Task 2 worker; the main thread reruns the verifier. Tags: `[T1]` exact proof or exact integer certificate,
`[T2]` exact computation over `F_251` and `F_1009` (or the small primes named), `[T3]` open, `[T4]` heuristic remark.
Notation as in `REPORT_W3F.md` Section 9: `S . T` intersection numbers on `X`, `<S', T'> = S . T - 2/3` the primitive
pairing, `R(F)_12^{tau = +1}` the `x_5`-odd part of the Jacobian ring in degree 12 (dimension `730`).

## 0. Results in one table

| Construction | file stem (`data/`) | surfaces | rank of the surface classes | with `R` | smooth mod 251, 1009 | `F` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `g144` (triple grid and a second complete grid with six new columns on a fourth quadric), scalings `(1, 1, -1)` | `w6_g144_construction_Q` | `144` | `75` (exact lower and upper bound) | no datum | yes | `286` monomials, content `1`, largest coefficient `2692`, `F(P_5) = 1` |
| `g144b`, scalings `(-1, 1, 1)` | `w6_g144b_construction_Q` | `144` | `75` | no datum | yes | `274` monomials, content `1`, largest coefficient `3140`, `F(P_5) = 1` |
| `grid16r` (the second grid on the two rows of the determinantal member `grid16tt`) | `w6_ruledR_construction_Q` | `60` | `36` | `37` | yes | `293` monomials, content `1`, largest coefficient `29465855`, `F(P_5) = -1` |

Records of Wave 3f: `65` without `R`, `27` with `R`. New: `75` without `R` (on two different smooth integer sextics) and
`37` with the non-Koszul residual `R` (target of the brief: `32`).

## 1. Theorem 34: the twelve-plane identity `[T1]`

In four independent linear forms `y_1..y_4` put

    b_1 = y_1                        c_1 = y_2
    b_2 = y_1 + y_2 - 4 y_4          c_2 = 3 y_1 + y_2 + 4 y_3 + 4 y_4
    b_3 = y_1 - y_2 + 2 y_3 - 4 y_4  c_3 = y_3
    b_4 = y_1 - y_2 + y_3            c_4 = 3 y_1 + y_2 + y_3 - 2 y_4
    b_5 = y_1 + y_2 + y_3 + y_4      c_5 = y_4
    b_6 = y_1 + 2 y_3 + y_4          c_6 = 3 y_1 - 2 y_2 + 4 y_3 - 2 y_4

    beta_1 = y_1^2 + 2 y_1 y_3 + y_1 y_4 - y_2^2 + 2 y_2 y_3 - y_2 y_4
    beta_2 = y_1^2 - y_1 y_2 + y_1 y_3 - 3 y_1 y_4 - y_2 y_4 - 4 y_3 y_4 - 4 y_4^2
    beta_3 = y_1^2 + y_1 y_2 + 3 y_1 y_3 - 4 y_1 y_4 + 2 y_2 y_3 + 2 y_3^2 - 4 y_3 y_4

Theorem 34. `b_1 b_2 b_3 b_4 b_5 b_6 - c_1 c_2 c_3 c_4 c_5 c_6 = beta_1 beta_2 beta_3` (an identity of sextic forms with
integer coefficients of absolute value at most `64`, `81`, `75`). Every `beta_k` restricted to every one of the twelve
hyperplanes is a product of two forms of the other family: `beta_k = lam c_m c_m'` modulo `b_j` and `beta_k = mu b_j b_j'`
modulo `c_m`, the partners being read off the table `KMAP[j][m] = class(2 j + 2 m + 1 mod 12)` (`j, m = 0..5`; classes
`{1, 11} -> 1`, `{3, 9} -> 2`, `{5, 7} -> 3`): the codimension-two space `V(b_j, c_m)` lies on the cone `V(beta_k)` exactly
for `k = KMAP[j][m]`. Every quadric contains `12` of the `36` spaces `V(b_j, c_m)`; every `b_j` and every `c_m` has two
partners for each quadric.

Where it comes from. The identity `prod b - lam prod c = kappa beta_1 beta_2 beta_3` is what a second grid with six new
columns needs (Section 2). It forces every `beta_k` to be a pair of planes on each of the twelve hyperplanes; for quadrics
of rank 4 this means cones with a common vertex and twelve tangent hyperplanes through it, so the configuration lives in
a `P^3`. In the dual `P^3` the twelve planes are twelve points on three quadrics; three quadrics through twelve points
lie in a pencil, so the points lie on an elliptic quartic curve `C`, and the line `V(b_j, c_m)` lies on `beta_k` iff the
secant of `C` through the two points lies on the dual quadric. The secants of one divisor class `D` sweep one quadric
`Q_D = Q_(h - D)` of the pencil. Take the curve `y^2 + x y + y = x^3 - x^2 - 122 x + 1721` with the point `P = (-9, 49)` of
order `12`, embedded by `|4 O|` as `[1 : x : y : x^2]`; `b_(j+1)` is the point `(2 j) P`, `c_(m+1)` the point
`(2 m + 1) P`. The secants between the two cosets have the six odd classes, which pair up as `{1, 11}`, `{3, 9}`, `{5, 7}`:
three smooth quadrics of the pencil (parameters `t = -10, 8, 80` in `M_2 + t M_1`), each with `12` of the `36` secants,
`6` in each ruling. A sextic of the pencil `prod b - lam prod c` that contains `beta_1` contains `beta_2` and `beta_3`
(the residual quartic contains six lines of one ruling of each of them), which is the identity. In the projective frame
in which `0, P, 5 P, 9 P` are the coordinate points and `8 P` is `(1 : 1 : 1 : 1)` all twelve points have coordinates of
absolute value at most `4`, and the constants of the identity are `1, 1, 1`.

Machine certificate (`lib/w6quad.py`: `twelve_plane_identity`, `elliptic_certificate`, `tangency_certificate`; check
`S1`): the identity over `Z` (also with four random `y`-forms in `x_0..x_4`); the point has order `12`; the twelve points
lie on both quadrics of the pencil; their coordinates in the frame are the vectors above; the secant classes are
`{1, 11}`, `{3, 9}`, `{5, 7}`; the three members are smooth and their adjugates are proportional to `beta_1, beta_2,
beta_3`; `36` lines on the quadrics, `72` lines off them with two distinct points; `36 + 36` partner factorisations; no
three of the twelve planes through a line; `42` quadruples of planes through a point (36 with two `b` and two `c`, 3 with
four `b`, 3 with four `c`).

## 2. Theorem 35: the sextic `g144`, span exactly 75

Construction `[T1]`. Rows `a_1..a_6` (linear forms in `x_0..x_4`), `y_i = x_i` (`i = 1..4`; the vertex of the three cones
is `(1 : 0 : 0 : 0 : 0)`), an even quadric `E = x_5^2 + q_E`, nonzero integers `kappa_1, kappa_2, kappa_3` with product
`kappa`, `Q_k = E - kappa_k beta_k`:

    F = c_a prod a_i + kappa prod b_j + Q_1 Q_2 Q_3 = c_a prod a_i + kappa prod c_m + E W,
    W = E^2 - sigma_1 E + sigma_2      (sigma_i the elementary symmetric functions of the kappa_k beta_k).

`F` is `x_5`-even, `F(P_5) = 1`. `X` contains the `108` surfaces `S_k(a_i, b_j) = V(a_i, b_j, Q_k)` (a triple grid) and the
`36` surfaces `T(a_i, c_m) = V(a_i, c_m, E)` (a second complete grid with six NEW columns on the fourth quadric), with the
cofactors `c_a prod a_i'`, `kappa prod b_j'` or `kappa prod c_m'`, `prod Q_k'` or `W`; all `144` identities are asserted over `Z`.

Intersection numbers `[T1 as geometry, T2 confirmed in every entry]`. On `V(b_j, c_m)` the quadrics `E` and `Q_k` agree
exactly for `k = KMAP[j][m]`. So `T(a, c_m)` and `S_k(a', b_j)` meet like surfaces on the SAME quadric for that `k` (`-6` if
`a = a'`: they share the conic `V(a, b_j, c_m, E)`; `2` otherwise: the two points over `V(a, a', b_j, c_m)`), and like
surfaces on different quadrics for the other two `k` (`4` if `a = a'`, `0` otherwise). All other pairs follow the table of
Wave 3f (`34, -6, 2` on one quadric; `-16, 4, 0` on two).

Rank `[T1]`. The predicted `144 x 144` integer matrix (three times the primitive Gram matrix) has exact rank `75`; the
greedy independent subset has `75` elements (`25` of them on `E`) with a positive definite Gram matrix of determinant
`13375565248934352031245861515653274879560267436972842215671280963977858996049651078858079966593024`; the `84` line relations
(`24` rows and `24` columns of six with sum `2 h^2`, `36` planes of three with sum `h^2`) have rank `69 = 144 - 75` and lie in
the kernel of the predicted matrix. So on a smooth member the span is exactly `75`. In terms of the fourfold `V(G)`,
`G = kappa prod b + Q_1 Q_2 Q_3`: its class group has the `18` divisors `V(b_j, Q_k)` (rank `10` modulo `H`) and the six
divisors `V(c_m, E)` (sum `2 H`): rank `15` modulo `H`, and `5 * 15 = 75`.

Stored members `[T2]` (`w6_quad_build.py G144 <seed> <tag> <kappa>`; node logs `logs/w6_g144_build.log`, `logs/w6_g144b_build.log`,
`logs/w6_g144*_classes_p*.log`).

| Quantity | `g144` | `g144b` |
| :--- | :--- | :--- |
| scalings `kappa_k` | `(1, 1, -1)` | `(-1, 1, 1)` |
| builder seed, attempt | `20270403`, `6` | `20270401`, `7` |
| `F` | `286` monomials, content `1`, largest coefficient `2692`, `F(P_5) = 1` | `274` monomials, content `1`, largest coefficient `3140`, `F(P_5) = 1` |
| towers modulo `251`, `1009` | smooth, `426 / 1751 / 426 / 1 / 0`, odd part `730` (`36 s`, `61 s`) | smooth (`40 s`, `69 s`) |
| rank of the `144` classes | `75` at both primes | `75` at both primes |
| rank on each quadric, on each pair | `25`; `50` | `25`; `50` |
| line sums zero | `84 / 84` | `84 / 84` |
| residue pairing | `k` times the predicted matrix in all `144 x 144` entries, `k = 132` and `799` | the same, `k = 143` and `953` |
| class computation per prime (node) | `107 s`, `141 s` | `106 s`, `134 s` |

## 3. What had to be understood before a smooth member appeared

(a) Special points `[T1]`. On the line joining a node `q = V(a, a', x, x')` (two rows, two columns) to `P_5` the sextic is a
cubic in `E`: `prod_k (E - kappa_k beta_k(q))` over a node of the first grid and `E (E^2 - sigma_1 E + sigma_2)` over a node of
the second. `X` is singular there when the cubic has a forced double zero: (i) `kappa_k beta_k = kappa_k' beta_k'` at a point
of a line `V(b_j, b_j')`; (ii) a point where two `b` and two `c` meet (there `E`, `Q_k`, `Q_k'` vanish together); (iii)
`sigma_2 = 0` at a point of a line `V(c_m, c_m')` (`E` and `W` vanish together); (iv) a double zero of `W` at which the
gradient of `sigma_1^2 - 4 sigma_2` vanishes. These are finitely many rational points of the `P^3` of the configuration
(`lib/w6quad.special_points_y`: `60` for the scalings `(1, 1, 1)` and `(-1, 1, 1)`, `69` for `(1, 1, -1)`), and the condition
on the rows is: no plane `V(a_i, a_i')` passes through the line joining one of them to the vertex. With coefficients in
`[-3, 3]` a random pair of rows satisfies it with probability about `0.27`, so random sextuples essentially never do
(the first three builders ran for a quarter of an hour on designs with `70..150` singular points each); the builder now
chooses the rows one by one under this condition, and `g144_general` verifies the design exactly.

(b) The scalings `(1, 1, 1)` are excluded `[T2]`. For `F = c_a prod a + prod b + (E - beta_1)(E - beta_2)(E - beta_3)` every
one of the fifteen linear spaces `V(a_i, a_i')` contains a singular point of `X` modulo `p`, as a rule one at which no column
form vanishes: `15` of `15` such points at `p = 29, 53, 101` on two designs drawn for these scalings, and with the rows of the
stored member all `15` spaces are hit at `p = 53` and `101`, `13` times without a vanishing column (check `S7`). This is what a
fourfold `V(G)` that is singular along a surface meeting every `V(a, a')` would give. For the other
sign patterns and for `(1, 1, 2)`, `(1, 2, 1)`, `(2, 1, 1)` there is no such point (`p = 53`). The exact description of that
surface was not obtained `[T3]`: it is not over the fixed lines of the involution `b_j <-> b_(j+3)` (the discriminant in `E`
is not identically zero there; `scratch/w6_g144_singline.py`).

(c) After (a) and (b) the first design of every builder that passed the modular filter was smooth at both primes.

## 4. Task (B): the second grid on the rows of the determinantal member

Setting (`lib/w6quad.py`, second half). `grid16tt` of Wave 3f: `F = Q Q_2 Q_3 + c_2 c' prod B + l_1 l_2 K_4'`, `Q_2 = Q_D + alpha kappa l_1 l_2`
with `Q_D` a FREE even quadric, `Q_3 = g_0 = eps_3 Q + N_3`, `eps_3 = kappa c_2 sigma_1`,
`N_3 = kappa c_2 c' E_w - kappa mu_1 l_1 l_2 + kappa alpha sigma_1 l_3 L_1 + l_4 ell`, `E_w = (n_1 n_2 n_3 - m_1 m_2 m_3) / L_1`.
Take for `B = {l_4, l_5, l_6, m_1, m_2, m_3}` the six planes `b_j` of Theorem 34, a fourth quadric `E = Q + t_1`, `Q_D = E - t_2`,
`(t_1, t_2, t_3) = (tau_1 beta_ka, tau_2 beta_kb, tau_3 beta_kc)` with `tau_1 tau_2 tau_3 = c_2 c'`. If

    eps_3 t_1 - t_3 = kappa c_2 c' E_w + kappa alpha sigma_1 l_3 L_1 + l_4 ell                      (coupling)

then `Q_3 = eps_3 E - t_3 - kappa mu_1 l_1 l_2` and

    F = E W_E + c_2 c' prod c_m + l_1 l_2 (K_4' - t_1 (kappa mu_1 t_2 - alpha kappa t_3 - alpha mu_1 l_1 l_2)),

so the two complete rows `l_1, l_2` carry the twelve further surfaces `T(l_i, c_m) = V(l_i, c_m, E)` (all identities asserted
over `Z` in `build_16r`): `60` surfaces. The predicted `60 x 60` matrix has exact rank `36` (the `48` old surfaces: `26`), so
the expected span with `R` is `37`, ten more than Wave 3f (the ruled quadric of the brief would add six).

The coupling is a statement about a conic `[T1]`. With `E_w = e_2 + L_1 lam_E`, `e_2 = s_1 m_2 m_3 + s_2 m_1 m_3 + s_3 m_1 m_2`,
it says that `Theta = th1 beta_ka - th3 beta_kc - u0 e_2` lies in the ideal `(L_1, l_4)`: the conic `Theta | {l_4 = 0}` is a pair of
rational lines, `L_1` is one of them, and `l_3`, `ell` are the cofactors. The complete list for `l_4 = b_p`, `m_k = b_(q_k)`:
`544` solutions (`coupling_candidates`), giving `1168` coupling data sets with integral `l_3`, `ell` in general position
(`coupling_data`; the smallest have coefficients at most `2`, for example `p = 2`, `m = (b_1, b_3, b_5)`, signs `(1, 1, -1)`,
`L_1 = y_2 + 2 y_3`, `l_3 = y_1 + y_2 - y_3`, `ell = y_1 - y_3 + y_4`).

Two forced singular loci found on the way `[T1]`.
(i) `mu_1 = 0` (the choice of Wave 3f). All of `l_3, l_4, .., m_k, L_1, ell` vanish at the vertex, so `Q_3 = eps_3 Q` modulo the
square of the ideal of the vertex line, `Q` and `Q_3` vanish together at its points with `E = 0`, the rest of `F` lies in that
square as well, and every member is singular there (verified exactly in check `S9`). With `mu_1 != 0` the three quadrics
are `E`, `E + alpha l_1 l_2`, `eps_3 E - mu_1 l_1 l_2` on the vertex line and the point is smooth (`mu_1 = eps_3 alpha` keeps the
zeros apart).
(ii) With `mu_1 != 0` most couplings still have `20..24` singular points over the special points at both primes (equal
numbers at `251` and `1009`, so forced); the first `272` coupling data sets in the order of size all fail this way. They
were not analysed one by one `[T3]`.

## 5. Theorem 36: the stored member of `grid16r`, span 36 and 37 with `R`

Coupling number `312` of the list (second line), with `alpha = 1`, `sigma_1 = -1`: `l_4 = b_5`, `(m_1, m_2, m_3) = (b_1, b_2, b_3)`,
`(l_5, l_6) = (b_4, b_6)`, signs `s = (-1, -1, -1)`, `(k_a, k_b, k_c) = (1, 3, 2)` in the numbering of Theorem 34, `th1 = 1`,
`th3 = -1`, `u0 = -1`; the conic is the pair of lines `y_4` and `L_1 = 29 y_1 + 12 y_2 + 18 y_3 - 6 y_4`; `l_3 = 26 y_1 + 12 y_2 + 16 y_3 + y_4`,
`ell = -y_1 - 14 y_4`; `c_2 = kappa = 1`, `c' = -1`, `eps_3 = -1`, `tau = (-1, -1, -1)`, effective scalings `(-1, 1, -1)`,
`mu_1 = -1`, `sigma_0 = -1`, `mu_0 = -2`, `b = -1`. The rows `l_1, l_2`, the quadric `Q` and `M_10, M_11` are random with
small coefficients, the rows chosen so that `V(l_1, l_2)` avoids the special points of Section 3(a) for the effective scalings.

| Quantity | `grid16r` (`data/w6_ruledR_construction_Q.json`; `w6_quad_det.py 20270421 _t1 1 4`, attempt `272`) |
| :--- | :--- |
| `F` | `293` monomials, content `1`, largest coefficient `29465855`, `F(P_5) = -1`; `F = w . g + D h` over `Z` |
| exact over `Z` | all identities of `build_16r`; `60 / 60` cofactor identities `F = a P_a + col P_col + Q P_Q` (stored cofactors) |
| modulo `251`, `1009` | smooth (towers `35 s`, `57 s`; odd part `730`); `F` in none of `(u)`, `(w)`, `(M g)`; `D h` not in `(w)`; `h != 0`; all `60` surfaces on `X`; Eisenbud block of `R` of reduced rank `6`, `--eval PASS` |
| surfaces, predicted rank | `60` (`48` of `grid16tt` and `T(l_i, c_m)`, `i = 1, 2`, `m = 1..6`), `36` (exact rank of the `60 x 60` integer matrix; the `48` old ones: `26`) |
| `rank(surfaces)` at both primes | `36` (on `Q`, `Q_2`, `Q_3`: `13` each; on `E`: `10`; `Q + Q_2`: `26`; `E + Q_k`: `23`) |
| `rank(surfaces + R)` in `R(F)_12^{tau = +1}` | **37** |
| line sums zero | `27 / 27` (`6 + 2` rows of six, `3` columns of six, `16` planes of three) |
| residue pairing of the surfaces | `k` times the predicted matrix in all `60 x 60` entries (`k = 3`, `382`) |
| `3 <R', S'>` (the same integers at both primes) | old surfaces as in Wave 3f (`+24, -24` on `Q`; `-30, +30` on `Q_2`; `+6, -6` on `Q_3`; column: `24, -24, -24, -24` / `6, 18, 18, 18` / `-30, 6, 6, 6`); new: `T(l_i, c_m)`: `0, -18, -18, 0, 18, 18` for `m = 1..6`, both rows; every row sums to zero |
| `3 <R', R'>` | `396` at both primes, `R^2 = 282` as in Waves 3b to 3f |
| exact Gram matrix of a maximal independent set with `R` | `37 x 37`, positive definite, determinant `691644745530846399450727064889659656391727513600000` |

Three further smooth members with the same coupling and other signs were produced by the parallel builders and are not
stored in this directory (`alpha = 1, sigma_1 = 1`: largest coefficient `23510724`; `alpha = -1, sigma_1 = 1`: `13930862`;
`alpha = -1, sigma_1 = -1`: `37381260`; all smooth at both primes with the non-Koszul tests passing); their classes were
not computed. The coefficients are large because this coupling has `L_1`, `l_3`, `ell` with coefficients up to `29`; the
`272` smaller coupling data sets were rejected by the modular filter (Section 4(ii)), so a member with small coefficients
is not excluded but was not found `[T3]`.

The class of `R` is, as in Wave 3f, the class of the reduced Eisenbud factorisation of `(w, D)`; with `M_01 = alpha l_1 l_2` the
scheme `V(w, D)` contains planted surfaces, and the part carried by them was not separated `[T3]`.

## 6. What is exact and what is not

Exact over `Z`: Theorem 34 with its elliptic certificate; the constructions and all cofactor identities; the special
points and the general position of the stored designs; the predicted intersection matrices, their ranks, the positive
definite minors and determinants, the ranks of the relations; the coupling statement and the list of couplings; the
vertex singularity for `mu_1 = 0`. Modulo `251` and `1009` only: smoothness (which implies smoothness in characteristic
zero), the Kapustin-Li classes, their ranks, the residue pairing. As in Waves 3b to 3f it is assumed that classes
computed modulo `p` are reductions of the characteristic-zero classes; for the surface classes the independence over `Q`
does not depend on it (exact Gram matrices of geometric intersection numbers, confirmed by the residue pairing in all
entries). The statement about the scalings `(1, 1, 1)` is a computation modulo small primes.

## 7. Files, commands, timings

| File | Contents |
| :--- | :--- |
| `lib/w6quad.py` | Theorem 34 (forms, identity, elliptic and tangency certificates), `g144` (construction, cofactors, special points, general position, predicted matrix, lines), `grid16r` (couplings, construction, predicted matrix) |
| `w6_quad_build.py` | builder `G144`, class pipeline `classes` (Kapustin-Li classes, normal forms, ranks, line sums, residue pairing against the prediction), modular filter over special points |
| `w6_quad_det.py` | builder `R16R` for `grid16r` (loops over the coupling data sets in the order of size) |
| `verify_w6_span_w3g.py` | checks `S1..S10`; receipts `receipts/verify_w6_span_w3g.json`, `_quick.json`, `_full.json` |
| `data/w6_g144_construction_Q*.json`, `data/w6_g144b_construction_Q*.json`, `data/w6_ruledR_construction_Q*.json` | integer constructions, reductions, class files (normal forms of the odd parts, pairings) |
| `logs/w6_g144_build.log`, `logs/w6_g144b_build.log`, `logs/w6_ruledR_build.log`, `logs/w6_*_classes_p*.log` | node logs of the searches and class computations |
| `scratch/w6_ell12_identity_probe.py` | the first check of the identity (main thread) |
| `scratch/w6_g144_predict.py`, `w6_g144_special.py`, `w6_g144_special2.py`, `w6_g144_rows.py`, `w6_g144_probe.py`, `w6_g144_debug.py`, `w6_g144_singlist.py`, `w6_g144_scan.py`, `w6_g144_pairscan.py`, `w6_g144_kappa_scan.py`, `w6_g144_singline.py`, `w6_scan_lib.py` | exploration: predicted ranks, special points, row search, singular point scans, the scalings |
| `scratch/w6_detB_search.py`, `w6_detB_screen.py` | exploration for (B): couplings and their screening |

Verification record: `verify_w6_span_w3g.py --quick` on the node (Linux x86_64, python 3.10): `9 / 9` checks in `9.5 s` (receipt
`receipts/node/verify_w6_span_w3g_quick.json`); on the laptop (Darwin arm64, python 3.12, load about 270 on 16 cores): `9 / 9`
checks, exit `0`, `10.8 s` of CPU time in `92 s` of wall time (`receipts/verify_w6_span_w3g_quick.json`,
`logs/w6_verify_quick_local.log`). Full mode was started on the node (folder `fable_w3g/t2` of the validation workspace, log
`logs/w6_verify_full.log` there): `S1..S8` had passed when this record was closed (`S7` at `p = 53` and `101`), `S9` with the
recomputation of the `544` couplings and `S10` (towers, classes, normal forms and pairings of the three stored constructions
at both primes, compared with the stored files) were still running; `scratch/w6_fetch_full_receipt.sh` copies the receipt
and the log when the run has finished. Planted faults (`S8`): a corrupted coefficient of `F` breaks the cofactor
identity; `V(a_1, c_1, Q_1)` and `V(a_1, b_1, E)` are not on `X` (and `T(a_1, c_1)` is); the prediction with the three classes
cyclically shifted differs from the residue pairing in `5184` entries; one wrong entry (`10` for `-20`) gives exactly `2`
mismatches; a random odd vector raises the rank to `76`, a dependent one leaves it at `75`; a design with two rows through
a special point fails the exact general-position test (`38` failures).
