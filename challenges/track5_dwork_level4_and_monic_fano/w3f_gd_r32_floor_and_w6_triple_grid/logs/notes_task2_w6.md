# Wave 3f Task 2 notes: three-quadric grids on W_6 (worker record)

Scope: Task 2 of the Wave 3f brief (`H3.1` on smooth `x_5`-even sextics `X -> W_6`). Everything here was produced by the
forked Task 2 worker; the main thread reruns the verifier. Tags: `[T1]` exact proof or exact integer certificate,
`[T2]` exact computation over `F_251` and `F_1009`, `[T3]` open, `[T4]` heuristic remark.

## 0. Results in one table

| Construction | file stem (`data/`) | surfaces | rank of the surface classes | with `R` | smooth mod 251, 1009 | `F` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| triple grid `tri108` | `w6_tri108_construction_Q` | `108` | `50` (exact lower and upper bound) | no datum | yes | `290` monomials, content `1`, largest coefficient `3561`, `F(P_5) = 1` |
| ruled grid `quad132` (fourth quadric) | `w6_tri132_construction_Q` | `132` | `65` (exact lower and upper bound) | no datum | yes | `294` monomials, content `1`, largest coefficient `933744`, `F(P_5) = 1` |
| rows and column on three quadrics `grid16tt` | `w6_tri_R_construction_Q` | `48` | `26` | `27` | yes | `294` monomials, content `1`, largest coefficient `26472`, `F(P_5) = -1` |
| rows on three quadrics `grid16t` | `w6_tri_R16_construction_Q` | `40` | `23` | `24` | yes | `296` monomials, content `1`, largest coefficient `11376`, `F(P_5) = 1` |

Records of Wave 3e: `25` without `R` (one quadric, `grid66`) and `18` with `R` (`grid21`). New: `50` and `65` without `R`,
`27` with `R`.
All ranks are ranks of Kapustin-Li classes in `R(F)_12^{tau = +1}` (dimension `730`) at `p = 251` and `p = 1009`, and the
ranks of the surface classes are also proved over `Q` by exact Gram matrices of intersection numbers.

## 1. The three-quadric lemma `[T1]`

Let `F` be `x_5`-even, `a, b` linear forms in `x_0..x_4`, `Q_k = e_k x_5^2 + q_k` even quadrics, and suppose
`F = c Q_1 Q_2 Q_3` modulo `(a, b)` with `c != 0`. Then `X cap V(a, b) = S_1 + S_2 + S_3`, `S_k = V(a, b, Q_k)`: the
linear space `V(a, b)` is a `P^3`, `X` cuts it in a sextic surface, and that surface is the union of three quadric surfaces.
Consequences: (i) `[S_1] + [S_2] + [S_3] = h^2`; (ii) a sextic `F = Phi(x_0..x_4) + c Q_1 Q_2 Q_3` carries three surfaces
over every plane of the threefold `V(Phi)` of `P^4`; (iii) a sextic that carries one grid on two quadrics,
`F = Phi + Q_1 Q_2 H`, carries it on the third quadric `H` as well, because every even quadric has the shape
`e x_5^2 + h`. So "the same grid on two quadrics" is always a triple grid, and the two-quadric statement of the brief is
the statement that the `72` surfaces on `Q_1`, `Q_2` already have rank `50` (`[S_3] = h^2 - [S_1] - [S_2]`).

## 2. The triple grid `tri108`

`F = c_a prod a_i + c_b prod b_j + c_q Q_1 Q_2 Q_3`, six `a_i`, six `b_j`, `e_k = 1`. Then `F(P_5) = c_q`, and the `108`
surfaces `S_k(a_i, b_j) = V(a_i, b_j, Q_k)` lie on `X` with the cofactors `P_a = c_a prod_{i' != i} a_i'`,
`P_b = c_b prod_{j' != j} b_j'`, `P_Q = c_q prod_{k' != k} Q_k'` `[T1]`.

Relations `[T1]`: `18` sums over `j` (fixed `i, k`) and `18` sums over `i` (fixed `j, k`) equal `2 h^2`, `36` sums over
`k` (fixed `i, j`) equal `h^2`. The primitive classes are a tensor on `[6] x [6] x [3]` with zero line sums, so the span
is at most `5 * 5 * 2 = 50`.

Intersection numbers on a smooth member (forms in general position) `[T1 as geometry, confirmed T2 by the residue pairing]`:

| pair | same quadric | different quadrics |
| :--- | :--- | :--- |
| same plane | `S^2 = 34` | `-16` (clean intersection along the elliptic quartic `V(a, b, Q_k, Q_k')`: `0 - 8 - 8 + 0`) |
| one common form | `-6` (common conic) | `4` (the four points of `V(a, b, b', Q_k, Q_k')`) |
| no common form | `2` | `0` |

Checks of consistency: `34 - 16 - 16 = 2 = S . h^2`; `-16 + 5 * 4 = 4 = S . 2 h^2`. With `<S', T'> = S . T - 2/3`:

    6 G = (12 I_6 - 2 J_6) (x) (12 I_6 - 2 J_6) (x) (3 I_3 - J_3),      G^2 = 72 G,      rank G = trace G / 72 = 50.

So `G` is positive semidefinite with the single nonzero eigenvalue `72` of multiplicity `50`: on a smooth member the span
is exactly `50` over `Q` (lower bound from the Gram rank, upper bound from the relations). An explicit independent
subset is `{S_k(a_i, b_j) : i <= 5, j <= 5, k <= 2}`; its `50 x 50` Gram matrix is positive definite with determinant
`237447961718694601807274935502403426190808657331333928559226912768` (`= 3^-50 * 41472^20 * (3/4)^25`).

Smoothness. The base locus of the net is the union of the `108` surfaces. On it the gradient is a combination of
`da_i`, `db_j`, `dQ_k` with coefficients the complementary products, so a singular point needs two vanishing factors in
each of the three slots. Over a node `p = V(a, a', b, b')` of the grid threefold this happens exactly when two quadrics
vanish together on the line joining `p` to `P_5`: `e_k q_k'(p) = e_k' q_k(p)` (exact test, `675` conditions). The same
condition modulo a prime fails with probability about `1/p` each: most random designs are singular modulo `251` at one
of these points (expected number `675 / 251 = 2.7`), which is why the builder filters on it before a tower is run. A scan
of all points of `P(1^5, 2)(F_13)` and `(F_17)` on the stored sextic found `38` and `32` singular points, every one of this
type (two `a`, two `b`, two `Q` vanish): no other mechanism occurs.

Stored member (`w6_tri_build.py Q108 20270301`, attempt `241`, design seed `201698607`): `c_a = c_b = c_q = 1`,
forms with coefficients in `[-3, 3]`, quadrics with coefficients in `[-2, 2]`; rejected before it: `54` designs with a
dependent quadruple of forms, `118` with two quadrics vanishing over a node exactly, `69` with the same modulo a prime;
the first design that passed the filters was smooth at both primes (towers `44 s` and `62 s` on the node).

Machine record `[T2]` (node, `logs/w6_tri108_classes_p251.log`, `_p1009.log`): `dim R(F)_12 = 1751`, `x_5`-odd part `730`;
rank of the `108` classes `50` at both primes; each quadric alone `25`, each pair of quadrics `50`; `72 / 72` line sums
zero; the residue pairing of the `108` classes equals `k` times the predicted integer matrix in all `108 x 108` entries
(`k = 30` at `251`, `k = 83` at `1009`); rank of the pairing on the odd part `730`. Time per prime `152 s` and `198 s`.

## 3. With the non-Koszul residual `R`

Family: `F = w . g + D h`, `w = M^T u`, `D = det M`, `u = (Q, l_1 l_2 l_3, l_4 l_5 l_6)`, `M_12 = 1`, `M_22 = c_2`,
`L_0 = l_4`, grid16 member of `lib/w6grid.py` (`h = b l_1 l_2 l_4`, `n_k = m_k + beta_k L_1`).

### 3.1 The hand derivation of the brief is correct `[T1]`

With `t = 0`, `M_02 = 0`, `s_0 = s_1 = 0`, `lam' = 0`, `M_01 = alpha l_1 l_2`:

    F = c_2 Q Q_D rho + c_2 c' l_4 l_5 l_6 m_1 m_2 m_3 + l_1 l_2 K_4,    K_4 = Q (alpha g_1 - mu_0 Q_D) + l_3 v_1 + b D l_4 + l_4 l_5 l_6 mu,

asserted in exact integer arithmetic for every member (`lib/w6tri.py`, `member16t`). This is `grid16t`: rows `l_1, l_2`
on the three quadrics `Q`, `Q_D = M_00`, `rho`; the column `l_4` with its four extra faces on `Q` only. `40` surfaces,
predicted rank `23` (exact), found `23` and `24` with `R` at both primes.

### 3.2 The column on three quadrics as well: `grid16tt` `[T1]`

Keep `M_02 = 0`, `M_01 = alpha l_1 l_2` (`alpha = +-1`), `t = 0`, and take `lam' = sigma_0 l_4 + sigma_1 L_1`,
`s_0 = c_2 sigma_0`, `s_1 = c_2 sigma_1` (so `lam = 0`), `g_1 = c_2 c' E + c_2 sigma_1 Q - mu_1 l_1 l_2`. Modulo `(a, l_4)`,
`a` in `{l_3, n_1, n_2, n_3}`, one finds `F = Q [Q_D g_0 + l_1 l_2 X]` with `X = alpha g_1 + sigma_1 l_3 L_1`. So the column is
carried by three quadrics as soon as `X` is proportional modulo `l_4` to one of `Q_D`, `g_0`. The coupling used is

    g_0 = kappa (g_1 + alpha sigma_1 l_3 L_1) + l_4 ell        (kappa = +-1, ell linear; i.e. rho = c_2 (g_0 - c_2 sigma_0 Q + mu_0 l_1 l_2)),

with `Q_D = M_00` a free even quadric. With `Q_2 = Q_D + alpha kappa l_1 l_2`, `Q_3 = g_0`, `A = {l_1, l_2, l_3, n_1, n_2, n_3}`,
`B = {l_4, l_5, l_6, m_1, m_2, m_3}`:

    F = Q Q_2 Q_3 + c_2 c' prod B + l_1 l_2 K_4'        (rows l_1, l_2, six columns each),
    F = Q Q_2 Q_3 + c' prod A + l_4 B'                  (column l_4, six rows),
    K_4' = c' l_3 n_1 n_2 n_3 + l_4 Z,   B' = c_2 c' l_5 l_6 m_1 m_2 m_3 + l_1 l_2 Z,   Z = -alpha kappa Q ell + sigma_0 Q l_3 + l_3 rho + l_5 l_6 mu + b D.

`16` planes, `48` surfaces, predicted rank `26` (exact rank of the `48 x 48` integer matrix). The `x_5^2` coefficients of
the three quadrics are `1`, `e(Q_D)`, `kappa c_2 sigma_1`.

Stored member (`w6_tri_build.py Q16TT 20270303`, attempt `0`): smooth at both primes; `F` in none of `(u)`, `(w)`, `(M g)`;
`D h` not in `(w)`; `h != 0`; the reduced Eisenbud factorisation of `(w, D)` has rank `6`, entry degrees `1..5`, and
passes the C++ kernel (`--eval PASS`) at both primes; rank of the `48` surface classes `26`, with `R` `27`; `25 / 25`
line sums zero (`6` rows of six, `3` columns of six, `16` planes of three); pairing equal to `k` times the prediction
(`k = 99`, `444`).

Pairings with `R` (the same integers at both primes), `3 <R', S'>`:

| surface | on `Q` | on `Q_2` | on `Q_3` |
| :--- | :--- | :--- | :--- |
| `S(l_i, l_4..l_6)`, `i = 1, 2` | `+24` | `-30` | `+6` |
| `S(l_i, m_k)` | `-24` | `+30` | `-6` |
| `S(l_3, l_4)` | `+24` | `+6` | `-30` |
| `S(n_k, l_4)` | `-24` | `+18` | `+6` |

Every plane sums to zero, as it must. On `Q` the values are those of the Wave 3e grid16 sextic. `3 <R', R'> = 396`,
`R^2 = 282` (as in Waves 3b to 3e). Exact Gram matrix of `26` independent surfaces and `R`: `27 x 27`, positive
definite, determinant `29089710359286032343951159695769600000`. For `grid16t`: same values on `Q`; on `Q_D`: `-30`, `+30`;
on `rho`: `+6`, `-6`; `24 x 24` Gram determinant `4329914959139011103606986034380800`.

Remark on the scheme `V(w, D)`. With `M_01 = alpha l_1 l_2` it contains the planted surfaces `V(l_i, l_4, Q_D)`, `i = 1, 2`
(there `w_1 = w_2 = 0`, `w_0 = Q Q_D`, `D = L_1 Q_D`). The class computed is the class of the reduced Eisenbud
factorisation of the ideal `(w, D)`; it is independent of the `48` planted classes (rank `27` against `26`), its
self-intersection is `282` and its pairings are the integers above. What part of it is carried by the two planted
components was not separated `[T3]`.

### 3.3 Two subfamilies with forced singular points `[T1]`

(a) `grid21t` (the same specialisation inside grid21: rows `l_1, l_2` on `Q`, `Q_D`, `g_0`, third row `n_3` and the column on
`Q`; `45` surfaces, predicted rank `27`). The three-quadric structure on all six columns needs `lam = 0`, which forces
`lam'` into `(L_0, L_1)`. At the points of `V(Q)` over `p_k = V(L_0, L_1, m_k, m_3)`, `k = 1, 2`, one has `n_3 = nt_k = l_4 = 0`,
`g_0 = s_0 Q`, `g_1 = s_1 Q`, so `Q` and `g_0` vanish together, `K_4` and `grad K_4` vanish, and `grad F = 0`: every member
is singular there. (In Wave 3e the same points were smooth because `G_4(p_k) = l_1 l_2 l_3 lam'(p_k) != 0`.) Verified in
exact arithmetic on two fresh designs (check `Q7`). Without `lam = 0` only the columns `l_4, l_5, l_6` of the two rows are
on three quadrics (`33` surfaces, rank `23`), which is not better than `grid16t`.

(b) First coupling of `grid16tt`: `Q_D = alpha g_1 + sigma_1 l_3 L_1 + l_4 ell` with `rho` free. The two identities of 3.2
hold, but `Q_D = alpha g_1` modulo `(l_3, l_4)`, and on `l_3 = l_4 = 0`

    B' = c_2 c' l_5 l_6 n_1 n_2 n_3 + Q (c_2 l_5 l_6 lam' - l_1 l_2 ell) + Q_D L_1 (b l_1 l_2 - alpha l_5 l_6),

so `B'` vanishes at the four points of `V(l_3, n_k, l_4, Q, Q_D)`, where `grad F = B' grad l_4`: twelve forced singular points.
Found by listing all singular points over `F_13`, `F_17` (`scratch/w6_sing_scan.py`: the type "`l_3, n_k, l_4` and `Q, Q_D, g_1`
vanish" recurs at every prime and design), then proved; the identity is checked exactly on the plane `V(l_3, l_4)` (`Q7`)
and fails for the final coupling. The first member of this version was singular modulo `251` although it passed every
filter on grid points.

## 4. What bounds the span at 50 for product-type constructions, and a ruled fourth quadric

`F = c_a prod a_i + G`: every surface of the shape (row form) x (Weil divisor of the fourfold `V(G)`) lies on `X`, and the
span of such classes is at most `5 * (rank Cl(V(G)) - 1)`. For `G = prod b_j + Q_1 Q_2 Q_3` with general quadrics the
divisors are the `V(b_j, Q_k)`, rank `10` modulo the hyperplane class: `50`. Alternatively, from the threefold side: the
span coming from a threefold `Y = V(Phi)` with isolated singularities through three quadrics is at most `2 * defect(Y)`,
and the grid threefold has defect `25`.

Two negative remarks `[T1]`. (i) Distinct complete grids on distinct quadrics need `Phi_1 - Phi_2` divisible by
`q_1 - q_2`; when that quadric has rank `5` its hyperplane sections are irreducible and the two grids coincide. On a
rank `4` quadric `y_1 y_2 - y_3 y_4` the only freedom is a ruling swap, by
`b(s,t) b(s',t') - b(s,t') b(s',t) = (s' - s)(t' - t)(y_1 y_2 - y_3 y_4)`, `b(s, t) = y_1 - s y_3 - t y_4 + s t y_2`.
(ii) A pencil-type family `G = g(u, v, T)` (all `b_j` in a pencil) is singular at `V(a_i, a_i', u, v, T)`.

A positive design that uses (i) `[T1 for the identities and the predicted rank, T2 for smoothness and the classes]`: the
ruled grid `quad132`. Let `M = [[b_5, b_3], [b_4, b_6]]`, `pi_{v w} = v^T M w` for integer
vectors, `pi_A = pi_{v w}`, `pi_B = pi_{v w'}`, `pi_C = pi_{v' w}`, `pi_D = pi_{v' w'}` for unimodular pairs, so that
`b_5 b_6 - b_3 b_4 = kappa (pi_A pi_D - pi_B pi_C)`, `kappa = +-1`. With an even quadric `E`,

    Q_1 = E - b_1 b_2,    Q_2 = E - b_3 b_4 + kappa pi_B pi_C,    Q_3 = E - b_5 b_6 - kappa pi_B pi_C,    F = c_a prod a_i + prod b_j + Q_1 Q_2 Q_3

is a triple grid, and modulo `E` it is a SECOND grid threefold with the same rows: `F = c_a prod a_i + b_1 b_2 pi_A pi_B pi_C pi_D`.
So `X` contains `24` more surfaces `T_X(a_i) = V(a_i, pi_X, E)` (the columns `b_1, b_2` of the second grid give old surfaces).
On a plane `V(pi_X, b_j)` the quadric `E` agrees with exactly one `Q_k` (`k = 1` for `j = 1, 2`; for `X = B, C`: `k = 2` for
`j = 3, 4` and `k = 3` for `j = 5, 6`; for `X = A, D` the other way round), and `T_X(a_i)` meets `S_k(a_i', b_j)` like a surface
of the same quadric for that `k` and like a surface of another quadric otherwise. The predicted `132 x 132` matrix has
exact rank `65`, with a positive definite `65 x 65` minor (determinant
`2338713397040722418332925958125893380650857488829578679007580192010477004246048833536`, `15` of the `65` surfaces on `E`).
All `132` cofactor identities hold over `Z`. In terms of the fourfold `V(G)`, `G = prod b_j + Q_1 Q_2 Q_3`: the four new
divisors `V(pi_X, E)` add `3` to the rank of its class group (their sum is `2 H - V(b_1, Q_1) - V(b_2, Q_1)`), so the span
is `5 * 13 = 65`. The relations are the `72` of the triple grid, the `4` columns `sum_i T_X(a_i) = 2 h^2` and the `6` rows
`sum_X T_X(a_i) + S_1(a_i, b_1) + S_1(a_i, b_2) = 2 h^2` (`82` lines, rank `67`).

Stored member (`w6_tri_build.py Q132 20270305`, attempt `461`, design seed `120970712`): `c_a = 1`, `v = (1, 2)`,
`v' = (1, 3)`, `w = (2, 1)`, `w' = (1, 1)`, `kappa = 1`; `a`-forms in `[-3, 3]`, `b`-forms and `E` in `[-2, 2]`; the ruling forms
have coefficients up to `23` and `Q_2`, `Q_3` up to `304`, which is why the coefficients of `F` are larger than for
`tri108`. Rejected before it: `169` designs not in general position (or with two quadrics vanishing over a node exactly),
`292` singular over a special point modulo `251` or `1009`; the first design that passed was smooth at both primes
(towers `59 s`, `97 s`). Machine record `[T2]`: rank of the `132` classes `65` at both primes; `82 / 82` line sums zero;
ranks by quadric `25, 25, 25` and `20` on `E`; by pairs `50, 50, 50` and `40` (`E + Q_1`), `45`, `45`; residue pairing equal
to `k` times the predicted matrix in all `132 x 132` entries (`k = 51` at `251`, `k = 854` at `1009`). The first version (`det M = b_5 b_6 + b_3 b_4`) had `Q_3 - Q_2 = b_3 b_4 - b_5 b_6`, which vanishes at sixty
nodes of the grid threefold, so two quadrics vanished together over them and every member had `120` singular points;
the sign change removes this (check `Q7`). Accidental singular points modulo a prime are more frequent than for `tri108`:
besides the `675` node conditions, a ruling form vanishing at a node makes `E` agree with two different `Q_k` on the line
over it. The scan over `F_13` of one member found `49` singular points, all of these accidental types.

Not attempted `[T3, T4]`: a second grid with six new columns (`prod b - prod c = t_1 t_2 t_3` with all `c_m` new would give
`75`); a ruled fourth quadric on the two rows of `grid16tt` (it needs one more quadric identity modulo `l_1 l_2` and would
add up to six classes next to `R`).

## 5. What is exact and what is not

Exact over `Z`: the constructions and all cofactor identities, the three-quadric identities, the eliminations
`Phi_{Q_k}`, general position of the forms, the absence of two quadrics vanishing together over a node, the predicted
intersection matrices with their ranks, the Kronecker identity and `G^2 = 72 G`, the Gram determinants, the two
obstruction statements of 3.3. Modulo `251` and `1009` only: smoothness (which implies smoothness in characteristic zero),
the non-Koszul tests, the Kapustin-Li classes, their ranks, the residue pairing, the pairings with `R` (read off
consistently at the two primes), the kernel evaluation of `R`. As in Waves 3b to 3e it is assumed that classes computed
modulo `p` are reductions of the characteristic-zero classes; for the surface classes the independence over `Q` does not
depend on that assumption (exact Gram matrices of geometric intersection numbers; the intersection numbers themselves
are the geometric ones above and are confirmed by the residue pairing in all entries).

## 6. Files, commands, timings

| File | Contents |
| :--- | :--- |
| `lib/w6tri.py` | constructions (`tri108`, `quad132`, `grid16t`, `grid16tt`, `grid21t`), exact identities, predicted intersection forms, general position and node tests |
| `w6_tri_build.py` | builders (`Q108`, `Q16TT`, `Q16T`, `Q132`), class pipeline (`classes`), modular special-point filter |
| `verify_w6_twoquadric_w3f.py` | checks `Q1..Q10`, `--quick` and full mode; receipts `receipts/verify_w6_twoquadric_w3f.json`, `_quick.json`, `_full.json` |
| `data/w6_tri108_construction_Q*.json`, `data/w6_tri132_construction_Q*.json`, `data/w6_tri_R_construction_Q*.json`, `data/w6_tri_R16_construction_Q*.json` | integer constructions, reductions modulo `251`, `1009`, class files (normal forms of the odd parts, pairings) |
| `logs/w6_q108_build.log`, `logs/w6_q132_build.log`, `logs/w6_q16tt_build.log`, `logs/w6_q16t_build.log`, `logs/w6_tri*_classes_p*.log` | node logs of the searches and class computations |
| `scratch/w6_tri_identities.py`, `scratch/w6_16tt_check.py`, `scratch/w6_quad_check.py`, `scratch/w6_det_singular_points.py`, `scratch/w6_sing_scan.py`, `scratch/w6_push_t2.sh` | exploration scripts (identities, predicted ranks, singular point scans over small fields), the push script for the node |

Verification record. `verify_w6_twoquadric_w3f.py --quick`: `10 / 10` checks (`Q1..Q5`, two `Q6`, `Q7`, `Q8`, `Q10`), `5 s` of
CPU time; wall `10.3 s` on the node at load `100`, `13.7 s` and `57 s` on the laptop at load `210` (receipt
`receipts/verify_w6_twoquadric_w3f_quick.json`). Full mode on the node (folder `fable_w3f_t2/final` of the validation
workspace, copy of this directory): `11 / 11` checks in `2584 s` at load `100..155`; `Q9` recomputes for all four
constructions at both primes the smoothness tower, the Kapustin-Li classes, the normal forms (equal to the stored ones),
the ranks (`50`, `65`, `26 + 1`, `23 + 1`), the residue pairing (equal to the stored one, rank `730` on the odd part) and the
kernel evaluation of `R` (`PASS`); receipt `receipts/verify_w6_twoquadric_w3f_full.json`, log `logs/w6_verify_full_final.log`.
An earlier full run on the first three constructions passed in `1862 s`. Planted faults (`Q8`): a corrupted coefficient
of `F` (identity fails, `6 / 6` tested planes leave the threefold); `V(a_1, b_1, Q_1 + x_0^2)` is not on `X`; the prediction
with `-6` in place of `-16` does not match the pairing; a design with `b_6 = a_1 + b_1` has `9` dependent quadruples; a
random odd vector raises the rank to `51`, a dependent vector leaves it at `50`.

Node timings (shared node at load `60..105`): tower `36..94 s` per prime; classes of `108` blocks `60 s`, normal forms
`40..60 s`, pairing `50..80 s`; full class run `152..255 s` per prime and construction.
