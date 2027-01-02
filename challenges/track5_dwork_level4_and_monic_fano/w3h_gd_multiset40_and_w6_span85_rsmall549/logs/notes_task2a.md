# Task 2a notes (Wave 3h, Thread 2h): two quadric-factor nodes on the twelve-plane sextic, certified span 85

Worker notes for the main thread; everything below is reproduced by `verify_w6_five_w3h.py` (quick mode about 2 s, full
mode recomputes towers, classes and pairings at both primes). Tags as in the reports: `[T1]` exact (integer or rational
arithmetic, complete finite check), `[T2]` exact modulo a prime, `[T3]` open, `[T4]` heuristic.

## 1. Bottom line

1. **Result.** On a smooth integer `x_5`-even sextic `X = V(F)` in `P(1^5, 2)` with `P_5` off `X`, `156` planted weighted
   complete intersections of type `(1, 1, 2)` have Kapustin-Li classes of rank **`85`** in `R(F)_12^{tau = +1}` (dimension
   `730`) at `p = 251` and `p = 1009`, against `75` for the Wave 3g construction g144 (the `144` old surfaces alone still have
   rank `75` on the new member). The exact predicted intersection matrix of the `156` surfaces has rank `85` with a positive
   definite `85 x 85` minor, and the residue pairing equals `120` times it at `p = 251` and `823` times it at `p = 1009`
   in all `156 x 156` entries. So the certified span is `85 > 75` `[T1]` for the independence over `Q` (exact Gram
   matrix of geometric intersection numbers, confirmed entry by entry by the pairing), `[T2]` for the ranks of the computed
   classes.
2. **Mechanism (Theorem 37).** The cubic `G(u) = prod_k (u - kappa_k beta_k) + kappa prod b` of g144 has, for a
   one-parameter family of scalings `kappa = (2c, -c(c-1), c-1)`, two further quadrics `gamma_1, gamma_3` at which its value
   is a product of five forms: `G(gamma_1) = b_1 b_2 c_6 l_1 Q_1` and `G(gamma_3) = b_1 b_6 c_1 l_3 Q_3`, with `l_1, l_3`
   NEW planes and `Q_1, Q_3` smooth quadrics. Each node plants twelve surfaces `V(a_i, l_n, E - gamma_n)` (type `(1, 1, 2)`)
   and `V(a_i, Q_n, E - gamma_n)` (type `(1, 2, 2)`), the other three factors reproduce old surfaces, and the node relation
   (the sum over the five factors is `2 h^2`) leaves exactly one new column class per node: `15 + 2 = 17` column classes,
   `5 x 17 = 85`.
3. **What did not work, and why.** The brief's lead (a fifth grid quadric with six new planes from a second coset
   structure) is impossible over `Q`: it needs a curve with torsion `Z/2 x Z/12`, which Mazur's theorem excludes (the
   two-torsion discriminant of the Kubert `Z/12` family is `(2t^2 - 2t + 1)(6t^2 - 6t + 1)` times a square, a square only at
   the degenerate `t = 0, 1`). Over `Q(sqrt(-15))`, the field of the other two-torsion points of the Theorem 34 curve, the
   four cosets exist and all six coset identities hold exactly, but a sign obstruction in their normalisations (the pairs
   `(B, C')` and `(C, B')` give sums, not differences) rules out every three- and four-node cubic. For the existing cubic,
   a fifth six-plane node is excluded by a chord argument on the twisted cubic of adjugates (routes through `prod b`) and by
   the independence of eight explicit quartics (routes through `prod c`), and no root of the restricted cubic exists on any
   of the `24` torsion planes or the cone planes. The quadric-factor nodes are what remains, and they are enough.

## 2. Theorem 37 (two quadric-factor nodes) `[T1]`

Notation of `lib/w6quad.py`: `y_1..y_4` four independent linear forms in `x_0..x_4`, `b_1..b_6`, `c_1..c_6` the twelve
planes and `beta_1, beta_2, beta_3` the quadrics of Theorem 34, `prod b - prod c = beta_1 beta_2 beta_3`. The six `b`
planes are dual to the even multiples `(2j) P` of the point `P` of order `12`; a pairing of the six into three pairs has
"one class" if the three secants `B_j B_j'` lie in one divisor class, which happens for exactly three of the fifteen pairings
(indices of `BY`):

| pairing | pairs | class of the secants | member of the pencil |
| :--- | :--- | :--- | :--- |
| 1 | `b_1 b_2, b_3 b_6, b_4 b_5` | `2P` | smooth quadric `Q_{2P}`, one ruling |
| 3 | `b_1 b_6, b_2 b_5, b_3 b_4` | `10P` | the same quadric, the other ruling |
| 2 | `b_1 b_4, b_2 b_3, b_5 b_6` | `6P` | the rational cone (`t = -16`) |

**(a) Relations.** For each of these three pairings (and for no other) the six quadrics `beta_1, beta_2, beta_3, P_1, P_2, P_3`
(`P_k` the products of the paired planes) are linearly dependent, with the unique relation `r . beta + s . P = 0`:
`r = (-1, 1/2, 1/2), s = (-1/2, -1/2, 1)` for pairing 1; `r = (2, -1, -1), s = (-2, 1, 1)` for pairing 3;
`r = (-1/4, 5/4, -1), s = (-5/4, 1/4, 1)` for pairing 2; in all three cases `r_1 r_2 r_3 + s_1 s_2 s_3 = 0`.

**(b) Nodes.** For a rational `c` not in `{0, 1}` put
`kappa = (2c, -c(c-1), c-1)`, `nu^(1) = (c, c(c-1), 2(c-1))`, `nu^(3) = (-2c, c(c-1), 1-c)`,
`gamma_1 = kappa_1 beta_1 + nu^(1)_1 b_1 b_2`, `gamma_3 = kappa_1 beta_1 + nu^(3)_1 b_1 b_6`. Then for `n = 1, 3`:
`nu^(n)_1 nu^(n)_2 nu^(n)_3 = - kappa_1 kappa_2 kappa_3`; with `q_n = kappa_1 beta_1 + nu_1 P_1 - kappa_2 beta_2 - nu_2 P_2`
the third difference `kappa_1 beta_1 + nu_1 P_1 - kappa_3 beta_3 - nu_3 P_3` equals `q_n / c`, and
`G(gamma_n) = nu_1 P_1 q_n (q_n / c + nu_3 P_3 + nu_2 P_2 / c)`.

**(c) The plane pairs.** `q_1 = c c_6 l_1` with `l_1 = y_1 + y_2 + (1 - c) y_3`, and `q_3 = - c c_1 l_3` with
`l_3 = (3c - 3) y_1 + (c + 1) y_2 + (c - 5) y_3 + (4 - 2c) y_4`. Hence `G(gamma_1) = b_1 b_2 c_6 l_1 Q_1` and
`G(gamma_3) = b_1 b_6 c_1 l_3 Q_3`, where `Q_n` is the primitive integer multiple of `q_n / c + nu_3 P_3 + nu_2 P_2 / c`
(`10` and `8` terms, determinants `81/16` in the frame: smooth quadrics). Moreover `gamma_1 = kappa_1 beta_1` modulo
`b_1` and modulo `b_2`, `gamma_1 = 0` modulo `c_6` (and `gamma_3 = kappa_1 beta_1` modulo `b_1, b_6`, `gamma_3 = 0` modulo
`c_1`), so the surfaces `V(a_i, b_1, E - gamma_1)`, `V(a_i, b_2, E - gamma_1)`, `V(a_i, c_6, E - gamma_1)` are the old
`S_1(a_i, b_1)`, `S_1(a_i, b_2)`, `T(a_i, c_6)`, and the new surfaces of the node are
`N_n(a_i) = V(a_i, l_n, E - gamma_n)` (type `(1, 1, 2)`) and `M_n(a_i) = V(a_i, Q_n, E - gamma_n)` (type `(1, 2, 2)`).
`l_1, l_3` are none of the twelve planes.

**Proof.** (a) is a rank computation of `6 x 10` rational matrices (all fifteen pairings; `verify` check V1). (b) and (c)
are polynomial identities in `y_1..y_4` with coefficients in `Q(c)`, checked exactly for the construction's `c = 1/2` and
for `c = 3, -2, -1/2, 5` by `lib/w6five.node_forms` (they were found with `c` symbolic; the identities are linear in the
relation, so (a) implies them: with `kappa = (r_1/(1-c), -r_2, r_3/c)` and `nu = (s_1/(1-c), -s_2, s_3/c)` the two
differences are both multiples of `q`, and `nu_1 nu_2 nu_3 = - kappa_1 kappa_2 kappa_3` is `r_1 r_2 r_3 + s_1 s_2 s_3 = 0`;
then `G(gamma) - kappa prod b = prod_k (gamma - kappa_k beta_k) = nu_1 P_1 (q + nu_2 P_2)(q/c + nu_3 P_3)` and the
`P_1 P_2 P_3` term cancels against `kappa prod b`). The statements about old surfaces are the congruences `gamma = root`
modulo the plane, checked exactly. QED.

**Degenerations.** `c = -1` gives `kappa` proportional to `(1, 1, 1)`: all three pairings are nodes at once, and this is
exactly the scaling that Wave 3g found singular for every design. `c = 2` gives `kappa_1 beta_1 = kappa_3 beta_3` on the
whole line `V(b_1, b_4)` (two of the grid quadrics coincide over a plane of `P^4`: singular), the two new planes coincide,
and the cubic restricted to that plane splits completely; the predicted Gram matrix of the old `144` surfaces then has rank
`90` instead of `75`, an artefact of the degenerate intersection numbers. Both are excluded; `c = 1/2`, `kappa = (4, 1, -2)`,
`nu^(1) = (2, -1, -4)`, `nu^(3) = (-4, -1, 2)`, `l_1 = (2, 2, 1, 0)`, `l_3 = (1, -1, 3, -2)` is used (all data integral,
no coincidence of any two `kappa_k beta_k` on any line `V(b_j, b_j')`).

**Geometry of the new planes `[T1]`.** In the dual space the points `L_1(c) = (1 : 1 : 1-c : 0)` and
`L_3(c) = (3c-3 : c+1 : c-5 : 4-2c)` move on two lines; the first passes through the point `C_3` of the curve (at
`c = infinity`) and meets `C` nowhere else, the second through `C_4`; both meet the cone secant `B_1 B_4` exactly at `c = 2`
(the degeneration). Neither `Q_1` nor `Q_3` lies in the four-dimensional span of the adjugates of the pencil.

## 3. Why one new column class per node `[T1]`

For a node `gamma` with `G(gamma) = f_1 ... f_k`, `X` meets `V(a_i, E - gamma)` in the `k` surfaces `V(a_i, f_l, E - gamma)`,
so their classes sum to `2 h^2`; the surfaces on old planes are old surfaces; hence a node adds (number of new factors)
minus one column classes: `l_n` and `Q_n` are new, so one class per node, carried by the six `N_n(a_i)` (the `M_n(a_i)` are
determined). The predicted `156 x 156` intersection matrix (rules of Wave 3f and 3g: same quadric `34 / -6 / 2`, different
quadrics `-16 / 4 / 0` according to the number of shared forms, where two columns `(l, gamma)`, `(l', gamma')` are "on the
same quadric" iff `gamma - gamma'` vanishes on `V(l, l')`, tested exactly) has rank `85 = 75 + 5 + 5`; with one node only the
rank is `80`. The relations among the `156` surfaces (rows of six, columns of six, planes of three) have rank `71 = 156 - 85`.

## 4. The construction and the numbers

`F = c_a prod a_i + G(E)` with `Y = (x_1, x_2, x_3, x_4)`, rows `a_i` with coefficients in `[-3, 3]` chosen pairwise
compatible with the `80` special points of this `kappa` (the filter of Wave 3g), `E = x_5^2 + q_E` with `q_E` in `[-2, 2]`,
`c_a = 1`, `kappa = (4, 1, -2)` (so `F = prod a + (-8) prod b + Q_1 Q_2 Q_3`, `Q_k = E - kappa_k beta_k`). Builder seed
`20270502`, design seed `29831926`, attempt `5` (five designs rejected by the modular special point filter), `292`
monomials, content `1`, largest coefficient `1650`, `F(P_5) = 1`, even in `x_5`, general position of all `14` column planes
with the rows (every quadruple independent), smooth modulo `251` and `1009` (towers `426 / 1751 / 426 / 1 / 0`, odd part
`730`). Surfaces: `108 S_k(a_i, b_j)`, `36 T(a_i, c_m)`, `12 N_n(a_i)`, `12 M_n(a_i)`: `168` Koszul blocks, all `168`
cofactor identities exact over `Z` (`P_l = G(gamma)/l`, `P_E = E^2 + E gamma + gamma^2 - sigma_1 (E + gamma) + sigma_2`).

| quantity | `p = 251` | `p = 1009` |
| :--- | :--- | :--- |
| rank of the `144` old surfaces | `75` | `75` |
| rank of the `156` surfaces of type `(1,1,2)` | **`85`** | **`85`** |
| rank of all `168` (with the `(1,2,2)` surfaces) | `85` | `85` |
| old `+ N_1`, old `+ N_3`, `N_1` alone, `N_3` alone | `80, 80, 5, 5` | `80, 80, 5, 5` |
| rank by quadric `E, E_1, E_3, Q_1, Q_2, Q_3` | `25, 10, 10, 25, 25, 25` | the same |
| line sums zero (`24` rows, `12` node rows, `28` columns, `36` planes) | `100 / 100` | `100 / 100` |
| residue pairing on the `156` block | `120 x` predicted, `0` mismatches | `823 x` predicted, `0` mismatches |
| rank of the full `168 x 168` Gram matrix | `85` | `85` |

Exact: predicted matrix rank `85`, greedy independent subset of `85` surfaces (ten of them on `E_1`, `E_3`) with positive
leading principal minors, determinant of the `85 x 85` minor
`61831503118849466182484391963375022046893528019486651082374094538330201176158104743803215552320575073411992678911231840228090461614956538185453142016`.
Controls and planted faults (check V6): a corrupted coefficient of `F` breaks a cofactor identity; a new surface placed on
`E` instead of `E_1`, or with `l_3` instead of `l_1`, breaks its identity; the node relation fails without the `(1,2,2)`
surface at both primes (the `M` surfaces are needed and their classes are right); swapping the node quadrics in the
prediction gives `1296` pairing mismatches; a random vector raises the rank to `86`, a dependent one leaves `85`.

## 5. Dead ends, with the reason `[T1]` unless marked

- **`Z/2 x Z/12` over `Q`.** Not in Mazur's list. Concretely, in the Tate normal form the order-12 condition is the quartic
  `3b^4 - b^3c^2 - 9b^3c + 10b^2c^2 + bc^4 - 5bc^3 + c^6 + c^4 = 0`, parametrised by Kubert's `t`; the quadratic factor of the
  two-division polynomial has discriminant `(t-1)^2 (2t-1)^6 (2t^2-2t+1)^3 (6t^2-6t+1)`, a square only for `t = 0, 1`
  (a search over `|p| <= 120, q < 60` finds nothing else; the curve `w^2 = (u^2+1)(3u^2-1)` has genus one).
- **The four cosets over `Q(sqrt(-15))`.** The Theorem 34 curve has two-division polynomial `(x+15)(4x^2-63x+459)`; with
  `T = ((63 + 15 w)/8, ...)`, `w^2 = -15`, the cosets `B' = T + H`, `C' = P + T + H` are Galois stable (since `T + 6P` is the
  conjugate of `T`), their plane products are rational sextics, and all six coset identities hold exactly (`(B, C)` and
  `(B', C')` with the same `beta_k`; `(B, C')` and `(C, B')` with a second triple `beta'_k`, one rational and two conjugate;
  `(B, B')` and `(C, C')` with two conjugate smooth quadrics and the two conjugate cone planes `v_0 v_1`). But with `Pi_B - Pi_C`
  and `Pi_B - Pi_B'` products, the products of the pairs `(B, C')` and `(C, B')` are `Pi_B + Pi_C'` and `Pi_C + Pi_B'`
  (sums), so no normalisation makes all six differences products: every three of the four cosets contain a bad pair, and a
  cubic with three or four six-plane nodes on these cosets does not exist.
- **A fifth six-plane node for the g144 cubic.** Through `G(gamma) - kappa prod b = prod (gamma - kappa_k beta_k)`: the
  three factors would have to be the three quadric factors of a coset product, which puts `gamma` on two chords of the
  twisted cubic of adjugates with four distinct end points; chords of a twisted cubic do not meet. Through
  `G(gamma) - G(0) = gamma W(gamma)`: `gamma` must be one quadric factor and `W(gamma) = gamma^2 - sigma_1 gamma + sigma_2`
  the product of the other two; in all four cases (`gamma = beta'_2`, `beta'_1`, `v_0 v_1`, `beta''_1`) the eight quartics
  `gamma^2, gamma beta_k, beta_k beta_l, other` are linearly independent (rank `8`), for every `kappa`. Two triple grids
  are impossible (they would need equal `sigma_1, sigma_2`). `v_0 v_1` is not in the adjugate span (rank `5`).
- **New plane factors from the torsion planes.** A plane `l` carries a root of `G|_l` iff some ordered partition of the six
  `b` lines in `l` into pairs makes `kappa_k beta_k|_l + nu_k (pair_k)` independent of `k`; this linear system (all `90`
  ordered partitions, `kappa` and `nu` unknown) has no solution on any of the six `c'` planes, the six `b'` planes, the two
  irrational cone planes, the rational cone plane or random planes (sanity: on `c_1` it returns the root `0`).
- **Nodes on the `c` side** of this cubic (the analogue of Theorem 37 for the singleton grid) were not examined; by the
  symmetry `[5]` of the configuration they correspond to the nodes of the cubic with the triple grid on `c` `[T3]`.

## 6. Open items `[T3]`

- Further nodes for the same cubic: the mechanism `gamma = kappa_1 beta_1 + nu b_a b_b` (which always makes `b_a b_b` divide
  `G(gamma)`) with the quartic cofactor reducible for special `nu` was only solved through the class pairings; other
  reducibility loci of the cofactor, and nodes of the shape `gamma = kappa_1 beta_1 + nu b_a b_b + (multiple of a plane)`,
  were not searched. The `(1,2,2)` surfaces carry nothing new here, but nodes at which `G(gamma)` has six factors, or the
  degenerate `c = 2` plane with three roots on a smooth member of another family, might.
- Whether `17` column classes is the maximum for cubics of this shape (`G` monic in `u` with the triple grid on `b`).
- Smoothness was decided by the towers modulo `251` and `1009` only; the forced singular points introduced by the new
  nodes (analogues of Wave 3g's special points) were not classified; the design was filtered with the old special points
  and passed both towers at the sixth design.
- The whole construction can be repeated with the residual `R` of Task 2b (the node planes are columns in `y` only, the
  determinantal rows would have to be added as in grid16r); not attempted here.

## 7. Files

| file | contents |
| :--- | :--- |
| `lib/w6five.py` | Theorem 37 (relations, nodes, closed forms, exact assertions), the construction `make_five`, surfaces with cofactors, the general same-quadric rule and predicted Gram matrix, lines, general position, JSON |
| `w6_five_build.py` | `FIVE [seed] [c] [tag]` builder (filters, towers, reductions) and `classes <reduction json>` (blocks, KL classes, ranks, line sums, pairing) |
| `verify_w6_five_w3h.py` | checks V1..V6 (quick) and V7 (full); receipt `receipts/verify_w6_five_w3h.json` (+ `_quick`, `_full`) |
| `data/w6_five_construction_Q.json`, `_p251.json`, `_p1009.json`, `_p251_classes.json`, `_p1009_classes.json` | the integer sextic with all forms, nodes and cofactors; reductions with towers; classes, ranks, pairings |
| `logs/w6_five_build.log`, `logs/w6_five_classes_p*.log`, `logs/w6_five_verify_full.log`, `logs/w6_five_probe_build_*.log` | run logs |
| `scratch/w6five_*.py` | the exploration: torsion search, cosets over `Q(sqrt(-15))`, route tests, plane roots, the pairing relations, closed forms, Gram scans, geometry |

Verifier: `python3 verify_w6_five_w3h.py --quick` (6 checks, `2.2 s`, exit 0, receipt `receipts/verify_w6_five_w3h_quick.json`)
and `python3 verify_w6_five_w3h.py` (adds V7, recomputes towers and classes at both primes: `7 / 7` checks in `338.6 s` on the
laptop, normal forms identical to the stored ones, receipt `receipts/verify_w6_five_w3h_full.json`; the merged
`receipts/verify_w6_five_w3h.json` holds the last run). Hygiene: no em or en dash, no host or login string, none of the listed
words in any file of this task (checked by a scan over `lib/w6five.py`, the two scripts and all `scratch/w6five_*`).
