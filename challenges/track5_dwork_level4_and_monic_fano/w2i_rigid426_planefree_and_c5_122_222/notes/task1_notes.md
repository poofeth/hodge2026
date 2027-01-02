# Task 1 notes: why the Wave 2h schedule stalls at `e_proj = 7`, and a schedule that does not

Thread `w2i_t5i`, Task 1 (`H4.1` / `H3`). All surfaces are split `(1,1,2)` quadric surfaces `S_i = Lambda_i cap V(q_i)`
over `F_13`, with `Lambda_i` a `P^3`. Tags: `[T1]` exact proof or exact finite-field computation, `[T2]` computational
with controls, `[T3]` open boundary, `[T4]` roadmap.

## 1. Bookkeeping

For a configuration `Z` of `n` surfaces with `L` shared ruling lines and `P` transversal incidence points, put
`h = h_Z` (conditions on sextics), `nb` (rank of `S_6 -> (+)_i (S/(L1,L2,q,Q1,Q2,G4))_6` at a member `F` of `(I_Z)_6`)
and `E = h - 35 - nb`. With independent incidences a surface with `l` lines to earlier surfaces and `p` points changes
`(h, nb, E)` by `(49 - 7 l - p, 32 - l, 17 - 6 l - p)`. The target `h = 461`, `nb = 426`, `E = 0` forces `n = 14`,
`L = 22`, `P = 71`.

`[T1]` Meaning of `E` at intermediate steps. `ker` of the joint map contains `(I_Z)_6 + J_6`, and
`dim ker / ((I_Z)_6 + J_6) = E + dim Stab(Z)`. So `E` is the dimension of the Zariski tangent space to the joint Hodge
locus modulo `PGL_6`, minus the stabilizer. A step is accepted only if the exact recomputed `(dh, dnb, dE)` equals the
independent value above.

## 2. Quadrics through a configuration: the `a_i` rule `[T1]`

`Q` lies in `(I_Z)_2` iff `Q|Lambda_i = a_i q_i` for every `i`. Hence:

1. If `S_i`, `S_j` do not share a line and `Lambda_i cap Lambda_j = n_ij` is a line on which `q_i|n_ij` and `q_j|n_ij`
   are not proportional (the two surfaces have at most one common point on `n_ij`), then `a_i = a_j = 0`.
2. If they share a line (`Lambda_i cap Lambda_j` is the shared line), no condition links `a_i` and `a_j`.
3. The quadrics with all `a_i = 0` are the quadrics through every `Lambda_i`. For two `P^3`s meeting in a line this is
   the 4-dimensional span of the products `l_i l_j` of their equations; a third `P^3` spanned by a line of each kills it.

Consequences, all confirmed by `src/explore_early.cpp` (exact `dim (I_Z)_2` on random `F_13` realizations):

| schedule | `dim (I_Z)_2` | `E` | explanation |
| --- | --- | --- | --- |
| `F,F` (two free surfaces) | 4 | -1 | `a_1 = a_2 = 0`, the 4 products remain (not 21 - 18 = 3) |
| `F,F,B12` | 1 | 4 | products die on `Lambda_3`, `a_3` free (bridge adjacent to both) |
| `F,F,L1` (option (a) of the brief) | 0 | 10 | products die on `Lambda_3`, `a_3 = 0` from the pair `(2,3)`, but 11 free parameters remain |
| `F,L1` | 6 | -7 | shared line: `21 - 15` |
| `F,L1,B12` | 3 | -2 | triangle of shared lines, three free `a_i`, no products |
| `F,L1,B12,B12` | 1 | 3 | two bridges between the same pair, see section 3 |
| `F,L1,L2` | 1 | 4 | |
| `F,L1,B12,P23:1,P14:2` | 0 | 5 | used here |

`Pab:k` is a bridge through rulings of `S_a`, `S_b` and `k` designed points on distinct surfaces.

## 3. Closed bridges between two line-sharing surfaces are forced `[T1]`

Let `S_1`, `S_2` share the line `l_12 = Lambda_1 cap Lambda_2`. Choose coordinates `z = (x_0, x_1)` on `l_12`,
`x = (x_2, x_3)`, `y = (x_4, x_5)` with `Lambda_1 = {y = 0}`, `Lambda_2 = {x = 0}`, and write
`q_1 = z^T N_1^T x + x^T C x`, `q_2 = z^T N_2 y + y^T C' y` (`N_1`, `N_2` invertible for smooth surfaces). The rulings
of `S_1` in the family of `l_12` are the graphs `z = Phi(t) x` with `Phi(t) = N_1^{-1}(-C - t J)`, those of `S_2` are
`z = Phi'(t') y` with `Phi'(t') = N_2^{-T}(-C' - t' J)`, `J = [[0,1],[-1,0]]`. The bridge `P^3`
`W(t,t') = {z = Phi(t) x + Phi'(t') y}` has coordinates `(x, y)`, and a bridge quadric through both rulings is
`x^T b y = 0`.

Lemma. Two bridge spaces `W(t,t')`, `W(s,s')` (`t != s`, `t' != s'`) meet in the line `x = R y` with
`R = -rho J K J`, `K = N_1 N_2^{-T}`, `rho = (t' - s')/(s - t)`. A bridge quadric in `W(t,t')` contains that line iff
`b` is proportional to `G = J K^{-T}`, which does not depend on `t, t', s, s'`.

Proof. Subtracting the two graph equations gives `(s - t) N_1^{-1} J x = (t' - s') N_2^{-T} J y`, i.e. `x = R y`.
`x^T b y` vanishes on it iff `R^T b` is antisymmetric, i.e. `b` is proportional to `R^{-T} J = rho^{-1} J K^{-T}`.

Consequences. Every bridge between `S_1` and `S_2` that shares a line with another such bridge is a "G-bridge"; any two
G-bridges share a line. Restricted to `W(t,t')`, `Q = c_1 (q_1 + x^T K C' y) + c_2 (q_2 + x^T C K^{-T} y) + delta x^T G y`
equals `(delta + c_2 t - c_1 det(K) t') x^T G y` (using `K J = det(K) J K^{-T}`), so this net of quadrics contains
`S_1`, `S_2` and every G-bridge. Hence "closer" surfaces (a bridge that also contains the intersection line with an
open bridge) cannot kill `(I_Z)_2` when their line sources share a line: every such early schedule tried
(`F,L1,O12,O12,C12(3),C..(4)` in three variants, 2400 random realizations) ended with `dim (I_Z)_2 = 3`.

## 4. The trap lemma bounds the early excess `[T1]`, `[T2]`

Wave 2h quadric trap: if `Q` contains `Z` and a bridge has two rulings in `Z` and three further points of `Z` with
distinct coordinates in the other factor, the bridge lies on `Q`. So while `(I_Z)_2 != 0` a bridge carries at most two
points that lower `dim (I_Z)_2`, and each such step raises `E` by at least 3. Among the schedules explored the minimum
of `E` at the first configuration with `(I_Z)_2 = 0` is 5 (`F,L1,B12,P23:1,P14:2`), against 10 for the Wave 2h start
(three free surfaces through six points). `[T3]` A proof that 5 is optimal over all incremental schedules is not claimed.

## 5. Dependent incidences and a biased estimator `[T1]`, `[T2]`

`nb` is lower semicontinuous in the member `F` of `(I_Z)_6`. Measured on saved checkpoints `[T1]`: about 85 percent of
random `F_13` members are singular at a grid point of `Z` (a rational point of a shared line is singular after only 2
conditions, about 8 percent per line, 22 lines), and the nonsingular ones give several ranks (300 to 303 on an `n = 10`
node). So the first search levels, which used one random `F_13` member per evaluation, over-reported dependence (about
85 to 90 percent of exact 5-point bridges looked dependent). The builder now evaluates `nb` at a random member over
`F_{13^3}` (`F = v_0 + t v_1 + t^2 v_2`), where the same degeneracy has probability `1/2197`.

Re-measured with the `F_{13^3}` evaluation on one level resumed from the `n = 9` checkpoint (750 moves,
`data/task1_evidence/dependency_remeasure_n9.log`) `[T2]`:

| move | independent | dependent | no evaluation failed |
| --- | --- | --- | --- |
| bridge, 5 points (exact) | 197 | 133 (`dnb = 29`: 126, `dnb = 28`: 7) | yes |
| bridge, 6 points (lowers `E` by 1) | 100 | 262 | yes |
| bridge, 7 points | 2 | 46 | yes |
| bridge, 8 points | 0 | 10 | yes |

So about 40 percent of exactly determined bridges are genuinely dependent. An earlier diagnostic, run with the
single-member estimator (so its dependent sample may contain false positives), found the deficit for every hit pattern
(five single points on five distinct surfaces included) and `(I_sub)_2 = 0` for the sub-configuration of the line
sources and hit surfaces in every sampled case, so it does not look like a local quadric trap `[T2]`. A natural reading is the
search bias suspected in Wave 2h (solution curves in the ruling-position plane have about 13 times more `F_13`-points
than isolated solutions), but it is not proved `[T3]`.

## 6. Smoothness of the unique sextic `[T2]`

At the last step `F` is unique, so nothing can be averaged: about 95 percent of last-step candidates have a sextic
singular at a grid point of `Z` (233 of 245 in seed 3, 1823 of 1941 in the seed-41 resume). Of 10 seed-41 finals with
`nb = 426`, 6 had a rational singular point and all 4 others satisfied `R(F)_25 = 0`.
