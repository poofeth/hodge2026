# Wave 3e Thread 3: the pencil from rank 323 to 404, the d_K = 4 cliff, an LLL integer sextic for five (1,2,2) atoms, and the Pfaffian surface atom

Thread: `w3e_t3_opus56_ann_pencil_rank418_cliff_lll_5x122_and_pfaffian5x5`, `Claude Opus 5.6`, date
`2027-01-02`. Fields: `F_251` for the multi atom work; `Q` for the lift, with reductions at the
`16` bit primes `65521, 65519, 65497`, an independent check at `65479`, and `31` bit primes for the
lattice and the exact solves. Campaign: Rational Hodge Conjecture on degree `6` hypersurfaces in
`P^5`. Hypotheses addressed: `H4.2`, `H3.2`. Pure projective hypersurface geometry in `P^5`.

Seed: `w3d_t3_opus56_planes16_blind304_ciplusres_minrank_and_nonci_ladder`, whose annihilator-ideal
pencil, C++20 tower and acceptance kernel are copied into `./src/` and `./scripts/` and extended here.

Verifier: `verify_wave3e_multiatom_and_qlift.py`, self contained, compiles `src/hlab.cpp` and
`src/blind_mf_eval_kernel.cpp` on demand into `.build_cache/` with `-O3 -std=c++20 -pthread`.
`--quick` (default) runs `20` checks, exact recomputation from the recorded data plus four planted
fault controls, in `21 s` to `57 s` over three runs at this load (`57.3 s` on the last). `--full` adds
`9` checks that re-run every blind cascade, the lattice reduction and the lift from the blind inputs
on fresh scratch paths, so no cached intermediate is reused: **`29 / 29` checks in `3627.5 s`**, with
`980 s` for the five blind cascades, `384 s` for the degree 1 tensor, `506 s` for the cliff probe,
`754 s` for the exact lift and less for each of the rest. Exit code `0` in both modes. Per check
verdicts are in `receipts/verify_quick_last_run.json` and `receipts/verify_full_last_run.json`, and
the summary receipt is `receipts/wave3e_multiatom_and_qlift_receipt.json`.

All runs were on the local macOS host at load average `60` to `115` on `16` cores, so every wall
clock figure is an upper bound.

Tags. `[T1]` is an exact computational claim re-derived by the verifier. `[T2]` is a method level
control or a measured limitation of a method. `[T3]` is a measured boundary: an item that did not
close, with its exact scope. `[T4]` is an interpretation or a conjecture that is not proved here.

---

## 1. Headline

1. **Blind recovery at rank `323, 342, 361` (`[T1]`).** The pencil, run on `(F, P_target)` alone,
   returns `dim N' = 17, 18, 19`, blocks of dimension `19` only, and the kernel returns `PASS` with
   **`total_rank 68, 72, 76`**, `c_scale 1` and `r12_mismatches 0`; `17/17`, `18/18`, `19/19` atom
   ideals match the planted ones under a bijection. Each run takes under `5` minutes.

2. **`k = 20` and `k = 21` built and solved blind at rank `380` and `399` (`[T1]`).** The bilinear
   two node solve is extended to planes meeting `7` earlier planes (a scan of `P^2(F_p)` for the
   second node) and `8` earlier planes (the first node also runs over a line). `inc20_bilin` has
   `m = 112`, `inc21_bilin8` has `m = 133`; both have codimension exactly `28 k - m`, smooth `X`,
   and measured Hessian rank exactly `19 k`. Both are solved blind: kernel `PASS`, **`total_rank 80`
   and `84`**, `c_scale 1`, `0` mismatches, `20/20` and `21/21` ideals matched. At `k = 21` the
   first random class merged two atoms (two weight ratios collided in `F_251`); a common refinement
   over three random classes of `N'` separates them, and is now part of the cascade.

3. **`k = 22` at rank `418` is out of reach of any plane by plane construction, and the reason is
   exact (`[T1]`, `[T3]`).** A plane has nine moduli, so a plane built from prescribed incidences
   meets at most nine earlier planes, and `sum_{i < k} min(i, 9) = 9 k - 45 = 153` at `k = 22`,
   below the `155` that `28 k - m <= 461` requires. Planes of one ruling family of a smooth quadric
   meet pairwise for free and supply the missing incidences, but they carry a dependency that this
   thread measured exactly: on `s` of them the node conditions have rank **`min(C(s, 2), 6 s - 20)`**,
   on two different quadrics and sextics, for every `s` from `6` to `13` on one and `6` to `12` on
   the other. The resulting `k = 22` fixtures sit at measured rank **`398`** and **`404`**, exactly
   as that law predicts.

4. **A second blind mechanism solves both `k = 22` fixtures (`[T1]`).** There the atom blocks meet
   the rank deficiency, so the pencil split does not exist (the probe finds no eigenvalue in `F_p`).
   `N'` is still exactly `22` dimensional. A plane class is the only kind of element of `N'` killed
   by linear forms, `l Q = 0` in `R_13` can be read off `H_Q` alone, and restricting `l` to a random
   four dimensional subspace of `S_1` turns the kernel into a rank `22` tensor that Jennrich's
   simultaneous diagonalization splits. Both fixtures: filter kernel of dimension exactly `22` out
   of `88` unknowns, kernel `PASS`, **`total_rank 88`**, `c_scale 1`, `0` mismatches, `22/22` ideals.

5. **The phase transition law, measured with equality (`[T1]`).** On every kernel of this thread
   the rank of `K_j R_6` after `j` generic elements of `Ann(P)_6` is exactly
   **`426, 851, 1275, 1698`** for `j = 1, 2, 3, 4`, the count `426 j - C(j, 2)`, and saturates at
   `1751 - k` at `j = 5`. So `dim N' > k` is forced exactly when `d_K <= 4`, that is
   `rank(H_P) >= 422`, and for `d_K >= 5` nothing beyond the count intervenes. Probed on
   `inc20_bilin`: with `j = 5` generators `dim N' = 20` and the pencil splits; with `j = 4`,
   **`dim N' = 53`** exactly, the plain pencil fails on every try, and the degree 1 filter still
   recovers all `20` atoms (`PASS`, `total_rank 80`); with `j = 3`, **`dim N' = 476`** exactly, and
   the products `w Q` it tests fill at most `948` dimensions of `R_13`, so its `1904` unknowns leave a
   kernel of at least `956`; the measured kernel is exactly `956`, and the filter is swamped.

6. **LLL gives a smooth integral sextic with five rational `(1,2,2)` atoms and `35` bit
   coefficients (`[T1]`).** The reduced row echelon basis of `C_6` has `682` bit heights and needs a
   `1364` bit CRT modulus (Wave 3d tried `80` bits). Clearing denominators row by row spans a
   sublattice of enormous index, so LLL on it cannot shorten anything; the saturated lattice
   `C_6 cap Z^462` is computed as the dual of the module spanned by the unit vectors and the
   non pivot columns, by a Hermite reduction modulo the common denominator. LLL then returns `16`
   vectors with entries at most `286`, which span the singular product part, and `21` with entries
   near `2 x 10^10`. The first of those is smooth modulo `251` and `65521`, so smooth over `Q`:
   `F` has `459` terms and largest coefficient `17851287112`.

7. **Blind exact `Q` lift on that fixture (`[T1]`).** At each of the three `16` bit primes the
   pencil returns `dim N' = 5` and five blocks of `54`. Each atom is labelled by its normalized linear form, which reconstructs as a
   rational vector at one prime by itself, so the labels match across primes with no pivot sort; the
   quadrics are lifted by CRT and agree with an independent fourth prime. Then everything is exact over
   `Q`: **`A B = B A = F I_4`** for all five blocks, the weights come back as the planted integers
   **`(2, -3, 5, -7, 4)`** under the recovered correspondence, `sum_a w_a (-J_a) = P_target` holds as a
   polynomial identity, and the kernel accepts the reductions at `251` and `1009` with `PASS`,
   `total_rank 20`, `c_scale 1`, `0` mismatches.

8. **The `5 x 5` skew Pfaffian surface atom (`[T1]`).** For a linear `5 x 5` skew matrix `M` the
   quintic del Pezzo `Z = V(Pf_4(M))` lies on a smooth `X`, and bordering `M` by the multipliers of
   `F = sum v_i Pf_i` gives a `6 x 6` skew `N` with `Pf(N) = F` and **`N N^# = N^# N = F I_6`**,
   entries in degrees `1, 2, 4, 5`. Measured **`(codim I_{Z,6}, rank H_{P_Z}) = (106, 71)`**, ratio
   `0.6698`, just below the plane (`0.6786`) and second only to it among all atoms measured in the
   campaign.
   With a disjoint plane on the same `X` the ranks add (`71 + 19 = 90`) and the blind pencil returns
   blocks `[71, 19]`, recovers the skew matrix from the five quadrics of the first block by one
   linear solve, and the kernel returns `PASS`, **`total_rank 10`**, `c_scale 1`, `0` mismatches.
   Nine graded Pfaffian patterns were also measured; all are lower, between `0.3324` and `0.6089`.

9. **A correction to the closed form used since Wave 3c (`[T1]`).** The contribution of a Koszul
   atom is the degree `6` coefficient of the Hilbert series of the six generator complete
   intersection `(u, g)`. The formula `H_Z(6) - sum_i H_Z(d_i)` misses the Koszul relations among
   the residual generators when `d_i + d_j >= 6`, so three entries of the Wave 3c table were low:
   `(3,3,3)` is `141`, not `138`; `(2,2,4)` is `92`, not `90`; `(1,1,5)` is `19`, not `17`, and
   the measured Hessian ranks of one atom of each profile are exactly `141`, `92`, `19`. The plane
   stays the maximum and no conclusion changes.

---

## 2. Task 1.1: rank `323, 342, 361` solved blind

The cascade is the Wave 3d one: `K = Ann(P)_6` from the Hessian, `N'` as the degree `12` inverse
system of the ideal `K` generates (C++20 mode `hlab ann12`), `T = H_P^{-1} H_Q` on `A_6 = R_6 / K`
for random `Q` in `N'`, the atom ideals from `Ann(P_a)_d` read off each block, and the Koszul
factorization of `F` as the only acceptance test for a generator triple. Two changes are new here.
The Kapustin-Li class of every recovered block is computed by one call of a new mode `hlab klmany`,
which builds the degree `12` Jacobian reducer once; it reproduces the kernel's canonical normal form
exactly (checked against the recorded classes) and replaces `k` separate kernel processes of about
`45 s` each. And the blocks are refined over three random classes, described in section 3.

| Fixture | `k` | `m` | `rank(H_P)` | `d_K` | `dim N'` | blocks | kernel | ideals | wall |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- | :--- | ---: |
| `inc17_cycle` | `17` | `17` | `323` | `103` | `17` | `19` x 17 | `PASS`, `total_rank 68`, `c_scale 1`, `0` | `17/17` | `267 s` |
| `inc18_hub3` | `18` | `48` | `342` | `84` | `18` | `19` x 18 | `PASS`, `total_rank 72`, `c_scale 1`, `0` | `18/18` | `274 s` |
| `inc19_hub6` | `19` | `80` | `361` | `65` | `19` | `19` x 19 | `PASS`, `total_rank 76`, `c_scale 1`, `0` | `19/19` | `283 s` |
| `inc20_bilin` | `20` | `112` | `380` | `46` | `20` | `19` x 20 | `PASS`, `total_rank 80`, `c_scale 1`, `0` | `20/20` | `229 s` |
| `inc21_bilin8` | `21` | `133` | `399` | `27` | `21` | `19` x 21 | `PASS`, `total_rank 84`, `c_scale 1`, `0` | `21/21` | `196 s` |

The last column of the kernel entry is `r12_mismatches`. The ideals are compared in degree `6`, as in
Wave 3d, because a planted generating triple is only one of many.

---

## 3. Task 1.1: climbing to `k = 20, 21, 22`

### 3.1 The bilinear two node solve, to `7` and `8` prescribed planes (`[T1]`)

A new plane `span(p1, p2, p3)` with `p1, p2, p3` on three prescribed planes `B_1, B_2, B_3` meets a
further plane `B_j` exactly when `det [p1; p2; p3; B_j] = 0`. With `p1` fixed this is bilinear in the
coordinates `(a, b)` of `p2` and `p3` on their host planes, `a^T M_j b = 0`, so for fixed `a` it is
linear in `b`, and `a` is admissible when the `(d - 3) x 3` matrix with rows `a^T M_j` drops rank.
`scripts/planegeo.plane_meeting` evaluates all its `3 x 3` minors at every point of `P^2(F_p)` at
once, `63253` points in one vectorized pass, and reads `b` off the kernel. That handles `d = 6, 7`.
For `d = 8` the five conditions cut a curve in `(P^2)^3`, so `plane_meeting8` also runs `p1` over the
`p + 1` points of a line of `B_1`, and every candidate is checked to span a plane meeting all eight
prescribed planes in single points (dependent triples, where every determinant vanishes trivially,
are rejected); an admissible plane over `F_p` was found for every one of the `13` spokes that needed
it.

`inc20_bilin` uses six mutually incident hubs and `14` spokes, spoke `j` meeting all six hubs and
spoke `j - 1`, so `m = 15 + 14 x 6 + 13 = 112`. `inc21_bilin8` uses seven hubs and `14` spokes meeting
all seven hubs and the previous spoke, `m = 21 + 7 + 13 x 8 = 132` prescribed, and the recomputed
incidence graph has `133`: over `F_251` two planes meet by accident with probability about `1/p` per
pair, and `inc21_bilin8` has one such pair. No pair meets in a line, there is no triple point, and
a random element of `GL_6(F_p)` is applied at the end.

| Fixture | `k` | `m` | `codim I_{W,6}`, measured | `28 k - m` | `dim C_6` | smooth member | `rank(H_P)` | `19 k` | class rank |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: |
| `inc20_bilin` | `20` | `112` | `448` | `448` | `14` | yes | **`380`** | `380` | `20` |
| `inc21_bilin8` | `21` | `133` | `455` | `455` | `7` | yes | **`399`** | `399` | `21` |

Both constructions reach the maximum a plane by plane build allows for their `d`:
`sum_{i < 20} min(i, 7) = 112` and `sum_{i < 21} min(i, 8) = 132`.

### 3.2 Why `k = 22` needs more than prescribed incidences (`[T1]`)

A plane built from prescribed incidences, each a codimension one condition on its nine moduli, meets
at most nine earlier planes, so a configuration built that way has at most
`sum_{i < k} min(i, 9) = 9 k - 45` prescribed incidences once `k >= 10`:

| `k` | incidences needed, `28 k - 461` | max with `7` per plane | max with `8` | max with `9` |
| ---: | ---: | ---: | ---: | ---: |
| `20` | `99` | `112` | `124` | `135` |
| `21` | `127` | `119` | `132` | `144` |
| `22` | `155` | `126` | `140` | **`153`** |
| `23` | `183` | `133` | `148` | `162` |

So `k = 21` needs planes meeting `8` earlier ones and `k = 22` is out of reach of the method,
whatever solver is used for each plane. The only ways past it are incidences that are not imposed one
plane at a time. Accidental incidences over `F_251` (section 3.1) are an artefact of the small field
and do not exist in characteristic zero.

### 3.3 Planes of one ruling of a quadric, and their dependency (`[T1]`, `[T4]`)

In Pluecker coordinates on `P^5 = P(Lambda^2 F^4)` the Klein quadric is `p01 p23 - p02 p13 + p03 p12`,
and a point `v` of `P^3` gives the alpha plane `A_v = { v ^ w }`. Two alpha planes meet exactly in
`v ^ w`, and three share a point only when their points are collinear, so `s` points of `P^3` in
general position give `s` planes with all `C(s, 2)` incidences and no triple point, with no equation
solved. A plane `Pi` not on the quadric meets it in a conic, which is one ruling of a quadric surface
`S_Pi` of `P^3`, and `Pi` meets `A_v` exactly when `v` lies on `S_Pi`. Nine points fix `S` by one
linear solve, and each ruling of a smooth split `S` spans a plane meeting those nine alpha planes.
`scripts/planegeo.py` implements both; the configurations impose exactly `28 k - m` conditions.

Sub-targets on one sextic locate the cost. The target supported on the first `s` alpha planes has
rank `19 s - (C(s, 2) - r(s))`, where `r(s)` is the rank of the node conditions on the direct sum of
the nine dimensional spaces `Jac(F)_6` restricted to each plane. Measured on both `k = 22` fixtures,
which use different quadrics and different sextics:

| `s` | `6` | `7` | `8` | `9` | `10` | `11` | `12` | `13` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| rank of the `s` alpha plane target | `114` | `133` | `152` | `169` | `185` | `200` | `214` | `227` |
| node condition rank `r(s)`, measured | `15` | `21` | `28` | `34` | `40` | `46` | `52` | `58` |
| `min(C(s, 2), 6 s - 20)` | `15` | `21` | `28` | `34` | `40` | `46` | `52` | `58` |

The ruling planes alone are fully additive (`171 = 19 x 9` and `190 = 19 x 10`). So the alpha plane
block wastes `C(s, 2) - (6 s - 20)` incidences from `s = 9` on. The law holds on both fixtures for all
eight values; why the rank is `6 s - 20` is not derived here (`[T4]`).

| Fixture | alpha planes `s` | ruling planes | `m` | `codim` = `28 k - m` | `dim C_6` | `rank(H_P)` | `418 - (C(s,2) - (6s - 20))` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `inc22_alpha` | `13` | `9` | `159` | `457` | `5` | **`398`** | `398` |
| `inc22b_alpha` | `12` | `10` | `156` | `460` | `2` | **`404`** | `404` |

With `s` alpha planes and `22 - s` planes meeting nine earlier ones, `m = C(s,2) + 9 (22 - s)`, which
reaches `155` only from `s = 12` on, so `404` is the best this family gives at `k = 22`.

Going to `k = 23` with `16` alpha planes and `7` ruling planes fails for a different reason, also
exact: on `H^0(O_Q(6))`, of dimension `336`, the alpha planes impose `28 x 16 - 120 = 328` conditions
and each ruling conic `4` more, `356` in all, so every sextic through the configuration contains the
quadric. Measured: codimension `441` instead of `461`, `dim C_6 = 21`, and all of `C_6` lies in
`q S_4`, so no member is smooth. The pencil ruling planes of a quadric pencil through an elliptic
quartic meet all alpha planes at once but sweep a threefold, and their conditions saturate at `321`
alone and `442` with `13` alpha planes, so they do not help either (`scripts/proto_elliptic_pencil.py`,
a prototype outside the verifier, `[T3]`).

### 3.4 Blind recovery when the ranks do not add (`[T1]`, `[T2]`)

On `inc22_alpha` the pencil returns `dim N' = 22`, equal to the number of planes, but the split fails:
the Krylov probe of `T` finds no root in `F_p` in six tries. The reason is structural. `A_6` is a
subspace of codimension `20` in the direct sum of the `22` atom pieces of dimension `19`, so a generic
such subspace meets no single piece, `T` has no block aligned eigenvector, and its eigenvalues are
no longer the weight ratios. That is a method level limit of the pencil (`[T2]`): it needs rank
additivity as well as `N' = span(P_a)`.

The degree 1 annihilator tensor of `scripts/annfilter.py` needs only the second. For a linear form
`l` and a class `Q`, `l Q = 0` in `R_13` exactly when `H_Q` vanishes on the image of `l S_5` in `R_6`,
because `R_13 x R_11 -> R_24` is perfect and `R_11 = S_5 R_6`. For a plane, `Ann(P_a)_1` is its three
dimensional space of linear forms; a random four dimensional `W` inside `S_1` meets it in a line
`w_a`. The linear system `sum X[t, b] H_{Q_b}(w_t S_5) = 0` over `W (x) N'` has the solutions
`w_a (x) P_a`, and when nothing else is killed its kernel is exactly their span, a rank `k` tensor of
shape `k x 4 x dim N'`. Two random contractions along the `W` mode give `M_1, M_2` with
`M_1 M_2^{-1}` diagonal in the basis of the terms, with eigenvalues `phi_1(w_a) / phi_2(w_a)` in
`F_p`, and repeated eigenvalues are split again recursively. Each term returns a class `P_a`, its
three linear forms come from `H_{P_a}` by the same kind of solve, and the Koszul factorization and
the kernel finish as before. The `107352` equations are compressed by a random projection of their
`R_18` side with enough columns that the compressed system keeps more equations than unknowns, and
every kernel vector is verified on the uncompressed system.

| Fixture | `rank(H_P)` | `dim N'` | unknowns | filter kernel | terms | kernel | ideals | wall |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- | ---: |
| `inc22_alpha` | `398` | `22` | `88` | **`22`** | `22` | `PASS`, `total_rank 88`, `c_scale 1`, `0` | `22/22` | `265 s` |
| `inc22b_alpha` | `404` | `22` | `88` | **`22`** | `22` | `PASS`, `total_rank 88`, `c_scale 1`, `0` | `22/22` | `232 s` |

---

## 4. Task 1.2: the `d_K <= 4` phase transition

### 4.1 The law, measured with equality (`[T1]`)

For any `j` dimensional `K_j` in `R_6`, `K_j R_6` is spanned by `426 j` products with `C(j, 2)`
coincidences `g_i g_k = g_k g_i`, so `dim N'(K_j) >= 1751 - 426 j + C(j, 2)`: at least `1325, 900,
476, 53` for `j = 1, 2, 3, 4`, and no constraint from `j = 5` on, since `2120 > 1751`. A target with
`rank(H_P) = 426 - j` has `d_K = j`, so this is the phase transition law for targets. The mode
`hlab ann12` now reports the rank of the condition system after every generator, which is
`dim(K_j R_6)` for `K_j` spanned by the first `j` generic elements of `Ann(P)_6`:

| Fixture | `k` | `d_K` | ranks after `j = 1, ..., 5` generators | `1751 - k` | `dim N'` |
| :--- | ---: | ---: | :--- | ---: | ---: |
| `inc17_cycle` | `17` | `103` | `426, 851, 1275, 1698, 1734` | `1734` | `17` |
| `inc18_hub3` | `18` | `84` | `426, 851, 1275, 1698, 1733` | `1733` | `18` |
| `inc19_hub6` | `19` | `65` | `426, 851, 1275, 1698, 1732` | `1732` | `19` |
| `inc20_bilin` | `20` | `46` | `426, 851, 1275, 1698, 1731` | `1731` | `20` |
| `inc21_bilin8` | `21` | `27` | `426, 851, 1275, 1698, 1730` | `1730` | `21` |
| `inc22_alpha` | `22` | `28` | `426, 851, 1275, 1698, 1729` | `1729` | `22` |
| `inc22b_alpha` | `22` | `22` | `426, 851, 1275, 1698, 1729` | `1729` | `22` |
| `pfaff_plane` | `2` | `336` | `426, 851, 1275, 1698, 1749` | `1749` | `2` |

`426 j - C(j, 2)` is `426, 851, 1275, 1698` for `j = 1, ..., 4`: equality in every row, and saturation
at the fifth generator in every row. So on these kernels nothing beyond the count intervenes, and the
exact threshold is: **`dim N' = k` for `d_K >= 5` (`rank <= 421`), and `dim N' >= 53 > k` for
`d_K <= 4` (`rank >= 422`).** Whether `K_j R_6` always has the generic dimension is a statement about
syzygies in `R` that is not proved here (`[T4]`); it holds on all `8` fixtures and all `5` values of
`j` measured.

### 4.2 No constructed algebraic target reaches rank `422` (`[T3]`)

The highest ranks built are `399` (additive, `21` planes) and `404` (`22` planes). Section 3 shows
why planes alone stop there with the tools of this thread, and section 6.3 shows that the Pfaffian
atoms, whose codimension grows to `417`, contribute at most `182`. Adding `(1,1,2)` atoms does not
help either: the non additive count `rank <= Sigma contributions` and the budget
`codim <= 461` admit `(19, 2)`, `(14, 5)` and `(2, 12)` mixes of planes and quadric surfaces at ranks
`425, 426, 422`, and they need at least `169`, `176` and `183` incidences. The most a one atom at a
time build gives is `160` and `166` for the first two (a plane meets at most nine earlier atoms, a
quadric surface at most seventeen), and for the third even every pair meeting as often as possible
gives only `181`. So the `d_K <= 4` side was probed on real kernels of larger `d_K`, with the true
target kept throughout.

### 4.3 The cliff, probed on `inc20_bilin` (`[T1]`)

`N'(K_j)` is built from only `j` generic elements of `Ann(P)_6` (the option `max_gens = j`), and the
true `P`, `H_P` and kernel are used for everything else:

| `j` | `dim N'(K_j)` | count bound | plain pencil | degree 1 filter |
| ---: | ---: | ---: | :--- | :--- |
| `5` | `20` | `0` | splits, `19` x 20 | `PASS`, `total_rank 80`, `20/20` |
| `4` | **`53`** | `53` | fails on all four tries: `H_Q` does not kill `Ann(P)_6` for `Q` outside the atom span | **`PASS`, `total_rank 80`, `c_scale 1`, `0` mismatches, `20/20`** |
| `3` | **`476`** | `476` | fails on all four tries | `1904` unknowns; the image lies in a `948` dimensional space, so the kernel is at least `956`; measured **`956`** |

The bound in the last column is met exactly. For `Q` in `N'(K_j)` and `g` in `K_j`,
`g (w Q) = w (g Q) = 0`, so every product `w Q` lies in the annihilator of `K_j R_5` inside `R_13`,
which has dimension `1686 - 246 j` because `K_j R_5` has its expected dimension `246 j` (the Koszul
relations among elements of `K_j` start in degree `12`): `948` at `j = 3`, against `1904` unknowns, and `702` at `j = 4`,
against `212` unknowns, where nothing is forced and the kernel is exactly the `20` planted terms.

Inside `N'(K_4)` the Hessian ranks separate the three kinds of classes: `422` for random classes
(they kill only `K_4`), `380` for random classes of the atom span, and `19` for single atoms. So the
rank filter named in the prompt does identify the atoms, as the rank `19` points of a `53`
dimensional space, but using it directly is a MinRank problem, while the degree 1 filter finds the
same points by linear algebra.

So at `d_K = 4` the pencil does fail as the law says, and the degree 1 filter is a secondary filter
that works inside `N'`: it isolates the `20` atom classes among `53` dimensions, with `212` unknowns.
At `d_K = 3` no linear filter of this kind can work on planes, because a four dimensional `W` is the
smallest that meets every three dimensional `V_a`, and the products `w Q` fill at most `948`
dimensions. What remains there is a MinRank problem for `rank(H_Q) = 19` inside a `476` dimensional space, which was not
attempted (`[T3]`). The cubic Macaulay moment named in the prompt was not implemented; the linear
filter above replaced it at `d_K = 4`.

---

## 5. Task 2.1: LLL on `C_6 cap Z^462` and the blind `Q` lift

### 5.1 The lattice (`[T1]`)

Five integral `(1,2,2)` complete intersections `Z_a = V(l_a, q_a1, q_a2)` with coefficients in
`[-2, 2]` were drawn, pairwise disjoint (checked by the Hilbert function of `I_a + I_b` in degree
`8`). Modulo a `31` bit prime, `C_6` is the null space of the stacked orthogonal complements of the
five `(I_a)_6` and has dimension `37`; its reduced row echelon basis is an invariant of the subspace.

| Step | Measured |
| :--- | :--- |
| height of the rational RREF basis of `C_6` | `682` bits, reconstructed at `44` primes (`1364` bit modulus), accepted after reducing correctly at two fresh primes |
| common denominator of that basis | `670` bits |
| row by row cleared basis, LLL | every vector keeps a `670` bit pivot: a sublattice of enormous index |
| saturation | Hermite reduction modulo the common denominator of the module spanned by `e_i` and the non pivot columns, dual basis `D H^{-T}`, `2 s` |
| LLL on the saturated basis | `44 s` with `sympy` over `ZZ` |
| reduced vectors `1` to `16` | largest entries `73` to `286`; their span is the `16` dimensional product part `Pi S_1 + (Pi / l_b) q_{b,i}`, whose members are singular (three checked) |
| reduced vectors `17` to `37` | largest entries `1.47 x 10^10` to `3.16 x 10^10` |
| first non product vector | smooth modulo `251` and modulo `65521`, hence smooth over `Q` |
| `F` | `459` terms, largest coefficient `17851287112`, **`35` bits** |
| `P_target = - sum_a w_a J_a`, `w = (2, -3, 5, -7, 4)` | exact integral degree `12` form with `166` bit coefficients |

The saturation step is what Wave 3d section 9.1 was missing: the `21` non product dimensions do have
short vectors, of about `35` bits, but they are invisible from any basis obtained by clearing
denominators. For each atom the canonical data are `l_a` in reduced row echelon form, `(q_a1, q_a2)`
the reduced row echelon complement of `l_a S_1` in `(I_a)_2`, the partner triple `g_a` as the
canonical particular solution of `F = l g_1 + q_1 g_2 + q_2 g_3` over `Q` (exact after `3` or `4`
primes), and `J_a = det d(u_a, g_a) / dx`. `F = sum u_i g_i` holds exactly over `Q` for all five.

### 5.2 The blind lift (`[T1]`)

The input is the integral pair `(F, P_target)` and nothing else. At each `16` bit prime the pencil
runs on the reductions, and every block returns `Ann(P_a)_1` and `Ann(P_a)_2`. Generic eight
dimensional subspaces of `S_2` all have the pivot tuple `(0, ..., 7)`, so the Wave 3d ordering by the
pivots of `Ann(P_a)_2` cannot match atoms across primes here. Instead each atom is labelled by the
reduced row echelon form of `Ann(P_a)_1`, whose entries are ratios of integers of size at most `2` and
therefore reconstruct exactly from a single prime.

| Step | Measured |
| :--- | :--- |
| `p = 65521, 65519, 65497` | rank `270`, `dim N' = 5`, blocks `[54, 54, 54, 54, 54]`, five atoms, rank progression `426, 851, 1275, 1698, 1746` |
| labels across primes | identical rational linear forms at all three primes |
| CRT of the canonical quadrics | exact rational reconstruction from the three primes |
| independent check at `p = 65479` | the lifted data reduce to the check prime output for all five atoms |
| partner triples over `Q` | canonical particular solutions, verified exactly |
| `A B = B A = F I_4` over `Q` | **exact for all five blocks** |
| exact rational weight fit | **`(2, -7, 4, 5, -3)` in label order, equal to the planted `(2, -3, 5, -7, 4)` under the recovered correspondence** |
| `sum_a w_a (-J_a) = P_target` | **exact polynomial identity over `Q`** |
| kernel at `p = 251` and `p = 1009` | `PASS`, `total_rank 20`, `c_scale 1`, `r12_mismatches 0` at both |
| recovered canonical nets | equal to the planted ones as a set |
| total | `962 s` |

This closes Wave 3d open item 1: the fixture it could not build exists, with `35` bit coefficients,
and the blind pencil lifts to exact characteristic zero on it.

---

## 6. Task 2.2: the `5 x 5` skew Pfaffian surface atom

### 6.1 The factorization (`[T1]`)

For a `5 x 5` skew matrix `M` the signed Pfaffians `q_i = (-1)^i Pf(M minus row and column i)`
satisfy `M q = 0`, and for general linear `M` they generate the ideal of a smooth quintic del Pezzo
surface with Buchsbaum-Eisenbud resolution `0 -> S(-5) -> S(-3)^5 -> S(-2)^5 -> S`. Measured Hilbert
function `1, 6, 16, 31, 51, 76, 106, 141` for `d = 0, ..., 7`, equal to the resolution's. A sextic in
`I_Z` is `F = sum c_i q_i` with quartics `c_i`; bordering gives
`N = [[M, v], [-v^T, 0]]` with `Pf(N) = F`, and the Pfaffian adjugate `N^#`, with entries
`(-1)^(i+j) Pf(N minus rows and columns i, j)` above the diagonal, satisfies
`N N^# = N^# N = F I_6`. `N` has entry degrees `1` and `4`, `N^#` has `5` and `2`, and the grading is
consistent, so the factorization is reduced and the acceptance kernel takes it as a rank `6` block.

### 6.2 Measurements on one atom and on two (`[T1]`)

| Quantity | `pfaff_single` | `pfaff_plane` |
| :--- | :--- | :--- |
| `X` smooth | yes | yes |
| `codim I_{Z,6}` | `106` | `106` (plus `28` for the plane) |
| `rank(H_{P_Z})` | **`71`** | `71` |
| `I_{Z,6}` inside `Ann(P_Z)_6` | yes, its `355` dimensional image in `R_6` is killed | yes |
| ratio | **`0.6698`** | |
| target rank | | `90 = 71 + 19` |
| blind `dim N'` | | `2` |
| blind blocks | | `[71, 19]` |
| Pfaffian block | | `Ann_1 = 0`, `Ann_2` five dimensional, `5` linear syzygies, one skew combination, its Pfaffians span the quadrics |
| kernel | | `PASS`, **`total_rank 10`**, `c_scale 1`, `0` mismatches, `2/2` ideals |

`71 = 426 - 355`: the image of `I_{Z,6}` in `R_6` has dimension `355` and is killed, so
`Ann(P_Z)_6 = I_{Z,6} + Jac(F)_6` exactly, `I_{Z,6} cap Jac(F)_6` is spanned by `F`, and no residual
ideal adds to it. Equivalently `71 = H_Z(6) - 35`. The blind step for the Pfaffian block is linear:
the five quadrics `q' = P q` of `Ann(P_Z)_2` have a five dimensional space of linear syzygies, the
rows of `M P^{-1}`, and the combination of those rows that is skew symmetric is `P^{-T} M P^{-1}`, the
unique solution (up to scalar) of `120` equations in `25` unknowns. Its Pfaffians span the same
quadrics, and solving `F = sum c_i Pf_i` gives the border.

### 6.3 The graded family (`[T1]`, `[T3]`)

For weights `e` the entry `M_ij` has degree `e_i + e_j` and the generators have degrees
`sum e - e_i`; all ten patterns with entries in degrees `1` to `5` and generators in `2` to `5` give a
reduced rank `6` factorization. Each was built on its own smooth `X`:

| Generator degrees | `codim I_{Z,6}` | `rank(H_{P_Z})` | ratio | `H_Z(6) - 35` |
| :--- | ---: | ---: | ---: | ---: |
| `2,2,2,2,2` | `106` | `71` | **`0.6698`** | `71` |
| `3,3,3,3,2` | `202` | `123` | `0.6089` | `167` |
| `4,3,3,3,3` | `262` | `152` | `0.5802` | `227` |
| `4,4,4,4,2` | `276` | `123` | `0.4457` | `241` |
| `4,4,4,3,3` | `307` | `158` | `0.5147` | `272` |
| `5,4,4,4,3` | `346` | `152` | `0.4393` | `311` |
| `4,4,4,4,4` | `362` | `182` | `0.5028` | `327` |
| `5,5,5,4,3` | `370` | `123` | `0.3324` | `335` |
| `5,5,4,4,4` | `389` | `158` | `0.4062` | `354` |
| `5,5,5,5,4` | `417` | `152` | `0.3645` | `382` |

`I_{Z,6}` lies in `Ann(P_Z)_6` in every row. Only the linear pattern reaches `H_Z(6) - 35`; in the
others `Ann(P_Z)_6` is strictly larger than `I_{Z,6} + Jac(F)_6`, and the ratio falls. A natural source
is the border entries of `N`, whose degrees drop to `1` to `3` in those patterns, acting as the
residual generators of a complete intersection do; that explanation was not checked (`[T4]`). So the Pfaffian family does not beat the plane: the
quintic del Pezzo at `0.6698` is its best member and the second best atom of the campaign after the
plane at `0.6786`, ahead of `(1,1,2)` at `0.6531`. The blind Pfaffian step above handles the linear
pattern; the graded patterns need syzygies of mixed degrees and were not run blind (`[T3]`).

---

## 7. The closed form, corrected (`[T1]`)

For a Koszul atom with generators of degrees `d_1, d_2, d_3` the residual has degrees `6 - d_i`, and
`R / Ann(P_Z)` is the Artinian complete intersection of the six forms `(u, g)`, so its degree `6`
dimension is the coefficient of `t^6` in `prod_i (1 + ... + t^{d_i - 1})(1 + ... + t^{5 - d_i})`.

| Profile | `H_Z(6)` | Wave 3c formula | Hilbert series | ratio |
| :--- | ---: | ---: | ---: | ---: |
| `(1,1,1)` | `28` | `19` | `19` | `0.6786` |
| `(1,1,2)` | `49` | `32` | `32` | `0.6531` |
| `(1,2,2)` | `85` | `54` | `54` | `0.6353` |
| `(2,2,2)` | `146` | `92` | `92` | `0.6301` |
| `(2,2,3)` | `187` | `106` | `106` | `0.5668` |
| `(3,3,3)` | `297` | `138` | **`141`** | `0.4747` |
| `(1,1,4)` | `74` | `32` | `32` | `0.4324` |
| `(2,2,4)` | `212` | `90` | **`92`** | `0.4340` |
| `(1,1,5)` | `80` | `17` | **`19`** | `0.2375` |

The two agree exactly when no two generator degrees sum to `6` or more. To settle the three rows
where they differ, one atom of each profile was built on a smooth sextic (`scripts/ci_rank_check.py`)
and its Hessian rank measured: **`141`, `92` and `19`**, the Hilbert series values. The per atom
blocks that Wave 3d measured by Hessian ranks (`19`, `54`, `92`) are all in rows where the two agree.

---

## 8. Controls

| Control | Tag | Behaviour |
| :--- | :--- | :--- |
| corrupted recovered plane generator, one coefficient plus one | `[T1]` | the clean triple builds a Koszul block, the corrupted one does not |
| corrupted border quartic of `N`, skew structure kept | `[T1]` | `N N^# = F I_6` holds before and fails after |
| `F + x_0^6` on the LLL fixture | `[T1]` | no rational solution of `F = sum u_i g_i`, so it leaves the atom ideal over `Q` |
| one planted weight shifted by one | `[T1]` | the exact class identity `sum w_a (-J_a) = P_target` fails |
| one plane moved off its node | `[T1]` | the recomputed incidence count drops below the recorded one |
| random degree `12` target on `inc20_bilin` | `[T2]` | the cascade does not reach `solved` |
| the plain pencil at `j = 4, 3` generators | `[T2]` | fails on every try, as the count forces |
| the pencil on `inc22_alpha` | `[T2]` | no eigenvalue in `F_p`, split absent, as section 3.4 explains |
| hidden data | | every fixture carries a `hidden` section that no solver opens; scoring runs after the cascade |

---

## 9. Open boundary after this thread

1. Build `22` planes, or any atoms, at rank `418` or above on a smooth sextic. Section 3.2 shows that
   prescribed incidences one plane at a time cannot do it, and section 3.3 that alpha planes of one
   quadric waste `C(s, 2) - (6 s - 20)` incidences. What is needed is a rigid core of planes each
   meeting ten or more others without that waste.
2. Explain the alpha plane law `r(s) = 6 s - 20` (section 3.3).
3. Prove that `K_j R_6` has the generic dimension `min(426 j - C(j, 2), 1751 - k)` for every target
   kernel, which is what the phase transition law of section 4.1 needs in general.
4. Recover atoms at `d_K <= 3`, where `N'` has dimension at least `476`: a linear filter in degree 1
   is swamped by count, so a MinRank solver for `rank(H_Q) = 19` or a higher degree invariant is
   needed.
5. Run the blind Pfaffian step on the graded patterns of section 6.3, which needs the skew
   combination of syzygies of mixed degrees.
