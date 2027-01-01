# Task 2(B) notes: the number of weighted conics through a point of W_6 (Wave 3e)

Tags: `[T1]` exact proof or deterministic certificate; `[T2]` exact computation over a finite field (`F_251`, and `F_241` where stated); `[T3]` open boundary; `[T4]` heuristic remark.

## 0. Result in one paragraph

`N = a_2 - a_1^2 / 2`, that is `N = 623700 - 64800 = 558900` conics through a general point of a smooth `W_6` in `P(1^5, 2)`. This is the value stated in Wave 2 from the quantum period; here it is obtained by an elementary argument that does not use mirror symmetry: the eliminated incidence system is a complete intersection in the weighted projective space `P(1^4, 2^5)` with weighted Bezout number `a_2 = 623700`, its only solution that is not a conic is the constant map, and the constant map is an orbifold point (stabiliser `mu_2`) whose local algebra has associated graded ring `B (x) B`, where `B` is the Artinian algebra of the weighted lines through the point, of length `a_1 = 360`. So the constant map absorbs `360^2 / 2 = 64800` of the Bezout number. The same statement holds on the ladder `W_{n+1}` in `P(1^n, 2)`: `210 = 138 + 72` for `n = 3` (the del Pezzo surface of degree 2, where `138 = 126 + 12` is classical) and `9450 = 7650 + 1800` for `n = 4`. Both lower rungs are verified completely by machine over `F_251`; on `W_6` the hypotheses of the theorem at the chosen point, the first nine layers of the local algebra of the constant map and the Hilbert function up to degree 18 are verified over `F_251`, and the finiteness of the system at that particular `F_251` point is the one thing that a computation of this size cannot certify.

## 1. Setting

`W = {G = 0}` in `P(1^n, 2)`, coordinates `x_0..x_{n-1}` (weight 1), `y` (weight 2), `deg G = n + 1`, so `-K_W = O(1)`. For `n = 5`, `G(x, x_5^2) = F` for an `x_5`-even sextic `F` and `W = W_6 = X / tau`. A conic is a map `P^1 -> W` of `O(1)`-degree 2:

    x_i(s, t) = P_i s^2 + a_i s t + b_i t^2,      y(s, t) = P_y s^4 + c_1 s^3 t + c_2 s^2 t^2 + c_3 s t^3 + c_4 t^4,

normalised so that `(1, 0)` maps to `P = (P_x, P_y)`, `P_0 = 1`. The reparametrisations fixing `(1, 0)` are `(s, t) -> (s + mu t, lambda t)`; `mu` is fixed by the gauge `a_0 = 0`; `lambda` acts with weights `a: 1`, `b: 2`, `c_k: k`. `E_k` = coefficient of `s^(2n+2-k) t^k` of `G(x(s,t), y(s,t))` is weighted homogeneous of degree `k`; `E_1..E_4` are linear in `c_1..c_4` with the constant coefficient `G_y(P)`, so the `c` are eliminated. What remains is

    E_5, .., E_{2n+2}   in   a_1..a_{n-1} (weight 1),  b_0..b_{n-1} (weight 2):    2n - 2 equations in P(1^(n-1), 2^n), dimension 2n - 2,

with weighted Bezout number `prod_{k=5}^{2n+2} k / 2^n = a_2`, where `a_d = ((n+1) d)! / (d!^n (2d)!)`: `a_1 = 12, 60, 360` and `a_2 = 210, 9450, 623700` for `n = 3, 4, 5`.

Coordinates used in the computations: `b_0 = L - lam . beta`, `b_i = P_i b_0 + beta_i` (`i >= 1`) with a random vector `lam`; then the constant map `x = P (s^2 + b_0 t^2)` is the point `O = (a = 0, beta = 0)` and `L` is a generic form of weight 2. Variable order: `a_1..a_{n-1}, beta_1..beta_{n-1}, L` (the last variable is the smallest in the term order).

## 2. Theorem and proof `[T1]`

**Theorem A.** Let `P` be a point of `W` with `P_0 != 0` and `G_y(P) != 0`. Assume
(H2) no weighted line of `W` (curve of `O(1)`-degree 1: `x = P + A w`, `y = P_y + eta_1 w + eta_0 w^2`) passes through `P`;
(H3) the set of conics of `W` through `P` is finite.
Then the scheme `Z` of the eliminated system in `P(1^(n-1), 2^n)` is finite, its points are the conics through `P` and the single point `O`, the point `O` has stabiliser `mu_2` and local multiplicity exactly `a_1^2` in its chart, and the conics through `P`, counted with their multiplicities in `Z`, number

    N = a_2 - a_1^2 / 2.

**Corollary.** In characteristic 0, for a general point `P` of a smooth `W` (`n = 3, 5`; for `n = 4`, `W` quasi-smooth and `P` general), (H2) and (H3) hold and every conic through `P` is a reduced point of `Z`: there are exactly `138`, `7650`, `558900` conics through `P`.

*Proof of the theorem.*

(a) Points of `Z`. A point of `Z` is a pair `(x, y)` of binary forms of degrees `(2, 4)` with `G(x, y) = 0` identically, `x(1,0) = P`, `y(1,0) = P_y`, up to `t -> lambda t`, with `a_0 = 0`. If the direction of `x(s,t)` is constant, then `x = P q` with a quadric `q`, and `G(P q, y) = 0` forces `y = r q^2` with `r` a root of `G(P, .)`; the marked point gives `r = P_y`. With the gauge `a_0 = 0`, `q = s^2 + b_0 t^2`, and `b_0 != 0` in the weighted projective space: this is the single point `O`. If `a = 0` and `b` is not proportional to `P`, then `c_1 = c_3 = 0` as well (they are solved from odd equations, which vanish with `a`), the map factors through `(s^2 : t^2)` and is a double cover of a weighted line through `P`: excluded by (H2). If `x = l x'` has a base point and `x'` is not of constant direction, then for `n` odd `G(0, y) = g y^((n+1)/2)` with `g != 0` forces `y = l^2 y'` and `(x', y')` is a weighted line through `P`: excluded by (H2); for `n` even the map passes through the singular point of the ambient space and is a conic through `P` in its own right. Every other point of `Z` is a generically injective map, that is a conic through `P`, and has `a != 0`, hence trivial stabiliser. By (H3) and (c) below `Z` is finite.

(b) Weighted Bezout. `Z` is finite and cut out by `2n - 2` forms in a weighted projective space of dimension `2n - 2`, so the forms are a regular sequence and `sum_z mult_z(Z) / |Stab(z)| = a_2`, where `mult_z` is the length of the local algebra in the orbifold chart. The point `O` (all weight-1 coordinates vanish) has stabiliser `mu_2`, every other point has trivial stabiliser.

(c) The local algebra at `O` (Lemma B). Work in the chart `b_0 = -1` (the same point of the weighted projective space over the algebraic closure), where `q = s^2 - t^2 = sigma tau` with `sigma = s - t`, `tau = s + t`. Put `A_i = (P_i + a_i + b_i) / 4`, `B_i = (P_i - a_i + b_i) / 4` (`i >= 1`, and `A_0 = B_0 = 0`); then

    x = (P - A - B) sigma tau + A tau^2 + B sigma^2,    y = (P_y - e1 - e0 - e3 - e4) sigma^2 tau^2 + e1 sigma tau^3 + e0 tau^4 + e3 sigma^3 tau + e4 sigma^4,

an invertible affine change of the unknowns `(a, b, c) <-> (A, B, e)`, and `O` is the origin. With `w = tau / sigma`, `z = 1 / w`,

    G(x, y) = (sigma tau)^(n+1) G( P + A (w - 1) + B (z - 1),  P_y + e1 (w - 1) + e0 (w^2 - 1) + e3 (z - 1) + e4 (z^2 - 1) ).

Give `A_i, B_i, e1, e3` the weight 1 and `e0, e4` the weight 2. Expand the right hand side at `(P, P_y)`. A monomial of the expansion that contributes to the coefficient of `w^k`, `k >= 1`, is a product of factors `A_i w`, `B_i z`, `-(A_i + B_i)`, `e1 w`, `-e1`, `e0 w^2`, `-e0`, `e3 z`, `-e3`, `e4 z^2`, `-e4`, with net exponent `k` after `w z = 1`. The factors with a positive power of `w` carry weight equal to that power (`A_i w`: 1 and 1, `e1 w`: 1 and 1, `e0 w^2`: 2 and 2), every other factor has positive weight and contributes a non-positive power of `w`. Hence every monomial in the coefficient of `w^k` has weight at least `k`, with equality exactly for the products of factors `A_i w`, `e1 w`, `e0 w^2` alone, and these sum to the coefficient `l_k(A, e1, e0)` of `w^k` in `G(P + A w, P_y + e1 w + e0 w^2)`: the equation of the weighted lines through `P`. Symmetrically the coefficient of `z^k` has initial form `l_k(B, e3, e4)`. The coefficient of `w^0` is minus the sum of all the others (the value at `w = z = 1` is `G(P) = 0`). So the `2n + 2` equations in the `2n + 2` local coordinates have, for the positive weights above, the initial forms

    l_k(A, e1, e0),  l_k(B, e3, e4),     k = 1, .., n + 1,

two copies of the line system in disjoint sets of variables. By (H2) the line system `l_1..l_{n+1}` in the `n + 1` variables `(A_1..A_{n-1}, e1, e0)` has only the zero solution (gauge `A_0 = 0`; `l_1`, `l_2` solve `e1`, `e0`; `l_3..l_{n+1}` are forms of degrees `3..n+1` in `A_1..A_{n-1}`), so it is a regular sequence and the initial forms are a regular sequence. For a system whose weighted initial forms are a regular sequence the initial ideal is generated by them, the local algebra is finite and its associated graded ring is the quotient by the initial forms: `gr = B (x) B` with `B = k[A_1..A_{n-1}] / (l_3, .., l_{n+1})`, `dim B = 3 * 4 * .. * (n + 1) = (n + 1)! / 2 = a_1`. So `mult_O = a_1^2` and `O` is an isolated point of `Z`. The involution `a -> -a` of the chart exchanges `A` and `B`, i.e. the two tensor factors.

(d) Count. By (b), `N + a_1^2 / 2 = a_2`.

*Proof of the corollary.* In characteristic 0 every rational curve through a general point of a smooth variety is free (Kollar, Rational Curves on Algebraic Varieties, II.3.11; for `n = 4` apply it on the smooth locus, a conic through a general point avoids the singular point). A free curve `C` has `-K . C >= 2`, so no weighted line (`-K . C = 1`) passes through a general point: (H2). For a free conic `f` through `P`, `H^0(f^* T_W (-1))` has dimension `-K . C = 2`, equal to the dimension of the group `(s, t) -> (s + mu t, lambda t)`, and `H^1 = 0`: the point of `Z` is isolated and reduced. Hence (H3) and multiplicity one.

*Consistency with the structure of the Hilbert series* `[T1]`. `prod_{k=5}^{2n+2} (1 - T^k) / ((1 - T)^(n-1) (1 - T^2)^n) = a_2 / (1 - T) + ((n+1)!/4) / (1 + T) + polynomial`, so the Hilbert function of the system is eventually `a_2 + a_1 / 2` in even and `a_2 - a_1 / 2` in odd degrees. Even degrees see the `mu_2`-invariant part of the local algebra at `O`, odd degrees the anti-invariant part: `Sym^2 B` and `Lambda^2 B`, of dimensions `a_1 (a_1 + 1) / 2` and `a_1 (a_1 - 1) / 2`, whose difference is `a_1`. So the stable values are `N + a_1 (a_1 + 1) / 2` and `N + a_1 (a_1 - 1) / 2`: `216 / 204`, `9480 / 9420`, `623880 / 623520`.

*Relation to Wave 2* `[T4]`. `a_2` counts the quasimaps of degree 2 through `P`; the constant quasimap with two base points contributes `a_1` for each base point (the quasimaps of degree 1 concentrated at it) and a factor `1/2` for the exchange of the two base points. This is the coefficient of `t^2` in `exp(-a_1 t) sum_d a_d t^d`.

## 3. The engine and why its Hilbert functions are exact `[T1]`

`src/w6_conic_macaulay.cpp`, mode `nf`. Let `S_d` be a monomial basis of `(R / I)_d` for `d < D` and `NF` the normal forms. Put `C_D = {x_i s : s in S_{D - w_i}}` and let `J_D` be the span, inside the formal vector space on `C_D`, of (i) the generators of degree `D`, each monomial `m` rewritten as `x_i * NF(m / x_i)` for some `x_i | m`, and (ii) the commutation relations `x_i * NF(x_j t) - x_j * NF(x_i t)`, `t in S_{D - w_i - w_j}`, `i < j`. Then `(R / I)_D = span(C_D) / J_D`.

Proof. Define `pi(m) = class of x_i * NF(m / x_i)` for a monomial `m` of degree `D` and a variable `x_i | m`. For two variables `x_i, x_j | m`, `m = x_i x_j m''` and `NF(m'') = sum_t d_t t`, the two values differ by `sum_t d_t (x_i * NF(x_j t) - x_j * NF(x_i t))`, an element of `J_D`; so `pi` is well defined. It kills `x_i I_{D - w_i}` (because `NF` kills `I`) and the generators of degree `D`, so it factors through `R_D / I_D`; it is surjective; and the natural map `span(C_D) / J_D -> R_D / I_D` (note `J_D` is in `I_D`) is a left inverse. So both are bijections.

The implementation uses a term order (weighted degree, then reverse lexicographic with the last variable smallest), for which the standard monomials form an order ideal: a candidate all of whose divisors are standard is tentative; a candidate with a non-standard divisor is rewritten through it, in increasing order; the other non-standard routes of the monomials `x_i x_j t` and the generators are reduced to vectors on the tentative monomials and eliminated with the largest monomial as pivot. Mode `plain` (all monomial multiples of the generators, dense rank) is an independent method; the two agree on six kinds of random ideals and on the conic systems in low degrees (check `C1`, and `plain_crosscheck` in every data file).

Finiteness certificate. If `(R / (I, L))_D = 0` for two consecutive degrees, it vanishes in all higher degrees (the weights are 1 and 2), so `V(I)` does not meet `{L = 0}` and is finite; then `I` is a complete intersection, `R / I` is free over `k[L]` with a basis in degrees up to the top degree `top` of `R / (I, L)`, and the weighted Bezout number is exact.

Stable range of the local truncations. `R / (I + (a, beta)^T)` is a quotient of the free `k[L]`-module `R / I` by a submodule generated in degrees at most `top + 2T`; by the structure of graded modules over `k[L]` its torsion lives in degrees at most `top + 2T - 2`. So from degree `top + 2T - 1` on the Hilbert function is 2-periodic and equals the dimensions of the invariant and anti-invariant parts of (local algebra at `O`) modulo the `T`-th power of its maximal ideal. All local runs for `n = 3, 4` go to degree `top + 2T + 1`. If the values for `T` and `T + 1` coincide, the `T`-th power of the maximal ideal is zero (Nakayama) and the value is the full local algebra.

## 4. Results on the rungs `n = 3` and `n = 4` `[T2]` (complete)

Data: `data/w6_conic_rung_n3_p251.json`, `data/w6_conic_rung_n3_p241.json`, `data/w6_conic_rung_n4_p251.json`, `data/w6_conic_rung_n4_p241.json`. `G` random dense (seed in the file), point random with `P_0 = 1`.

| Quantity | `n = 3`, `p = 251` (and `241`) | `n = 4`, `p = 251` (and `241`) |
| :--- | :--- | :--- |
| Jacobian ideal of `G` | Artinian, length `27` (smooth) | Artinian, length `384` (quasi-smooth) |
| line algebra `B` | Hilbert function `1,2,3,3,2,1`, length `12` | `1,3,6,9,11,11,9,6,3,1`, length `60` |
| locus `a = 0` | length `12`, one point (`b = P`) | length `60`, one point |
| `R / (E, L)` | equals the complete-intersection series, zero from degree `21`, length `420 = 2 * 210` | zero from degree `37`, length `18900 = 2 * 9450` |
| stable Hilbert function of `R / E` | `216 / 204` (from degree `19`) | `9480 / 9420` (by the series; the complete intersection is certified) |
| local truncations `T = 1..` | equal to the `Sym^2 / Lambda^2` prediction for every `T <= 12` | equal for every `T <= 20` (`p = 251`), `T <= 8` (`p = 241`); values for `T = 17..20`: `(1826, 1767)`, `(1829, 1770)`, `(1830, 1770)`, `(1830, 1770)` |
| local algebra of `O` | `144 = 12^2` (`78 + 66`), reached at `T = 11`, unchanged at `T = 12` | `3600 = 60^2` (`1830 + 1770`), reached at `T = 19`, unchanged at `T = 20` |
| `N` by subtraction | `210 - 72 = 138` | `9450 - 1800 = 7650` |
| `N` directly | rank of 14 successive multiplications by a generic linear form in `a` on the stable quotient: `196, 188, 171, 165, 153, 150, 143, 142, 139, 139, 138, 138, 138, 138` | `R / E` computed to degree `38` (equal to the series, `9480 / 9420` from degree `35`); ranks of `Op, Op^2, Op^4, Op^8, Op^16, Op^32` on the 9480-dimensional piece of degree `36`, `Op = (generic linear form in a)^2 / L`: `8992, 8554, 7952, 7655, 7650, 7650` (`p = 251`) |
| reducedness | characteristic polynomial of a generic degree-0 operator: `x^78` times a squarefree factor of degree `138`: `138` distinct reduced conics | not computed |
| initial forms at `O` | equal to the two line systems (symbolic check) | equal |
| Singular (independent) | chart `L = 1`: `vdim 420`; chart `a_1 = 1`: `vdim 138` | chart `a_1 = 1` (expected `vdim 7650`): no result after 70 minutes, stopped (Section 6) |

So the split `a_2 = N + a_1^2 / 2` is verified completely on both rungs, three times over: the total by the finiteness certificate and the Bezout number, the degenerate multiplicity by the complete local algebra, and `N` itself directly (rank of a generic multiplication on the stable quotient; for `n = 3` also by Singular and with the reducedness test).

## 5. Results on `W_6` (`n = 5`) `[T2]`

Data: `data/w6_conic_rung_n5_p251_span8.json` (the span-8 integer sextic of Wave 3c modulo 251, point `P = (1, 233, 146, 219, 250)`, `y = 92`, off the eight planted surfaces) and `data/w6_conic_rung_n5_p251_random.json` (a random dense `x_5`-even sextic, control).

| Quantity | span-8 sextic | random sextic |
| :--- | :--- | :--- |
| Jacobian ideal of `G` in `P(1^5, 2)` | Artinian, length `6250 = 5^5 * 4 / 2` (smooth) | same |
| system | `E_5..E_12` with `195, 416, 818, 1499, 2612, 4382, 7083, 10785` terms | similar |
| numeric re-evaluation, `(sigma, tau)` chart, initial forms | `0` mismatches; initial forms of the `w^k`, `z^k` equations are the line forms, `k = 1..6` | same |
| line algebra `B` (H2) | Hilbert function `1,4,10,19,30,41,49,52,49,41,30,19,10,4,1`, length `360`, zero from degree `15` | same |
| locus `a = 0` | complete intersection of length `360`, one point: with `(beta)^15` added the length stays `360` | same |
| local truncations | `(1,0), (5,4), (25,20), (84,79), (245,230), (596,581), (1299,1265), (2527,2493), (4518,4454)` for `T = 1..9`, equal to the prediction from `B (x) B` (2-periodic over at least 19 consecutive degrees each) | equal for `T = 1..5` |
| `R / (E, L)` against the series | equal up to degree `18` (`27076` standard monomials in degree `18`, `114461` in degrees `0..18`) | equal up to degree `13` |
| `R / E` against the series | equal up to degree `12`; plain Macaulay matrices agree up to degree `11` (the first Koszul syzygy is in degree `11`) | equal up to degree `11` |

What follows for `W_6`:
- `[T1]` `N = 558900` for a general point of a smooth `W_6` in characteristic 0 (Corollary). No mirror theorem is used.
- `[T2]` for the span-8 sextic modulo 251 at the stored point: (H2) holds (the line algebra is Artinian of length exactly `360`), `G_y(P) != 0`, the initial forms are the two line systems, hence by Lemma B the constant map is an isolated point of multiplicity `129600 = 360^2` in its chart and absorbs `64800` of the Bezout number `623700`; the first nine layers of the local algebra (`8972` of its `129600` dimensions) are confirmed by an independent global computation. Consequently: if the conic scheme through this point is finite, the conics through it number exactly `558900` with multiplicity.
- `[T3]` the finiteness of the system at this particular `F_251` point (equivalently, that `E_5..E_12, L` is a regular sequence): the certificate is the vanishing of `R / (E, L)` in degrees `57` and `58`, and the quotient has `68562` standard monomials in degree `28` alone; the engine reaches degree `16` in one minute and degree `18` in six minutes on the shared node, and each further degree costs about three times more. Reducedness of the `558900` conics over `F_251` is open for the same reason.

## 6. Runs, commands, timings, dead ends

Commands (all from this directory; the engine is compiled into `.build_cache/` on first use):

    python3 w6_conic_count.py 3                       # rung 3 complete, 0.5 s
    python3 w6_conic_count.py 3 --p=241               # second prime
    python3 w6_conic_count.py 4 --tmax=8              # rung 4: Jacobian, builder, line, a = 0, Artinian (complete), T <= 8, low degrees
    python3 w6_conic_count.py 4 --parts=local --tlist=19 --tag=T19      # one truncation order (T = 9..20 were run this way)
    python3 w6_conic_count.py 4 --parts=pchain --tag=pchain --threads=12   # the direct count on the 9480-dimensional stable piece
    python3 w6_conic_count.py 5 --source=span8 --tmax=8 --artdeg=16 --fulldeg=12
    python3 w6_conic_count.py 5 --source=span8 --parts=artin --artdeg=18 --tag=art18
    python3 w6_conic_count.py 5 --source=span8 --parts=local --tmax=9 --tag=loc9
    python3 w6_conic_count.py 5 --source=random --tmax=5 --artdeg=13 --fulldeg=11
    python3 scratch/conic_merge.py BASE.json OUT.json PART.json ...   # assembles the canonical data files (system hash compared)
    python3 verify_w6_conics_w3e.py [--quick | --deep] [--threads=N]

Canonical data files: `data/w6_conic_rung_n3_p251.json`, `data/w6_conic_rung_n3_p241.json`, `data/w6_conic_rung_n4_p251.json` (merged from `_base`, `_T9_10_11_12_13`, `_T14_15`, `_T16`, `_T17`, `_T18`, `_T19`, `_T20`, `_pchain`), `data/w6_conic_rung_n4_p241.json`, `data/w6_conic_rung_n5_p251_span8.json` (merged from `_span8_rerun`, `_span8_art18`, `_span8_loc9`), `data/w6_conic_rung_n5_p251_random.json` (copy of `_random_rerun`). Every file stores `G`, the point, `lam`, the seed and the sha256 of the system; the verifier rebuilds the system and compares the hash.

Timings (shared validation node, which was at load 50 to 100 on 48 threads throughout, `nice -n 5`; wall seconds): rung 3 complete `4`; rung 4 Artinian reduction (degree 39) `11`; rung 4 truncations `T = 8, 12, 16, 19, 20`: `14`, `168`, `670`, `1302`, `1492`; rung 4 direct count `3226` (the engine to degree 38 and six 9480 x 9480 products and ranks); `W_6`: system build `3`, Artinian reduction to degree `13 / 16 / 18`: `2.4 / 63 / 373`, truncations `T = 6, 7, 8, 9`: `10`, `26`, `121`, `740`, full quotient to degree 12: `3`. The verifier on this machine (under load): quick mode `5` s, full mode `32` s (`8` checks, all pass; `--deep` recomputes every rung-4 truncation and takes about an hour).

Cross-checks and controls.
- Mode `nf` against mode `plain` on six kinds of random ideals (complete intersections, positive-dimensional, over-determined, with monomial generators, sparse) and on all three conic systems in low degrees: identical Hilbert functions.
- Singular 4.x (independent of the engine), rung 3: chart `L = 1` gives `vdim 420 = 2 * 210` (the orbifold cover: `2 N + a_1^2`), chart `a_1 = 1` gives `vdim 138` (`logs/w6_conic_singular_n3_p251.log`).
- Two primes for rungs 3 and 4; the system hashes of the node runs (Python 3.10) are reproduced on this machine (Python 3.12).
- Planted faults in the verifier: a point off `W` is rejected; a corrupted equation (one coefficient of `E_8` on rung 3) destroys the constant map, the local truncation collapses to `(0, 0)` and the direct count becomes `204` instead of `138`; the series of degrees `(5, 6, 7, 9)` is rejected; the prediction from a wrong line algebra is rejected; a corrupted generator of an ideal with a common zero is seen by both modes.

Dead ends and incidents.
- Why the three Singular runs of Wave 3d could not finish: the ideal they attacked has `558900` isolated solutions (their gauge `L(a) = 1` removes the constant map, the eliminated form keeps it with multiplicity `129600` in the chart). A Groebner basis of an ideal of that degree in 8 or 12 variables is far beyond a session.
- A complete computation for `n = 5` with this engine: the Artinian reduction has length `1247400` and `68562` standard monomials in degree `28`; degree 18 takes 6 minutes, degree 20 about an hour and a half (the run to degree 20 was started and stopped to free the node for the rung-4 runs), degree 57 is out of reach. The truncation `T = 10` (`14808` dimensions) was started and stopped for the same reason.
- Singular on rung 4, chart `a_1 = 1` (`scratch/conic_singular_crosscheck.py 4 251 1 a1`): no result after 70 minutes on this machine (heavily loaded), stopped. The engine's direct count (`7650`) replaces it.
- The first sequential scan of the rung-4 truncations ran `T = 1..16` on the node (log kept: `logs/w6_conic_rung4_p251_first_sequential_run_T1_16.log`, same values) and was replaced by parallel runs, one per truncation order, because the node gave each process about half a core.
- Two drivers started in the same second shared engine work-file names (the first extended `W_6` run and the random control). The names are now unique per process; both runs were repeated alone and gave identical Hilbert functions; the canonical files come from the repeated runs.
- The first version of the relation reduction used a scalar loop with a division per entry; the lazy 32-bit accumulation halved the cost of the heavy degrees.
- An attempt to stop node processes with a pattern match killed the remote shell itself (the pattern matched its own command line), as Wave 3d had warned; processes were then stopped by PID only.

## 7. Files

| File | Contents |
| :--- | :--- |
| `src/w6_conic_macaulay.cpp` | the engine: mode `nf` (normal forms by degree), mode `plain` (full Macaulay matrices), analyses `--chain`, `--pchain`, `--charpoly` |
| `lib/w6conics.py` | the system builder for `n = 3, 4, 5`, derived systems (Artinian reduction, local truncations, `a = 0` locus, line system, Jacobian ideal), numeric and symbolic checks of the builder and of the initial forms, Hilbert series and predictions, engine glue |
| `w6_conic_count.py` | the driver (one rung per call, parts selectable) |
| `verify_w6_conics_w3e.py` | checks `C1..C8`, receipt `receipts/verify_w6_conics_w3e.json` |
| `data/w6_conic_rung_n*.json` | results (canonical files and the part files they were merged from) |
| `scratch/conic_engine_selftest.py`, `scratch/conic_singular_crosscheck.py`, `scratch/conic_merge.py` | engine self-test, Singular cross-check, merge of part runs |
| `logs/w6_conic_*.log` | run logs (node and local), `logs/notes_task2b_conics.md` (this file) |
