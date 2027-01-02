# Wave 3h Task 2 item 2 notes: small-coefficient determinantal members next to the non-Koszul residual R, and the components of the residual scheme (worker record)

Scope: Task 2 item 2 of the Wave 3h brief, together with the "with R" half of item 1 (H3.1 on smooth integer x_5-even
sextics X -> W_6 carrying the determinantal residual R = V(w, D)). Everything here was produced by the forked Task 2b worker;
the main thread reruns the verifier. Tags: [T1] exact proof or exact integer certificate, [T2] exact computation over F_251 and
F_1009 (or the primes named), [T3] open, [T4] heuristic remark. Notation as in REPORT_W3F.md Section 9 and REPORT_W3G.md
Section 8: the determinantal family F = w . g + D h (u = (Q, l_1 l_2 l_3, l_4 l_5 l_6), w = M^T u, D = det M of degree 3),
grid16t / grid16tt / grid16r, the twelve-plane identity prod b - prod c = beta_1 beta_2 beta_3 with its planes b_1..b_6, c_1..c_6
and quadrics beta_1, beta_2, beta_3 in the coordinates y_i = x_i (vertex (1 : 0 : 0 : 0 : 0)), S . T intersection numbers on X,
<S', T'> = S . T - 2/3 the primitive pairing, R(F)_12^{tau = +1} the x_5-odd part of the Jacobian ring in degree 12 (dimension 730).

## 0. Results in one table

| Member | file stem (data/) | design | surfaces | rank of the surface classes | with R | smooth mod 251, 1009 | F |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Wave 3g grid16r (reference) | w6_ruledR_construction_Q, class files w6_rsmall_ref_ruledR_p* | coupled: two rows on four quadrics, column l_4 on three | 60 | 36 | 37 | yes | largest coefficient 29465855 |
| grid16r, admissible coupling, smallest parameter ranges | w6_rsmall_r16_construction_Q | coupled | 60 | 36 | 37 | yes | 293 monomials, largest coefficient 3716181, F(P_5) = -1 |
| grid16e (uncoupled), smallest member | w6_rsmall_n_construction_Q | two rows on four quadrics, column l_4 on Q | 52 | 33 | 34 | yes | 285 monomials, largest coefficient 549, F(P_5) = 1 |
| grid16e, second member | w6_rsmall_n_1_construction_Q | the same | 52 | 33 | 34 | yes | 293 monomials, largest coefficient 614, F(P_5) = -1 |

Intersection dimensions between span([R]) and the planted grid span (exact ranks in R(F)_12^{tau = +1}, identical at p = 251 and
p = 1009, on every member above): for the single class [R]: 0 (rank(grid) + 1 = rank(grid + R)); for the span of all
residual-type classes ([R], the six planted components of V(w, D), and the class [R_nk] of the non-Koszul part): rank 7,
intersection 6, spanned exactly by the six components; [R_nk] = [R] - sum of the six is not in the grid span. So the non-Koszul
part of R is the only class beyond the grid on all of these members, and R . h^2 = 30 splits as 18 + 6 * 2.

Targets of the brief: largest coefficient below 10^4 (better below 10^3): reached, 549 and 614 (Wave 3g: 29465855), at the price
of the eight column surfaces on the second and third quadric (span 33 + 1 instead of 36 + 1). Inside the coupled design grid16r
the target is unreachable for an exact reason (Section 1); the best coupled member has largest coefficient 3716181.

## 1. The obstruction inside grid16r [T1]

grid16r (lib/w6quad.py, second half) is F = Q Q_2 Q_3 + c' prod A + l_4 B' with rows A = {l_1, l_2, l_3, n_1, n_2, n_3},
B' = c_2 c' l_5 l_6 m_1 m_2 m_3 + l_1 l_2 Z, and Q = E - t_1, Q_2 = E - t_2 + alpha kappa l_1 l_2, Q_3 = eps_3 E - t_3 - kappa mu_1 l_1 l_2
with t_k the scaled quadrics of the twelve-plane identity (r_1 = tau_1 beta_ka, r_2 = tau_2 beta_kb, r_3 = eps_3 tau_3 beta_kc as
values of E). A column node is a point q = V(l_i, a', l_4, x) of P^4 with i in {1, 2}, a' in {l_3, n_1, n_2, n_3} and x one of the
other eleven column forms. Its image in the P^3 of the configuration is the point z = V(a', l_4, x), which depends only on the
coupling data (l_3, L_1, hence n_k = m_k + s_k L_1, are y-forms fixed by the coupling), not on the free parameters l_1, l_2, Q,
M_10, M_11, sigma_0, mu_0, b.

Lemma 1. Let x be a b-plane, or a c-plane such that a second b-plane passes through z. Then every member of the coupling is
singular over q as soon as two of r_1(z), r_2(z), r_3(z) coincide.
Proof. c' prod A contains the factor l_i a' and vanishes to second order at q. B'(q) = c_2 c' (l_5 l_6 m_1 m_2 m_3)(q) since
l_i(q) = 0, and this vanishes under the hypothesis on x, so l_4 B' vanishes to second order as well. Hence grad F = grad (Q Q_2 Q_3)
on the line over q, where the corrections alpha kappa l_1 l_2 and kappa mu_1 l_1 l_2 vanish; the cubic Q Q_2 Q_3 in E has the
roots r_1(z), r_2(z), r_3(z), and at a double root both the value and the gradient of Q Q_2 Q_3 vanish (over the algebraic
closure the point with the right value of x_5^2 exists). When a', l_4, x are dependent the nodes fill a line on which each binary
quadric r_k - r_k' has two roots over the algebraic closure, so the conclusion holds as well; this case does not occur among the
1168 coupling data sets.

Screening (lib/w6rsmall.forced_double_roots, screen; check V1; data/w6_rsmall_admissible.json). Over the 1168 coupling data sets
of Wave 3g (in the order of size), 13048 forced coincidences were found (5640 with x a b-plane, 7408 with x a c-plane and a second
b-plane through z); exactly 64 data sets are admissible, all with coupling forms of size at least 29: the Wave 3g coupling (number
312, L_1 = 29 y_1 + 12 y_2 + 18 y_3 - 6 y_4, l_3 = 26 y_1 + 12 y_2 + 16 y_3 + y_4, ell = -y_1 - 14 y_4) and its sign variants (16 data
sets of size 29), 16 of size 31, 16 of size 41, 16 of size 42. All 1088 data sets of size at most 25 are inadmissible. The
mechanism is what Wave 3g recorded as "20..24 singular points over special points at both primes" for the 272 smallest couplings
without analysing them. Positive control [T2]: for the smallest coupling (number 106, size 2, six forced points z, for example
V(l_3, l_4, m_3) = V(n_1, l_4, m_3), a point where two b and two c planes meet) a member built with rows avoiding the row special
points is singular modulo 251 exactly over the 36 predicted column nodes (18 points times two rows), and nowhere else among the
listed nodes.

Consequence. Since the coefficients of F are products of the coupling forms with the plane forms, every smooth member of grid16r
has coefficients of the order of 10^6 or more: with the admissible coupling of Wave 3g and the smallest parameter ranges (rows,
Q, M_10, M_11 with coefficients in {-1, 0, 1}) the smallest of 24 candidates is smooth at both primes with largest coefficient
3716181 (data/w6_rsmall_r16_construction_Q.json, builder w6_rsmall_build.py build16r 20270502; node log logs/w6_rsmall_node/);
its classes have rank 36 and 37 with R at both primes, the residue pairing matches the predicted matrix in all 60 x 60 entries
(scales 13 and 634), 3 <R', R'> = 396, the Gram matrix with R is the same positive definite 37 x 37 matrix as in Wave 3g
(determinant 691644745530846399450727064889659656391727513600000), and the residual scheme decomposes as in Section 3.

## 2. The uncoupled design grid16e [T1 for the identities and the predicted rank, T2 for smoothness and the classes]

Where the coupling came from: grid16tt makes the column l_4 complete on three quadrics by tying the free quadric rho of grid16t to
g_1 (the coupling g_0 = kappa (g_1 + alpha sigma_1 l_3 L_1) + l_4 ell), and the E-grid on the rows then needs the conic condition of
Wave 3g, whose solutions are the 1168 data sets. In grid16t itself (lib/w6tri.py: F = c_2 Q Q_D rho + c_2 c' prod B + l_1 l_2 K_4, rows
l_1, l_2 on the three quadrics Q, Q_D, rho, column l_4 on Q only, with R) the third row quadric rho and the forms l_3, L_1 are free.
So take the six b-planes as the columns B = {l_4, l_5, l_6, m_1, m_2, m_3} (roles: l_4 = b_p, (l_5, l_6) and (m_1, m_2, m_3) the
other five), and

    Q = E - t_1,   Q_D = M_00 = E - t_2,   rho = e_rho E - t_3,   t_k = tau_k beta_(k),   tau_1 tau_2 tau_3 = c',   e_rho = +-1,

with E = x_5^2 + q_E a free even quadric. Modulo (l_i, E): F = c_2 (-t_1)(-t_2)(-t_3) + c_2 c' prod b = c_2 c' (prod b - beta_1 beta_2 beta_3)
= c_2 c' prod c, so the two rows carry the twelve surfaces T(l_i, c_m) = V(l_i, c_m, E):

    F = E W + c_2 c' prod c + l_1 l_2 K_4,     W = c_2 [e_rho E^2 - (t_3 + e_rho t_1 + e_rho t_2) E + t_1 t_3 + t_2 t_3 + e_rho t_1 t_2],

with the cofactors l_other K_4, c_2 c' prod_{m' != m} c_m', W (all identities asserted over Z in lib/w6rsmall.build_16e; the
three-quadric cofactors are those of grid16t). 52 surfaces: 36 on the rows (three quadrics), 12 on the rows (E), 4 on the column
l_4 (Q). The intersection numbers are those of Wave 3f and 3g (same quadric 34, -6, 2; different quadrics -16, 4, 0; T(a, c_m) and
S_q(a', b_j) meet like surfaces on the same quadric exactly when q is the quadric with E = Q_q on V(b_j, c_m), read off KMAP). The
predicted 52 x 52 integer matrix (three times the primitive Gram matrix) has exact rank 33 on every member (grid16r: 36, grid16tt:
26, grid16t: 23), with a positive definite 33 x 33 minor (10 surfaces on E) of determinant 1208324153617830886531668527060900867211264000
times 3^33 in the integer normalisation, and the 21 line relations (8 rows of six and 1 column of six with sum 2 h^2, 12 planes
of three with sum h^2) have rank 19 = 52 - 33 and lie in the kernel. So the span on a smooth member is exactly 33 over Q
(the eight lost surfaces S_{Q_D}(a', b_1), S_rho(a', b_1) account for 36 - 33 = 3).

Smoothness conditions (all exact except the last two).
(a) The scalings kappa_eff = (tau_1, tau_2, tau_3 e_rho) in the raw numbering must not be all equal (the fourfold V(G) is
singular along a surface for (1, 1, 1), Wave 3g Section 3(b)).
(b) The rows l_1, l_2 avoid the special points of the configuration for kappa_eff (lib/w6quad.rows_compatible).
(c) The column nodes V(l_i, a', l_4, x): by Lemma 1 (the same proof, with the first-order term l_i K_4 where K_4 = Q (...) vanishes
whenever Q does, so a coincidence involving Q is fatal and the others are excluded for safety) the three values t_1, t_2, t_3 / e_rho
must be distinct at every node with x a b-plane or with a second b-plane through the node. Here l_3 and L_1 are FREE y-forms: the
builder draws them with coefficients in [-2, 2] and [-3, 3] such that l_3 and the three n_k = m_k + s_k L_1 vanish at no special
point and lie in no pencil spanned by l_4 and another column plane (lib/w6rsmall.yform_avoiding), and then checks the exact
condition at all 88 nodes (member_column_double_roots). With l_3, L_1 in {-1, 0, 1}^4 the condition failed on 20 to 46 nodes per
attempt (tiny forms pass through the special points with small coordinates); with the ranges above it passes once the special
points are avoided.
(d) The vertex: all y-forms vanish there, so on the vertex line F = E [c_2 e_rho E^2 - mu_0 l_1 l_2 E - alpha mu_1 (l_1 l_2)^2] and
the gradient is proportional to grad E; the three roots are distinct iff mu_1 != 0 and mu_0^2 + 4 c_2 e_rho alpha mu_1 != 0. The
builder takes mu_1 = c_2 e_rho alpha (discriminant mu_0^2 + 4).
(e) The modular filter over all 969 to 985 nodes of the configuration (pairs of rows times pairs of columns, the mixed nodes and
the vertex) at both primes, then (f) the towers (hlab) at p = 251 and p = 1009: smooth iff the Jacobian ring has the Hilbert
function of a smooth sextic (dimension 1751 in degree 12, x_5-odd part 730).

Search record (w6_rsmall_build.py build16e 20270503 _n 300 2 on the node; logs/w6_rsmall_node/): 642 attempts gave 300 candidates
passing (a) to (e) in 192 s (rejections: scalings all equal 163, no admissible L_1 in range 138, singular over a listed node
modulo a prime 32, hidden dependent planes 9); the recipes of all 300 are stored in data/w6_rsmall_candidates_grid16e_n_seed20270503.json
(largest coefficients from 482 to 14300; median about 2500). The smallest (482, attempt 506) is singular modulo 251 away from the
listed nodes (x_5-odd part 0); the next two, 549 (attempt 208) and 614 (attempt 1), are smooth at both primes and are the stored
members. A laptop run with seed 20270601 (stopped before certification when the laptop was overloaded) found candidates down
to 602 among 300.

The stored member w6_rsmall_n_construction_Q (largest coefficient 549) [T1 for the exact data]: roles p = 1 (l_4 = b_2 = y_1 + y_2
- 4 y_4), (l_5, l_6) = (b_5, b_6), (m_1, m_2, m_3) = (b_3, b_1, b_4), quadrics (ka, kb, kc) = (1, 2, 0), tau = (1, 1, 1), e_rho = -1,
signs s = (1, 1, 1), c_2 = -1, alpha = -1, c' = 1, b = 1, mu_0 = 0, mu_1 = -1, kappa_eff = (-1, 1, 1);
l_1 = x_0 + x_1 - x_2, l_2 = -2 x_0 - x_2 - x_3 + x_4, l_3 = 2 y_1 + y_2 - y_3 - 2 y_4, L_1 = -y_1 + 3 y_2 + 2 y_3 - y_4,
M_10 = y_1 + y_3 - y_4, M_11 = -y_1 + y_2 + y_3 - y_4, E = x_5^2 + x_0^2 + x_0 x_1 - x_0 x_2 - x_0 x_3 - x_0 x_4 + x_1^2 + x_1 x_2 - x_1 x_3
- x_1 x_4 + x_2^2 - x_2 x_3 - x_2 x_4 - x_3^2. F has 285 monomials, content 1, F(P_5) = 1, all 52 cofactor identities and
F = w . g + D h hold over Z, no hidden dependent planes, no row node with two equal quadric values, no column double root.

Classes [T2] (w6_rsmall_build.py classes on the node, both primes; class files data/w6_rsmall_n_construction_Q_p*_classes.json,
checks V3, V4): the 52 classes have rank 33 and 34 with R at both primes (by quadric: Q 13, Q_D 10, rho 10, E 10), the 21 line sums
vanish, the x_5-even parts vanish, the Eisenbud block of R has reduced rank 6 and passes the independent kernel evaluation, the
residue pairing of the surfaces equals k times the predicted matrix in all 52 x 52 entries (k = 160 at p = 251, 107 at p = 1009),
the pairings 3 <R', S'> are the same integers at both primes, 3 <R', R'> = 396 (R^2 = 282), and the exact Gram matrix of the 33
independent surfaces with R is positive definite (34 x 34). The second member (614, attempt 1; roles p = 2, (l_5, l_6) = (b_2, b_4),
(m_1, m_2, m_3) = (b_5, b_1, b_6), (ka, kb, kc) = (1, 0, 2), tau = (-1, -1, -1), e_rho = -1, kappa_eff = (-1, -1, 1), 293 monomials,
F(P_5) = -1) passes the same checks with the same ranks (check V2b).

## 3. The residual scheme V(w, D): six planted components and the non-Koszul part [T1 for the identities, T2 for the ranks]

With M_02 = 0 and M_01 = alpha l_1 l_2 (grid16t, grid16tt, grid16r, grid16e alike): on l_i = l_j = 0 for i in {1, 2} and
j in {4, 5, 6} one has w_2 = l_1 l_2 l_3 + c_2 l_4 l_5 l_6 = 0, w_1 = alpha l_1 l_2 Q + M_11 l_1 l_2 l_3 + M_21 l_4 l_5 l_6 = 0,
w_0 = Q_D Q and D = L_1 Q_D - alpha l_4 l_1 l_2 = L_1 Q_D, so the six planted surfaces V(l_i, l_j, Q_D) = S_{Q_D}(a_i, b_j) (named
S_Q2(a_i, b_j) on grid16r, S_QD(a_i, b_j) on grid16e; Q_2 = Q_D + alpha kappa l_1 l_2 agrees with Q_D on l_i = 0) are components of
the scheme V(w, D). Wave 3f had noticed the two with j = 4 (the column l_4). Machine checks (check V5, recomputed by the verifier
at both primes on every member): ideal membership of w_0, w_1, w_2, D in (l_i, l_j, Q_D) modulo p holds exactly for these six
planted surfaces and for no other planted surface; the Jacobian matrix of (w_0, w_1, w_2, D) has rank 3 at a general F_p-point of
each component (eight random points per component and prime), so the scheme is smooth of dimension 2 there and each component is
reduced (multiplicity 1 in the fundamental cycle). Where the rank drops [T1 for the formula]: at a point of S = V(l_i, l_j, Q_D) the
Jacobian rows are Q dQ_D, l_i' (alpha Q + M_11 l_3) dl_i + M_21 l_j' l_j'' dl_j, l_i' l_3 dl_i + c_2 l_j' l_j'' dl_j and L_1 dQ_D (i' the
other row, j', j'' the other two of l_4, l_5, l_6; M_21 = c_2 M_11 - L_1), so the rank is 2 exactly on the conics S cap {l_i' = 0},
S cap {l_j' = 0}, S cap {l_j'' = 0} (the intersections with the other three components through S) and on the quartic curve
S cap {c_2 alpha Q + L_1 l_3 = 0} (the intersection with the non-Koszul part), and at the points S cap {Q = L_1 = 0}. The random
points that showed rank 2 (two of 96 at p = 251 on the 549 member, one on the 614 member, two on the Wave 3g member, none at
p = 1009) all lie on these curves (check V5 records the flags), as the frequency about 7 / p predicts. Other surface components: on l_4 = 0 the scheme is l_1 l_2 l_3 = 0, l_1 l_2 (alpha Q + M_11 l_3) = 0, Q_D Q + M_10 l_1 l_2 l_3 = 0,
L_1 Q_D = 0, whose surface components are exactly V(l_i, l_4, Q_D); on l_1 l_2 = 0 they are the six above; so every further
component lies in the part R_nk = closure of V(w, D) minus the six surfaces, of degree 30 - 12 = 18 (the degree of V(w, D) is
fixed by the degree type of the resolution). Whether R_nk is irreducible was not tested [T3]; the class algebra below does not
depend on it.

Classes. The class of the reduced Eisenbud factorisation of (w, D) is the class of the fundamental cycle, [R] = [R_nk] + sum of the
six component classes, so [R_nk] = [R] - sum (the six are among the planted classes). Exact ranks in R(F)_12^{tau = +1}, identical at
p = 251 and p = 1009:

| member | rank(grid) | rank(R) | rank(grid + R) | intersection for [R] alone | rank of the residual-type span | rank(grid + residual-type span) | intersection | [R_nk] in the grid span |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Wave 3g grid16r | 36 | 1 | 37 | 0 | 7 | 37 | 6 | no |
| grid16r small ranges | 36 | 1 | 37 | 0 | 7 | 37 | 6 | no |
| grid16e 549 | 33 | 1 | 34 | 0 | 7 | 34 | 6 | no |
| grid16e 614 | 33 | 1 | 34 | 0 | 7 | 34 | 6 | no |

So the intersection of span([R]) with the planted grid span is zero for the single class and is exactly the span of the six
planted components (dimension 6) for the span of all residual-type classes; the non-Koszul part is independent of the grid in
every case. Pairings (bilinearity checks at both primes, check V5): 3 <R_nk', S'> = 3 <R', S'> - sum_c 3 <S_c', S'> holds entry by
entry, and 3 <R_nk', R_nk'> = 1044 on all four members (the two residues 40 mod 251 and 35 mod 1009 determine it; on grid16r
3 <R', S_c'> = -30 for the six components, so R . S_c = 0, and 1044 = 396 + 360 + 288 by bilinearity), which with R_nk . h^2 = 18
gives R_nk^2 = 402. So the non-Koszul part has the same numerical invariants (degree 18, self-intersection 402, orthogonal to the
six planted components in the sense R . S_c = 0) on the coupled and the uncoupled members.

## 4. What is exact and what is not

Exact over Z: Lemma 1 and the screening of the 1168 couplings (forced_double_roots is exact rational arithmetic on the fixed
planes and quadrics); the constructions grid16e and grid16r with all cofactor identities and F = w . g + D h; the coefficient
profiles; the predicted intersection matrices, their ranks, positive definite minors and determinants, the ranks of the relations;
the general-position and column-node conditions of the stored members; the identities exhibiting the six components. Modulo 251
and 1009 only: smoothness (which implies smoothness in characteristic zero), the non-Koszul tests, the Kapustin-Li classes, their
ranks, the residue pairings, the ideal memberships and Jacobian ranks on the components (the ideal memberships are inequalities
that hold over Z once they hold modulo a prime for the membership, and equalities that could in principle fail over Q only if a
generator lay in the ideal over Q but not modulo p, which the degree-by-degree linear algebra excludes for these primes). As in
Waves 3b to 3g it is assumed that classes computed modulo p are reductions of the characteristic-zero classes; for the planted
surface classes the independence over Q does not depend on this (exact Gram matrices of geometric intersection numbers, confirmed
by the residue pairing), and the statements about [R] and [R_nk] do.

## 5. Dead ends and caveats

- Couplings with tiny forms (sizes 2 to 25, 1088 of 1168) are all inadmissible by Lemma 1; no frame change helps (incidences are
  projective invariants, and the admissible couplings have inherently large coordinates in the frame where the twelve planes are
  small).
- In grid16e the first attempts with l_3, L_1 in {-1, 0, 1}^4 failed the column-node condition on 20 to 46 nodes; the remedy is to
  avoid the special points exactly (Section 2(c)); with L_1 in [-2, 2] only 2 percent of the attempts have an admissible L_1, with
  [-3, 3] about half.
- The modular filter over the listed nodes misses singular points elsewhere: the candidate with largest coefficient 482 was
  singular modulo 251 (x_5-odd part 0) although it passed every exact and modular node test; the towers are the final arbiter.
- The record step of the builder was wrong twice (the cofactor helper multiplied the fourth quadric into the three-quadric
  cofactors; a None scalar in the reduction writer); candidates were lost once, which is why the recipes of all candidates are now
  stored and a `certify` mode rebuilds them.
- The laptop was at load 120 to 190 on 16 cores during this session and the node at load 15 to 27 on 16 threads (two Wave 3g
  enumerators running); wall times in the logs overstate the cost.
- Not done [T3]: raising the span with R above 37 (the brief's item (c)); irreducibility of R_nk; a coupled member with small
  coefficients (impossible by Lemma 1 within the 1168 couplings; other coupling structures were not explored).

## 7. Verification record

verify_w6_rsmall_w3h.py --quick: 9 / 9 checks (V1, V5b, V2c, V2, V3, V4, V5, V6, V2b), exit 0, on the node (Linux x86_64, python 3.10)
in 14.6 s (receipt copied to logs/w6_rsmall_node/verify_w6_rsmall_w3h_quick.json) and on the laptop (Darwin arm64, python 3.12, load
above 100 on 16 cores) in 70.8 s of wall time (receipts/verify_w6_rsmall_w3h_quick.json, receipts/verify_w6_rsmall_w3h.json).
Quick mode uses the stored class files and recomputes everything exact (rebuilds of the members from their parts, the 52 + 60
cofactor identities, the screening of 200 couplings including all 64 admissible ones and the mechanism control modulo 251, the
predicted Gram matrices with their minors and relations, the six components with Jacobian ranks at eight random points each,
the span analysis at both primes, the planted faults). Full mode (node, log logs/w6_rsmall_node/verify_full_node.log, receipt
receipts/verify_w6_rsmall_w3h_full.json): 10 / 10 checks, exit 0, 1005.9 s on the node under load about 25: V1 rescreens all 1168
couplings (64 admissible, sizes 29, 31, 41, 42) and V7 recomputes the towers (smooth, odd part 730), the Kapustin-Li classes, normal
forms (equal to the stored ones), residue pairings (equal to the stored ones and to the prediction) and the six components of both
grid16e members at both primes (245 s, 303 s, 214 s, 206 s for the four prime-member pairs).

Planted faults (V6, all detected): a corrupted coefficient of F breaks a cofactor identity; V(a_1, c_1, Q) and V(a_3, b_1, Q_D) are
not on X while T(a_1, c_1) is; a random odd vector raises the rank 33 to 34, a dependent one leaves 33; the E-matching cyclically
shifted mismatches the residue pairing in 640 entries; l_3 through a special point produces 10 column double roots (the
obstruction mechanism reappears in grid16e as soon as the rows are not placed).

## 6. Files

| File | Contents |
| :--- | :--- |
| lib/w6rsmall.py | Lemma 1 screening (roles, column_node_points, forced_double_roots, screen), the grid16e construction (build_16e, cofactors, nodes, column double roots, the attempt routine, records, recipes, rebuild), the residual scheme (residual_components, jacobian_ranks_on_component, span_analysis) |
| w6_rsmall_build.py | modes screen, build16e, build16r, certify, classes (classes, normal forms, spans, lines, pairing with R and R_nk, components, intersection dimensions), analyse |
| verify_w6_rsmall_w3h.py | checks V1 .. V7; receipts/verify_w6_rsmall_w3h.json (+ _quick, _full) |
| data/w6_rsmall_couplings.json, data/w6_rsmall_admissible.json | the 1168 coupling data sets (cached) and the screening record |
| data/w6_rsmall_n_construction_Q*.json, data/w6_rsmall_n_1_construction_Q*.json | the two grid16e members: integer constructions, reductions, class files |
| data/w6_rsmall_r16_construction_Q*.json | the grid16r member with the smallest parameter ranges |
| data/w6_rsmall_ref_ruledR_p*.json | the reductions and class files of the Wave 3g member (copied for the residual analysis) |
| data/w6_rsmall_candidates_grid16e_n_seed20270503.json, data/w6_rsmall_build_*.json, data/w6_rsmall_certify_*.json | the 300 candidate recipes and the build records |
| logs/w6_rsmall_*.log, logs/w6_rsmall_node/ | local and node logs (diagnostic, screening, builds, classes) |
| scratch/w6rsmall_diag.py | the first diagnostic that located the forced singular points |
