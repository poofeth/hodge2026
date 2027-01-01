# Wave 2 Thread 2 Report: the Dwork block V_0 at Guillera's fiber psi = 5/3

## Bottom line

1. **Verdict:** REAL PROGRESS on the target class (it is now an explicit, certified rational Hodge class with exact lattice and de Rham coordinates), NEGATIVE FALSIFICATION of every tested construction mechanism for the cycle itself (planes, line families, isogeny-locus splitting at levels 2, 4, 5, 7, 19, generic matrix factorization families, induced-from-Q(sqrt19) structure), so the explicit surface or matrix factorization remains open.
2. **Metric vs baseline:** Hodge class omega' = (-43, 82, -102, 58, -13) in the integral monodromy lattice e_k = T_0^k delta, residuals below 1e-98 on all four period conditions versus no relation at the control point z = 1/20; self-intersection 4104 = 216 x 19; Guillera's operator 532 theta^2 + 126 theta + 9 applied to Omega is proportional to omega' with coefficients -9/532 and -126/532 reproduced to 29 digits (and the analogous statement holds at all four other Ramanujan or Guillera points tested). Baseline before this thread: only the conjectural existence of a 4 + 1 split. Cycle side: 0 candidate surfaces with nonzero lambda, against the required nonzero coefficient 26600/9 on (x_0...x_5)^2.
3. **Plain-English significance:** the thread proves (numerically, to 100 digits, with positive and negative controls) that V_0 at psi = 5/3 contains a Q-rational Tate class, identifies Guillera's 1/pi^2 polynomial as the de Rham coordinate vector of that class, and fixes the exact arithmetic structure (Tate class plus Asai transfer of a weight (2,4) Hilbert form over Q(sqrt19), not an induction), but it rules out all low-complexity geometric sources of the cycle and reduces the construction to a sharply constrained search (anti-invariant under the Cremona involution, no odd permutation in the stabilizer, rigid in psi).
4. **Next decision:** freeze planes, lines, coordinate-hyperplane surfaces, uniform isogeny loci and uniform multisections for this fiber; the one untested structural escape is a psi-special 2-parameter family of sextics T^6 - e_1 T^5 + ... - e_5 T + e_1^6/10^6 with square discriminant that does not deform with the constant 10 (equivalently a surface in the double cover of P(1,2,3,4,5) branched along the discriminant that is not pulled back from the base), so the corridor stays open only in that direction.

## 1. What the fiber actually is

The Guillera point is z0 = psi^(-6) = (3/5)^6 = 729/15625, i.e. 6 psi = 10 and F_{5/3} = sum x_i^6 - 10 x_0 ... x_5. The square class of 1 - z0 is 19, since 1 - z0 = 2^4 7^2 19/5^6. Point counts of the G_D-quotient M_psi = {(sum y)^6 = (6 psi)^6 prod y} give Tr(Frob_p | V_0) = #M_psi(F_p) - (1 + p + p^2 + p^3 + p^4) in O(p^3) time (`v0_trace_count.cpp`, brute force cross checked). Results (`verify_frobenius_structure.py`, `receipts/frobenius_structure_receipt.json`):

1. The normalized traces t_p = Tr/p^2 over 72 good primes below 400 have mean 0.83 +- 0.10 (8 sigma) and second moment 1.46, against mean 0.13 +- 0.11 and 0.01 +- 0.12 for psi = 2 and 3/2. This is the Sato-Tate signature of V_0 = Q(-2) + (4-dimensional piece), with a Galois invariant Tate class (trivial character).
2. With Tr(Frob_p^2) from F_{p^2} counts, the eigenvalues at the primes 11, 13, 23, 29, 37, 41, 43 (all inert in Q(sqrt19)) are {p^2, p^2, -p^2, b, bbar}, and at the split primes 17, 31 the two pair traces are conjugate irrationals. The sign of the middle eigenvalue equals the Legendre symbol (19/p) at all nine primes, so det V_0 = chi_19 p^10.
3. This pattern is incompatible with an induced piece (trace 0 at inert primes), with two Q-rational 2-dimensional pieces, with Sym^4 of an elliptic curve and with a weight 4 tensor weight 2 product, and it is exactly the Asai transfer of a Hilbert modular form of weight (2,4) over Q(sqrt19): V_0(5/3) = Q(-2) + As(rho_f)(1). The brief's phrase "splits off a 4D piece over Q(sqrt19)" is correct only in this Asai sense; the cycle must be Q-rational, not a Q(sqrt19) conjugate pair.
4. Guillera's second point psi^6 = -512000 carries a Tate class with a nontrivial character (mean 0, second moment 1.49), matching the sqrt5 in its constant 128 sqrt5/pi^2. A scan of 1957 rational values of psi^6 with numerator and denominator at most 40 finds no further Q-rational Tate signature.

## 2. The Hodge class, certified

`hyp_hodge_class.py` builds the Frobenius basis of the operator theta^5 - z prod (theta + k/6), continues it around the conifold z = 1, extracts the vanishing cycle delta, and works in the lattice basis e_k = T_0^k delta in which T_0 is the companion matrix of (T - 1)^5, T_1 is the Picard-Lefschetz reflection with (e_k . delta) = (2, 6, 21, 56, 126), and (T_1 T_0)^(-1) has characteristic polynomial T^5 + T^4 + T^3 + T^2 + T + 1 (checked to 1e-98). PSLQ on the conditions <omega', Omega> = <omega', theta Omega> = 0 returns

omega' = (-43, 82, -102, 58, -13), self-intersection 4104, (gamma_0 . omega') = -108 for the torus cycle gamma_0 = (1, -4, 6, -4, 1),

with a nonzero pairing against theta^2 Omega, and no relation at the control z = 1/20. The K3 control (1/4,1/2,3/4) at Ramanujan's z = -1/4 returns the class (-9, 8, -3) and nothing at z = 1/7. The same machinery finds Hodge classes at Guillera's other three points (z = -1/512000 for the same operator, z = -1/4 and -1/1024 for (1/2)^5). All receipts are re-verified from disk with exact Decimal arithmetic by `verify_hodge_class_receipts.py`.

## 3. Guillera's polynomial is the class

Writing theta^2 Omega = A Omega + B theta Omega + C omega' at z0, the computed coefficients are A = -9/532 and B = -126/532 to 29 digits, so

(532 theta^2 + 126 theta + 9) Omega(z0) = 532 C omega',  532 C (gamma_0 . omega') = kappa 375/(4 pi^2),

with kappa the torus period normalization. `verify_guillera_hodge_bridge.py` confirms the identical statement for all five receipts against the published polynomials (532, 126, 9), (5418, 693, 29), (20, 8, 1), (820, 180, 13) and (20, 3), with relative errors about 1e-28 and planted faults detected. The explanation is that a Galois invariant Tate class has a Q-rational de Rham realization, and the Griffiths residues Res((prod x)^k Omega_0/F^(k+1)) are Q-rational. Converting theta = -(psi/6) d/dpsi, the Tate class at psi = 5/3 is proportional to

81 Res(Omega_0/F) - 560 Res(x_0...x_5 Omega_0/F^2) + 26600 Res((x_0...x_5)^2 Omega_0/F^3).

So the V_0 projection of any realizing matrix factorization must be proportional to 26600/9 on (x_0...x_5)^2 relative to 81 on the (4,0) part; this is the exact target for `lam_psi` in `dwork_kl.py`.

## 4. Structure theorems that constrain the cycle

1. Transpositions act by -1 on V_0 and G_D acts trivially, so a surface stabilized by an odd permutation (times G_D) has zero V_0 component. The 360 Fermat cones in the coordinate hyperplanes and all transposition fixed loci are excluded.
2. The mirror M_psi fibers over B_psi = {nu1 nu2 = (9 psi^2 - s^2)^3} with fibers E_{nu1} x E_{nu2}, E_nu : (x + y + z)^3 = nu xyz, j = nu (nu - 24)^3/(nu - 27) (the X_0(3) universal curve, checked by point counts). The deck involution s to -s lifts to the cubic Cremona involution sigma(y) = (Y_2^2 y_{0,1,2}, Y_1^2 y_{3,4,5}) of P^5 preserving every M_psi; M_psi/sigma is a single fourfold independent of psi and M_psi is its double cover branched along {m = 9 psi^2}. Therefore sigma = -1 on V_0, and a surface contributes only if m - 25 is a square on it: even poles of m and a doubled fiber at m = 25. Every psi-uniform construction gives flat classes and zero V_0 component.
3. M_psi/S_6 = P(1,2,3,4,5) and H^4(M_psi/A_6) = Q h^2 + V_0 exactly, so the problem is equivalent to a non-pulled-back surface on the double cover of P(1,2,3,4,5) branched along the discriminant of T^6 - e_1 T^5 + e_2 T^4 - e_3 T^3 + e_4 T^2 - e_5 T + e_1^6/10^6.

## 5. Constructive searches performed and their outcome

| Mechanism | Tool | Result at psi = 5/3 |
|---|---|---|
| Planes on X_{5/3} | `fano_planes.sing`, F_31 and F_37 | none (empty Fano scheme in the covering chart) |
| Lines on X_{5/3} | `count_lines2.cpp`, `count_lines3.cpp`, p = 13 to 29 | only Fermat cone rulings (psi independent) plus a zero-dimensional set of lines meeting one {x_i = x_j = 0}; no psi-special surface |
| Isogeny-graph surfaces over N-isogeny loci in B_psi | `isogeny_locus.py` (N = 2, 4, 5, 7 over Q), `isogeny_locus_modp.py` (N = 19 mod 101, 103, 107) | same factor structure at psi = 5/3 as at psi = 2, 7/5, 4/3; no splitting |
| Generic rank 6 determinantal matrix factorizations (Family 1, tau = -3) | `verify_kl_v0_functional.py` | lam = 0 at six primes (flatness) |
| Rational points of height <= 10 on the affine mirror | `rational_points_mirror.cpp` | 9102 points at 6 psi = 10 against 6057 to 9714 at controls; no excess |
| Induced-from-Q(sqrt19) 4-dimensional piece (brief's premise) | `verify_frobenius_structure.py` | refuted (trace -5 at the inert prime 11) |

## 6. Files

Verifiers (all executable with `python3 -B`, each with positive and planted negative controls): `verify_kl_v0_functional.py`, `verify_frobenius_structure.py`, `verify_hodge_class_receipts.py`, `verify_guillera_hodge_bridge.py`. Receipts in `receipts/`. Raw traces and scans in `data/`. Tools: `v0_trace_count.cpp`, `v0_trace_count_q.cpp`, `dwork_kl.py`, `hyp_hodge_class.py`, `isogeny_locus.py`, `isogeny_locus_modp.py`, `fano_lines.sing`, `fano_planes.sing`, `count_lines.cpp`, `count_lines2.cpp`, `count_lines3.cpp`, `rational_points_mirror.cpp`. Sequential notes in `LAB_NOTES.md`.
