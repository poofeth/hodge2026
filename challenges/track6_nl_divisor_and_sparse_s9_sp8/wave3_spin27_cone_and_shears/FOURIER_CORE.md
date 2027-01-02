# What has to happen at the limiting twist

There is a stronger test than counting [the colliding rational twists](COLLIDING_LEVELS.md). It works even if arbitrarily many twists approach one value. We require the small terms in the group to be ordered as a complex on \(B\) into positive, central and negative parts as described below. It is an assertion about the actual differential. A decomposition of the character alone would not suffice.

Use a bounded sequence \(P\) of three-term ambient complexes satisfying [the real limit condition](REAL_LEVELS.md) at one rational value \(\lambda\). As in that result take a fixed multiplication cover clearing \(\lambda\) and remove the common shift. We write \(P\) for the result. In particular the errors and the distances of the remaining polar exponents from zero tend uniformly to zero. Suppose in this sequence the corrected second character has the form
\[
            \operatorname{ch}_2(P)=Y Z-c\theta^2/2,\qquad Y>0 .
                                                                         \tag{1}
\]
By boundedness take fixed characters on a subsequence. The matrix sign gives \(c\ge 8Y\). In any putative bounded-output sequence of the type in [the collision proof](COLLIDING_LEVELS.md) with finitely many distinct limiting values in a fixed central interval and gaps beyond it, one of the groups must have (1). The same proof works for that conclusion without a bound on the number of terms in each group. The interval must include the fixed region used to remove the two ends. Alternatively (1) may be tested on any single bounded family satisfying the assumptions above.

Let there be a filtration by subcomplexes with successive quotients \(P_+,P_0,P_-\) in this order, each with terms in \(-1,0,1\). Every term of \(P_+\) must have cohomology only in degree zero after every flat twist. For \(P_-\) use only degree sixteen. For example, assign terms with polar exponents strictly above their individual error bounds to \(P_+\), and those strictly below the negative of those bounds to \(P_-\). The remaining terms are the central part \(P_0\). One can also leave additional terms in \(P_0\). All its terms must still satisfy the small bounds of the whole group about zero. The filtration hypothesis holds if the maps preserve the three parts, including automatically where each separating gap exceeds the sum of the corresponding errors. If this fails one must take a larger central part or check the maps themselves.

The following conditions are necessary.

* In the derived category \(P\) is a direct summand of \(P_0\). In fact an explicit truncation of the Fourier transform of \(P_0\) recovers \(P\) independently of the off-diagonal maps.
* The central part needs both outside degrees. It must have middle cohomology after flat twists along an entire surface in the dual torus. At a general flat twist on that surface, the hypercohomology of \(P_0\) is nonzero **in every degree from 1 to 15**.
* The group of flat lines \(L\) for which \(P_0\otimes L\simeq P_0\) has **uniformly bounded order**. In particular the entire central complex cannot come from a single growing multiplication push with its maps. Even a single symmetry whose order tends to infinity is excluded.

## Recovering the summand

Write \(F=\Phi(P), A=\Phi(P_+), Q=\Phi(P_0), C=\Phi(P_-)\), and \(G\) for the transform of the nonnegative subcomplex. Use \({}^\vee\) for the derived dual on the dual torus. The two probes of [the Fourier proof](FOURIER_LEVELS.md) give ordinary sheaf cohomology bounds
\[
          F\in D^{[15,17]},\qquad F^\vee\in D^{[-1,1]} .
\]
The two outside transforms \(A,C\) have **Tor amplitudes** in \([-1,1]\) and \([15,17]\) respectively by the condition on all flat twists. We have triangles
\[
               G\longrightarrow F\longrightarrow C,\qquad
               A\longrightarrow G\longrightarrow Q .
\]
The map \(F\to C\) vanishes since its dual goes from \(D^{\le-15}\) to \(D^{\ge-1}\). Hence \(G\simeq F\oplus C[-1]\), in degrees at least fifteen. The map \(A\to G\) vanishes as well. Thus
\[
           Q\simeq F\oplus C[-1]\oplus A[1],\qquad
           F\simeq \left(\tau_{\ge-1}
                      \big((\tau_{\ge15}Q)^\vee\big)\right)^\vee .      \tag{2}
\]
In particular the object on the right is functorial even without choosing splittings. These are truncations of cohomology sheaves. Truncating fibers over points would not give (2). Inversion proves the summand assertion.

At the generic point of a two-dimensional component of the support of \(F\), the local ring of the dual variety is regular of dimension fourteen. The only possible cohomology of \(F\) is a nonzero finite length module in degree 15, by the two bounds and duality as in [the support calculation](FOURIER_LEVELS.md). The module has projective dimension fourteen by depth, and a minimal free resolution cannot have a gap. Its derived residue fiber thus has nonzero cohomology in every degree from 1 through 15. This persists at general closed points of the component by semicontinuity and gives the same nonvanishing for \(Q\), by (2).

If \(P_0\) had terms only in degrees \([i,j]\) of width at most one, apply the two probes to its summand \(P\). The uniform Serre choice is for the bounded \(F,F^\vee\), while the degree bounds on sections come from the terms of \(P_0\). This gives intervals \([16+i,16+j]\) and \([-j,-i]\) for \(F,F^\vee\) respectively, forcing support codimension at least \(16+i-j\ge15\). This rules out (1). With the middle term missing the central complex is a direct sum of its two extremes. Apply the functor in (2) separately. Its outputs are summands of \(F\), hence bounded, and their inverse transforms are summands of the respective one-term pieces. To justify the last statement, use the two vanishing maps proving (2), or the following direct argument. The low summand \(A[1]\) in \(Q\) is its entire truncation below 15, with split truncation triangle. On each summand of \(Q\) the truncation triangle splits as well, since its connecting map is a summand of zero. Apply the same argument to the truncation after dualizing. The probe argument thus excludes a missing middle term too.

## A uniform bound on symmetry

Let \(S\) be the reduced union of surface components of the support of \(F\). It is nonempty by (1). A flat line symmetry of \(P_0\) induces a translation symmetry of \(Q\) and hence by (2) of \(F\) and \(S\). The total degree of \(S\) in a fixed very ample embedding is bounded by the degree \(D\) of the effective cycle \(-\operatorname{ch}_{14}(F)\), which counts the generic lengths. These degrees are bounded along the sequence.

The stabilizer of \(S\) is finite. Otherwise its connected part would supply a fixed nonzero tangent vector \(v\) in every general tangent plane of every component. The matrix of the averaged surface cycle would have rank at most fifteen, since all corresponding bivectors lie in \(v\wedge\mathbb C^{16}\). This uses the complementary matrix identification from [the Fourier proof](FOURIER_LEVELS.md), up to transpose. But the eigenvalues of the matrix in (1) are
\[
                 c+48Y,\quad c-8Y,\quad c+8Y,\quad c,
\]
of multiplicities \(1,21,63,35\). Its rank is at least 99.

There is even the elementary bound \(D^3\) on the size of the stabilizer. It is the intersection of the translates \(S-z\) for \(z\in S\). Inclusion of a translate in \(S\) gives equality because the translates have the same finite number of irreducible components of the same dimension. Start with one such surface union of degree at most \(D\). For each positive-dimensional component choose one further translate that does not contain it, possible since the intersection is finite. The total degree of the new components is at most \(D^2\) by the projective Bezout inequality. Keep isolated points. Repeat on the remaining curves for the bound \(D^3\). All translates have the same degree in the fixed embedding.

For example if \(P_0=[a]_*M\) with all maps obtained by the same push, every flat \(a\)-torsion line preserves it by projection formula. This excludes \(a\to\infty\). The assertion still holds when the symmetry is verified on an object before clearing a fixed denominator, since pullback by the fixed multiplication can lose at most its fixed kernel. In checking this condition, arbitrary maps between the pushed terms may break the symmetries.

There is a variant for a direct sum of central complexes with **different** symmetry groups. The functor (2) splits \(F\) accordingly, and any nonzero summand supported on a surface has an effective cycle with the same sign as the total, of degree at most \(D\). If a subgroup of \(a\)-torsion of order \(h\) preserves this summand, then
\[
                               h\le D a^4 .
\]
Indeed pushing its reduced surface union down by multiplication by \(a\) gives degree at most \(Da^4\), while every generic point of its image has at least \(h\) preimages by the free translations. Thus even the direct sum of unrelated growing multiplication pushes is impossible when the maps respect that sum. This last bound works without the rank 99 estimate on the individual summands.

[Check 195](receipts/195_core.json) tests the two truncation directions, the short-complex cases and both symmetry bounds. The binomial fiber counts in the receipt illustrate a general surface of multiplicity one. The proof of nonvanishing does not presume multiplicity one.
