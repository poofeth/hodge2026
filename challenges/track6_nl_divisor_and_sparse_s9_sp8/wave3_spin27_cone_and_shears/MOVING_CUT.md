# Recovering a bounded complex at a moving rational cut

We work with polar shifts of the [small push terms](SMALL_PUSH.md) on \(B=E_i^{16}\). An input at rational exponent \(v\) with error \(\delta\ge0\) has the coresolution tests of that proof, with the shift removed, on a common multiplication cover. Namely its first sixteen polar exponents for the corrected block and its dual are bounded above by \(\delta\) in the original units. We allow fixed-exponent sums, extensions and summands satisfying the same cohomology tests. Use the closed interval \([v-\delta,v+\delta]\). The interval of a pure rational polar block may be a point. For example a bundle that splits on the cover into flat translates of the same polar line has error zero. All lists are finite at each member of the sequence.

The terms of a three-term complex are built from such blocks, on \(B\) or restricted to the fourfold \(X\). Take direct sums or filtrations ordered by decreasing exponent, including the blocks used in each extension. A **cut** is a rational number in none of the intervals. All maps preserve the parts above the cut. Indeed the difference from any higher block to a lower one is strictly negative including both errors. Hom and first Ext in that direction vanish by the cover test and, on \(X\), the negative Koszul calculation. On any range of intervals of total width less than \(t\), the corresponding graded complex on \(X\) lifts to one on \(B\). For this, every Hom bundle twisted by any negative Koszul power has the strict negative test. Restriction is an isomorphism on Hom and first Ext, giving the extensions, arrows and zero product. No bound on the ranks is assumed.

## The assertion

Fix a rational number \(s\) and take cuts \(q_l>s\) with \(q_l\to s\). Let \(K_l\) be one of the following.

1. A bounded family of three-term complexes on \(B\) as above.
2. The pushforwards from \(X\) of a bounded family of three-term complexes on \(X\) as above. In this case require the intervals above \(q_l\) to lie below \(q_l+t\).

Write \(P_l\) for the ambient complex of the upper part. In case 2 it exists by the width condition just given. We have a map \(P_l\to K_l\), in case 2 by restriction and inclusion. The **\(P_l\) form a bounded family**, even when the distances from the cuts tend to zero arbitrarily fast and the denominators of the cuts grow. In case 1 the upper subobject with its map to \(K_l\) is independent of the particular cuts sufficiently close to \(s\) on this side, among cuts outside all intervals. A dual assertion holds below \(s\) in case 1.

Here boundedness refers to finite type families of perfect complexes as in [the integer proof](FOURIER_LEVELS.md). The individual terms of \(P_l,K_l\) can be unbounded. A monad on \(X\) with bounded output is an example for case 2.

## The rational test via a varying isogeny

Take a **fixed** multiplication by \(m\) with \(m^2s\) integral. Pull back and remove \(\Theta^{m^2s}\) throughout. The cuts become \(u=m^2(q_l-s)=a/b>0\), and \(u\to0\). The cuts of the fourfold now have exponent \(m^2t\). We suppress this fixed change in the notation until the last step. Denote the normalized Poincare transforms in the two directions by \(\Phi,\widehat\Phi\), and use the functor
\[
         \Psi_{a,b}(T)=
        \widehat\Phi\left([a]^*\Phi(T)\otimes\widehat\Theta^{ab}\right).
                                                                        \tag{1}
\]
On derived fibers this functor tests a twist by \(-u\) in the current units. In fact \([a]^*\Phi(T)=\Phi([a]_*T)\) by base change and the biextension identity. At a point \(x\) the right side of (1) has derived fiber
\[
          R\Gamma\left(T\otimes
                       [a]^*\widehat\Phi(\widehat\Theta^{ab}
                                             \otimes\mathcal P_x)\right).
\]
The second factor is a bundle splitting after a further cover with exponent \(-a^2/(ab)=-u\), by the transform of the positive line as in [the Serre tests](FOURIER_LEVELS.md). This computation works also for a pushed-forward complex on the fourfold.

By the strict cut inequalities, \(\Psi_{a,b}(P_l)\) has cohomology in degrees \(-1,0,1\). In case 1 the cone of the upper map transforms into degrees at least 15, since all lower terms have the negative test. In case 2 the lower part on the fourfold and the cone of restriction of the upper part both transform into degrees at least \(16-12-1=3\). Indeed for the latter, the first negative Koszul twist takes every upper block strictly below the cut. The bounds on all derived fibers give the same bounds for the cohomology sheaves by local cancellation of units. We obtain a canonical identification with the map to the whole object
\[
             \Psi_{a,b}(P_l)=\tau_{\le1}\Psi_{a,b}(K_l).               \tag{2}
\]

On the other hand \(Q_l=\Phi(K_l)\) is bounded. For every cohomology sheaf \(W\) of these objects,
\[
           \widehat\Phi\left([a]^*W\otimes\widehat\Theta^{ab}\right)
                       \text{ is a bundle in degree zero}             \tag{3}
\]
once \(b/a\) is sufficiently large for the bounded family. To see this use seventeen terms of resolutions by bounded sums of fixed negative polar lines, obtained by uniform generation. Their twists upstairs have exponents \(ab-a^2c>0\) for all the exponents \(-c\) used. The remaining kernel in degree \(-17\) cannot give higher cohomology. This proves the all-flat-twist higher vanishing. Constancy of Euler characteristic and base change give (3). This proof does not apply Serre vanishing to an uncontrolled collection of pullbacks.

Apply (3) through the truncation triangles of \(Q_l\). The right side of (2) is the image under \(\widehat\Phi(-\otimes\widehat\Theta^{ab})\) of \([a]^*\tau_{\le1}Q_l\) with its truncation map. Invert that equivalence. We conclude that the **actual map**
\[
                            \Phi(P_l)\to Q_l
\]
becomes the upper truncation through degree one after the flat pullback \([a]^*\). Thus it already is that truncation before pullback. Indeed faithful flatness detects the vanishing above degree one in the source and the isomorphisms in degrees at most one. This step is what allows unbounded denominators in the cuts.

The fixed initial pullback and twist are the only changes left. Inverting \(\Phi\) bounds the transformed upper complexes, then undoing the fixed twist and taking the trace summand after the fixed finite push bounds the original \(P_l\). These boundedness operations are explained in [the integer proof](FOURIER_LEVELS.md). For two cuts on the same side, the transition between upper parts induces an isomorphism after the fixed changes, since both maps to \(Q_l\) are the same truncation. Hence the transition is an isomorphism by faithful flatness. On \(B\) one may dualize the entire complex to handle lower quotients, with reflected exponents. All inequalities persist for sufficiently close cuts outside the intervals. In case 2 we only need boundedness of the upper complex.

## Passing across a fixed range of exponents

Suppose the maximum length of a connected component of the union of the closed intervals tends to zero on a fixed compact range, including a neighborhood of both endpoints. Then one can choose cuts approaching any specified interior rational \(s\) from above, or from below. Indeed each finite union is closed, and an interval avoiding its complement lies in just one component. This remains true when all the reciprocal integer probes in a prescribed short range are blocked.

Consequently a bounded output on \(X\) gives bounded ambient complexes in slabs between finitely many moving cuts chosen this way, as long as their limiting separations are strictly less than \(t\). Start with the top slab and use case 2. Quotienting by that upper part is a cone of a map between bounded families on \(X\), so the proof iterates. If the original levels were unbounded but the component lengths tend uniformly to zero, first choose high and low cuts beyond the uniform coresolution exponents for the bounded output and its dual. Remove the resulting two ends by [the end removal argument](FOURIER_LEVELS.md). It uses only the strict downward Hom and first Ext vanishings, and those from the entire high part towards the output or its dual. This requires no fixed lower bound for the gap. Thus only one bounded range of exponents needs subdivision.

[Check 196](receipts/196_moving_cut.json) tests the two scaling factors, the Koszul gap, the use of the actual map under a growing pullback, and a family of intervals obstructing all the specified reciprocal probes.
