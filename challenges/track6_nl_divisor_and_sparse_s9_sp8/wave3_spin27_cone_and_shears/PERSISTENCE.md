# What happens to the large positive subbundle under deformation

The [rank-eight compression](FIXED.md) produces \(V=U\oplus K\) with a large positive half \(U\) of rank four. For general choices in this construction, \(U\) persists uniquely as a subbundle under arbitrary small deformations of \(V\). The degree in [the boundedness test](DEGREE.md) cannot be reduced by breaking the splitting locally. The other half need not stay a direct summand.

There is also a converse deformation statement for one fixed determinant. With the choices below, an equisingular deformation over any local Artin period base forces both original ambient bundles \(D_+,D_-\) to deform over that base. This allows arbitrary changes of the sections and of all lower jets of the central matrix. Conversely lifts of the two bundles give some equisingular lift. This strengthens [the specified-jet obstruction](MISSING.md) for these generic presentations. It is a criterion for existence over a given base. It does not assert uniqueness of the matrix or of the two ambient lifts.

## Generic choices in a fixed presentation

Use any of the integral levels in [the seven-branch construction](TOWER.md). Start with an actual expression \(y=[D_+]-[D_-]\) on the ambient scheme, and pad both sides by the same trivial lines to have common rank \(s\ge5\). Take the central cuts sufficiently high after fixing this pair. The restriction maps on
\[
       H^i(B,\operatorname{End}D_{\pm,0})\to
       H^i(X,\operatorname{End}(D_{\pm,0}|_X)),\qquad i=1,2
\]
are isomorphisms by the Koszul resolution, since the negative terms contribute only from total degree four onwards. Throughout this argument the subscript zero refers to the central fiber.

On \(X\), with \(H\) of class \(e\theta\), put the two sides of the five-term Koszul expression into \(E,F\). In \(E\) use \(\binom5j\) copies of \(D_+\otimes H^{ja}\) for \(j=1,3,5\) and \(\binom5j\) copies of \(D_-\otimes H^{ja}\) for \(j=2,4\), all restricted to \(X\). Interchange the signs for \(F\). Choose \(a\) sufficiently large. This gives equal ranks \(r=31s\) and the same class difference on \(X\). With \(k=r-4,\ h=r+4\), use general maps
\[
             g:\mathcal O^k\longrightarrow E,\qquad
             f:\mathcal O^h\longrightarrow F,\qquad
             U=\operatorname{coker}g,\qquad K=\ker f .
\]
Both are of maximal rank everywhere by generation and dimension. The central choices can be made by sections over the given base, by Serre vanishing and base change.

The determinants of \(D_+\) and \(D_-\) agree. If the first-order spin variations are present, their central class is \(u\theta\) by the two-form test. Consequently
\[
        c_1(U)=d\theta,\qquad d=31u+80s a e\ \ge\ 49s a e ,
\]
where the inequality follows from generation of \(D_+\otimes H^a\) on \(X\). This is the positive degree that will persist. For fixed cuts and fixed \(s\), increasing the auxiliary powers cannot give a bounded-degree shortcut.

## The mixed linear map

All groups in this section are on the central \(X\). We claim
\[
                    \operatorname{Hom}(U,K)=
                    \operatorname{Ext}^1(U,K)=0 .                    \tag{1}
\]
For the Hom group use the inclusion into \(K\)'s trivial presentation and \(H^0(E^\vee)=0\). Compute the Ext group by representing \(U\) by \([\mathcal O^k\to E]\) in degrees minus one and zero, and \(K\) by \([\mathcal O^h\to F]\) in degrees zero and one. The Hom complex has terms
\[
        (E^\vee)^h,\qquad
        \mathcal Hom(E,F)\oplus\mathcal O^{hk},\qquad F^k
\]
in degrees zero, one, two. Both \(H^0\) and \(H^1\) of the first term vanish by the high twists and duality. Thus the first Ext group is exactly the kernel of
\[
   (p,c)\ \longmapsto\ p g-f c,\qquad
   \operatorname{Hom}(E,F)\oplus\operatorname{Mat}_{h,k}(\mathbb C)
                         \longrightarrow H^0(F)^k .                    \tag{2}
\]
Keeping the constant matrix \(c\) matters. Separate injectivity of the two terms need not imply this simultaneous injectivity.

Here is a specialization proving that (2) is injective on a nonempty open set. The specialization itself need not give subbundles.

1. Make \(g\) vanish at two distinct points. At these points choose the values of \(f\) jointly injective as a map from \(\mathbb C^h\) to the sum of the two \(F\)-fibers. This is possible since \(h\le2r\). Equation (2) in the kernel forces \(c=0\).
2. Use the first \(r-s\) columns of \(g\) entirely in the summands of degrees \(a,2a,3a,4a\) in \(E\). Require full span of those summands at a third point. This gives full span on a dense open set. Thus \(p\) vanishes on those summands.
3. Every map from the top summand \(D_+(5a)\) into the lower summands of \(F\) vanishes by Serre duality and high twist. The top-to-top maps form the fixed space \(\operatorname{Hom}(D_+|_X,D_-|_X)\). Choose finitely many distinct further points and one vector in each indicated source fiber detecting all such maps. This is possible by successively detecting a nonzero member of the remaining space at a fresh point. Prescribe those vectors, in local line frames, on one of the \(s-4\) remaining columns of \(g\) going into the top summand. Hence \(p=0\).

The points and detecting vectors may be fixed before the large power \(a\). Evaluation of the required sections at these finitely many points is surjective for large \(a\). Injectivity in (2) is open, so it holds together with the maximal rank requirements since the parameter space of sections is irreducible. This proves (1).

## Passing through all Artin orders

Suppose \(V\) deforms with \(X\) over a local Artin base. For a small extension, local splittings lift the existing rank-four subbundle locally. The failures of agreement in the lower off-diagonal block give a one-cocycle in \(\mathcal Hom(U,K)\) tensored with the small kernel. Its first cohomology is zero by (1), and the possible corrections differ by the zero Hom group. This lifts \(U\) uniquely as a subbundle and gives the quotient deforming \(K\). Iterating works over every Artin base. In analytic families the same statement holds locally, by the relative Quot space, which is etale at this point by the two vanishings. The positive degree is constant there. In particular an arbitrary small perturbation cannot give a slope-semistable central representative, even though the sum of the first characters vanishes.

Next suppose the central determinant in [the construction](JETS.md) deforms equisingularly in its prescribed line. Use its unreduced eight-column presentation. Choose the final twist large after fixing \(V\). At every small extension [the determinant resolution in Wave 2, Section 2](../../../docs/WAVE2_SPIN27_FIVEPLANE_BUNDLE_AND_FOURFOLD_GYSIN.md) lifts a presentation matching the given section up to projective normalization. The hypotheses \(H^1(V(l))=H^2(V^\vee(-l))=0\) hold in the chosen polar units. Its source may vary. Untwisting the target gives a lift of \(V\), so the preceding argument gives lifts of \(U,K\).

Recover \(E\) and \(F\) from these two lifts. The [small-extension argument for the two orientations of a presentation](KERNEL_SLICE.md) applies since \(\operatorname{Ext}^2(E,\mathcal O^k)=\operatorname{Ext}^2(F,\mathcal O^h)=0\) by duality. More explicitly, the lift of \(U\) permits a lift of its extension by \(\mathcal O^k\), allowing the kernel bundle to deform. The obstruction of that kernel maps injectively by composition with the extension, and the same exact sequence makes the choices of its first-order lift surject onto the remaining extension error. From the lift of \(K\) one lifts the middle bundle in \(0\to K\to\mathcal O^h\to F\to0\) and the injection, again allowing the middle bundle to deform. The obstruction map for the middle bundle into the obstruction group for the injection is injective by the stated vanishing, and its first Ext maps onto the group of lifting errors. The cokernel stays locally free.

The degree-five summand in each of \(E,F\) occurs **once**. Its cross first Ext in both orders with every lower summand is zero by the large gaps between the twists, Serre vanishing and duality. Thus it lifts as a summand. Indeed at every small step the two off-diagonal overlap errors can be removed by one-cochain vanishing in cohomology, or equivalently by changing the local frames. Untwisting gives lifts of \(D_\pm|_X\). Finally those lifts arise from ambient lifts with the specified restrictions. Use the restriction isomorphisms at the start at each step. Injectivity in degree two gives existence and surjectivity in degree one adjusts the restriction to the desired lift.

Conversely given lifts of both ambient bundles, restrict and make the same five-term sums. Lift the two matrices using the high positive twists, and take the quotient and kernel. If the determinant of their sum needs correction, twist the rank-eight bundle by the inverse eighth root of its determinant, trivialized at the starting fiber. Such a root exists on the infinitesimal relative Picard kernel by the logarithm in characteristic zero. Lift the final columns by high twist. Transversality gives an equisingular determinant. The argument also works relative to a smaller fixed jet when all initial presentations and determinant identifications there are retained.

Thus for this generic presentation the image in the Artin period bases is controlled by the **individual ambient bundles** even when all jets of the matrix are allowed to vary. This identifies a restriction on the compression method. It does not preclude a better choice of ambient bundles, special generators for which (1) fails or a different central divisor.

[Check 113](receipts/113_persistence.json) verifies the five-term ranks and the coefficient 80, and tests (2) on an explicit polynomial model. Its combined 212 columns are independent. A planted change preserving the two separate injections leaves a two-dimensional kernel of the combined map.
