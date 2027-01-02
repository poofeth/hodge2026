# Arbitrary twists of a short complex with flat factors

Keep the abelian scheme \(\mathcal B\) and its fourfold \(\mathcal X\) over any of the complete local bases \(S_h\) of [the joined family](TOWER.md). Write \(\iota\) for the inclusion and \(H\) for the relatively very ample polar line. In this note a bundle with flat factors means a successive extension of lines in \(\operatorname{Pic}^0\) on the central fiber.

Let \(C\) be a perfect complex on \(\mathcal X\) whose **central derived restriction** has cohomology bundles with flat factors, in degrees \(-2,-1,0\). Suppose their ranks are bounded. Write \(a\) for the signed rank. Then for any integer \(u\)
\[
                       H^{-u}([C]-a)                                  \tag{1}
\]
has a presentation as a difference of two bundles from bounded central families over the same base. There is no need for the cohomology bundles to deform separately, locally freely or flatly. The calculation gives at most 35 differences of complexes before turning the answer into bundles. It works in ordinary integral \(K_0\).

## Lifting off the fourfold

Write \(X\subset B\) for the central fiber. Every flat line on \(X\) is a restriction from \(B\), by weak Lefschetz for \(H^1\) and the exponential sequence. For a bundle \(M\) on \(B\) with flat factors the cone of restriction
\[
                  R\Gamma(B,M)\longrightarrow R\Gamma(X,M|_X)
\]
has cohomology only in degrees at least four. Indeed the Koszul resolution for the twelve polar cuts has negative terms starting in degree \(-12\) and each acquires cohomology only in degree 16. The argument passes to extensions by their long exact sequences. It applies also to Hom bundles of this kind. It follows first by induction on the filtration that every bundle with flat factors on \(X\) is the restriction of one on \(B\).

For complexes of these bundles, including those built just by triangles with the indicated cohomology bundles, the analogous cone for derived Hom has cohomology only in degrees at least \(4-l\), where \(l\) is the span between the largest and smallest degrees used. Indeed a pair of pieces in degrees \(i,j\) shifts the lower bound to \(4-i+j\). Apply triangles in both arguments. For \(l\le2\), Hom and first Ext are isomorphic under restriction and second Ext maps injectively. Induct on the cohomology truncations of \(C_0\). The connecting class for adding a cohomology sheaf is a first Ext from that sheaf in its indicated degree to the lower truncation, so it comes from the product. This produces a central complex on \(B\) with restriction \(C_0\), with the lifted bundles as cohomology.

It also produces a lift \(\widetilde C\) on \(\mathcal B\) with \(L\iota^*\widetilde C\simeq C\). Here are details concerning the infinitesimal bases. Use [Lieblich, Theorem 3.1.1 and Corollary 3.1.2](https://arxiv.org/pdf/math/0502198#page=12). Over a small extension the obstruction upstairs is in the central second self-Ext tensored with the small kernel. Restriction carries it to the obstruction downstairs, which vanishes. Injectivity therefore gives a lift. The lifts form a torsor under the corresponding first Ext, so change the chosen one to obtain the prescribed lift below, retaining the identification at the smaller order. These comparisons use naturality under derived restriction. In the construction by the base extension triangle in sections 3.2 and 3.4 of that paper, derived pullback commutes with the triangle, its connecting map and the torsor action. The two squares with the smaller base are Tor independent because both families are flat over the base. Equivalently one can restrict the local free resolutions and the errors of their lifted differentials and overlap maps.

Iterate over powers of the maximal ideal. Algebraize the compatible complexes by [Proposition 3.6.1](https://arxiv.org/pdf/math/0502198#page=19) of the same paper. The complex is perfect by the derived fiber criterion on the center and properness. The compatible identifications algebraize too. Indeed the derived global Hom for perfect complexes on either family is a perfect base complex with derived base change, by [cohomology and base change](https://stacks.math.columbia.edu/tag/0A1G). On a finite free model compatible Hom classes come from the complete ring, by the inverse limit sequence and the descending chain condition on images at each finite level. An isomorphism on the central fiber suffices to test the resulting map by Nakayama and properness. This argument does not require vanishing of negative self-Ext.

## A polynomial of degree four with values in integral K-theory

Put
\[
        f(n)=[\,L\iota^*[n]^*\widetilde C\,],\qquad
        x=[H^{-1}]-1,\qquad \Delta f(n)=f(n+1)-f(n).
\]
The notation for multiplication pullback includes the derived pullback at zero. Thus \(f(0)=a\), since a perfect complex over a local base has class its signed rank. We will use
\[
          x^j\Delta^k f(n)=0\qquad(j+k\ge5,\ j,k\ge0).                 \tag{2}
\]

Let \(\widehat{\mathcal B}\) be the dual abelian scheme and \(\mathcal P\) the normalized Poincare line. Write \(\widetilde C\) as the transform from the dual of a perfect complex \(D\). We recall why this inversion holds over this base. With the dual line for the other transform and a shift by 16, the convolution kernel is obtained by pulling the direct image of the Poincare line back by the difference map and shifting by 16. This follows by the biextension identity, base change and the projection formula. The direct image before shifting restricts on the central fiber to a skyscraper at zero in degree 16 by [Mukai, Theorem 2.2 and its proof](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). The same direct image is perfect with derived base change over the family.

After shifting, this gives a sheaf flat over the base by the fiber criterion. More explicitly a complex of vector bundles exact except at degree zero on the closed fiber reduces locally to a resolution ending in degree zero by canceling surjective differentials. Flatness of each successive cokernel follows from fiber injectivity starting at the left end. Properness extends the assertion from a neighborhood of the closed fiber. Its support is finite, since it is proper with finite closed fiber over a local base and the positive-dimensional fiber locus is closed. Its direct image to the base is free of rank one. Thus the sheaf is a line on a section. This section is zero even on the nilpotents. Pull back by the zero section and take ordinary cohomology in degree zero. By normalization and base change this is \(R^{16}\widehat\pi_*\mathcal O_{\widehat{\mathcal B}}\), a line on the base by duality. For a line on another section it would be a line modulo the ideal of coincidence. That ideal must be zero. The harmless line from the local base is free. The convolution kernel is therefore the diagonal sheaf as asserted.

For the resulting \(D\), its central support is finite. The transform of any central flat line has support at just one point by the vanishing of cohomology for all other flat twists. Extensions, triangles and shifts preserve finite support. On \(\mathcal X\times\widehat{\mathcal B}\), write \(p,q\) for the projections and \(P\) for the restriction of the Poincare line. Then
\[
                  f(n)=p_!\big([P]^n [q^*D]\big).
\]
Indeed multiplication on the first variable raises the kernel line to that power. The formula for \(n=0\) also follows by derived base change. A factor \(\Delta\) inserts \(P-1\), and \(x\) inserts \(p^*H^{-1}-1\).

Any five line differences kill \([q^*D]\). To verify this first take relatively generated lines and choose five sections with no simultaneous zero on the **support on the closed fiber**, of dimension at most four. This uses the infinite residue field and relative generators. There is no common zero on the support anywhere by properness over the local base. Tensor their Koszul complex with \(q^*D\). It is acyclic, proving the identity. For arbitrary lines write each difference using two sufficiently positive lines as in [the line correction](FLAT_CORRECTION.md). This proves (2). No regular embedding of the support, algebraic cycle computation or rationalization is needed.

## Compressing a large integer

Expand (1) as
\[
             \sum_{j=0}^3 \binom uj x^j\Delta f(0)
\]
using (2). For fixed \(j\), eliminate the coefficients of \(x^j\Delta^r f(0)\), \(1\le r\le4-j\), in increasing order. To remove the current integer coefficient \(m\), output
\[
                     x^j\Delta^{r-1}(f(m)-f(0)),                      \tag{3}
\]
where the difference operator means evaluating \(\Delta^{r-1}f\) at \(m\) and at zero. The binomial expansion of the shift \((1+\Delta)^m\) gives the prescribed coefficient and changes only larger indices. It is a finite expansion here even for negative \(m\). This completes the elimination. As in [the line case](FLAT_CORRECTION.md), \(j=0\) uses a single difference and the remaining three values use at most \(14,12,8\) differences. The polar powers after expansion are \(0,-1,-2,-3\).

All complexes in (3) have central cohomology bundles in bounded families. Multiplication by a nonzero integer preserves the property of having flat factors and their number. Pullback by zero gives a constant complex of bounded ranks. Bundles with a bounded number of flat factors are bounded by induction on extensions, starting with the Picard variety. For detail, relative first Ext between two bounded families is computed on finitely many strata by finite complexes of vector bundles of constant differential ranks. The spaces of cocycles there give bounded parameters for the extensions. Alternatively use a common generating and acyclic twist of the factors, which works for every extension as well, and the fixed Hilbert polynomials.

Finally turn such complexes into bounded lists of bundles. After one fixed twist their central cohomology sheaves are generated and have zero higher cohomology. A fixed number of generators of the top cohomology sheaf lifts to hypercohomology, by a minimal free model of the direct image as in [the divisor argument](SMALL_DIVISOR.md). Take the cone of the corresponding map of twisted-back free bundles. Its top degree has decreased by one. At the center the new highest cohomology bundle is an extension involving a kernel of evaluation and the old next cohomology bundle. These are bounded, by the same extension argument and by the bounded family of the evaluation maps. Iterate until only a shifted bundle remains. Perfection and the fiber test ensure it is a bundle up to shift over the whole base. The number of degrees is fixed. This proves the assertion for (1).

[Check 156](receipts/156_transform_twists.json) tests all integral Newton coefficients in 40 cases through \(10^{40}+3\), including negative exponents, and 1,071 finite difference identities. It checks the range of the restriction argument and includes tests with torsion coefficients, a changed multiplication map and a support dimension too large for the truncation.
