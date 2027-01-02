# Opposite outer lines cost slope

Use units of the principal polarization \(\Theta\) on the fourfold. Let
\[
        A=\Theta^{-p}\xrightarrow{\alpha} B
                        \xrightarrow{\beta} C=\Theta^p
\]
be a complex with zero product and exact ends on an open set with complement of dimension at most one. Flat twists of the two outer lines are allowed. Write \(F\) for the middle cohomology and use reflexive extensions on the central fiber. Suppose
\[
 r=\operatorname{rk} F\ge2,\qquad c_1(F)=0,\qquad
         \operatorname{ch}_2(F)=b Z|_X,\qquad \delta=8b/5.
\]
The ranks of most interest are two on the open and five on all of the fourfold. Write \(M=\mu_{\max}(F)\) on the center. Suppose neither \(\alpha\) nor \(\beta\) has a splitting on the central open.

For a complex on just the central open put \(e_0=1/16\). If the **whole monad on the open** is over one six-dimensional coordinate branch, use \(e_0=1\). This includes the joined and the thickened unions when the monads themselves lift there. If \(p\ge (r-1)M+2e_0\), then
\[
 \boxed{\quad {r\choose2} M^2+\delta-D(B)
           \ \ge\ e_0(2p-r M-2e_0).\quad}                            \tag{1}
\]
Here \(D(B)=\sum_i\lambda_i(B)^2/2-\gamma(B)\ge0\) is [the slope defect](DEFECT.md), measured in \(\Theta\) units. In the branch version evaluate it on the geometric generic fiber of the trait below. One can always drop this term on the left.

Thus a monad with these two nonsplit outer twists going to infinity cannot give a bounded maximum. The complementary case \(p<(r-1)M+2e_0\) already gives linear growth. For an actual branch and fixed \(b\) the lower limits of \(M/\sqrt{p}\) are at least \(\sqrt{2}\) in rank two and \(1/\sqrt{5}\) in rank five. The rank-two constant is [attained in the limit with the primitive class present](SHARP_OPPOSITE.md).

## The degree unit on a branch

Use a trait \(t_j=u_j x\) in the given six coordinate directions, with the \(u_j\) independent indeterminates over \(\mathbb C\) and coefficient field \(K\) the algebraic closure of their rational function field. Use the geometric generic fiber over \(K((x))\). Any line there is defined after a finite extension. After the corresponding change of trait its divisor extends by closure to a Cartier divisor on the regular total fourfold family. All its intersections with powers of the polarization specialize.

The central class of this line comes from the Gaussian sixteenfold by integral weak Lefschetz. This holds also over \(K\), by invariance of Neron-Severi groups under algebraically closed extension, or by spreading the line over a connected finite type base and specializing to a complex point. Its central flat part extends from the dual abelian scheme by weak Lefschetz and smoothness. The integral class must pass the six tests of [the divisor calculation](SIXTH_DEGREE.md). To see this even under ramification, write \(x=z^d\) in a uniformizer, absorbing a unit by taking its root. Through \(z^d=0\) the family is constant. Any lower flat terms in the line may be removed using the smooth dual abelian scheme. Indeed the restriction of flat lines gives the full tangent space \(H^1(\mathcal O_X)\), so one can remove each successive term. In order \(d\) the obstruction for the constant line is contraction of its first class with the first-order direction \(\sum u_j g_j\). This is the usual first-order type test, pulled back from the ambient family by naturality, and restriction on \(H^2(\mathcal O)\) is injective by weak Lefschetz. The central class is fixed over \(\mathbb C\), so independence of the \(u_j\) forces the separate tests. The answer is \(m\theta+n h_j\) with \(j\) the omitted direction. The Gaussian diagonal entries read \(m\in\mathbb Z\), and \(h_j\) is primitive for the polarization, as in [the two halves](HALVES.md). Thus the normalized degree is an integer. In particular every nonzero effective divisor has degree at least one.

The maximal slope on this fiber is at most \(M\). One way to check this for a bundle on a varying open is to extend it coherently over the whole trait and take its double dual. This is flat over the trait. Extend a generic slope quotient by properness of Quot. Its kernel injects after specialization by flatness of the quotient. The central extension is torsion free since the total extension is reflexive and the fiber is Cartier, so depth is at least one at every positive-codimension point of the fiber. It embeds into the given central reflexive hull, with equality on the open. The determinant degrees of the kernels are constant. This proves the claim and works after a finite trait extension.

Also both splittings remain absent when \(p>(r-1)M\). On the center \(\operatorname{Hom}(C,B)=0\) on the open, since a nonzero composite with \(\beta\) would split, and a map into its kernel is zero by the slopes of \(A,F\). Dually \(\operatorname{Hom}(A^\vee,B^\vee)=0\). A nonzero map on the geometric generic open would give a nonzero map on the central open after clearing denominators and dividing out common uniformizer powers. This can be done on a finite open cover since the bundles are flat, and the order at the generic point of the central fiber is finite. Finally \(\gamma(F)=-\delta\) stays the same by restriction to a relative complete intersection surface missing the omitted set. Such a surface exists using two general high polar cuts on the center and properness. These arguments use an actual open family on the branch. For just a single fiber the divisor estimate is the one in [the defect proof](DEFECT.md).

## Two simultaneous losses

Use the fiber just specified, or work entirely on the center in the first version. List slopes with rank multiplicities. The two short exact sequences of the monad give majorization of the slope list of \(B\) by
\[
             (p,\underbrace{M,\ldots,M}_{r-1},-(r-1)M,-p).
\]
Indeed the slopes of \(F\) are majorized by the interior entries, and [the subsheaf argument](TAILS.md) applies off codimension three since intersections, projections and determinants are determined in codimension one.

If the top slope has multiplicity at least two it is at most \((p+M)/2\le p-e_0\). Otherwise a top line projecting nontrivially to \(C\) loses the degree of a nonzero effective divisor. Zero loss gives a splitting since a section defined off codimension two extends on the open. A top line with zero projection has slope at most \(M\). Apply the same proof to the dual monad, using \((r-1)M\) for the bound on the dual. Thus the list is majorized even by
\[
       (p-e_0,\ M+e_0,\ \underbrace{M,\ldots,M}_{r-2},
                             -(r-1)M-e_0,\ -p+e_0).
\]
Only the first and penultimate partial sums decreased. The second character is additive and the polar lines contribute \(p^2\), giving \(\gamma(B)=p^2-\delta\). Taking half the sum of squares proves (1). If just one splitting is absent, keep just the corresponding loss, \(e_0(p-M-e_0)\) at the top or \(e_0(p-(r-1)M-e_0)\) at the bottom. If both split the cohomology is already a direct summand on that open.

[Check 267](receipts/267_opposite.json) tests majorization, both losses separately, the endpoints and split counterexamples for ranks two through seven.
