# The degree that would give one fixed family

Let \(X\subset B=E_i^{16}\) be the central fourfold given by twelve polar cuts of class \(t\theta\) in [the determinant construction](JETS.md). Keep the family of cuts fixed over the analytic seven-variable graph. Use the positive integer \(b\) of [the compatible classes](TOWER.md). The rank-eight representatives there have the form
\[
      V=U\oplus W^\vee,\qquad \det U\simeq\det W,\qquad
      \operatorname{ch}(V_0)=8+bZ|_X .                                 \tag{1}
\]
Both \(U,W\) have rank four and are generated. In [the compression formula](FIXED.md), \(W=K^\vee\). Each half is a quotient of eight trivial lines by the same dimension argument. The following tests apply to arbitrary such pairs on the full infinitesimal levels \(A_h\), \(h\ge2\). They need not come from a particular decomposition in algebraic K-theory.

The central first character of either half is \(d\theta|_X\) with \(d\) a positive integer. We get three conclusions.

* If \(d\) can be kept bounded along arbitrarily large orders, then there is **one analytic family** of such pairs over the entire seven-dimensional graph near the center. This gives a fixed determinant and a primitive algebraic class. No compatibility of the chosen pairs between orders is needed.
* Necessarily
\[
        65d^4-208bd^2-176b^2\ge0,\qquad d^2>3.895145378334\, b .
\]
* If \(2d<t\), or the halves come by the ambient generation method described below, then
\[
                              d^2\ \ge\ 24b.                           \tag{2}
\]
The constant 24 is exact for the indicated positivity test on the sum of second Chern classes on the ambient torus. The proof does not construct a generated pair at equality.

In particular a fixed degree of the determinant twist in the rank-eight method would be enough. If \(V(l\theta)\) is generated, so is its quotient \(W^\vee(l\theta)\), and taking the determinant gives \(d\le4l\). With (2) this already requires \(l^2\ge3b/2\). These tests do not supply the required upper bound.

## The first-order restriction

The Chern classes of a bundle lifted over the tangent directions are killed by the corresponding first variations of Hodge type. Indeed contraction of the Atiyah class with each Kodaira-Spencer vector is the bundle obstruction. Applying the trace to its products with further Atiyah factors gives the lowered Chern character, as in [Buchweitz and Flenner, Theorem 4.4](https://arxiv.org/pdf/math/9907004#page=7). This gives the assertion also for the ordinary Chern classes by the product rule. On the joined levels \(S_h\) one could equally use the seven genuine branch families for this argument.

By weak Lefschetz the degree-two cohomology comes integrally from \(B\). The seven real lowerings, their conjugates and Hodge rotation give the spin action in [the trace proof](TRACE_BOUND.md). Its invariant two-forms are the scalar multiples of the polarization. This proves the claimed first character, using primitivity of \(\theta\) and generation for nonnegativity. If \(d=0\), the Plucker maps have degree zero on every curve and are constant, contrary to (1).

We need one additional consequence. For \(x\) the second Chern class of any of the lifted bundles, the class \(\theta x\in H^6(X)\) is proportional to \(\theta^3\). In fact \(H^2(X)\to H^6(X)\) by cup product with \(\theta^2\) is an isomorphism by hard Lefschetz, compatible with variation and of Hodge bidegree \((2,2)\). Apply its inverse and use the same degree-two argument. Thus
\[
               x=\lambda\theta^2+x_{\rm prim},\qquad
               \theta x_{\rm prim}=0 .
\]
The intersection pairing on the real classes of this form and of type \((2,2)\) is positive definite by the [Hodge-Riemann relations](https://webusers.imj-prg.fr/~claire.voisin/Articlesweb/voisinhodge.pdf#page=6). In general the middle cohomology of a fourfold also has a summand of the opposite sign. The first-order restriction is what removes that summand here.

## The fourfold inequality

Use eight generating sections of each half over the jet. If generation was given by more sections, take eight general combinations. The bad locus has expected codimension five and is empty on the central fourfold, so the quotient maps remain surjective. Let \(G_1,G_2\) be the dual kernels of the two maps. They are also generated rank-four bundles of determinant class \(d\theta\). Put \(x_i=c_2(G_i)\), \(D=d^2\theta^2\). The even components in (1) give
\[
        x_1+x_2=D+bZ,\qquad
        \operatorname{ch}_4(G_1)+\operatorname{ch}_4(G_2)=0 .
\]
For a generated rank-four bundle \(G\) write \(c_j=c_j(G)\). Newton's identity gives
\[
                 24\operatorname{ch}_4(G)
               =D^2-4D c_2+2c_2^2+4(c_1c_3-c_4).
\]
The last parenthesis has nonnegative integral. It is the pullback of the Schubert class \(\sigma_{3,1}\) of the universal quotient on \(\operatorname{Gr}(4,8)\), by [Pieri's formula](https://homepages.math.uic.edu/~coskun/poland-lec2.pdf#page=3). A general translate meets properly, or equivalently its intersection with the effective image cycle has nonnegative degree.

Add the two identities and use \(\int_X(x_1-x_2)^2\ge0\) from the first-order restriction. This yields
\[
     0\ \ge\ \int_X \big(2D^2-4D(D+bZ)+(D+bZ)^2\big)
        =\int_X(-D^2-2bDZ+b^2Z^2).
\]
The integrals of \(\theta^4,\theta^2 Z,Z^2\), in units of \(t^{12}16!\), are \(1,-8/5,176/65\) by [the fourfold calculation](SLICE.md). This gives the quadratic inequality. Retaining the primitive norm \(176/65-64/25=48/325\) matters in the last term.

## The ambient inequality

Suppose first that \(2d<t\). Each of the maps \(X\to\operatorname{Gr}(4,8)\) is given by 70 Plucker sections of its determinant line. The line extends to \(B\) by weak Lefschetz and the exponential sequence, with class \(d\theta\). All 70 sections extend uniquely and their quadratic relations still hold on \(B\). Indeed the negative twists in the restriction Koszul resolution for that line or its square have cohomology only in degree 16, so they affect neither the sections nor the injectivity of restriction. The base locus is disjoint from \(X\) and has codimension at least five in \(B\), since every closed subvariety of dimension at least twelve meets twelve ample cuts.

There are thus two Grassmannian maps on an open set with complement of codimension at least five. The two classes \(x_i\) extend as effective classes of codimension two. Take the closures of inverse images of general Schubert representatives, using general translation on the Grassmannian, and then restrict to \(X\). By weak Lefschetz \(H^4(B)\to H^4(X)\) is injective. The two extended classes therefore have sum exactly \(d^2\theta^2+bZ\) on \(B\).

There is a second way to get the same conclusion, with **no inequality on \(t\)**. In the compression of an ambient virtual class, make both sides \(E,F\) generated on \(B\) by taking the polar powers sufficiently large on \(B\). For the Koszul identity with five sections use it only on \(X\). At the center the five-term polynomial already gives the correct ambient Chern character through degree four in cohomology since the omitted term starts in codimension five. In particular
\[
     \operatorname{ch}_1(E)=\operatorname{ch}_1(F)=d\theta,\qquad
     \operatorname{ch}_2(E)-\operatorname{ch}_2(F)=bZ
\]
by restriction and injectivity. Now \(c_1(E)^2-c_2(E)\) and \(c_2(F)\) are effective ambient classes by generation. Their sum is \(d^2\theta^2+bZ\). This route applies to the representatives built from the ambient classes in [the tower](TOWER.md), with this choice of powers.

On an abelian variety the translation average of an effective codimension-two cycle is a strongly positive constant form. Indeed the integration current at a smooth point is a positive multiple of the projector given by the decomposable complex conormal bivector in a unitary frame. Singular points have measure zero in the integration and translations act trivially on cohomology. In [our convention](TRACE_BOUND.md) this means that \(-T\) of the constant representative is a sum or integral of positive multiples of decomposable projectors. In particular it is positive semidefinite. Since \(T(\theta^2)=-2I\), the four eigenvalues for the sum are
\[
             2d^2-48b,\quad2d^2+8b,\quad2d^2-8b,\quad2d^2 .
\]
This proves (2).

At \(d^2=24b\) the normalized block traces of the positive matrix are \((0,7,15,10)/32\). Use the holomorphic basis \(e_a\) of the first marking, numbered from zero. Take \(p=e_0+i e_2\). The three decomposable lines spanned by
\[
 p\wedge(e_4+i e_6),\qquad p\wedge(e_7+i e_5),\qquad p\wedge(e_5+i e_7)
\]
give normalized block traces
\[
       (0,16,16,0)/32,\quad(0,0,16,16)/32,\quad(0,8,8,16)/32 .
\]
Their Clifford-color averages are scalar on the four blocks. Weights \(3,4,1\) divided by eight give exactly the required normalized matrix. Larger values of \(d^2\) add a positive multiple of the identity. This proves sharpness for strong positivity alone. It uses the specific real and Gaussian planes displayed here and no diagonalization of a nonreal Gaussian projector.

## Why a bound would suffice

Suppose \(d\) is bounded at arbitrarily high orders. Keep a single value occurring at unbounded orders. The two quotient maps give one map to \(\operatorname{Gr}(4,8)^2\). In the product of the fourfold with the two Grassmannians, take an embedding with a fixed sufficiently high class \(k\theta\) on the fourfold and both Plucker lines. The central graph has polarization class \((k+2d)\theta\). Its Hilbert polynomial is exactly
\[
             \sum_{j=0}^{12}(-1)^j\binom{12}{j}
                            \big((k+2d)s-jt\big)^{16}.
\]
This follows by Riemann-Roch as in [the earlier polynomial](FIXED.md). The graph is flat over each jet base. We therefore have one finite type parameter space, the open set of graphs in the fixed relative Hilbert scheme. See [the graph construction for Hom schemes](https://people.math.harvard.edu/~bejleri/teaching/math259xfa19/math259x_lecture8.pdf#page=1). Include the determinant isomorphism by the relative Hom scheme and the inverse equations. Use a finite type algebraic chart for the abelian family and cuts, pulled back by their convergent period map, as in the jet argument.

The central Chern characters are constant on connected components of the fiber of this space, since the central fourfold is fixed. Select the components giving (1). They are open and closed in that fiber, so remove the other components in a neighborhood of the fiber. Finitely many affine charts suffice. One chart meets arbitrarily high orders. In that chart the equations are polynomial in finitely many unknown coordinates with convergent coefficients in the period variables. Invert any required nonzero coordinates by additional variables.

For detail on taking a single solution, introduce all Taylor coefficients of the unknown coordinates as variables. The coefficient equations form a countable polynomial system over the countable subfield generated by the given coefficients. Every finite subsystem is soluble over \(\mathbb C\) by an available sufficiently high order. The ideal is proper. A maximal ideal containing it gives a field generated over that subfield by at most countably many elements. Such a field embeds in \(\mathbb C\) over the subfield, by taking a transcendence basis and extending to the algebraic part. This gives one formal solution. [Analytic Artin approximation](https://arxiv.org/abs/1506.04717) now supplies a convergent solution with the same central point. The periods are the independent variables throughout.

This proves the boundedness criterion. Conversely a single analytic family of generated pairs of the stated kind supplies a bound by restriction. This is an equivalence for this type of representative, with equality of central cohomological characters. It does not assert that a family produced by compactness has the same algebraic K-theory class as a given prior tower. The primitive pairing still follows from (1) by the incidence calculation after one fixed high twist.

[Check 112](receipts/112_degree.json) includes the fourth Newton identity, the rational bounds, an independent Clifford calculation for the three plane averages and the fourth differences of the graph polynomials. Its faults include dropping the primitive norm and interchanging two plane weights.
