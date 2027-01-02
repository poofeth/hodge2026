# Two remaining ranks and a visible surface

On each [whole branch union](WHOLE_TOWER.md), let \(V\) denote a rank-five bundle representing \(5+\xi_h|_{\mathcal X}\). Write \(H=e\theta\) for the fixed very ample line and use it for twists and normalized slopes. The following construction works over the whole base, including the nilpotents. At every order separately there is a rank-two bundle **off a relative curve** with trivial determinant and central second character \(bZ|_X\). In fact one can choose a flat coherent extension given by
\[
  0\longrightarrow \mathcal O(-10a)^3\oplus\mathcal O(-11a)
     \xrightarrow{\ (\phi,\psi)\ } V(-9a)\oplus\mathcal O(4a)
     \longrightarrow F\longrightarrow0                               \tag{1}
\]
for each sufficiently large integer \(a\). The threshold can depend on the rank-five bundle used at that order. The center \(F_0\) is reflexive and
\[
                   \mu_{\max,H}(F_0)=4a .                             \tag{2}
\]
Thus the construction by itself has no uniform slope bound.

Combining [the open return](OPEN_RETURN.md) with (1), the ordinary rational class criterion is equivalent to the following condition. For **some one** \(b>0\), at arbitrarily large orders on the generic line there are rank-two bundles off sets of codimension at least three, with central first class zero, central second character \(bZ|_X\), and uniformly bounded central maximal slope. The same equivalence holds if the orders must be taken on the full unions or the original joined schemes. In the forward direction the criterion supplies a single rank-five bundle over \(A\) for a fixed multiplier. Choose \(a\) and both maps only once over \(A\). In the reverse direction there is no requirement of a presentation (1), any particular curve, or any extension flat over the missing locus. The resulting rank-five return is for [the normalized integral classes](WHOLE_TOWER.md), after the possible multiplier there.

## Geometry of the map

For fixed \(V\), both rows of maps have relatively generated entries for all large \(a\). For \(\phi\) one needs \(V(a)\) and \(V(2a)\). For \(\psi\) one needs \(\mathcal O(14a)\) and \(\mathcal O(15a)\). Sections on the center can be lifted by relative vanishing, or use finite generating lists on the total space. Choose the matrix generally. The rank-three locus of \(\phi\) has codimension two and the rank-three locus of \((\phi,\psi)\) has codimension three. Both are smooth on the center, with the lower ranks absent. This follows by the surjective evaluation onto every matrix fiber, smoothness of the exact rank strata and generic smoothness. Rank at most two has codimension six for the first matrix and eight for the second. These expected loci are nonempty by the positive degrees below. The relative assertions follow from the relative Jacobian criterion on the respective rank-three charts and properness over the local base.

Write \(S\) for the surface from \(\phi\) and \(C\subset S\) for the curve from the combined map. In the rank-three charts reduce an invertible three by three submatrix of \(\phi\). Its remaining column has entries \(f,g\) cutting \(S\), and with \(\psi\) there is a third entry \(z\) giving \(C=V(f,g,z)\). Thus \(\phi\) is injective, with cokernel \(I_S(-4a)\) by the two-entry Koszul relation and the determinant. For the combined column the cokernel is a rank-two bundle off \(C\). It is flat over the base by exactness on the fibers and the flatness criterion, and has projective dimension one at the central curve. In particular \(F_0\) is torsion free and satisfies the depth condition \(S_2\), hence is reflexive. The line from the last row gives
\[
       0\longrightarrow\mathcal O(4a)\longrightarrow F
                              \longrightarrow I_S(-4a)\longrightarrow0 .  \tag{3}
\]
On the center the rank-one quotient is torsion free of slope \(-4a\), proving (2). The singular point set of \(F_0\) is exactly the curve. The determinant is trivial on the whole family, using the two-term resolution.

## The two degree tests

Put \(x=aH\). Through degree three on the center, (1) gives
\[
      (5+bZ)e^{-9x}+e^{4x}-3e^{-10x}-e^{-11x}
              =2+bZ+125x^3-9b x Z+\cdots .
\]
Indeed the first two scalar moments vanish. Equation (3) and the expected degeneracy class give
\[
             [S]=16x^2-bZ,\qquad [C]=250x^3-18b x Z.                \tag{4}
\]
For the latter use \(c_3(F_0)=2\operatorname{ch}_3(F_0)\). Alternatively the first sheaf Ext of \(F_0\) into \(\mathcal O_X\) is a line on \(C\) by the three-entry chart. The ordinary dual of \(F_0\) is itself by reflexivity, rank two and the determinant. Comparing its derived dual character with the original character gives exactly the second equality of (4). With \(h_X=\int H^4\) the surface and curve degrees, divided by \(h_X\), are
\[
        16a^2+\frac{8b}{5e^2},\qquad
        250a^3+\frac{144ab}{5e^2}.
\]
In particular the missing curve is not forced to have bounded degree. These examples realize the quadratic and cubic costs in a presentation whose slope equals \(4a\).

To see how the integers were selected, allow a row \(V(-u)\oplus\mathcal O(p)\) and four source exponents \(-u-d_i\) with strictly positive \(d_i\). The scalar first and second moments give
\[
      u=p+\sum d_i,\qquad
             2p^2=(\sum d_i)^2+\sum d_i^2.                           \tag{5}
\]
For positive \(p\), the smallest possible \(u\) is nine, coming from \(p=4,\ d=(1,1,1,2)\). At sum four all \(d_i=1\) would give \(p^2=10\), and at sum at least six (5) implies \(u>9\). In particular the row of positive degree cannot be dropped while retaining the moments and positive gaps. This minimality concerns the four-source pattern only.

[Check 260](receipts/260_open_two.json) recomputes the moments, Chern classes, rank strata, minimum and costs, including the effect of reversing the sign of the primitive part.
