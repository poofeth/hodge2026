# Three projections on a fourfold

Use the [signed trace](LOCAL_RESIDUE.md) on the jet in dimension \(d=4\) or 16. Suppose a single equation \(f\in H^0(L^m)\), \(m>0\), is nonzero on the central variety and its central divisor contains every codimension-two component of support. Require smoothness of this divisor just at the **generic point of each such component**. No hypothesis at the intersections, singular curves or other special points is needed.

Use \(d-1\) fixed plane projections as in [the vertical calculation](VERTICAL_POLE.md). Only finiteness on the support and generic smoothness there are needed. At each of those generic points require the following independence. For a nonzero central covector \(\xi=df\) in a frame there, the projections to fiber two-forms jointly distinguish all the \(d-1\) dimensions
\[
                             \xi\wedge\Omega^1 .                        \tag{1}
\]
General linear projections satisfy this condition. If, for each projection separately,
\[
       s_\pi(f^s g)=0\qquad\text{for all affine polynomials }g,
\]
then \(f^s\eta=0\) for the **entire** supported two-form. Thus [the period criterion](SUPPORTED_PERIODS.md) applies at \(\log h>C(1+sm)^d\). There is no shortening. On the fourfold the trace test uses three projections. Compare [the six unrestricted projections](LOCAL_RESIDUE.md) and [one with a codimension condition](VERTICAL_POLE.md).

## Proof

At a generic support point, project \(\eta\) to the fiber two-forms of each projection. These images are killed by \(f^s\) by the local formula. All coefficients of \(\eta\) are killed by some power of \(f\), since they belong to local cohomology along a set contained in the central divisor. Suppose the least such power is \(q>s\). In a frame, differentiate \(f^q\eta=0\). Closedness gives
\[
                         df\wedge f^{q-1}\eta=0 .
\]
Since \(df\) is part of a basis, its wedge kernel on two-forms with coefficients in **any** module equals its wedge image from one-forms. But (1) gives an invertible matrix on this image, even in the local ring, by reduction to the residue field. All projections of \(f^{q-1}\eta\) vanish, a contradiction. This proves the claim at all generic points, and hence everywhere by depth. Apply the original pole complex for \(f^s\). For varying \(s\) one can take this power as the equation of degree \(sm\), without imposing the root in the period argument.

To see the independence, choose \(e_1,\ldots,e_d\) dual to a basis beginning with \(\xi\). The two-planes \(\langle e_1,e_i\rangle\), \(i>1\), give the required tests on (1). They can be varied in an open set to be transverse also to the tangent space of the corresponding support. Taking differentials of linear projections from the embedding realizes general two-planes, so the open conditions at finitely many generic points can be met at once. This is a statement about the geometry of the tests. It does not imply their trace identities.

## A test independent of the normal to the divisor

One more plane can avoid choosing the tests using \(df\). At a given smooth generic point of support let \(N\) be its two-dimensional conormal in the central cotangent space \(V\). For all nonzero \(\xi\in N\) at once the projective union of (1) has dimension \(d-1\). Indeed \([\xi]\) contributes one parameter and the second factor contributes \(d-2\), with \([\xi]\) determined by a general decomposable two-form in this union. A single random fiber plane imposes one genuine equation on this union at each fixed form, since a nonzero two-form is nonzero on some pair. The incidence dimension bound thus gives simultaneous injectivity for \(d\) general planes. With only \(d-1\) tests the projective dimension theorem forces a common kernel point on the union over the algebraic closure. This is a sharp count for these linear tests uniform over the conormal directions. It does not assert that the offending covector occurs for a global equation.

[Check 279](receipts/279_fewer_planes.json) gives explicit test matrices, uniform pencil controls and the missing-test failure. It also checks why the argument must use the last nonzero power before differentiating.
