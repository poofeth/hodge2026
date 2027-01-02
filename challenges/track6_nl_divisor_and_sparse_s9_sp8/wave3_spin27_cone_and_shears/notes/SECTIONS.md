# Sixteen labels recover the quadratic relation after a rank loss

At a four-coordinate site call the 16 planes of lattice determinant three the selected labels. They are the \(A_2\) planes of `the original list`. Any two of them can be joined through the list by paths that alternate between selected labels and odd-dimensional neighbors. In fact the graph on these 16 labels with one edge for a common neighbor has degree nine and diameter two by `receipt 66`. All labels on such paths have multiplicity one.

Work in \(W=\mathbb R^8\) with \(J_0=JII,\ H=IIJ,\ T_0=J_0 H\) and \(R=x^tx-y^ty\). Use the rotations of [the denominator proof](DENOMINATORS.md). We need three facts for generic rotations \(g\).

1. Every selected \(gG\) meets any prescribed linear space in the minimum possible dimension.
2. Inside any one graph take a common kernel of one or two distinct incident step covectors, of dimension three or two. Its rotation also meets any prescribed subspace in the minimum dimension.
3. Given a subspace \(E\subset W\) of dimension at least six, the 16 sections \(gG\cap E\) span \(E\). Their symmetric squares have codimension one in \(\operatorname{Sym}^2 E\). The only quadratic relation up to scale is the restriction of \(R\circ g^{-1}\).

In each assertion the subspaces are fixed before rotating this site. A finite list of such requirements can be imposed at once. For families involving independent rotations at other sites we can condition on those other rotations. Equivalently these are rank conditions on matrices with real analytic entries on the open sets where the preceding ranks are maximal.

## Intersections with a fixed subspace

Write \(W=W^+\oplus W^-\) for the eigenspaces of the symmetric involution \(T_0\). Each has real dimension four. The rotations act separately by a copy of \(SU(2)\) on each. Each copy acts freely and transitively on its unit sphere. This follows also by taking any unit vector and its three orthonormal images under the quaternion generators.

For a selected graph, the compression of \(T_0\) has eigenvalues \(\pm\sqrt{2/3}\), each twice. On the other even-dimensional labels the compression is zero. Labels are indexed by the dimension of the original subspace in four coordinates. These calculations are checked over the integers in `verifier 66`. No nonzero vector on any of these graphs has a zero component in the splitting. The same holds in every kernel in item 2 since it lies on the common graph of the two ends of an edge and one end has even label. The two-step rank tests use all 768 unordered choices of two neighbors.

Let \(P\) be one of the spaces to be rotated, of dimension \(d\). It suffices to test transversality to a prescribed \((8-d)\)-space \(B\), enlarging or reducing the prescribed space if necessary. Fix a unit vector \(v\in B\) with both components nonzero. The choices of \(g\) with \(v\in gP\) are parametrized by the unit vectors of \(P\) with the same two component lengths as \(v\). Indeed each match gives a unique rotation on each sphere. If the ratio of component lengths varies on \(P\), this set has dimension at most \(d-2\) by the nontrivial quadratic constraint. The unit sphere in \(B\) has dimension \(7-d\). The sum is at most five, strictly below the six dimensions of the rotation group.

If the ratio is constant on \(P\), we are in item 2 and \(\dim B\ge5\). The same ratio on \(B\) now cuts out a proper quadratic subset, since the form has signature \((4,4)\). This removes one dimension from the choices of \(v\) and gives the same bound. The dimension arguments concern real polynomial sets on spheres. The projected sets of rotations have empty interior. Transversality itself is open and is tested by minors.

## The surviving quadratic relation

First assume \(\dim E=6\). Move \(E\) by \(g^{-1}\), keeping the selected graphs fixed. Use its symplectic orthogonal \(D=E^\perp\), a real two-plane. We may test a complex limit of its orbit, provided all intersections at the limit have the expected dimension. Indeed the span condition is nonvanishing of a minor calculated on a chart using these intersections. Equivalently use the contractions of the four-vector of each graph by the two linear conditions defining the section. The resulting two-vector spans the determinant line of the section when that section has dimension two. The entries are polynomial in the wedge for \(D\), and the vector space of a nonzero two-vector is obtained by contracting it by arbitrary linear forms. Therefore nonvanishing at a complex limit suffices by analytic continuation from the real group.

If the two projections of \(D\) onto \(W^\pm\) have rank one each, \(D\) is the sum of a line in each. The group is transitive on such pairs. The split test in `receipt 66` gives rank six on the vectors and rank 20 on their symmetric squares.

Otherwise at least one projection has rank two. On that four-space take a unit imaginary quaternion generator \(l\). For generic \(l\), the projected real plane maps onto the \(+i\) eigenspace of \(l\) under complex projection. Indeed dependence would say that for a basis \(v,w\) of the real plane, \(w\) belongs to the real span of \(v,lv\). The unit vectors \(lv\) run over the sphere of radius \(|v|\) perpendicular to \(v\). In the complexified circle acting by \(z,z^{-1}\) on the two eigenspaces, let \(|z|\) tend to infinity while keeping the opposite four-space fixed. The limiting plane is the \(+i\) plane on the chosen side. All such planes for that side are conjugate by the real rotations.

The two complex tests use \(l=(2JXI+3JZI+6JJJ)/7\) on the indicated side. Its square is \(-I\). For both choices, all 16 sections have dimension two. Their symmetric squares have rank at least 20 by elimination modulo 1009 with \(i=469\). The calculation certifies nonvanishing over the Gaussian rationals by reduction. The relation \(R\) holds on every original graph, and the restriction of this nondegenerate form to a six-space cannot be zero. This proves the exact rank. Testing the identity form instead gives nonzero pairings, and six labels alone reach only ranks 14 or 16 in these tests.

For dimension seven or eight, take three distinct hyperplanes of \(E\) and use the assertion in one lower dimension on each of them with the same rotation. A quadratic relation must be proportional to the given one on each hyperplane. The constants agree since any two of these hyperplanes intersect in dimension at least five, where the given form cannot vanish. A quadratic polynomial vanishing on three distinct hyperplanes is zero. The spanning assertion follows from spanning each hyperplane. This proves item 3.

## Common zeros as the rotation varies

The orbit of \(R\) spans \(R\) and \(2x^t c y\) for \(c=XI,ZI,JJ\). Commuting \(R\) with \(J\otimes c\) gives the other three forms, and the Clifford relations preserve their span. A vector on all four quadrics must satisfy \(|x|=|y|\) and \(y\) perpendicular to the three vectors \(cx\). For \(x\ne0\) these are mutually orthogonal and span the perpendicular to \(IJ\,x\). Thus \(y=\pm IJ\,x\). The union of \(W^+\) and \(W^-\) is exactly this common zero set. Each rotated \(R\) pairs these two spaces perfectly and is zero on either one. This observation will be used to identify the same coefficient on different sections.
