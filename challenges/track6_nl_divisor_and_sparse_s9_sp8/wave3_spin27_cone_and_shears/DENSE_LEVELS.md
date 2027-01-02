# An obstruction without any bound on the number of rational twists

Consider central three-term monads on the fixed fourfold \(X\) with output rank five and character \(5+bZ|_X,\ b>0\) fixed. Use the shifted small push terms and the ordered extensions of [the moving cut calculation](MOVING_CUT.md), with rational exponents \(v\) and error intervals \([v-\delta_v,v+\delta_v]\). Require the signed individual characters on \(B\) to have the form
\[
                      e^{v\theta}(r_v+\beta_v Z).
\]
A signed sum at one exponent can be used if kept together with a common bound. Auxiliary polar terms with \(\beta_v=0\) are allowed. The monad maps on \(X\) can be arbitrary subject to the monad conditions. A relative construction would have to satisfy these at the center.

The number of twists, their denominators, their range, the ranks and the number of connected components of their intervals may all grow without bound. Assume only the following condition on the widths.
\[
       \max\left\{\operatorname{length}(J):
            J\text{ a connected component of }\bigcup_v
                     [v-\delta_v,v+\delta_v]\right\}\to0 .            \tag{1}
\]
It suffices that \(\sum_v\delta_v\to0\), or that the intervals at distinct exponents be disjoint with maximum error tending to zero. Arbitrarily dense rational polar auxiliaries with zero error do not increase a component length in a finite list. On the other hand, shrinking every individual error is insufficient for (1) when intervals overlap.

Suppose the output maximal slopes stay bounded. Then on a subsequence there are components \(J_l\) and one **fixed rational** \(\lambda\) with the following properties.

1. Each \(J_l\) contains \(\lambda\), and the sum of its signed \(\beta_v\)'s is a fixed \(Y>0\). In particular there is no rounding of the location of the necessary component.
2. The ambient graded complex on this component is bounded as a perfect complex. After correcting the shift \(\lambda\) its character is
\[
                R+U\theta+\tfrac12 V\theta^2+Y Z,\qquad V\le-8Y.      \tag{2}
\]
3. At least **15 distinct exponents in this one component** are needed, or 17 under the additional two moment equations (2) of [the reciprocal calculation](COLLIDING_LEVELS.md). There must also be a surface of flat twists with middle cohomology as in [the Fourier core test](FOURIER_CORE.md).

In particular the output maximal slope tends to infinity if every component meeting a nonzero net primitive coefficient has at most fourteen exponents. This excludes **all disjoint intervals at distinct rational exponents**, however many. These are necessary conditions on a presentation. They do not imply divergence for all bundles in the K-class.

## Proof

Assume boundedness on a subsequence. By [the moving cut proof](MOVING_CUT.md) discard both extremes of the list and choose finitely many slabs between cuts approaching fixed rational numbers, each of limiting width strictly below \(t\). The remaining ambient complexes of the slabs are bounded. The operations remove exact complexes on \(X\), so the sum of the retained \(\beta_v\)'s is \(b\). Indeed degree-four restriction is injective and \(Z,\theta^2\) are independent.

Choose a connected component with positive sum in each member of this subsequence. After further restriction these lie in one slab, and by (1) they converge to one point \(\lambda\). The [three-axis measurement](THREE_AXES.md) applied within that bounded slab shows that the sums can be taken constant \(Y>0\) and the limit is rational. The proof allows other components arbitrarily close on either side.

Use the ambient assertion of the moving cut proof on the slab. If a component lies wholly to the right of \(\lambda\), choose two rational cuts immediately on its two sides, both greater than \(\lambda\) and tending to it. Cuts outside the full range of the slab are allowed at an end. The two upper subcomplexes give the same truncation with its map to the full slab, after a fixed cover and untwisting. The inclusion of one in the other is therefore an isomorphism in the derived category. Its cone is the graded complex on this component, whose character would vanish, contradicting \(Y>0\). Use the dual proof for a component wholly to the left. Passing to the tail establishes \(\lambda\in J_l\).

Take the adjacent cuts again. This time one lies to the right and one to the left of \(\lambda\). The upper subcomplex beyond the right cut is bounded, and the lower quotient below the left cut is bounded by duality. Taking two cones bounds the remaining graded complex on \(J_l\). All its terms satisfy [the real limit condition](REAL_LEVELS.md) about \(\lambda\), by (1). The corrected first character is polar by the assumed input characters. Its corrected second character has the form in (2). The Fourier matrix inequality on the block of multiplicity 21 gives the bound on \(V\). The argument in [the rank lattice and reciprocal interpolation](COLLIDING_LEVELS.md) now applies on just this connected component. It does not use the sizes of any other components. Finally the [Fourier support proof](FOURIER_CORE.md) applies with the central part taken to be the full corrected group. The nonzero \(Y\) gives a surface.

[Check 198](receipts/198_dense_levels.json) includes over a thousand twists in one shrinking component, a counterexample using small individual errors covering a whole interval, and the two directions of the cone test. [The next construction](SECOND_INTERLEAVE.md) excludes a choice of the actual rank-17 inputs even with arbitrarily many rational auxiliary exponents inside each component.
