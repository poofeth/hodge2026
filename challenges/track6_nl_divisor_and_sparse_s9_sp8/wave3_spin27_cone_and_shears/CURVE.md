# A single curve tests the required bound

Keep one fourfold \(X\) and the [rank-five Hilbert polynomial](INTERLEAVE.md). Take \(H=e\theta\) very ample, and fix **one** smooth complete intersection \(C\) of three members of \(|H|\) on \(X\). Write \(\mu_H\) for degree against \(H^3\) divided by rank, with no division by \(H^4\). For any collection of central rank-five bundles of this polynomial the following conditions are equivalent.

1. The maximal slope of a subsheaf is bounded above throughout the collection.
2. The bundles form a bounded family on \(X\).
3. There is one integer \(n\) such that for every bundle in the collection
\[
                         H^0(C,V|_C(-n\theta))=0.                       \tag{1}
\]

The third test only involves the central bundles. The lift to the period jets must be checked independently. The same assertions hold for a set of representatives taken from arbitrarily high levels without any compatibility choices.

Indeed (1) in the numbered list implies (2) by [Langer, Theorem 4.2, also Definition 4.3 and Theorem 4.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p04.pdf#page=21). Boundedness gives a uniform generating twist of the duals by relative Serre vanishing. Dualize the evaluation maps and restrict to \(C\) to get (3).

Conversely if the vanishing holds at \(C\), it holds on general smooth cuts of the same degrees for this \(V\), by upper semicontinuity. For any saturated subsheaf \(F\subset V\) take such a curve avoiding the codimension-two exceptional set of the subsheaf and quotient. The restrictions are bundles and the inclusion persists. Put
\[
      \delta=\deg_C\theta=t^{12}e^3\,16!,\qquad
      g=1+(12t+3e)\delta/2 ,
\]
where \(t\theta\) is the class of each of the original twelve cuts. These follow by adjunction. Riemann-Roch and (1) give
\[
                 \mu_H(F)\le n\delta+g-1 .
\]
Saturation can only increase slope. A fixed bound on \(h^0(C,V|_C)\) also suffices, adding at most that bound to \(g-1\). The same fixed test curve works for all the bundles, even if it was special for some of them.

## The sixteenfold

On \(B=E_i^{16}\) at the center use the sixteen coordinate elliptic curves \(C_j\) through the origin. In dimension sixteen with fixed Hilbert polynomial replace (1) by the same test on all \(C_j\) with one \(n\). A fixed generating twist of the duals again suffices. For the converse use general translates of each curve and Riemann-Roch as above. Now
\[
 \mu_{e\theta}(F)
       =15!\,e^{15}\sum_j \frac{\deg_{C_j} F}{\operatorname{rk}F}
       \ \le\ 16!\,e^{15} n.                                         \tag{2}
\]
Here the degrees are intersection numbers. The formula follows by expanding the fifteenth power of the product polarization. At \(n=0\) with \(c_1(V)=0\) the tests imply slope semistability. In fact one can use any flat twist on each test curve, extending the twist to the translates. The [fourth-character argument](SEMISTABLE.md) gives an obstruction to this endpoint for the full ambient tower.

## Consequence for the seven variables

Suppose (1) holds for representatives of \(5+y_h|_X\) at arbitrarily large \(h\). Then a single analytic family of rank-five bundles exists on the seven-parameter germ with central character \(5+bZ|_X\). Use the same reasoning on the abelian variety with (2) for the ambient version. Here is the step from boundedness to an analytic lift.

Boundedness gives a uniform generating twist and no higher cohomology of the central bundles after that twist. Thus restriction to the full jets \(A_h\) gives points of a **fixed** relative Quot scheme. A basis of twisted sections at the center lifts by the cohomology vanishing at each step and still generates. The number of sections is fixed by the polynomial. We take the locally free open locus, over the family induced by the convergent period map and the fixed cuts. On the central fiber select the connected components with the stated character. They are open and closed there. Additional open conditions such as slope semistability can be retained if the original representatives satisfy them.

Now apply the finite-chart and countable coefficient argument of [the degree proof](DEGREE.md) and analytic Artin approximation. This gives an analytic solution with the stated central conditions. Taking the determinant construction with a single sufficiently positive twist gives an analytic family of nodal determinants and the primitive pairing in [the normal section proof](JETS.md). This implication only asks for equality of the central cohomological character in the final family. It does not identify its higher algebraic K-theory classes with the particular \(y_h\)'s.

The [explicit interleaved presentations](INTERLEAVE.md) each give \(\mu_H(V)\) of average zero and maximal slope at least \(pa\,e\delta\) when their very ample line is \(H\). Consequently a uniform bound in that construction requires \(pa\) bounded. Even with trivial K-class after subtracting rank, a family need not be bounded. Take the kernel of a general surjection \(\mathcal O^5\to H^m\) on the fourfold, then add back \(H^m\) as a direct summand. There are no common zeros by the dimension count. The class is 5 and the maximal slope is unbounded as \(m\) grows. This example concerns the insufficiency of the class alone. [Check 122](receipts/122_curve.json) verifies the degree factors and the examples.
