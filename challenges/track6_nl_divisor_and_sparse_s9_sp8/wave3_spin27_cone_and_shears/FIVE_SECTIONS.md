# Five sections need only work away from a surface

On the fourfold \(X\) keep the same very ample \(H=e\theta\), the joined bases \(S_h\) and the compatible integral classes of [the tower](TOWER.md). The following conditions at arbitrarily high orders are equivalent.

1. Bundles of exact class \(5+y_h|_X\) have a choice with bounded central maximal slope.
2. For integers \(u\to\infty\), there are bundles \(F\) of exact class
\[
                          5+y_h|_X-[H^{-u}]
\]
and one fixed \(k>0\) for which **five sections of \(F(k)\) on the central fourfold** span at every point off a closed subset of codimension at least two.

Equivalently, the five maximal minors have no common divisor. Equivalently, one can ask that five sections coming from \(X\) span on some smooth complete intersection of three members of \(|H|\), which can depend on the bundle. Every effective divisor would meet such a curve, while a general curve misses any given closed set of codimension at least two. The five sections need no lifts to the joined base. If the entire space of sections spans off such a set, five general sections still suffice by the codimension two of rank at most three among four by five matrices.

The forward implication follows from [the rank-four proof](RANK_FOUR.md), which gives generation everywhere. Here we prove the converse with the weaker condition. In fact it gives a uniform twist that generates \(F\) everywhere. The argument works also for the version with only the specified central characters. No existence assertion for nonzero \(b\) is made here.

## The scheme where the sections fail

Work first at the center. Put \(s=u-k\) and \(L=H^{s+5k}\). Dualizing the map of the five sections gives
\[
         0\to F^\vee(-k)\to\mathcal O^5\to\mathcal I_T L\to0 .         \tag{1}
\]
Indeed the cokernel has rank one and is locally free in codimension one. Its resolution has length one, so its depth at points of codimension at least two is at least one. It has no torsion. Its double dual is the determinant line \(L\) since the given class has the prescribed determinant. The quotient by the ideal in (1) gives a pure surface scheme \(T\) if nonempty. The depth bound at codimension at least three shows there are no embedded associated points of \(\mathcal O_T\). In the character-only version a varying flat tensor factor in \(L\) is harmless. It is enough that \(c_1(L)=(s+5k)H\) and \(\mathcal I_T(s+c)\) is generated for some fixed \(c\), using a uniform generating twist of the flat factors.

Write \(H\) also for the class of the very ample line. The central characters are
\[
 \begin{split}
 \operatorname{ch}(\mathcal I_T L)&=e^{sH}+5-(5+bZ)e^{-kH},\\
 \operatorname{ch}(\mathcal O_T)&=1-e^{-5kH}-5e^{-(s+5k)H}
                                      +(5+bZ)e^{-(s+6k)H},\\
 [T]&=(5ks+15k^2)H^2+bZ,\\
 \operatorname{ch}_3(\mathcal O_T)&=-5ks^2H^3/2+O(s).
 \end{split}
\]
Thus [the surface scheme estimate](SLICE_LENGTH.md) applies with \(q=5kH^4\). By [the lifting argument](SLICE_LIFT.md) there is an effective divisor \(Y\) on \(X\) with \(H^3Y=q\) such that \(R=(T:Y)\) has bounded degree. Since multiplication by the local equation of \(Y\) embeds the residual module into \(\mathcal O_T\), the residual is empty or pure of dimension two.

## A bounded quotient on the divisor

There is an exact sequence
\[
          0\to\mathcal I_R L(-Y)\to\mathcal I_T L
                                \to C\to0,\qquad C\subset L|_Y.      \tag{2}
\]
Here \((-Y)\) means tensoring by the ideal line of \(Y\). This follows by computing the kernel of restriction to \(Y\). The sheaf \(C\) is pure of dimension three, including when the divisor is nonreduced. Its generic rank on the divisor is one. It is a quotient of \(\mathcal O_Y^5\). Its degree and its next Hilbert coefficient are bounded. Indeed its first Chern character is \([Y]\), and its second character is
\[
       \operatorname{ch}_2(C)
         =\tfrac12 s^2H^2-\tfrac52 k^2H^2-bZ
                         -\tfrac12((s+5k)H-Y)^2+[R].
\]
After intersecting with \(H^2\) the coefficient of \(s\) cancels. Here the possible classes of \(Y\) form a finite set as proved in the lifting argument.

For clarity, those two coefficients and the quotient suffice for the required boundedness. Project \(Y\) finitely to \(\mathbb P^3\) by four general sections of \(H\). They have no common zero by dimension and the map is finite by ampleness. The direct image of \(C\) is torsion-free there by purity and finiteness. Its rank and determinant degree are bounded by the two Hilbert coefficients since the pullback of \(\mathcal O(1)\) is \(H|_Y\). It is a quotient of five copies of the direct image of \(\mathcal O_Y\). These last sheaves form a bounded family, since the divisors and choices of projections belong to a finite type family of finite morphisms. For example take the open set of quadruples with no common zero over the family of divisors. The resulting map to the product with \(\mathbb P^3\) is projective and quasi-finite, and finite direct image commutes with base change.

Hence a uniform twist of the direct images of \(C\) is generated by a bounded number of sections. Use the [exterior product argument](RANK_FOUR.md) with rank minus one generators at a time. It realizes each twisted direct image as the image of a bounded matrix of sections of its determinant. The Hilbert polynomials on \(\mathbb P^3\), hence those of \(C\) on \(X\), form a finite set. Now \(C\) and
\[
                         W=\ker(\mathcal O_X^5\to C)
\]
belong to bounded families by the finitely many corresponding Quot schemes.

## The residual is empty

The characters of \(C\) take finitely many values in rational cohomology. The classes \([R]\) do also. For instance integration of any fixed smooth four-form over a surface cycle is bounded in absolute value by a constant times its degree, by the bound on the form on unit tangent planes in the compact ambient manifold. Use finitely many test forms and the integral lattice. In the displayed formula for \(\operatorname{ch}_2(C)\), the only remaining term which could grow is \(s H(Y-5kH)\). The classes of \(Y\) take finitely many values and cup product by \(H\) in degree two is injective by hard Lefschetz. We conclude that \(Y=5kH\) in rational cohomology for all sufficiently large \(s\).

It follows from (2) that \(\operatorname{ch}(\mathcal O_R(s))\) takes only finitely many values. Indeed the exponentials \(e^{sH}\) coming from \(L(-Y)\) and \(\mathcal I_T L\) cancel. Suppose a nonempty residual persists. Cut it by a general fixed-degree hyperplane of the \(H\) embedding. This gives a curve \(D\) of positive bounded degree \(n\) with \(\chi(\mathcal O_D(s))\) bounded. But
\[
              p_a(D)=1-\chi(\mathcal O_D(s))+s n
                              \le (n-1)(n-2)/2 .
\]
The upper bound holds for nonreduced curves too. Use the first moment inequality of [the Hilbert function proof](SLICE_LENGTH.md) on a hyperplane section of \(D\). Its Hilbert function is at least \(\min(n,i+1)\) in degree \(i\), so the sum of deficits is at most \(n(n-1)/2\). This proves the inequality. Its left side tends to infinity, a contradiction.

## Recovering the bounded bundle

Since \(R\) is empty, (1) and (2) give
\[
               0\to F^\vee(-k)\to W\to L(-Y)\to0 .
\]
The right term has the form \(H^{u-k}P\) for a flat \(P\) since \(H^2(X,\mathbb Z)\) is torsion-free. The middle term is a bundle by the exact sequence. Thus \(B=(W(k))^\vee\) is bounded and fits in
\[
                       0\to H^{-u}P^{-1}\to B\to F\to0 .
\]
The inclusion \(W\subset\mathcal O^5\) gives \(\mu_{\max}(B)\le4k\) in units of \(H\), before any correction of the flat line. A uniform generating twist of the central \(B\)'s generates the \(F\)'s as claimed.

Apply [the lifting argument](RANK_FOUR.md) to this presentation. The group in degree two for maps from \(B\) to the negative line vanishes uniformly for large \(u\), so the exact sequence lifts with the given \(F\) over each joined base. [The integral correction](FLAT_CORRECTION.md) handles the possible flat discrepancy and recovers a bounded family of bundles in the requested exact class. The argument produces no bound on the correcting twist from \(b\) alone.

[Check 146](receipts/146_five_sections.json) computes the characters and the sliced moments in 216 instances. It tests the bounded-degree residual inequality at 240 integer endpoints, the effect of changing the sign of the twist and the cancellation in the case \(b=0\).
