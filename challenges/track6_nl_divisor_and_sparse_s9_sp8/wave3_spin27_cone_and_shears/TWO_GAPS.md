# An exact identity for changing the column twists

The rank-two presentation in [the open construction](OPEN_TWO.md) uses one very positive line. It is forced for the following much wider class of two-term constructions. The degrees may be at different scales. The calculation applies to the dual kernel version as well.

On the fixed central fourfold take a map of bundles \(A\to B\), injective as a subbundle off a subset of codimension at least three. Let the rank-two cokernel be \(F\). It is reflexive on the fourfold by the length-one resolution and the codimension bound. Use the following hypotheses.

* Both terms are sums of blocks \(D(j)\) with \(c_1(D)=0,\ \operatorname{ch}_2(D)=b_D Z|_X\), with arbitrary rational \(b_D\), including zero. The twist is \(H^j\), in integral units of \(H\). Flat twists can be absorbed into \(D\).
* The matrix only has entries from smaller to **strictly larger** levels \(j\).
* \(c_1(F)=0,\ \operatorname{ch}_2(F)=b Z|_X\). There is at least one source.

The requirement on blocks is through degree two only. It allows, for instance, copies of any rank-five representative and its dual, without semistability. It also allows the degree-two character with negative coefficient, as occurs after reversing a presentation.

Write the levels in decreasing order, repeated by rank,
\[
        a_1\ge\cdots\ge a_n,\qquad b_1\ge\cdots\ge b_{n+2}.
\]
Here \(b_i\) are twist levels, independent of the coefficient \(b\). Then
\[
 \begin{gathered}
        d_i=b_{i+2}-a_i>0,\qquad R=\sum_i d_i,\qquad
             \Delta_i=b_2-b_{i+2}\ge0,\\
        b_2=-b_1-R,\qquad
        \boxed{\quad 2b_1^2=R^2+\sum_i d_i^2+2\sum_i d_i\Delta_i.\quad} \tag{1}
 \end{gathered}
\]
In particular \(b_1>0\), **the top block is a single line** and all other levels in both terms are negative. If this line is not a direct summand of \(A\), its map into \(F\) is nonzero, so
\[
                  \mu_{\max,H}(F)\ge b_1\ge R/\sqrt2 .                \tag{2}
\]
The nonsummand condition holds for indecomposable source blocks, any semistable centered source blocks, or simply if the top line has no map into the source. A source already hiding this same line as a summand would need a different analysis. For a kernel of a map onto a bundle off codimension three, use the dual presentation. Dualizing does not change the maximal slope in rank two with first degree zero.

## The two extra rows

For any source level \(a\), let \(A'\) include all source blocks at levels at least \(a\) and \(B'\) all targets at levels strictly above \(a\). The entire map from \(A'\) lands in \(B'\). Suppose their ranks are \(k\) and \(l\), respectively. Injection implies \(l\ge k\). Equality is impossible. A generic nonzero determinant confined to these terms would have strictly positive degree, by the strict inequality for every matched pair, but could have no divisorial zero by the subbundle condition.

Suppose \(l=k+1\) for some such threshold. The quotient is a line on the whole fourfold. Indeed \(A'\to B'\) is a subbundle inclusion off codimension three. Its cokernel has depth at least two at the remaining points by the resolution, hence is reflexive, and the fourfold is smooth. A rank-one reflexive sheaf there is invertible. Its first character is \(uH\) for \(u=\sum_{j\le k+1} b_j-\sum_{i\le k}a_i\).

For each \(i\le k\), the same rank test at \(a_i\) has already excluded equal ranks. Hence \(b_{i+1}>a_i\). Put \(e_i=b_{i+1}-a_i\). The second character of the line, compared in the \(H^2\) direction, forces
\[
     u^2=b_1^2+\sum_{i=1}^k (2 b_{i+1}e_i-e_i^2).
\]
Here \(H^2,Z|_X\) are independent by [the primitive pairing](SLICE.md). The right side is at most \(b_1^2+2 b_1\sum e_i-\sum e_i^2\), strictly below \((b_1+\sum e_i)^2=u^2\). Thus \(l\ge k+2\) at every source threshold, giving the asserted strict inequalities even inside repeated blocks.

## The remaining two moments

The first two scalar moments of the full lists agree by the same comparison. Substitute \(a_i=b_{i+2}-d_i\). The first moment gives \(b_2=-b_1-R\). The second now gives (1) on expanding. The negative root is impossible, since it would have \(b_1<-R/2\) and thus \(b_1<b_2\). If the top line died in the quotient it would factor through \(A\). Composing with the projection back to the line shows that it splits off \(A\), proving (2).

In particular a presentation with bounded maximal slope in (2) can have only boundedly many nonzero gaps, all other levels satisfy
\(\Delta_i\le b_1^2/d_i\), and every gap is bounded. Equality in the formula with the last sum dropped occurs precisely when all \(b_{i+2}=b_2\), as in [the original example](OPEN_TWO.md). There is no requirement of a common large lower bound on the gaps.

One further restriction follows directly from (1). For any \(i\),
\[
             4b_1^2-(R+d_i)^2
                =(R-d_i)^2+2\sum_{j\ne i}d_j^2+4\sum_j d_j\Delta_j.
\]
The right side stays positive if there are at least two gaps, but a very low isolated row can still have \(R+\Delta_i+d_i>2b_1\). Thus the [global square test](ROW_RESCUE.md) for equal lower rows should not be inferred for arbitrary unequal ones.

[Check 265](receipts/265_two_gaps.json) includes an exhaustive small list with unequal levels, the rank-one comparison and planted violations at the thresholds. The rank-two identity applies to a three-term monad only when a reduction to a two-term presentation with these hypotheses has been justified.
