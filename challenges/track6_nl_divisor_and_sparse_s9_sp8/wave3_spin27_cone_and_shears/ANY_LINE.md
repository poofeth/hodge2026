# Any line on a polar divisor

Here is a version of [the divisor criterion](SMALL_DIVISOR.md) with **no condition on the degree or class of the quotient line**. It needs more sections on the kernel. Use the same fourfold, joined bases and very ample line \(H\) as in that criterion. Each of the following suffices for the other at arbitrarily high orders.

1. There are bundles of exact class \(5+y_h|_X\) with bounded central maximal slope.
2. For \(u\to\infty\), there are bundles \(F\) of exact class \(5+y_h|_X-H^{-u}\) and, at the center only, an elementary modification
\[
                 0\to G\to F_0\to i_*Q\to0 ,
                 \qquad i:Y\hookrightarrow X,\quad [Y]=qH ,
                                                                         \tag{1}
\]
where \(q\ge1\) is an arbitrary integer, \(Q\) is a line on this effective Cartier divisor and \(G(k)\) is generated off finitely many points for one fixed positive \(k\).

The forward implication follows from the two columns of [the preceding construction](SMALL_DIVISOR.md). The converse below does not require \(u-q\) to tend to infinity. The line can be nonpolar and \(Y\) can be singular or nonreduced. The divisor is still polar. We do not yet know how to obtain (1) with the generation condition at nonzero primitive coefficient.

## Four effective classes

Every line on \(Y\) extends to \(X\) by [the ample divisor argument](DIVISOR.md). Write \(M\) for the integral first Chern class of the extension of \(Q\). Use
\[
       r=u-q,\quad R=r-k,\quad U=u-k=R+q,\quad W=M+rH .
\]
We write \(e^R\) for \(e^{RH}\) in exponents that use this shorthand. Take eight general sections of \(G(k)\). They generate away from the finite exceptional set by the codimension-five failure count. Dualize to obtain an exact sequence of sheaves
\[
                  0\to G^\vee(-k)\to\mathcal O^8\to D\to0 .           \tag{2}
\]
The rank-four \(D\) is generated and reflexive. Indeed it is a bundle off the finite set, and has depth at least three there by its resolution. Put \(C=8-(5+bZ)e^{-kH}\) at the level of characters. Then
\[
  \operatorname{ch}(D)=C+e^U+e^{RH-W}-e^{UH-W}
                      =C+e^R+(e^U-e^R)(1-e^{-W}) .                  \tag{3}
\]
This uses the sign in dualizing the class of the divisor quotient. In particular \(m=r+4k\ge0\) since \(c_1(D)=mH\).

Write \(C_j\) for the Chern classes obtained from \(C\), and \(c_j=c_j(D)\). The total Chern factor of the three exponential terms in (3) is
\[
                \frac{(1+UH)(1+RH-W)}{1+UH-W}
                     =1+RH-\frac{qHW}{1+UH-W}.
\]
This gives (1) of [the eigenvalue estimate](LINE_ESCAPE.md). We also have effectivity or vanishing of each of
\[
                       c_2,\quad c_3,\quad c_4,\quad c_2^2-c_1 c_3 .
\]
Use general maps \(G^\vee(-k)\to\mathcal O^j\) for \(j=5,6,7\), testing rank at most three, and \(j=4\) testing rank at most two. Apply the [Thom-Porteous formula, equation (16)](https://arxiv.org/pdf/math/0105151#page=16). The difference of target and source has the indicated Chern classes. Failure has codimension at least the expected one off the finite set by arbitrary evaluations, and the extra finite set cannot lower it since the expected codimensions are \(2,3,4,4\). The determinantal height bound and the expected-dimension formula give the asserted classes, with zero allowed for an empty locus.

Thus [the eigenvalue estimate](LINE_ESCAPE.md) applies, giving \(q\|W\|=O(1+m)\). It also proves the precise implication
\[
                          HA(H-A)=0\quad\Longrightarrow\quad
                                          A=0\ \text{or}\ H            \tag{4}
\]
for any real divisor class \(A\). Testing only the scalar intersection against \(H\) would not suffice.

## The bounded-degree case

If \(r\) stays bounded then \(q\to\infty\). The estimate and discreteness of the lattice give \(W=0\) eventually. Write \(Q\) as \(H^{-r}P_0|_Y\) with \(P_0\) flat. Now \(\operatorname{ch}(G)=5+bZ-e^{-rH}\). The central \(G\)'s are bounded. Indeed their minimum slope is bounded below by \(-k\) by generation at the generic point, their total degree is bounded and their Hilbert polynomials range over a finite set. Apply [boundedness](CURVE.md). Pull back (1) along \(H^{-r}P_0\to i_*Q\). This gives a bounded extension \(B_0\) of \(H^{-r}P_0\) by \(G\) with a quotient \(B_0\to F_0\) whose kernel is a flat twist of \(H^{-u}\). Apply [the lifting argument](RANK_FOUR.md) and [the integral correction](FLAT_CORRECTION.md).

## When the kernel degree grows

It remains to consider \(r\to\infty\). We can pass to subsequences throughout, since we only seek representatives at arbitrarily high orders. All slopes of \(D\) in (2) are nonnegative by generation. By (3) and \(q\|W\|=O(R)\),
\[
        2\langle H^2\operatorname{ch}_2(D)\rangle=R^2+O(R),
                       \qquad c_1(D)=(R+5k)H .
\]
Here brackets mean integration divided by \(H^4\). The [slope argument](RANK_FOUR.md) gives a saturated rank-one first slope sheaf \(L\) of degree \(R+O(1)\). It is a line bundle, since the ambient \(D\) is reflexive and the quotient torsion-free. The rank-three quotient \(D/L\) is generated of bounded degree, hence bounded by the exterior product argument there. In particular
\[
                 c_1(L)=RH+V,\qquad V\text{ in a finite set}.
\]
The inverse image \(E\) of \(L\) in \(\mathcal O^8\) is a bounded bundle, being the kernel of the map to the bounded quotient and an extension of \(L\) by \(G^\vee(-k)\). Write \(B_G=(E(k))^\vee\). We have
\[
      0\to L^{-1}(-k)\to B_G\to G\to0 .                               \tag{5}
\]

Keep \(V\) fixed along a subsequence. Subtract \(e^{RH+V}\) in (3). The second and third components of the result are bounded. In degree two the varying part is
\[
                            H(qW-RV)-V^2/2.
\]
Thus \(qW=RV+O(1)\) by hard Lefschetz. In degree three the varying part is
\[
 \tfrac12\big(q(2R+q)H^2W-qHW^2-R^2H^2V-RHV^2\big)-V^3/6 .            \tag{6}
\]

* If \(q\to\infty\), divide (6) by \(R(R+q)\). Since \(\|W\|=O(R/q)\), the limit is \(H^2V/2\). Therefore \(V=0\), and boundedness of \(qW\) gives \(W=0\) eventually.
* If \(q\) stays bounded, fix it along a subsequence. Divide (6) by \(R^2\). It gives \(H V(H-V/q)=0\), so (4) forces \(V=0\) or \(V=qH\). In the first case \(W\) stays in a finite set. The term \(qR H^2W\) in (6) forces \(W=0\) for large \(R\). In the second case \(W-RH\) is bounded, so \(M=W-rH\) is bounded.

When \(W=0\) we have exactly the negative quotient line in [the divisor criterion](SMALL_DIVISOR.md). Five general sections of \(G(k)\) span off codimension at least two, since the original exceptional set is finite. That proof handles the exact integral class, without needing the quotient line to deform on its own.

When \(q\) and \(M\) are bounded and \(V=qH\), the kernel in (5) has class of first degree \(-uH\). The sheaves \(i_*Q\) form a bounded family since the divisor and the extending lines do. For the kernel \(K=L^{-1}(-k)\) of (5), we have
\[
                           \operatorname{Ext}^2(i_*Q,K)=0
\]
for sufficiently large \(u\), by the two bounded lines resolving the divisor sheaf and negative twist vanishing. Hence (5) extends to an extension of \(F_0\) by \(K\). The resulting bundle \(B_0\) is bounded as it is an extension of \(i_*Q\) by \(B_G\). Use once more the lifting and flat correction of [the rank-four proof](RANK_FOUR.md). This exhausts the cases.

[Check 152](receipts/152_line_cases.json) verifies the Chern subtraction and both surviving choices. Among 128 tests on a scalar slice, all 128 have bounded degree-two remainders and only 16 have bounded degree-three remainders. [Check 151](receipts/151_escape.json) separately tests the transverse calculation and the fourth coefficient.
