# The arbitrary line criterion allows isolated common zeros

The isolated-point condition in [the incidence proof](INCIDENCE_SURFACE.md) can be removed. On the fourfold let \(F\) and its single line quotient on a polar divisor be as in [the arbitrary line criterion](ANY_LINE.md). It suffices that the central elementary kernel \(G\) have one fixed twist \(E=G(k)\) satisfying the following conditions.

* Evaluation is onto off a closed set of dimension at most one.
* Evaluation has rank at least three off a finite set.

There are **no conditions on ranks or lengths at the remaining points**. Equivalently for the proof one may replace the second assumption by the numerical inequality
\[
                        \int_X A^2\ge m\int_X HB,                      \tag{1}
\]
where \(A,B\) denote the second and third Chern classes of \(-E^\vee\) and \(c_1(E)=mH\). Indeed the rank assumption implies (1) by the four-section count in the incidence proof. The conclusion is the existence of bounded central rank-five representatives of the exact integral class at the indicated sufficiently high joined orders, if such \(F\)'s and quotients exist for \(u\to\infty\). The converse uses the earlier construction. This criterion does not require the upper modification to lift.

We prove this with a new argument, independent of the incidence surface. It bounds the Euler characteristic after removing a large line in a different polarization. In particular it does not assign a sign to the fourth Chern class on an excess locus.

## What a divergent line would require

Choose eight general sections from the generating space and dualize,
\[
                0\to E^\vee\to\mathcal O^8\to D\to0.
\]
The rank-four \(D\) is generated and reflexive, since the failure set has codimension at least three and the resolution has length one. Write \(A=c_2(D), B=c_3(D), D_4=c_4(D)\). The first two are effective or zero by the five- and six-section counts. Also \(c_2(E)=m^2 H^2-A\) is effective or zero, by three general sections. The dimension allowance for the exceptional set suffices in each case.

Use \(W,M,R,U,q,m\) from [the class formulas](ANY_LINE.md) and \(\langle\alpha\rangle=\int_X\alpha/H^4\). Suppose \(q\|W\|/(1+m)\) becomes unbounded. Apply [the eigenvalue proof](LINE_ESCAPE.md) only through its fourth coefficient computation, which uses effectivity of \(A,B\) and (1). Along the resulting subsequence put \(s=-\langle H^3 W\rangle\), and let \(P\) be the projector onto the exceptional negative eigenvector. We have
\[
 \begin{gathered}
    q\text{ fixed},\qquad m=U+O(1)\to\infty,\qquad s/m\to\infty,\\
    \langle H^2 A\rangle=qs+O(m),\qquad
    \langle H P A\rangle=O(m),\qquad
    \|B\|=O(s),\\
                 \langle D_4\rangle\sim -q m^2s/4.                    \tag{2}
 \end{gathered}
\]
The mixed estimate uses the fifteen eigenvalues of size \(O(U)\), since insertion of \(P\) omits the exceptional one. Effectivity of \(c_2(E)\) gives \(s=O(m^2)\).

## Changing the slope test

Use slopes from the three ample classes \(H,H,P'\), dividing by \(H^3P'\) so \(H\) has slope one. Here \(P'\) is a rational ample approximation to \(P\), chosen separately for each member so that
\[
       \langle H^3 P'\rangle\ge1/32,\qquad
                   \langle H P' A\rangle=O(m).
\]
This uses the full real Hermitian divisor space on the marked Gaussian product. Add a small positive scalar and approximate by rational Hermitian matrices, then restrict. One can clear denominators for all slope tests. Choose the norm error smaller than \(1/(1+m+\|A\|)^2\), for instance.

Let \(\lambda_i\) be the Harder-Narasimhan slopes of \(D\) with repetitions. They are nonnegative by generation and sum to \(m\). Apply [Langer, Theorem 3.2](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n1-p04.pdf#page=11) to each torsion-free slope factor, with the first class \(H\) and the other two \(H,P'\). In characteristic zero ordinary semistability is enough. Hodge index on a complete intersection surface of multiples of \(H,P'\) then gives
\[
   m^2-O(m)\le
      \frac{2\int_X HP'\operatorname{ch}_2(D)}{\int_X H^3P'}
                 \le\sum_i\lambda_i^2\le m\lambda_1 .
\]
Thus the top saturated subsheaf is a line \(L\), by reflexivity. Its quotient \(Q\) is generated torsion-free of rank three. Write \(d=c_1(Q)\), \(a=\langle H^3 d\rangle\). We have
\[
              c_1(L)=mH-d,\qquad
                 \langle H^2 P' d\rangle=O(1).
\]
It is important that this is not a bound on \(a\). The class \(d\) is effective by generation of the quotient. Its norm is bounded by a constant times \(a\). Hence
\[
              \langle H^2 P d\rangle=O(1)+O(a/m^2).
\]
One can also avoid this error entirely by choosing \(P'\) **above** \(P\) in the positive semidefinite order. In the approximation just described, take the rational perturbation smaller than half the added positive scalar. Effectivity of \(d\) then gives \(\langle H^2 P d\rangle\le\langle H^2 P' d\rangle=O(1)\). We use this choice.

The quotient has a resolution of length one since the preimage of \(L\) in \(\mathcal O^8\) is an extension of \(L\) by \(E^\vee\), hence a bundle. At every codimension-two point \(D\) is locally free, so the one relation hypothesis of [the residual surface estimate](RESIDUAL.md) holds. We obtain
\[
     \|d^j\|=O(1+a)\quad(1\le j\le4),\qquad
     \|c_2(Q)\|=O(1+a),\qquad
     \chi(Q)\le O((1+a)^3).                                            \tag{3}
\]
The norm of \(c_2(Q)\) uses its effective representative in that estimate.

## The incompatible fourth character

Divide \(c(D)\) by \(1+mH-d\). In the second class we have \(A=c_2(Q)+(mH-d)d\). Intersecting with \(H^2\) and using (2) and (3) gives
\[
                          ma=qs+O(m+1+a).
\]
Consequently \(a\sim qs/m\to\infty\) and \(a=O(m)\). The next two classes satisfy
\[
 \begin{split}
    c_3(Q)&=B-(mH-d)c_2(Q)=O(ma),\\
    \langle c_4(Q)\rangle
           &=\langle D_4-(mH-d)c_3(Q)\rangle
                              \sim -m^3a/4 .
 \end{split}
\]
The error in the second line is \(O(m^2 a)\). The fourth Newton identity and (3) now force
\[
                \frac{\chi(Q)}{\int_X H^4}\ \sim\ \frac{m^3 a}{24}.   \tag{4}
\]
In detail \(24\operatorname{ch}_4=d^4-4d^2 c_2+2c_2^2+4d c_3-4c_4\). Every term except the last contributes at most \(O(m^2 a)\). So do the lower character terms against the fixed Todd class. These identities hold for the given locally free resolution, even though \(Q\) need not be a bundle.

Since \(a=O(m)\), the quotient \(m^3a/(1+a)^3\) tends to infinity. This contradicts (3). We conclude \(q\|W\|=O(1+m)\) with no test on the isolated points. Now apply the bounded-degree and large-line parts of [the arbitrary line proof](ANY_LINE.md). The only regularity needed for the dual cokernel there is reflexivity, already established here. In particular this argument treats the exact integral class as well as the central cohomological character.

[Check 160](receipts/160_mixed_slopes.json) tests 20,474 slope lists and computes the fourth coefficient by exact Chern division in the ring with an isotropic axis. It tests the growth of (4) against a cubic and the failure of the leading term when \(c_4(Q)\) is dropped. [Check 159](receipts/159_residual.json) covers the independent upper estimate. These are tests of the formulas. They do not exhibit a geometric family realizing the divergent pattern.
