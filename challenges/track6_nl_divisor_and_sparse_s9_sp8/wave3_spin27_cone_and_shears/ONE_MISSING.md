# A quadratic test insensitive to one missing direction

Suppose a stable hull \(G\) in [the metric proof](CENTRAL_ENERGY.md)
has rank \(r=2\) or \(3\) and at least six active directions.
Write \(x=c_1(G)\). Its centered second character
\[
                 U=\operatorname{ch}_2(G)-x^2/(2r)
\]
can only be a multiple of the square of the omitted line axis.
If there are seven directions it vanishes.

First, [six-metric regularity](SIX_METRICS.md) gives a smooth
bundle. Choose a real rotation of the seven axes and the unitary
second chart so the omission corresponds to \(C=ZII\) among the
five symmetric Clifford words. Let \(h=h_C\) as in
[the minor proof](MINOR_GRAM.md). All characters of \(G\) are
invariant under the six active lowerings, \(N_I\), and their
upperings, by the invariant connections and variation of metric.
The degree-four invariant space is two-dimensional by
[the spin count](receipts/27_singlets.json), row B4 before color.
It contains the independent elements \(Z,h^2\). The first class
is a multiple of \(h\). Hence \(U=uZ+v h^2/2\) with real \(u,v\).

In the Atiyah translations subtract the scalar translations of
\(x/r\). The trace products give
\(\chi=e^{-x/r}\operatorname{ch}(G)\). This is a shift by constant
forms and makes no change to the endomorphism algebra or its
adjoint. Newton identities with the shifted roots of rank two or
three and sum zero give \(\chi_4=U^2/12\).
For each active \(A\) the shifted \(o_A\) vanishes. Indeed it is
trace-free, its harmonic contraction is scalar by stability, and
\(\operatorname{tr}(o_A z_j)=0\) follows from \(N_A U=0\).
Its conjugate is a combination of scalar times translation terms.
Thus its primitive norm is zero. The projection \(P_1\to Q_2\)
is available since it uses the first two lowerings, so the full
positivity argument of [the minor proof](MINOR_GRAM.md) applies
to the shifted letters.

Write \(s_P=\operatorname{tr}(PS)/8\) for the 36 symmetric words.
Put \(D=\sum_{j=1}^5 s_{C_j}^2-s_I^2\). Use the quadratic
\[
                 Q(S)=-\frac76D+\frac1{24}
                             \operatorname{tr}(\Lambda^2 C\,\Lambda^2 S).
\]
This is a linear combination of second minors since
\[
     D=\operatorname{tr}\big((\sum_j\Lambda^2 C_j-I)\Lambda^2 S\big)/48 .
\]
All 666 quadratic coefficients are verified in
[check 229](verify_229_one_missing.py). The coefficient of \(s_C^2\)
in \(Q\) is **zero**. On \(s_I^2\) it is one, on each of the
four other distinguished squares it is minus one, and on the
remaining thirty squares it is \(+1/6\) twelve times and \(-1/6\)
eighteen times. There are no products of distinct coordinates.

Use the Gaussian pairing rule for \(e^U\), with the usual
variances multiplied by \(u\) and an extra \(v\) only on \(C\).
Even when some entries are negative, this is a polynomial identity
by continuation from positive covariances. It gives
\[
       \mathbb E Q=-10u,\qquad
       \mathbb E Q^2=\left(100+2(45+30/36)\right)u^2
                       =\tfrac{575}3 u^2 ,
\]
independently of \(v\). The two test words are the empty minor and
this combination of second minors. On the actual character their
pairing is
\[
                    \begin{pmatrix}
                    r&-10u\\-10u&575u^2/18
                    \end{pmatrix}.
\]
Indeed the degree-four character is one sixth of the corresponding
term in \(e^U\). Its determinant is \(-325u^2/9\) in rank two
and \(-25u^2/6\) in rank three. Thus \(u=0\). For all seven
directions the only invariant in degree four is \(Z\), so also
\(v=0\).

For the discarded scalar \(v\) the test has imposed no sign or
magnitude assumption. This matters for two stable factors, whose
individual centered characters are not prescribed. [The receipt](receipts/229_one_missing.json)
also tests every choice of omitted symmetric word.
