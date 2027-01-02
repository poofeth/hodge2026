# An arbitrary line quotient with generation away from a curve

Here is the strongest version of the single line test. On the fixed fourfold take the same \(H,\mathcal X,S_h,y_h,b\) as in [the original divisor criterion](SMALL_DIVISOR.md). The following existence statements at arbitrarily high orders are equivalent.

1. There are bundles of exact integral class \(5+y_h|_{\mathcal X}\) with bounded central maximal slope.
2. For \(u\to\infty\) there are rank-four bundles of exact class \(5+y_h|_{\mathcal X}-H^{-u}\) and, at the **center only**, an exact sequence
\[
                 0\to G\to F\to i_*Q_Y\to0,\qquad
                 i:Y\hookrightarrow X,\quad [Y]=qH,\ q\ge1 ,
\]
where \(F\) denotes the central rank-four bundle, \(Y\) is an effective Cartier divisor, \(Q_Y\) is any line on it and \(G(k)\) is generated outside a set of dimension at most one for one fixed positive \(k\).

There is no upper bound on \(q\), no smoothness condition on \(Y\) and **no rank condition along the exceptional set**. The entire space of sections can vanish at all points of a curve. One does need a line on the divisor and the stated generation away from curves. This is a conditional equivalence. A sequence meeting these conditions with nonzero primitive coefficient has not been found.

## The two curve classes

Use the notation of [the arbitrary line result](ANY_LINE.md) and [the mixed-slope argument](MIXED_SLOPES.md). In particular
\[
 \begin{gathered}
 E=G(k),\quad m=r+4k,\quad r=u-q,\quad R=r-k,\quad U=R+q,\\
 W=c_1(Q_X)+rH,\qquad
 0\to E^\vee\to\mathcal O^8\to D\to0,\qquad
 A=c_2(D),\quad B=c_3(D).
 \end{gathered}
\]
Here \(Q_X\) extends \(Q_Y\), the eight sections are general and \(D\) is generated and reflexive. Use brackets for integration normalized by \(H^4\). We have \(m\ge0\), and \(A,c_2(E)=m^2H^2-A,B\) are effective or zero, by degeneracy counts of expected codimension at most three. The extra positive class we need is
\[
                    J=mHA-B=c_1(E)c_2(E)-c_3(E).                      \tag{1}
\]

For five general sections ask that the first three have rank at most two and all five rank at most three. The conditions have joint codimension three in the space of matrices. One can count by the first rank, then by the additional rank of two columns in the quotient. The dense case has ranks two and three. Thus the locus has codimension at least three on the generated open and nowhere can the given exceptional set lower it. This argument allows the whole curve to be in the locus.

For detail on the class, work first in the space of all five-column matrices over \(X\). Adjoin a line of relations among the first three columns, with hyperplane class \(h\) on \(\mathbb P^2\). The universal condition that the line map to zero is regular of rank four, with class \(c_4(E\boxtimes\mathcal O(1))\). The residual determinant on the four-dimensional domain quotient has class \(mH-h\). The construction is generically one-to-one over the stated rank conditions since the relation is then unique. It covers all rank cases, and is irreducible since on the relation bundle the remaining determinant is an ordinary determinant. The coefficient of \(h^2\) in the product is (1).

Pull back along the graph of the five sections. The intersection is proper or empty by the dimension count, so the pulled-back cycle is effective or zero. This is the expected-codimension flag calculation of [Fulton on degeneracy loci](https://sites.math.washington.edu/~billey/classes/schubert.library/fulton.essential.set.pdf#page=16). Equivalently, in the matrix space the graph has a regular sequence of twenty local equations. On each component of the proper intersection its coefficient is the positive intersection multiplicity, the parameter-ideal multiplicity of those equations on the rank variety. Computing in the universal bundle first avoids any assumption about the dimension of the incidence **after** substituting the sections. In particular (1) holds here without the fourth-degree test of the earlier proofs.

## The case of comparable eigenvalues

We show \(q\|W\|=O(1+m)\). Otherwise take a divergent subsequence. Write \(x_i\) for the sixteen eigenvalues of \(W\), with \(H\) the identity, and put
\[
                   s=-\langle H^3W\rangle,\qquad v=\langle H^2W^2\rangle .
\]
By the formula \(A=C_2+5kR H^2-qHW\) and positivity of \(A\), the first argument of [the eigenvalue proof](LINE_ESCAPE.md) gives
\[
          s>0,\quad qs/(1+m)\to\infty,\quad \|W\|=O(s).
\]
Also \(qs\le m^2+O(1+m)\) by \(c_2(E)\), so \(m\to\infty\). Since
\[
                    B=C_3+RHC_2+qHW((U-5k)H-W),
\]
its nonnegative degree gives \(v\le -(U-5k)s+O(m/q)\). But \(|v|=O(s^2)\), so \(s\) is at least a positive constant times \(U\) for large members. In particular \(q=O(m)\) and \(U=m+q-5k\) is comparable to \(m\).

Normalize
\[
        p_i=-x_i/(16s),\qquad \sum p_i=1,\qquad
                    z=(\textstyle\sum p_i^2-1)/2 .
\]
These are bounded. For each \(i\) insert the corresponding rank-one projector \(P_i\) in the inequalities \(B,J\ge0\). The mean and mean of pair products of the fifteen remaining eigenvalues are respectively
\[
        -16s(1-p_i)/15,\qquad
           -(16s)^2\big(z+p_i(1-p_i)\big)/105 .
\]
Indeed inserting \(P_i\) multiplies the omitted mean by \(1/16\). Thus, with \(h_i=z+p_i(1-p_i)\),
\[
 \frac{7(U-5k)}{16s}(1-p_i)-O\left(\frac{m}{q s^2}\right)
       \ \le\ h_i\ \le\
 \frac{7(U-5k+m)}{16s}(1-p_i)+O\left(\frac{m^2}{q s^2}\right).           \tag{2}
\]
The first error comes from the fixed terms in \(B\), the second includes the fixed and linear terms of \(A\) times \(mH\). Positivity of \(A\) also gives \(1-p_i\ge-O(m/(qs))\).

Suppose \(s/m\) stays bounded on a subsequence. Necessarily \(q\to\infty\). Pass to limits in all sixteen coordinates and in \(7(U-5k)/(16s)\), whose limit \(t\) is positive. Both errors tend to zero. Since \(U=m+q-5k\), (2) gives
\[
                p_i\le1,\qquad
                t(1-p_i)\le h_i\le 2t(1-p_i).                         \tag{3}
\]
Summing gives \(14z\ge15t>0\), so no \(p_i=1\) is possible. Some entry is negative since otherwise the sum of squares would be at most one.

Write \(-a=\min p_i,\ c=\max p_i\), so \(a>0,\ 0<c<1\). The ratio \(h_i/(1-p_i)=p_i+z/(1-p_i)\) increases in \(p_i\). Comparing the two extremes of (3) gives
\[
                z\left(\frac2{1+a}-\frac1{1-c}\right)\ge c+2a .
\]
The factor is positive and at most one, so \(a+2c<1\) and \(z\ge c+2a\). On the other hand summing \((p_i+a)(c-p_i)\ge0\) gives \(2z\le c-a+16ac-1\). Hence
\[
                              (16a-1)c-5a-1\ge0.
\]
For \(16a\le1\) this is impossible. Otherwise substitute the upper bound \(c<(1-a)/2\). It would require \(16a^2-7a+3<0\), also impossible. This proves that \(s/m\to\infty\) on the divergent subsequence.

## One exceptional eigenvalue

Now (2) gives \(h_i=O(m/s)\) for all \(i\). Using \(\sum h_i=14z\) gives \(p_i(1-p_i)=O(m/s)\). Each \(p_i\) lies within \(O(m/s)\) of zero or one, and exactly one lies near one by the sum. Write \(P\) for the corresponding projector. The other fifteen \(x_i\) have size \(O(m)\). If their mean is \(y\), then
\[
                 v=-2sy+O(m^2)
\]
by counting pairs with the exceptional eigenvalue. The degree inequality for \(B\) therefore forces \(y\ge U/2-o(m)\). Positivity of \(A\) against \(HP\) gives \(qy\le 5kR+O(1)\). Thus \(q\) is bounded. Keep it fixed on a subsequence. In particular \(\langle HPA\rangle=O(m)\).

Apply the **change of slope test** in [the mixed-slope proof](MIXED_SLOPES.md) at this point. That step only uses the mixed estimate for \(A\), generation, reflexivity and \(c_1(D)=mH\). It gives a line \(L\subset D\) and a torsion-free generated rank-three quotient \(Q\) to which [the residual estimate](RESIDUAL.md) applies. Put \(d=c_1(Q)\), \(a=\langle H^3 d\rangle\), reusing \(a\) after the finite-limit argument. Once again the second character gives
\[
                     ma=qs+O(1+m+a),\quad a\sim qs/m,\quad a=O(m).
\]
We still need the improved size estimate for \(B\), since we never assumed the fourth-degree inequality used in the mixed-slope proof.

## The third class from a curve

Take the surface \(T\) of (3) of [the residual argument](RESIDUAL.md), so \([T]=c_2(Q)\) has degree \(O(1+a)\). Newton's formulas and that exact sequence give
\[
                           c_3(Q)=-d[T]-2\operatorname{ch}_3(\mathcal O_T).
\]
Its degree against \(H\) is bounded above by \(O((1+a)^2)\). Indeed if \(T\) is nonempty take a general hyperplane curve \(C\) of degree \(n=O(1+a)\). Riemann-Roch gives
\[
       \chi(\mathcal O_C)=
          \int_X H\operatorname{ch}_3(\mathcal O_T)-H(H+K_X)[T]/2 .
\]
The right hand side here denotes the integral of both terms. The curve has arithmetic genus at most \((n-1)(n-2)/2\), by the hyperplane length argument in [the five-section proof](FIVE_SECTIONS.md), valid for a Cohen-Macaulay curve with multiplicities. This bounds the negative of the third character as needed. For \(T\) empty it is zero.

From \(B=(mH-d)c_2(Q)+c_3(Q)\) and the bound on \(c_2(Q)\), this proves
\[
                     0\le\langle H B\rangle=O(ma)=O(s).
\]
Effectivity gives \(\|B\|=O(s)\). Now for any of the fifteen ordinary indices \(i\), omit \(x_i\) in the formula for \(B\) and use this norm bound. Among the fourteen remaining ordinary eigenvalues the mean must be \(U/2+O(1+m^2/s)\), by the same pair calculation with the exceptional one. The full mean \(y\) of the fifteen satisfies the same equality. Subtraction gives \(x_i=U/2+o(m)\) for each ordinary eigenvalue.

The fourth formula of [the eigenvalue calculation](LINE_ESCAPE.md) therefore gives \(\langle c_4(D)\rangle\sim-qm^2s/4\). All of (2) of [the mixed-slope proof](MIXED_SLOPES.md) has now been established without its numerical hypothesis (1). Its Euler contradiction applies verbatim. This rules out the divergent subsequence, hence proves \(q\|W\|=O(1+m)\). The reduction in [the arbitrary line proof](ANY_LINE.md) finishes the implication for the exact integral class. The converse follows by the two columns of [the original criterion](SMALL_DIVISOR.md).

[Check 161](receipts/161_curve_escape.json) derives the flag codimension and class, checks 1,600 omitted-direction calculations, and tests the extreme inequalities. A planted list passes the averaged version of (3) but violates the directional conditions. [Checks 159](receipts/159_residual.json) and [160](receipts/160_mixed_slopes.json) concern the upper and lower estimates used after the directional argument.
