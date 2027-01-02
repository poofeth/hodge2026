# Large divisor separation in quotient rank three

Let \(E\) be any rank-five bundle with trivial determinant, with
\[
           \gamma(E)=\frac{\operatorname{ch}_2(E)\theta^2}{\theta^4}
                             =-\delta\le0 ,
\]
containing a line of positive degree \(P\) in principal units. Consider
\[
           0\to U\to E\to i_*Q\to0,\qquad \operatorname{rk}_D Q=3
\]
as in [the dual bound](DUAL_DIVISOR.md). Thus \(D\) has degree \(d>0\) and \(\det Q\) extends to \(L\) of class \(c\theta\). Put \(K=\ker(E|_D\to Q)\). Suppose
\[
   d-c>4P,\qquad
      \det K\ \hookrightarrow\ \Lambda^2 E|_D
        \quad\text{lifts to a section }
                    A\in H^0(X,\Lambda^2 E\otimes L).                 \tag{1}
\]
Then
\[
                        \boxed{\qquad D(U)\ge C_2 P^2 \qquad}          \tag{2}
\]
for a positive absolute constant. This holds regardless of the singularities of \(D\) or the lifted bivector. A cohomology condition giving (1) on the interleaved presentation is checked below.

## A slope fact

For a descending slope list \(\lambda\), suppose a descending list \(x\) of equal length and sum has smaller or equal initial partial sums. Then
\[
       \sum(\lambda_i-x_i)^2\le \sum\lambda_i^2-\sum x_i^2
\]
by summation by parts with \(x\). In particular, given an injection into a rank-\(r\) bundle of a rank-\(b\) sheaf of degree \(a\), one can use the list constant at \(a/b\) for its first \(b\) entries and constant at the remaining mean afterward, provided this list is descending. Indeed the slope polygon is concave and lies at height at least \(a\) at rank \(b\).

Argue by contradiction along any sequence with \(D(U)=o(P^2)\). This scale-free argument requires only \(P>0\). We have
\[
  c_1(U)=-3d\theta,\quad\gamma(U)=-\delta+3d^2/2-dc,\qquad
        D(U)\ge\delta+dc-3d^2/5.                                      \tag{3}
\]
Put \(J=U^\vee(-D)\). It has degree \(-2d\), \(\gamma(J)=-\delta+d^2-dc\), \(D(J)=D(U)\). The dual sequence is
\[
                     0\to J\to E^\vee\to i_*K^\vee\to0 .
\]
Let \(s_D\) cut out the divisor. By [the exterior identity](PFAFFIAN.md),
\[
       A\wedge A/2=s_D\nu,\qquad
        \nu\in H^0(X,E^\vee\otimes L^2(-D)),\qquad \iota_\nu A=0.
\]
Write \(l=2c-d\), the degree of the line in this section.

## Rank two away from finitely many points

If \(\nu=0\), then \(A\) has rank two wherever nonzero. Its zero set misses \(D\), hence is finite by ampleness. On the complement it gives a plane subbundle \(W\subset E\) of determinant \(L^{-1}\) restricting to \(K\), also scheme-theoretically. In fact locally a unit entry splits off a two-dimensional alternating block and the remaining block is zero by the Pfaffians. Write \(F=E/W\) there. The modification has exact sequence
\[
                     0\to W\to U\to F(-D)\to0
\]
on this same open. Use saturated extensions and slope computations in codimension one.

By the slope fact with \(b=2\) use the list
\[
                  x=(-c/2,-c/2,c/3-d,c/3-d,c/3-d).
\]
It is descending because \(c<d\). Its half square sum minus \(\gamma(U)\) equals \(\delta+5c^2/12\). Consequently \(c=o(P)\) and the slopes of \(U\) differ entrywise from this list by \(o(P)\). Thus \(W\) has maximal slope at most \(o(P)\), and \(F\) has minimal slope at least \(-o(P)\) since \(F(-D)\) is a quotient. As \(\deg F=c=o(P)\), also \(\mu_{\max}(F)\le o(P)\). The original positive line in \(E\) cannot map to \(F\) or lie in \(W\), a contradiction.

## Rank four at the generic point

Suppose \(\nu\ne0\). Remove its entire divisorial zero part of degree \(g\ge0\), allowing a divisor of arbitrary class. The resulting map \(\nu':E\to L'\) has \(\deg L'=l'=l-g\), with image of rank one and full degree \(l'\). Let \(W=\ker \nu'\), of degree \(-l'\). The dual line \(L'^{-1}\to E^\vee\) lies in \(J\). Indeed contraction with \(A\) still vanishes after dividing, and on \(D\) the kernel of contraction is precisely the annihilator of \(K\), since its plane bivector is a generator there. This is an equality over the divisor ring. The line is saturated in \(E^\vee\), since its generators have no common divisorial factor on the smooth variety. It is therefore saturated in \(J\).

We may assume \(l'\le 2d/5\). Otherwise \(l>2d/5\) and \(c>7d/10\), giving \(D(U)>d^2/10\) by (3), with \(d>4P\) by (1) and positivity of \(c\). Use the slope fact for \(J\) and its line with list
\[
             x=(-l',m,m,m,m),\qquad m=(-2d+l')/4 .
\]
The half square sum minus \(\gamma(J)\) is
\[
                         \delta+5(l')^2/8+dg/2.                       \tag{4}
\]
Thus \(l'=o(P)\), \(dg=o(P^2)\). Since \(l=l'+g\ge l'\) and \(d-l=2(d-c)>8P\), we have \(d\ge 8P-o(P)\), so also \(g=o(P)\) and \(l=o(P)\). All slopes of \(J\) differ from \(x\) by \(o(P)\). The quotient \(\bar J=J/L'^{-1}\) therefore has maximal slope at most \(m+o(P)\). To see this, take the preimage of any rank-\(b\) subsheaf and use the first \(b+1\) slopes of \(J\), then subtract the line degree.

There is a generically invertible injection
\[
                            \bar J\hookrightarrow W\otimes L(-D).
\]
Indeed \(A:J\to E\otimes L\) vanishes modulo the divisor because its reduction on \(E^\vee\) factors through \(K^\vee\). After division by \(s_D\) its image is annihilated by \(\nu'\). Its generic kernel is the line just found, by rank four, and that line is saturated. The difference of degrees between target and source is
\[
             -l'+4(c-d)-(-2d+l')=2g .
\]
The given line of degree \(P\) in \(E\) lies in \(W\), since \(l'=o(P)\). After twisting, intersect it with the image of \(\bar J\). At each prime divisor the lost length is at most the length of the full cokernel, so the total degree loss is at most \(2g\). Consequently
\[
             \mu_{\max}(\bar J)\ge P+c-d-2g
                                    =m+P-o(P),
\]
contradicting the upper bound. No condition on zeros of \(\nu'\) in codimension two or higher was used. This finishes (2).

## Application to the original list

For \(E\) from [the interleaved construction](INTERLEAVE.md) use the line of degree \(P=pa\). In addition to the separation of [the surface argument](REFLECTED_DIVISOR.md), assume vanishing below degree four after every flat twist and every negative twist of magnitude at least \(P\) for the tensor products of any two input bundles, including repetitions. This holds after increasing the scale for each given pair, by duality and uniform Serre vanishing. It is used only here.

Resolve \(\Lambda^2 E\) by
\[
          \operatorname{Sym}^2 T\longrightarrow T\otimes G
                                \longrightarrow\Lambda^2 G
\]
for the presentation \(0\to T\to G\to E\to0\). The resolution is locally split exact before the cokernel by the exterior power formula. After twisting by \(L(-D)\), every exponent is at most \(2P+c-d<-2P\). The required groups in degrees three, two and one, respectively, vanish by the preceding hypothesis and Kodaira duality for lines. Hence the first cohomology of \(\Lambda^2E\otimes L(-D)\) vanishes. The Plücker section lifts, as required in (1).

Thus a single polar divisor change of any nontrivial quotient rank in this class still has unbounded defect as \(P\to\infty\), even allowing the polar part of the second character to vary. Rank three was the last case by [the cohomology bound](DUAL_DIVISOR.md). `Check 303` verifies the two losses, the extra divisorial factor and the two maps on a nonreduced example.
