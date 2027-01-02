# Allowing a curve of rank loss in the arbitrary line test

In [the arbitrary line criterion](ANY_LINE.md), replace generation of \(E=G(k)\) off finitely many points by the following weaker hypothesis.

* The fixed twist \(E\) is generated off a set of dimension at most one.
* The space of sections evaluates with rank at least three except at finitely many points, and has rank at least one everywhere.

The conclusion still holds, with **no restriction on the line quotient on the polar divisor**. There is no condition on the infinitesimal multiplicities of the curve. A precise version allowing some isolated common zeros is given below.

The difficulty is that the fourth Chern sign in [the previous estimate](LINE_ESCAPE.md) need no longer follow from the determinantal count. The replacement is an intersection inequality on a surface. It uses an isotropic class, meaning a nonzero divisor class with zero square, from the product.

## A surface of relations among three sections

Let \(c_1(E)=mH\). Write \(A,B,D\) for the degree two, three and four Chern classes of the virtual bundle \(-E^\vee\). Degrees here count codimensions. We have
\[
 \begin{split}
 c_2(E)&=m^2H^2-A,\\
 mHc_2(E)-c_3(E)&=mHA-B,\\
 m^2H^2c_2(E)-2mHc_3(E)+c_4(E)&=A^2-D.                                \tag{1}
 \end{split}
\]
These follow by multiplication by \(c(E^\vee)\). Use three general sections of \(E\), and take the locus \(T\) in \(X\times\mathbb P^2\) where their indicated linear combination vanishes. Put \(h=c_1(\mathcal O_{\mathbb P^2}(1))\). For an evaluation rank \(j\) stratum of dimension \(d\), incidence with the sections as variables gives dimension at most \(d+2-j\) for a general triple. The bound is two on the generated open set and strictly smaller elsewhere, except for isolated points where the rank is zero.

Every component of a nonempty zero scheme has dimension at least two since there are four equations. Thus \(T\) is a complete intersection locally of expected dimension, with class \(c_4(E\boxtimes\mathcal O(1))\). Write \(J=mH-h\) on \(T\), with \(H\) pulled back. For the projection \(p\) to \(X\), (1) gives
\[
              p_*[T]=m^2H^2-A,\quad
              p_*(J[T])=mHA-B,\quad
              \int_T J^2=\int_X(A^2-D).                               \tag{2}
\]
This includes all multiplicities. The same formulas give zeros if the scheme is empty.

Here is why we may apply the surface index inequality to these total numbers. Fix a countable algebraically closed field of definition containing the data of the variety, bundles, sections used as basis and a basis of the divisor space of the marked product. Take the coefficients of the three sections algebraically independent over this field. Over the generated open the incidence with variable triples is a vector bundle over that open times \(\mathbb P^2\), since the evaluation equations are independent. It is irreducible and smooth. If it dominates the parameter space, its generic fiber is integral and its geometric components are conjugate. Indeed a proper orbit union of components would descend to a proper closed subset of the same dimension of the integral generic fiber. In characteristic zero the generic fiber is geometrically reduced. These facts pass to the chosen complex fiber. If it does not dominate, there is no such component. Every component in (2) meets this open by the preceding dimension bound. Thus all components have the same pairings of \(H,h\) and the named product classes. This also holds for real linear combinations of those classes. The full real Hermitian divisor space of the product is spanned by algebraic classes here. For example the real and imaginary pair entries follow by polarization of the Gaussian rank-one matrices.

For any such real class \(P\) with \(P^2=0\) on \(X\), assume \(\int_T HP>0\). Normalize every intersection by \(H^4\) on \(X\), writing the resulting numbers as \((\ ,\ )_T\). Then
\[
 \begin{split}
   \lambda&=(J,P)_T/(H,P)_T,\\
             (J,J)_T&\le 2\lambda (J,H)_T-\lambda^2(H,H)_T .            \tag{3}
 \end{split}
\]
Indeed \(J-\lambda H\) is orthogonal to the nonzero isotropic class \(P\) on each component. On a resolution the intersection form has just one positive direction by the [Hodge index theorem](https://web.math.ucsb.edu/~drm/manuscripts/cortona.pdf#page=22). Therefore the orthogonal class has nonpositive square. Sum over the components. In general an argument on the aggregate of unrelated components would fail.

If the evaluation rank is zero at isolated points, they can contribute components supported over points in \(X\times\mathbb P^2\). The dimension bound still gives expected dimension at most two. These components contribute only to \((J,J)_T\), each with **positive** sign. Thus (3) as written for the total need not apply in this case. Write \(v_0\) for their total multiplicity divided by \(H^4\). Subtract this number from the left hand side of (3) to apply the argument to the remaining components. Each multiplicity is the local length of the zero of a general section, by taking the generic point of the parameter plane in the incidence equations.

## The fourth coefficient

Return to the setting of [the arbitrary line proof](ANY_LINE.md), including its notation for \(r,u,q,m,R,U,W\). The Chern formulas (1) of [the eigenvalue calculation](LINE_ESCAPE.md) hold with our \(A,B,D\) as \(c_2,c_3,c_4\). The classes \(A,B,c_2(E)\) are effective or zero. The extra curves are of codimension three, so cannot lower the expected codimension for any of these tests. Also
\[
                            \langle A^2\rangle\ge m\langle HB\rangle.
\]
Indeed take four general sections of \(E\) and the rank-at-most-two locus as in the previous proof. Along the locus of evaluation rank three this condition on the four sections has codimension two among their possible values. Hence a general choice avoids it on a curve. The finitely many other points cannot spoil the expected codimension four. Thus the only missing sign is that of \(D\).

Suppose \(q\|W\|/(1+m)\) is unbounded. Work on the divergent subsequence of the eigenvalue calculation, using its argument only up to the final sign contradiction. Put \(w=\langle H^3W\rangle\) and \(s=|w|\). It gives
\[
 \begin{gathered}
   q\text{ fixed},\quad m=U+O(1),\quad w<0,\quad s/U\to\infty,\\
   \langle A^2\rangle=O(Us),\quad \|B\|=O(s),\qquad
   \langle D\rangle/(qU^2s)\longrightarrow-1/4 .                       \tag{4}
 \end{gathered}
\]
One eigenvalue of \(W\) is exceptional and the other fifteen are asymptotic to \(U/2\). Since \(c_2(E)\) is effective or zero and \(\langle H^2 A\rangle=qs+O(U)\), we also have \(s=O(U^2)\).

For \(P\) use the rank-one Hermitian projector in the exceptional direction, with \(H\) the identity. Its square vanishes. Inserting \(P\) omits the exceptional eigenvalue. In particular
\[
 \langle H^3P\rangle=1/16,\quad
 \langle HPA\rangle=O(U),\quad \langle PB\rangle=O(s).
\]
The constants are uniform in the unit eigenvector. Thus by (2)
\[
 \begin{split}
    (H,P)_T&=m^2/16+O(U)>0,\qquad (J,P)_T=O(U^2),\\
    (H,H)_T&=O(U^2),\qquad (J,H)_T=O(Us).
 \end{split}
\]
In particular the incidence cannot be empty. The right hand side of (3) is \(O(Us)\). But the left side on the full scheme is asymptotic to \(qU^2s/4\) by (4). This contradicts (3). More generally, if zero-rank points are allowed, this argument rules out the divergence whenever
\[
                  \limsup\frac{v_0}{m^2\langle H^2 A\rangle}<1/4       \tag{5}
\]
along all subsequences with \(\langle H^2 A\rangle/m\to\infty\). Under divergence the moving components alone still have positive \((H,P)_T\) and the same pairings involving \(H,P\). The only correction is the subtraction of \(v_0\). No estimate for \(v_0\) is needed when each point has at least one nonzero evaluation.

## Recovering the bundle

We have proved \(q\|W\|=O(1+m)\). To finish, the dual cokernel in (2) of [the arbitrary line argument](ANY_LINE.md) is still reflexive. It has a resolution of length one and is locally free in codimension two. At points of codimension at least three its depth is at least two, as required. The proof there from the bounded-degree case to the end now applies without change. In particular the bounded rank-five bundle lifts with the correct integral class after correction. The fourfold can be fixed and the line on the divisor is unrestricted.

[Check 158](receipts/158_incidence_surface.json) verifies 8,190 Chern computations and 400 Lorentzian examples. The numerical tests have the problematic eigenvalue of size \(8U^2\) in absolute value. At large \(U\) the index inequality against \(H\) alone permits the list, while (3) excludes it. A control with unrelated components explains the need for the incidence argument. The optional bound (5) is a sufficient condition derived from this comparison.
