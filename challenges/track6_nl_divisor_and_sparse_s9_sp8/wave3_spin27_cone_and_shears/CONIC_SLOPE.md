# Conics through an arbitrary point

Let \(G\) be a vector bundle of rank \(r\) on complex projective space \(\mathbb P^N\) with \(N\ge2\). Suppose the summand degrees on a general line lie in \([-U,U]\), \(U\ge1\), and
\[
                     \operatorname{ch}_2(G)\cdot H^{N-2}\ge -U^2.
\]
For **every** point \(x\), a general smooth conic through \(x\) has ordinary splitting degrees in
\[
                         [-24(r+1)U,\ 24(r+1)U].                       \tag{1}
\]
Degrees on the conic use its isomorphism to \(\mathbb P^1\), so the ambient line has degree two. A general line need not pass through \(x\). The point of (1) is the uniformity even when \(x\) is special.

## The plane and the slope as the polarization changes

Choose a plane through \(x\) containing a line with the stated splitting. This is possible by spanning \(x\) and a general line missing it. The absolute slopes on the plane are at most \(U\), since a saturated subsheaf of a bundle there is locally free and injects on restriction to that line. Use the same observation for the dual.

Blow up \(x\) on the plane, with exceptional divisor \(E\) and plane pullback \(H\). Denote the pulled-back bundle by \(A\). We use **ordinary** slopes, with no division by the square of the polarization, for
\[
                         H_t=H-tE,\qquad 0\le t\le 1/2 .
\]
These divisors are ample for positive \(t\). At zero they give the original plane slopes by birational pullback. We justify the following use of finitely many linear pieces. Embed \(A\) into a sum of \(R H\) for some fixed sufficiently large \(R>0\) by dual generation downstairs. For a saturated rank \(b\) subsheaf with determinant \(z H+aE\), one has \(a\ge0\) by saturating the subsheaf pulled back from the plane as in [the point calculation](PLANE_POINTS.md). In fact the following argument needs only the upper bound \(a\le bR-z\). A nonzero determinant map into \(bRH\) gives
\[
                  z\le bR,\qquad a\le bR-z
\]
since a nonzero plane form has point multiplicity no greater than its degree. Every vertex of the slope polygon of \(A\) at rank \(b\) has height at least \(-bU\), by the mean slope. Thus \(z+t a\ge-bU\), giving \(z\ge-2bU-bR\). Only finitely many such integral lines with \(a\ge0\) occur. For the sign assertion, the saturated subsheaf is determined by its generic subspace, and the determinant of the saturation of the pullback gains the length at the exceptional generic point, a nonnegative integer. Include the full bundle in these statements.

The polygon is the upper concave envelope of the resulting rank and degree points, with the zero point included. This proves that the individual slopes \(\lambda_i(t)\), repeated by rank, are continuous and piecewise affine with finitely many breaks. It suffices to use rational \(t\) in identifying the polygons and applying Bogomolov's inequality. Between breaks the consecutive vertex ranks and the determinant degrees at them are fixed linear functions. Thus each graded slope of multiplicity \(b\) has
\[
          c_1/b=uH+vE,\qquad \lambda=u+t v,\qquad \lambda'=v
\]
for its semistable factor. Two identical affine functions of \(t\) have the same two coefficients.

## A uniform differential inequality

The Bogomolov bound on every factor gives
\[
         -2U^2\le 2\int\operatorname{ch}_2(A)
                \le \sum_i (u_i^2-v_i^2)
                \le 2\sum_i\lambda_i^2-\tfrac12\sum_i v_i^2 .
\]
Indeed \(u_i^2=(\lambda_i-tv_i)^2\le2\lambda_i^2+2t^2v_i^2\). Put \(Z(t)=U^2+\sum_i\lambda_i(t)^2\), a positive scalar function unrelated to the spin class. Then
\[
                 \sum_i v_i^2\le4Z(t),\qquad Z'(t)\le4Z(t)
\]
by Cauchy-Schwarz, so \(Z(1/2)\le\exp(2)(r+1)U^2\). This estimate is independent of \(R\).

Use the very ample line \(B=2H-E\) of the smoothly resolved conics through the point. It is very ample by the graph of projection from the point and the Segre embedding. Its slope spread on the surface is at most \(4\exp(1)\sqrt{r+1}\,U\). The discriminant is at most \((r^2+2r)U^2\). By the one-step calculation in [Langer's Addendum, proof of Theorem 4.1 prime](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n3-p10.pdf#page=3), for \(r\ge2\) the square of the ordinary slope spread on a very general conic is at most
\[
          16\exp(2)\,r(r+1)U^2+6(r+2)U^2 .
\]
Use the maximum minus minimum as in that proof. The ordinary mean on the conic has absolute value at most \(2U\), which suffices also in rank one. This proves (1) on at least one smooth conic. The same bounds hold on an open set of smooth parametrized conics through \(x\) by semicontinuity of sections of the pullback and its dual at the two fixed thresholds. That parameter space is irreducible, as seen by fixing a value at one marked point of \(\mathbb P^1\) in the space of tuples of binary quadratics. This proves the general assertion.

[Check 290](receipts/290_conic_slope.json) tests the varying-polarization inequality, the endpoint factor of two, the finite range of determinant coefficients and the restriction constants.
