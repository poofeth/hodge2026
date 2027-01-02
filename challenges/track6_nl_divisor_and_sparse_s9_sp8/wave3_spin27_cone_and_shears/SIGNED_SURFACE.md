# Signed surfaces and bounded lengths at their generic points

Use \(A,A_h,X_h,H\) and the embedding of [the positive calculation](SURFACE_NORMS.md).
Consider perfect complexes \(C_h\) on \(X_h\) with support of dimension
at most two, along arbitrarily high orders. Write \(C_{h,0}\) for **derived**
restriction to the center. Assume
\[
     \operatorname{ch}_2(C_{h,0})=aZ|_X+c\theta^2|_X,\qquad a\ne0
\]
with fixed coefficients. At each irreducible surface \(S\) write \(\eta_S\)
for its generic point. Put
\[
   d_h=\sum_{S,i} \deg_H(S)\,
       \operatorname{length}_{\mathcal O_{X,\eta_S}}
                          H^i(C_{h,0})_{\eta_S}.                        \tag{1}
\]
If \(d_h\) is bounded, then [the ordinary class criterion](GAUSSIAN_PROJECTOR.md)
holds, with the resulting single rank-five bundle and the prescribed
point-jet classes after a constant multiplier. The converse follows from
the positive case. Even the cohomological amplitude can grow without bound.

The point of (1) is the use of positive lengths on **both** parities.
Their difference has fixed degree automatically. Nothing in
[the compatible support construction](FIXED_SUPPORT.md) bounds their sum.

## Relations satisfied before taking the limit

Project as in the positive case with common center disjoint from all
supports. Use the same coordinates \(z_j\) of weight one. Then
\(P_h=Rp_*C_h\) is perfect on \(\mathbb P^2_{A_h}\) and its formation commutes
with restriction to smaller orders. Indeed remove the projection center
before applying the affine projection. On a plane chart this computes
the push by restriction of scalars on a bounded complex of finite
projectives on an affine smooth \(A_h\)-scheme. There is bounded Tor
amplitude over \(A_h\) and finite cohomology modules over the chart
ring by finiteness of the support. A bounded above finite free resolution
over the local ring reduces to a perfect complex over the central regular
local ring. Minimality, or cancellation of units followed by Nakayama,
then gives perfection upstairs.

Form the polynomials \(s_\alpha\) by the same perfect trace as before.
On any chart write \(s(z^\alpha)=s_\alpha\) and extend linearly on the
polynomial algebra. These functionals vanish on the ideal of \(X'\).
They depend only on the supported K-class and commute with reduction.
For additivity one can resolve a triangle on the affine source by a map
and its cone with multiplication by the given function. After restriction
of scalars to the plane the trace is additive on this cone. To see this
with finite projectives, replace the two objects by perfect resolutions,
transport the map and multiplications up to homotopy and use the cone of
the transported map. The intertwining homotopy is off the diagonal in the
cone and does not change the trace.

At the generic point of the central plane represent \(P_h\) by a minimal
free complex over the local Artin ring. Its total rank is \(d_h\), by
reduction, finiteness on the supports and the generic degrees of projection.
Write \(D\) for a common upper bound. Two families of equations follow.

* The matrix \((s_{\alpha+\beta})_{\alpha,\beta}\) has vanishing minors
  of size \(D^2+1\). Indeed choose chain representatives for each
  monomial. The entry is the supertrace of a product. This factors the
  matrix through the space of graded endomorphisms, free of rank at most
  \(D^2\). No commuting representatives are needed.
* For a polynomial \(f\) with indeterminate coefficients set
  \[
       \sum_{k\ge0}r_k u^k
          =\exp\left(-\sum_{j\ge1}s(f^j)u^j/j\right).
  \]
  The matrix \((r_{D+1+i+j})_{i,j\ge0}\) has vanishing minors of size
  \(D+1\). Indeed the series is the determinant of \(1-u f\) on even
  terms divided by that on odd terms, using any one chain map for \(f\).
  The formal determinant identity holds over every commutative rational
  algebra. Both degrees are at most \(D\), and the denominator has
  constant term one. Thus the tail satisfies a monic forward recurrence
  of length at most \(D\).

These equations are polynomial, coefficient by coefficient. They extend
from the generic Artin ring to the affine chart by injectivity as in
[the positive argument](SURFACE_NORMS.md).

## Passing to all orders without losing the central class

At the center the even and odd cohomologies separately give two unordered
tuples over the plane by the positive calculation. Choose a subsequence
with their degrees fixed. The ordered pair of tuples belongs to a fixed
finite type space over \(\mathbb C\). As in that calculation, stratify
into finitely many smooth connected locally closed pieces on which their
cohomology classes are constant. Pass to a single such stratum and an
affine open of it occurring at arbitrarily high orders.

Introduce unknown homogeneous polynomials \(s_\alpha\) of their prescribed
degrees over \(A\). Impose both sets of equations on every chart, together
with \(s(z^\alpha g)=0\) for the defining equations \(g\) of \(X'\) and
all monomials. Impose the central values as the differences of the
power sums of two variable tuples in the chosen stratum, including the
zeroth sum. This is true at each actual order by additivity of trace on
the central generic cohomology. On expanding all coefficients in the
base variables there are countably many polynomial equations in countably
many scalar unknowns, including affine coordinates for the stratum.
Each finite subsystem has a solution from a sufficiently high order.

For completeness, take the countable field generated by the coefficients,
and the ideal generated by the equations in the polynomial ring over
that field. The ideal is proper since membership of 1 would be finite.
A maximal ideal gives a countable field extension, which embeds into
\(\mathbb C\) over the coefficient field by choosing a transcendence
basis and then using algebraic closure. Thus all the required polynomials
exist over \(A\). This argument does not assert compatibility of the
original complexes.

## What the two ranks imply over a field

At the generic point of \(\mathbb P^2_A\) work over its field \(K\).
The ideal
\[
                  I=\{f:s(fg)=0\text{ for every }g\}
\]
has quotient of dimension at most \(D^2\), by the first matrix rank.
Extension to an algebraic closure commutes with this construction by
using a maximal independent set of rows and finitely many separating
columns. The quotient is supported in \(X'\).

For every \(f\) over the algebraic closure the second equation implies
rationality of the displayed series. Indeed the span of the shifts of
its coefficient tail is finite dimensional and stable under shift.
A polynomial annihilating the shift gives a recurrence. If \(f\) is
nilpotent in the quotient then the exponent is a polynomial in \(u\).
Its exponential can be rational only if that polynomial is constant,
since the logarithmic derivative of a rational function tends to zero
at infinity. Thus \(s(f)=0\) for every nilpotent. As the nilradical is
an ideal, the quotient is reduced by the definition of \(I\). For each
primitive idempotent \(e\) the series is \((1-u)^{s(e)}\). The residue
of its logarithmic derivative at 1 is an integer. We have proved
\[
                   s(f)=\sum_i n_i f(w_i),\qquad
                   n_i\in\mathbb Z\setminus\{0\}
\]
for distinct points \(w_i\) in the generic fiber of the projection.
The positive and negative parts are separately Galois invariant.

## Extending the two tuples

On a standard chart let \(R=A[x,y]\) be its regular coordinate ring.
The quotient of \(R[z]\) by the contraction of \(I\) is **finite over
\(R\)**. Indeed choose a finite set of columns \(g_1,\ldots,g_q\) testing
the kernel over \(K\), with each \(g_i\) a monomial. The quotient injects
as an \(R\)-module into \(R^q\) by \(f\mapsto(s(fg_i))_i\). Now use that
\(R\) is noetherian. In particular all point coordinates are integral
over \(R\). The invariant polynomials on each tuple are integral and
lie in \(K\), hence belong to \(R\) by normality. These sections extend
uniquely, including across the chart boundaries, and land in the
respective symmetric products of \(X'\).

The difference of the two sets of power sums agrees with the prescribed
\(s_\alpha\), by generic equality. At the central generic point the
difference of the specialized cycles is therefore exactly the original
signed cycle of the chosen stratum. Indeed interpolation separates a
finite set of geometric points, including after collisions. The
[ordered cover argument](SURFACE_NORMS.md) returns a difference of
ordinary rational perfect classes over \(A\) with the required central
character. This proves the claim.

[Check 202](receipts/202_signed_surface.json) tests the two ranks,
specialization with cancellations, and the separate failures for a
derivative distribution and a fractional weight. It also checks why
the second rank on linear functions alone, **without** the first rank,
can miss a failure. [The quadratic test](QUADRATIC_MOMENTS.md) removes
the first rank altogether.
