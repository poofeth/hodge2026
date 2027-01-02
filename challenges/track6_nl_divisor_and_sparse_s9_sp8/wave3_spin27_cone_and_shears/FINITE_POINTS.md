# A fixed normal thickness can suffice

Use the notation of [the point trace calculation](POINT_TRACES.md).
Fix homogeneous equations of degrees at most \(\delta\) for
\(\mathcal Y\subset\mathbb P^N_A\) with \(A=\mathbb C[[t_0,\ldots,t_6]]\).
Take a positive configuration of \(D\) graphs with **distinct** points
on the central surface. Use equal normal thickness \(n\) in the \(p\)
variables. The following test uses a single such thickness:
\[
                 n>\max\{2D,\ D-1+\delta\}.                           \tag{1}
\]
Suppose the following hold over arbitrarily high period orders.

* The union of the graphs has K-class on \(Z\) restricted from a
  rank-zero determinant-trivial class on \(\mathcal Y_R\).
* The latter class has central second character \(aZ_{\rm spin}+c\theta^2\)
  with \(a\ne0\). Here \(Z_{\rm spin}=\Xi+L_{\rm spin}^2\) is the marked
  class, restricted to the chosen variety. The letter \(Z\) in the
  point calculation denotes the thickened surface.

Then [the ordinary class criterion](GAUSSIAN_PROJECTOR.md) follows.
In fact the assumptions suffice with **bounded** \(D\), with \(n\)
allowed to vary subject to (1). We can keep the same extra coordinate
\(s_0\) by avoiding the countably many central points of a sequence.
The proof also works with one solution over \(A\) if its reductions
satisfy the assumptions. In that case the configuration itself is
the germ of an actual cycle over \(A\). No Serre extension for the
point ideal and no slope bound are required.

Conversely the ordinary criterion gives configurations with one fixed
\(D\) for **all** normal thicknesses. To see this take its bundle of
rank \(d+1\) with central second character \(b'Z_{\rm spin}\) on
\(\mathcal Y\). Twist it sufficiently and take \(d\) general sections.
On \(S\) their maximal minors give a transverse finite zero set, by
generation of first jets and the rank strata. Rank drop by two has
expected codimension six there and is avoided. Rank drop by one is
locally given by two equations and is simple. Globally on the center
the degeneracy has codimension two, since any divisor meets \(S\)
in dimension at least one. Its ideal has the signed resolution given
by the sections and the determinant, by the maximal minors formula,
also over the base by lifting the exact central resolution. Equivalently
use the rank-one quotient and determinant map of
[the surface norm argument](SURFACE_NORMS.md). Its structure sheaf
is a perfect class of rank zero and trivial determinant with nonzero
primitive coefficient \(-b'\). Near \(S\) its two equations give the
required graphs by the formal implicit function theorem.

## Reconstructing the unordered points

Introduce variables \(v_j\) dual to the \(z_j\) and one variable \(T\).
In the box \(Q\) put
\[
           F(T,v,x)=\prod_{r=1}^D(T-v\cdot z(P_r(x)))
                  =\sum_{i=0}^D c_i(v,x)T^{D-i}.
\]
By (1) in [the point test](POINT_TRACES.md) and Newton identities
\(c_i\) lifts uniquely to a polynomial of degree at most \(i\) in
\(x\), homogeneous of degree \(i\) in \(v\). Keep \(c_0=1\).
Now use **only these lifted polynomials**. Compute \(s_m(v,x)\) by
Newton from \(F\) for all required \(m\), beginning with \(s_0=D\)
for the power sums. These have degree at most \(m\) in \(x\) and
agree with the original power sums in the box. For any polynomial
\(g(x,z)=\sum g_{a\beta}x^a z^\beta\) define
\[
   B_k(g)=\sum_{a,\beta}g_{a\beta}x^a
       \frac{k!}{(k+|\beta|)!}\partial_v^\beta s_{k+|\beta|},
   \qquad
   P_g=\sum_{i=0}^{D-1} T^{D-1-i}\sum_{k=0}^i c_{i-k}B_k(g).
\]
The total degree of \(P_g\) in \(x,T\) is at most \(D-1+\deg g\).
In the box the formula is just
\[
        P_g=\sum_r g(x,z(P_r))\prod_{u\ne r}(T-v\cdot z(P_u)).
\]
This follows by taking the polynomial part at infinity of the product
of \(F\) with the simple fractions. In particular \(P_g=0\) there
for every dehomogenized equation of the variety. For \(P_{jk}=P_{z_jz_k}\)
we also have
\[
           F F_{v_jv_k}-F_{v_j}F_{v_k}
                 =F(P_{jk})_T-P_{jk}F_T.                              \tag{2}
\]
Divide by \(F^2\) to check it. Both sides then equal the sum of
\(-z_j(P_r)z_k(P_r)/(T-v\cdot z(P_r))^2\). One can use Laurent
expansions at infinity over the Artin ring.

Each side of (2) has total degree at most \(2D\) in \(x,T\). Thus
(1) upgrades both (2) and the equations \(P_g=0\) to **polynomial
identities** over \(R\), since reduction to the box is injective in
the indicated degrees. There are only finitely many scalar equations
on the coefficients. Pass to a subsequence with \(D\) fixed. By
[strong approximation as used for the monad test](FILTERED_LEVELS.md),
one gets coefficients over \(A\) with the same central polynomials
as a sufficiently high order sample. For this use reduction of the
rectangular rings to the ordinary point jets. With a single compatible
configuration over \(A\) the polynomial identities already hold.

Over \(A[[x]]\) and near a constant \(v^*\) separating the distinct
central points, the monic polynomial \(F\) now has simple roots
\(\lambda_r(v,x)\) by Hensel lifting in \(t,x,v-v^*\). Equation (2)
forces
\[
                         \partial_{v_jv_k}\lambda_r=0.
\]
Indeed divide by \(F^2\) and compare simple pole coefficients at a
root over the fraction field of the completed coefficient ring.
On the right a \(T\)-derivative of a rational function has zero
residue. On the left the coefficient is
\(-\partial_{v_jv_k}\lambda_r\). The degree-one scaling of roots in
\(v\) follows by implicit differentiation of homogeneity in \(T,v\).
Consequently \(\lambda_r=v\cdot z_r(x)\) with \(z_r(x)\in A[[x]]^{N-p}\).
By the formula for \(P_g\), evaluation at a simple root now gives
\(g(x,z_r(x))=0\) for every defining equation. This proves both
splitting and membership in the variety.

## Keeping the character

The invariant polynomials of \(D\) points are generated by the
polarized power sums of degrees at most \(D\), as in
[the norm proof](SURFACE_NORMS.md). Those of our tuple are polynomials
in \(x\) of the required degrees. They give a section of the relative
symmetric product over \(\mathbb P^p_A\), in the complement of the
projection center. Indeed all relations hold over the completion just
used, hence as polynomial identities. Homogenize each power sum to
its prescribed weight. The equations on the other charts follow by
density since those charts are integral. The points have weight one
in the affine bundle \(\mathcal O(1)^{N-p}\), and the original variety
cuts a closed subscheme of this bundle.

Take the reduced incidence of the section with its points. It is
finite over \(\mathbb P^p_A\), since it is the image of the finite
ordered cover with a distinguished point. On the distinct locus
it is the finite etale family of the points, seen on the ordered
cover. It is closed in \(\mathcal Y\) since projection identifies
the affine bundle with the complement of the center and the
incidence is proper over \(A\). Its structure sheaf gives an ordinary
perfect class by regularity of the total space.

In the central fiber at \(x=0\) the points are distinct and the
completion is the disjoint set of graphs just recovered. On reducing
to the central box they agree with the original sample. Indeed
\(F\) agrees there, and the simple lifted roots near \(v^*\) are
unique even over the truncated ring. No further points on the
central surface can occur, since the closed incidence misses the
projection center. Its derived restriction to the first normal
neighborhood of \(S\) thus gives exactly the sample class there.
One can check this by the two regular graph equations, including
after the restriction. By [the injectivity on first normal
forms](SURFACE_TUBE.md) the central second character on \(Y\) is the
specified one. This proves the claim.

For [the unconditional construction](RECTANGULAR.md) the number of
points on the reduced surface grows quadratically in \(n\). This
particular sufficient bound on \(n\) therefore fails there. The
bound is an interpolation estimate, not a proved minimum for the
geometric problem.

[Check 216](receipts/216_finite_points.json) tests (2), the
polarization and degree rules and a configuration which passes all
lower coefficients but fails the last quadratic identity.
