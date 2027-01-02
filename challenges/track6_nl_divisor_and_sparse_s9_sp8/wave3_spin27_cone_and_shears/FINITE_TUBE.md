# One finite surface neighborhood in every rank

This gives a quantitative form of [the surface test](SURFACE_TUBE.md)
under the ambient class hypothesis. It applies to the
[rank-two construction](RANK_TWO_TUBE.md) and to the rank-five
class. The surface bundles need not have a section or a specified
presentation.

Use the smooth family \(\mathcal Y/A\) of dimension \(d=4\) or
16, \(p=d-2\), and the \(p\) cuts of a sufficiently high fixed
power \(L\) of the polarization. Use \(L\) as the twist unit.
Write \(\mathcal S\) for their smooth relative intersection,
\(S\) for its center, and
\[
                 \mathcal S[n]=V(\mathcal I_{\mathcal S}^{\,n}).
\]
One can also start on \(V(s_1^n,\ldots,s_p^n)\), since it contains
\(\mathcal S[n]\). The normal order \(n\) below is **one fixed
integer**. Only the orders of the period jets need go to infinity.

Suppose over arbitrarily high period jets there is a rank \(r\)
bundle \(G\) on \(\mathcal S[n]\) with trivial determinant and
second character from the ambient family, of prescribed central
value \(z=\alpha Z_{\rm spin}+c\theta^2,\ \alpha\ne0\). A
sufficient condition is restriction of its K-class from such
a class on the ambient period jet. The exact meaning of the
weaker character hypothesis is given below. Write \(F=G|_S\).
Take fixed integers \(t\ge1\) and \(0\le\rho\le t\). Suppose
\[
 \begin{split}
     &F(\rho)\ \text{is generated},\\
     &\sum_{j=0}^{n-1}h^1(S,F(t-j))\ \le\ t-\rho,\\
     & n\ \ge\ 4rt+d+p-1 .                                            \tag{1}
 \end{split}
\]
Then the [ordinary class criterion](GAUSSIAN_PROJECTOR.md) holds.
In particular after a fixed multiplier there is a single rank-five
bundle on the fourfold over \(A\) with the prescribed integral
point-jet classes and bounded central maximal slope. As before
the K-classes on entire branches are separate data.

For the rank-five test on the fourfold the last inequality is
\(n\ge20t+5\). For rank two it is \(n\ge8t+5\) there and
\(n\ge8t+29\) on the product. The sum in (1) is bounded by the
sum of first cohomologies over **all** twists, which is finite
by Serre vanishing and duality. The test also works if the
bundle is already given on \(\mathcal S[n]\) over \(A\).
The consequences of replacing the cohomology requirement by a
slope bound are addressed separately.

## Passing to a family on just this neighborhood

Use the second character computed from half the trace of the
square of the Atiyah class of \(G\), with differential forms
relative to the period jet. On restriction to \(\mathcal S[n-1]\)
take the ambient differentials. This is well defined since
differentiation of a relation of normal order \(n\) gives zero
there. The weaker hypothesis is that this class is the restriction
of a class in
\[
                    H^2(\mathcal Y,\Omega^2_{\mathcal Y/A})
\]
with the indicated base change to the period jet and central
value \(z\). We do not need compatibility at different period
orders. The case of a K-class follows by functoriality and
additivity. Resolutions by bundles on the ambient jets may be
used since the schemes have a relatively ample line.

There is a simultaneous \(G\) with this property over \(A\).
Indeed \(F\) has fixed rank, determinant and second Chern number,
hence fixed Hilbert polynomial. Its generating twist gives a
slope bound on the dual, and hence on \(F\) by its zero first
degree. The central restrictions to this fixed neighborhood
are bounded as in [the surface proof](SURFACE_TUBE.md), using
its finite filtration. A fixed sufficiently large twist
therefore gives sections with no higher cohomology and a Quot
chart for all these bundles on the neighborhood, also on the
period jets by the base filtration. Include a trivialization of
the determinant. Generation and the finite sum in (1) can be
retained at the center by stratifying by section dimensions and
using the evaluation maps. The class condition is a finite
cohomology equality on the parameter chart. More explicitly take
the relative Atiyah class of the universal bundle, restrict the
cup square with ambient forms as above, and take its difference
from the ambient variable. The latter belongs to a free module
with base change by smooth projective Hodge theory. On an affine
chart the difference is represented by a cocycle in a perfect
direct image complex, with base change since the restricted
ambient form bundle is flat and the morphism projective. Require
a primitive for the difference in this complex. As in
[the fraction argument](CLOSED_RESIDUE.md), these are finite
equations with auxiliary variables. The countable coefficient
argument gives the asserted solution. At no step is a uniform
bound on resolutions representing the input K-classes required.

## How many sections can be lost

Write \(C_0\) for the sum in (1) on the center. On \(S\) every
subspace of \(H^0(F(t))\) of codimension at most \(C_0\) generates
away from finitely many points. In fact if it missed a quotient
line at the generic point of an integral curve, some section at
\(\rho\) maps nontrivially to that line. Its products by forms
of degree \(t-\rho\) have at least \(t-\rho+1\) independent images
over the ground field. Use the powers of two linear forms with
nonconstant ratio on the curve. This exceeds \(C_0\). Generic
rank failure on the surface would also give rank failure on curves.
This argument works over every field extension of the center.

On the geometric generic period the same conclusion holds for
subspaces of codimension at most
\[
                    C_*=\sum_{j=1}^{n-1}h^1(S,F(t-j))                 \tag{2}
\]
computed there. Indeed section dimensions at \(t\) may drop, but
the loss is at most the **central** \(h^1(F(t))\), by the constant
Euler characteristic and upper semicontinuity also in degree two.
The remaining terms bound (2) by semicontinuity. Any failing
subspace would specialize to one of codimension at most \(C_0\).
For precision use the injective arc of
[the generic return](GENERIC_RETURN.md) with independent
coefficients, extending its fraction field finitely if necessary.
Over the resulting discrete valuation ring take the saturated
lattice in the module of sections. Its reduction injects into
central sections by the exact sequence of the uniformizer.
The locus of evaluation rank loss would still have dimension
at least one on the center by properness. The same argument or
the parameter Grassmannian allows further extension fields.
This explains inclusion of \(j=0\) in (1). If the input is given
on the generic period directly with its own generation condition,
that term is unnecessary.

## The blowup and the lifted frames

Work on the geometric generic period. Blow up \(S\) in \(Y\).
Write \(\pi:W\to Y\), \(D\) for the exceptional divisor and
\(q:W\to\mathbb P^{p-1}\) for the map of the pencil of cuts, in
the sense of [the surface proof](SURFACE_TUBE.md). Write \(P=\pi^*L\),
\(Q=q^*\mathcal O(1)\). Then
\[
          D=S\times\mathbb P^{p-1},\qquad
                      \mathcal O_W(D)=P Q^{-1}.
\]
Write \(D_j\) for the \(j\)-th thickening. The pullback of \(G\)
is a bundle there for \(j\le n\). Let
\(M_j=q_*((\pi^*G)P^t|_{D_j})\).
For \(1\le j<n\) the restriction maps give
\[
  0\to H^0(S,F(t-j))\otimes\mathcal O(j)
     \to M_{j+1}\to M_j\to H^1(S,F(t-j))\otimes\mathcal O(j).
\]
Also \(M_1=H^0(S,F(t))\otimes\mathcal O\).

At the generic point or the generic point of any divisor of
\(\mathbb P^{p-1}\), reduction to the residue field in the map
\(M_{j+1}\to M_j\) loses at most \(h^1(F(t-j))\) dimensions
of \(M_j\). At a divisor the local ring is a discrete valuation
ring. The cokernel embeds in a free module of that rank, hence
is free and its fiber dimension satisfies the same bound. This
does not assert cohomology base change at all points of the
parameter space. Iterating bounds the loss in the image in
\(M_1\) by (2).

Choose \(u\) sufficiently large to generate \(M_n(u)\) on the
parameter space. The bundle
\[
                       J=(\pi^*G)P^tQ^u|_{D_n}
\]
is generated on \(D\) off a set of codimension at least two.
Indeed over the generic parameter use (2) to exclude any curve
of rank loss in the surface. Over the generic point of each
parameter divisor the whole surface cannot be lost by the same
argument. A divisor in \(D\) would give one of these two cases.
No upper bound on \(u\) is used.

Take \(r+1\) general sections as in
[the frame calculation](FRAME_RESIDUE.md), with determinant
sections \(f,g\) of \(P^{rt}Q^{ru}\) on \(D_n\).
Their common zero set has codimension at least two on \(D\).
The next calculation extends them to \(W\).

## Negative powers on the threefold fibers

Choose \(L\) high enough for all exterior powers of the cotangent
bundle on \(Y\) with all positive powers of \(L\) to have zero
higher cohomology. This choice can be made on the center and
retained on the generic fiber. We use the estimate
\[
   H^i(W,\Omega_W^k P^{-j}Q^v)=0
       \quad (i<3,\ j\ge d-k+p,\ v\in\mathbb Z).                    \tag{3}
\]
It holds in particular for \(k=0,2,3\).

The incidence graph \(W\subset Y\times\mathbb P^{p-1}\) is cut
by the section of \(L\) tensored with the universal quotient
bundle of rank \(p-1\). This follows from the blowup charts for
the regular sequence. Every fiber is a complete intersection
of \(p-1\) members of the system, of dimension three. It has
that dimension along \(S\) by the independent differentials.
A higher dimensional component would meet the last ample cut
in dimension greater than two. Thus the fibers are complete
intersections, and \(q\) is flat by the dimension criterion.
They are Gorenstein even if singular.

On a fiber \(U\), duality turns the required vanishing into
higher vanishing of \(\Omega_W^{d-k}|_U(j)\), since
\(K_W|_U=K_U\) up to a constant line. Resolve this exterior power
using the incidence conormal sequence. Its terms on \(U\) are
sums of ambient forms restricted from \(Y\), with the extra
negative exponent \(a\) between zero and \(d-k\) from symmetric
powers of the conormal. Resolving \(U\) on \(Y\) costs at most
\(p-1\) further negative powers. The residual exponent is positive
by \(j\ge d-k+p\). Both resolutions have their terms in
nonpositive complex degrees. This proves the higher vanishing.
Cohomology and base change give vanishing of the direct images
in degrees below three, and Leray proves (3). In particular
\(Q^v\) is unrestricted.

Apply (3) first with \(k=0\) to extend \(f,g\) uniquely to \(W\).
Indeed \(n-rt\ge d+p\) by (1). There is no common divisor off
\(D\). Any divisor would have positive dimensional fibers over
some parameter, and \(D\) is relatively ample, so that it would
meet \(D\) in at least codimension one there in the sense of
dimension at least \(d-2\). This contradicts the frame choice.
The complete intersection \(T=V(f,g)\) is therefore regular in
sequence, as are the two squares and the addition of any power
of the equation of \(D\).

## Extending the closed class to the blowup

Use the fraction of the two frames on \(D_{n-1}\), with numerator
in \(\Omega_W^2 P^{2rt}Q^{2ru}\) restricted to \(T\cap D_{n-1}\).
Its image with support forgotten is ambient by the character
hypothesis. In fact it is the pullback of the given ambient class
plus the ordinary rank twist \(r(t c_1(P)+u c_1(Q))^2/2\), up to
the sign convention of the fraction. This uses trivial determinant
and naturality of the differentiated transition matrices after
one order is lost.

Use [the extension proof](CLOSED_RESIDUE.md) with just the
one cutting equation of \(D\). For clarity the obstruction to
extending the numerator belongs to
\[
        H^1(T,\Omega_W^2 P^{2rt}Q^{2ru}(-(n-1)D)|_T),
\]
where the notation means the entire twisted bundle restricted
to \(T\). It injects into
\(H^3(W,\Omega_W^2(-(n-1)D))\) by the Koszul pair and (3), since
\((n-1)-2rt\ge d+p-2\). Its image is zero by reversing the
boundaries and using the ambient origin on \(D_{n-1}\).
This gives a global numerator. Formula (4) in the same proof
vanishes already on \(D_{n-2}\) by the cubic cancellation in
[the frame proof](FRAME_RESIDUE.md). It vanishes globally by
(3) on the squared complete intersection, now using
\[
                          (n-2)-4rt\ge d+p-3 .
\]
Finally \(H^2(W,\Omega_W^2)\) injects on restriction with ambient
forms to \(D_{n-1}\), by (3). Thus the resulting closed residue
has precisely the required ambient class, up to the stated twist
and boundary sign.

By the de Rham argument of [the closed fraction proof](CLOSED_RESIDUE.md),
its class is a linear combination of algebraic cycles on \(W\).
Remove the polar and parameter twist contributions and push
forward along the blowup. Projection formula gives the original
ambient class on the geometric generic \(Y\) in the span of
algebraic classes. Specialize by the finite-extension and
constant-rank argument of that proof. This proves the criterion.

[Check 239](receipts/239_finite_tube.json) verifies the indices
of all three resolutions, the codimension bookkeeping, the
one-degree failure at the derivative margin and the dimension
test for a lost curve. The argument gives a sufficient thickness.
The construction on [the single boxes](RECTANGULAR.md) has a
growing positive line and does not satisfy these estimates.
