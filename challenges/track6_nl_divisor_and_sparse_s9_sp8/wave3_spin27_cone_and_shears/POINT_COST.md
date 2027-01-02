# The slope order for general auxiliary pairs

The linear slope growth of [the construction on a single normal thickness](RECTANGULAR.md)
is sharp under the following restrictions, even allowing an unbounded
number of auxiliary pairs.

* On the **whole central normal thickness** start with a fixed finite
  list of general complete intersections of two very ample divisors
  from the product, as in that construction. Their summed class is
  \(C H^2-mbZ\), \(mb\ne0\). Add any number of general polar pairs
  of degrees \(a_i,a_i\) in units of \(H\), with
  \[
                       \sum_i a_i^2=w^2-C .
  \]
  Generality is joint for the given list of degrees.
* On each first-order period direction allow any motion of the
  distinct points as graphs in the normal coordinates. Require their
  K-class to come from a rank-zero determinant-trivial ambient class.

Then \(w\ge c n-C'\) for some \(c>0,C'\) independent of the list of
polar degrees. In particular in a rank-two extension
\[
               0\to H^w\to E\to I_P(-w)\to0
\]
of this type the maximal slope on the reduced testing surface grows
at least linearly with the normal thickness \(n\). The number of
points there grows at least quadratically. The construction attains
these two orders together over all period orders. This conclusion
does not apply to arbitrary rank-two bundles, or even to arbitrary
central point schemes of the same degree.

## A criterion for recovering just one velocity

Fix one smooth component \(T\), and let \(l\) satisfy both hypotheses
of [the velocity lemma](VELOCITIES.md) for \(T\) alone. We can use
the bound of [the transverse calculation](TRANSVERSE_PAIRS.md)
with just this one pair. Suppose two sections \(F,G\) of \(L^r\)
vanish on all the other components. Assume that on \(T\) they are
nonzero and have no common divisor. The conclusion for \(T\) alone
holds if
\[
                            n\ge l+2r-p+2 .                           \tag{1}
\]

Indeed multiply every ambient test form from the lemma by \(F\).
All other components drop out of the absolute differential calculation
since it uses **values on the central components**. The traces now
have degree at most \(l+r-p-1\). The linear relations and duality
of that proof give a global section \(\nu_F\) of \(N_T(r)\) agreeing
with \(F\nu\) on the box modulo \(x_j^{n-1}\), using unit weights.
Do the same for \(G\). The section \(G\nu_F-F\nu_G\) is zero on
the box and hence identically zero. To see the last implication use
the generating sections of \(\pi_*G_T(l)\) from the lemma. Their
trace pairings are polynomials of degree at most \(l+2r-p-1<n-1\),
so vanish identically. Similarly \(d\epsilon(\nu_F)=F\), using
generation of \(\pi_*\omega_T(l)\) by Kodaira vanishing and regularity.
The two quotients \(\nu_F/F,\nu_G/G\) agree and define a section
off a set of codimension at least two. On smooth \(T\) it extends
by depth of the vector bundle. This lifts the component, proving (1).

## Applying the criterion

One of the fixed pairs must fail to move in at least one period
direction by [the ample product calculation](TRANSVERSE_PAIRS.md).
Call it \(T\). The other fixed pairs have two common vanishing
equations with no common divisor, of a fixed sufficiently large
degree, by generation of their ideal after twisting. Multiply these
by equations for the polar pairs from [the two-equation lemma](TWO_EQUATIONS.md).
The resulting linear system has no fixed divisor, since this holds
separately for the two systems. Pad to units of \(L=H^v\) and take
two general members. They have degree
\[
                r\le c_0+c_1\sqrt{\sum_i a_i^2}\le c_0+c_1w
\]
for fixed constants. For an empty auxiliary list omit that factor.

The common zero set meets the independent general \(T\) in codimension
at least two there. One way to see the generality assertion with
varying equations is to work first over the function field of the
other pairs. On an open set the systems through them are kernels
of constant rank maps on sections, by the flat family argument of
the two-equation lemma. The general two sections have the specified
property by proper intersection with two general very ample divisors.
It persists on a dense open by fiber dimension and openness of the
vector bundle projection. Hence (1) fails and
\[
                         n\le l+2c_0+2c_1w-p+1 .
\]
The number of points on the reduced surface is
\(w^2\int_S H^2-mb\int_S Z\), so the lower bound follows.

## Attaining the order on this same open set

In the upper construction the \(q\) extra complete intersections
were initially chosen using products of pencil members. They may
be perturbed to independent general pairs of the **same** degrees.
The required property is the injectivity of a finite evaluation map
on \(\operatorname{Hom}(\mathcal E,\omega_{Z(n)})\), evaluating on
the finite intersections. In the product example the differential of
the product at each of those schemes is the differential of its vanishing
factor times a unit. Thus the map remains injective when the second
equations are the full products. This is an open condition in the
sections and their first base lifts, by flatness of the transverse
finite intersections and the maximal minors of the evaluation.
The lift spaces for the polar powers project onto the central section
spaces by higher vanishing. We can impose joint generality as above,
also over the algebraic field by nonemptiness of the finite open
conditions. Higher coefficients of the equations lift by the same
vanishing. The point corrections and the extension now apply unchanged.
This gives \(w=O(n)\) on the stated class of inputs.

The lower bound has two qualifications. A special pencil can violate
the two-equation estimate even with transverse members. Also the central
assumption concerns the entire thickening, not just the finite set of
points on \(S\). [Check 220](receipts/220_point_cost.json) tests both
degree losses, the number of points, and the slope order of the actual
upper construction.
