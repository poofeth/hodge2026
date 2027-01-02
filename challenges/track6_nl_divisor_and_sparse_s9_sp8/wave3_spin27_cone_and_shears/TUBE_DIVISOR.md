# A sharp test for a line quotient on a polar divisor in rank two

Take \(S,H,E,V,F,u_i,l,w,T\) as in [the rank-two formula](RANK_TWO_TUBE.md).
Work on the central surface and measure slopes in units of \(H\), dividing
degrees by \(H^2\). The factor \(a\) in that formula is taken sufficiently
large **after** \(V\) is fixed at each order. The following lower bounds
use only explicit vanishings listed below.

Let \(C\) be any effective Cartier divisor of class \(pH\), \(p>0\), and
let \(P\) be a flat line on \(S\). Given a surjection
\[
                    E|_S\longrightarrow i_* (P(b)|_C),
\]
put \(G\) equal to the kernel. We allow rational \(p,b\) in units of
\(H=e\theta\), with \(ep, eb\) integral, using powers of the fixed polar
line for the twists. A flat factor in the equation of \(C\) is allowed
as well. Use the normalization adding \(p/2\) to both slopes. When
the half twist is integral this is \(G(p/2)\).

**No choice of these quotients can give a bounded normalized bundle as
\(a\to\infty\)**. In particular the test applies to maps over the joined
base after restriction to \(S\) when the divisor cuts \(S\) properly
and the central quotient line restricts as above. The equation of the
divisor may be nonreduced.

## The forced exponent

From the Cartier sequence, the change of the second character on \(S\)
after normalization, in units of \(H^2\), is
\[
                          p(p/4-b).                                   \tag{1}
\]
The line \(H^w(-C)\) remains in \(G\), so the normalized maximum is
at least \(w-p/2\). Thus \(p\) must go to infinity for boundedness.
With bounded change in (1) the fixed exponent lattice forces
\(p=4b\) eventually. If equality of the second characters is required
this holds from the start.

For \(p=4b\) there are two stronger lower bounds:
\[
    \mu_{\max}(G)+2b\ \ge\
             \begin{cases}
                  w+2b& b<w,\\
                  b& b\ge w .
             \end{cases}                                             \tag{2}
\]
In the first case the map from \(H^w\) to \(P(b)|_C\) is zero. Indeed
use the restriction sequence for \(P(b-w)\) with both exponents
negative and Kodaira vanishing by duality for the first cohomology
of the kernel. Hence \(H^w\) itself remains.

## All maps lift in the second case

For \(b\ge w\) the restriction of the map to \(C\) comes from a map
\(E|_S\to P(b)\) on \(S\). The required vanishing is
\[
                         H^1(S,E^\vee(-3b)\otimes P')=0,               \tag{3}
\]
where \(P'\) incorporates the flat factor of the divisor. Dualize the
resolution (2) in [the rank-two formula](RANK_TWO_TUBE.md) on \(S\).
After twisting, its target consists of lines of exponents
\(u_i+l+w-3b\le u_i+l-2w<0\). In fact for \(m=\max u_i\),
\[
                4w^2-(l+m)^2=(l-m)^2+2(\sum_i u_i^2-m^2)>0.
\]
The middle terms are a negative line and \(V^\vee(l+w-3b)\), up to
the flat factor. It suffices that
\[
        H^1(S,V^\vee(-j)\otimes P')=0
                     \qquad(j\ge 2w-l,\ P'\text{ flat}).              \tag{4}
\]
For the two lists \(2w-l=3a,9a\), respectively. One can ensure (4)
at each level by duality and uniform Serre vanishing on the proper
variety of flat twists. These conditions prove (3).

By rank two and trivial determinant the lifted nonzero map gives a
nonzero map from \(P^{-1}(-b)\) into \(E|_S\) with composite zero,
using the alternating pairing. Its image lies in \(G\), proving (2).
This last step does not require the lifted map to be onto away from \(C\).

For a smooth central ample divisor on the original fourfold or product
with a **global** quotient line lifting in all tangent directions, the
polar restriction condition follows from weak Lefschetz for divisors
and the same first-order argument as in [the degree test](DEGREE.md).
In more detail the degree-two cohomology is identified with that of
the original product, compatibly with the infinitesimal Hodge
filtrations by restriction. The seven lowerings annihilate the first
class of the line, so it is a multiple of the primitive polarization.
The difference is flat. This consequence need not apply to a line
given only near the test curve in the divisor.

## A restriction even for arbitrary lines on the curve

Suppose instead the quotient is an arbitrary line on \(C\) and
\(W=G(p/2)\) exists and is bounded. The original line gives
\(p\ge2w-O(1)\). Compose the inclusion \(W(-p/2)\to E|_S\) with the
projection to \(I_T(-w)\). This is nonzero by generic ranks, giving
\[
           0\ne H^0(S,W^\vee\otimes I_T(p/2-w)).
\]
For any fixed bound on \(W\) this forces
\[
                         p\ \ge\ 2(w+l)-O_V(1).                       \tag{5}
\]
Here the dependence on the input can be made negligible by taking
\(a\) sufficiently large at each level. Indeed use
\[
               0\to\bigoplus H^{-u_i-l}\to V(-l)\to I_T\to0
\]
on \(S\). Line exponents below a uniform negative threshold give
zero first cohomology after tensoring by \(W^\vee\), and the sections
of \(W^\vee\otimes V(j)\) vanish for \(j<-\mu_{\max}(V)-O(1)\)
by the slope test. Thus one can take the error in (5) to be
\(2\max(0,\mu_{\max}(V|_S))+O(1)\), with the constant depending on
the bounded output family. The same holds with flat twists. For
\(a\) dominating the input slopes this gives lower limits \(18a\)
and \(66a\), up to \(o(a)\), compared with \(4w=16a,56a\).
This last test leaves large degrees with nonpolar quotients open.

[Check 207](receipts/207_tube_divisor.json) tests the normalized class,
polar lattice, forced lower bounds and the two different thresholds.
