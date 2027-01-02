# A quadratic nef twist in projective three-space

Let \(G\) be any vector bundle of rank \(r\) on complex projective three-space. Suppose that on a general plane its ordinary slopes are bounded in absolute value by \(U\ge1\), and that \(\operatorname{ch}_2(G)\cdot H\ge-U^2\), with \(H\) the hyperplane class. There is a constant \(C_r\) depending only on the rank such that
\[
 \boxed{\qquad G(m),\ G^\vee(m)\text{ are nef for }
                                   m\ge C_r U^2.\qquad}                \tag{1}
\]
In particular all higher cohomology of \(G(j)\) and of \(G^\vee(j)\) vanishes for \(j>C'_r U^2\). We prove the estimates also for bundles that are unstable. The slope bound and second-character bound must both be retained.

It suffices for (1) to show that for **every** integral curve \(C\) of degree \(d\) the normalized pullback to its smooth model has all ordinary slopes bounded by \(C_r U^2 d\) in absolute value. Indeed on a finite cover of smooth curves the slope bounds multiply by the degree in characteristic zero. This follows by taking a Galois closure and descending the maximal destabilizer as in [the cover argument](FRACTIONAL_CURVE.md). A curve in the projective bundle either lies over a point or gives a line quotient after such a cover. The tautological line therefore has nonnegative degree on every curve after the twist.

## An estimate using a surface containing the curve

Take an integral surface \(\Sigma\) of degree \(k\) containing \(C\), smooth at its generic point. Here that means smooth at the generic point of \(C\). Let \(S\) be the minimal resolution of the normalization of \(\Sigma\), and \(C_0\) the strict transform. On \(S\) the pullback \(H\) has \(H^2=k\), \(H\cdot C_0=d\). We have
\[
                          K_S\cdot C_0\le (k-4)d.                     \tag{2}
\]

For completeness, adjunction gives \(\omega_\Sigma=\mathcal O_\Sigma(k-4)\). On the normalization the canonical divisor is the pullback of this one minus an effective divisor over the nonnormal locus. Indeed finite duality identifies the normalized dualizing sheaf, after pushforward, with \(\operatorname{Hom}(\nu_*\mathcal O_{\Sigma^\nu},\omega_\Sigma)\). In codimension one the Hom into \(\mathcal O_\Sigma\) is the conductor ideal, by multiplication in the common function field. See also [the conductor calculation](https://math.umd.edu/~dbejleri/teaching/math290fa20/math290_lecture24.pdf#page=9). On \(S\) the difference of \(K_S\) from the pullback of \((k-4)H\) is thus a negative effective part off the exceptional curves, plus a divisor supported on them. Every exceptional component \(E\) satisfies \(K_S\cdot E\ge0\) by adjunction, negative self-intersection and absence of exceptional smooth rational curves of square \(-1\). The exceptional part of the difference therefore has nonnegative intersections with every exceptional component. It has no positive coefficient, since pairing with its positive part would otherwise be strictly negative by negative definiteness, with off-diagonal intersections nonnegative. For this last argument Hodge index against the nef and big \(H\) suffices, since a nonzero effective positive part is not numerically trivial. The resulting negative effective difference contains no \(C_0\) in its support, proving (2).

Suppose the pullback of \(G\) to \(S\) has slopes for \(H\), divided by \(k\), of absolute value at most \(M\). Its integrated second character is at least \(-kU^2\). By [the fractional curve inequality](FRACTIONAL_CURVE.md) the absolute slopes on \(\bar C\) are bounded for every \(n\ge1\) by
\[
        n k(U^2+r M^2)+
                 \frac{(r+1/2)d^2/k+kd+2}{n}.                         \tag{3}
\]
It suffices to bound \(M\) on **one** smooth integral member of the pulled-back plane system, dividing the ordinary curve slopes by \(k\). A saturated subsheaf of a bundle on the smooth surface is locally free. Its restriction to this curve is still injective because its quotient on the surface is torsion-free and the curve is Cartier. This bounds the maximum, and use the dual for the minimum.

## Curves of degree at most U squared

Use \(k=8r^2 d+3\) and choose a general surface of that degree through \(C\). The ideal of \(C\) has regularity at most \(d+1\) by [Gruson, Lazarsfeld and Peskine, Theorem 1.1](https://commack.math.stonybrook.edu/robert.lazarsfeld/Reprints/Gruson.Laz.Peskine.Castelnouvu.Bound.pdf#page=4) in its linear span, or the plane equation and line cases. In particular the system is generated away from \(C\) and generates the ideal at its smooth points. It has general member smooth away from \(C\) by Bertini. On the smooth curve the two conormal entries impose two independent conditions at a point for singularity. A general surface therefore has singularities only at finitely many possible points of \(C\), and is integral and normal. A reducible or multiple hypersurface would be singular in positive dimension.

Take first a general plane \(\Pi\) meeting \(C\) transversely at \(d\) distinct smooth points, avoiding singularities of \(C\), with the stated bounds on \(G|_\Pi\). The exact plane restriction of the ideal has kernel \(\mathcal I_C(k-1)\), with vanishing first cohomology by that same regularity. Thus the curve on the plane is a general member of the **complete** system through those points. We can choose the surface to meet also the very general choices of [the prescribed-points estimate](PLANE_POINTS.md). This smooth curve avoids the singularities of the surface. Its bound gives \(M\le10r^2 U\). In (3) take \(n=1\). Since \(d\le U^2\) and \(d\le k\le(8r^2+3)d\), the result is \(O_r(U^2d)\).

## Larger curves

For \(d>U^2\) take a surface of smallest degree containing \(C\). It is integral by minimality. At least one partial derivative of a defining polynomial is nonzero, and that partial cannot vanish on all of \(C\), again by minimality. Thus the required generic smoothness holds. Also
\[
                            k\le4\sqrt d .
\]
Indeed in degree \(j=\lceil 3\sqrt d\rceil\) the ambient dimension \(\binom{j+3}3\) exceeds \(jd+1\), an upper bound for the section dimension on the integral curve by pullback to the normalization.

Take a general plane. Its pullback to \(S\) is a smooth integral curve by Bertini for the base-point-free system with two-dimensional image. It is birational to the plane section and hence is its smooth model. In this case the plane section can be singular and need not be general in its degree. Apply (4) of [the curve estimate](FRACTIONAL_CURVE.md) on the plane and divide by \(k\). This gives
\[
                           M\le (2r+4)(U+U^2/k).
\]
Set \(a=k+U^2/k\) and \(n=\lceil d/a\rceil\). The first summand of (3) is at most \(O_r(U^2)(d+a)\). We have \(a\le5d\). For the second summand use \(k^2\le16d\) and \(1/n\le a/d\). It is at most
\[
                           O_r(d)\,(1+U^2/k^2)\le O_r(U^2d).
\]
This proves (1). One may use \(C_r=10000(r+1)^7\) in both cases, by the displayed estimates. The two choices of surface avoid multiplying the \(M^2\) error by a large degree while also controlling adjunction.

## Positive twists

For \(m=\lceil C_r U^2\rceil+1\), \(D=G(m)\) is ample, since its tautological line is the nef tautological line one step earlier plus the pullback of an ample line, and it is relatively ample. Concretely on any subvariety of the projective bundle the term in the top power with base exponent equal to the dimension of its image has positive intersection, by ampleness on the fiber and on the base. All other terms are nonnegative. For the quotient convention the canonical line on the projective bundle is
\[
      K_{\mathbb P(D)}=\mathcal O(-r)\otimes
                  \pi^*(K_{\mathbb P^3}\otimes\det D).
\]
Apply [Kodaira vanishing](https://math.uchicago.edu/~amathew/kodaira.pdf) after tensoring by the ample \(\mathcal O(r+1)\) and any further nonnegative base twist, and push down. This gives
\[
             H^i(\mathbb P^3,G(j))=0\quad
                (i>0,\ j\ge (r+1)m+\deg G-4).
\]
Here \(|\deg G|\le rU\) by the plane assumption. The dual calculation proves the asserted common order.

[Check 288](receipts/288_three_space_nef.json) tests the two cut degrees, the shift of canonical class, the weighted choice of \(n\), the conductor sign and the constants. The [return to the fourfold](QUADRATIC_WINDOW.md) gives its consequence for monads.
