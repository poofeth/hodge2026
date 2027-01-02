# A larger range of excluded outer twists

Take an ambient monad \(P=[A\to E\to C]\) with arrows
\(\alpha,\beta\) in the setting of [the outer term test](END_TERMS.md).
After common covers use its upper exponent bounds \(d\) for
\(E,E^\vee\) and \(a\) for \(A,C^\vee\). Assume
\[
                  0\le d<1,\qquad a\le d,\qquad a+d<1 .
\]
Then a necessary condition for the monad is that, in one orientation
\(P\) or \(P^\vee\), there is an actual **nonzero** cross component
\[
        T\in H^0(B,A\otimes C\otimes L^{-1}),\qquad c_1(L)=\theta ,
\]
using the terms in that orientation. It participates in the
cycle equation \(R\beta^t=\pm\alpha T\), where
\(R\in H^0(B,\Lambda^2 E\otimes L^{-1})\). A section of the
cross bundle alone need not work.

In particular for a further upper bound \(c\) on \(A^\vee,C\),
the condition \(a+c<1\) excludes the monad. This replaces
\(a+3d<2\) in [the earlier plane test](ELLIPTIC_PAIR.md) by
\(a+d<1\). For instance \(a=c=0,\ d=9/10\) now fails as well.
No upper bound on the ranks is needed.

## A determinant with a matrix lower bound

Let \(G\) be the rank-five cohomology bundle on the open part of
the product where the monad is exact outside degree zero. Its
complement has codimension at least five. For a rank \(j\)
subsheaf on this open set, suppose its determinant matrix is at
least \(b I\) in the Hermitian order. Then
\[
                            b\le \min(j,5-j)d .                       \tag{1}
\]
For \(j=5\) this follows from the zero first class. Otherwise take
the determinant or its complementary exterior section of the dual
bundle. The latter changes the determinant only by a flat line.
For \(e=\min(j,5-j)\) the section extends to degree-zero
hypercohomology of the ambient exterior power, by the depth
calculation of [the two-half test](HALVES.md). If \(b>ed\),
twisting by the inverse determinant makes the controlled terms
strictly negative in every direction on the common cover. The
line cohomology in the coresolutions then starts in degree 16.
At \(e=2\) only the uncontrolled term \(A\otimes C\) in degree
zero can contribute. Its outgoing component to \(E\otimes C\)
is injective on sections by generic injectivity of \(\alpha\).
This proves (1), also in the dual orientation. The argument uses
a lower matrix bound and does not assert a bound just from the
average of the eigenvalues.

## The support of the lifted bivector

By [the outer term argument](END_TERMS.md) we have \(d\ge1/2\)
and a nonzero ambient exterior section of degree two in one
orientation, twisted by \(L^{-1}\) with \(c_1(L)=\theta\). The
terms of negative complex degree in that exterior complex have
upper bounds \(2a-1,a+d-1<0\) after twisting. Hence an ordinary
degree-zero cocycle \((R,T)\) exists as claimed. The displayed
cycle equation is its component in \(E\otimes C\). On the
bundle locus the resulting exterior section is nonzero generically.
This follows by the local cohomology estimate used for (1).

Suppose \(T=0\). Then \(R\) is supported in \(\ker\beta\).
Let its generic skew rank be \(2k\) and let \(W\subset E\) be
the saturated image of the contraction map, so \(W\subset\ker\beta\).
Its determinant is at least \(k I\) since \(R^k\) gives a
nonzero map \(L^k\to\det W\). All determinant statements can be
read off the complement of codimension two and extended into
lines. Put \(s=\operatorname{rk}(W\cap\alpha A)\) and \(j=2k-s\).
The projected bivector on \(G\) is nonzero, so \(2\le j\le5\).
The determinant of the intersection is at most \(sa I\).
Indeed the initial injections of the coresolutions give this by
taking exterior powers on a cover. The same bound passes through
extensions by intersecting and projecting, and to summands.
An effective divisor on an abelian variety has nonnegative
Hermitian matrix by translation. Thus the image subsheaf on \(G\)
has determinant at least \((k-sa) I\).

Using (1) gives the numerical inequality
\[
                      k\le(2k-j)a+\min(j,5-j)d .                       \tag{2}
\]
For \(k\ge2\) the right side increases when \(a\) is replaced by
\(1-d\) if \(s>0\). At that endpoint the result is affine in \(d\).
At \(d=1/2\) it is at most \(k\), and at \(d=1\) at most two.
If \(s=0\) and \(k\ge2\), necessarily \(j=4\) and the original
right side is \(d<1\). Thus (2) forces \(k=1\).

The rank-two support in \(E\) contradicts the elliptic surface
argument in [the plane proof](ELLIPTIC_PAIR.md). Precisely, on
the general translated product of two coordinate elliptic curves
the bivector gives a plane of determinant the product polarization
up to flat twist, stable on both general types of fiber. The
bound \(d<1\) forces its second Chern number to be one whereas
stability on both fibers excludes one. These steps use only the
middle term bound once the plane is present. This proves the
necessity of a nonzero \(T\).

[Check 232](receipts/232_support_plane.json) evaluates both endpoints
and a local example where \(\beta\alpha=0\), \(T\ne0\) makes the
lifted skew rank four and the projected rank is only two. Thus
dropping the cross term in the remaining case would be an error.
