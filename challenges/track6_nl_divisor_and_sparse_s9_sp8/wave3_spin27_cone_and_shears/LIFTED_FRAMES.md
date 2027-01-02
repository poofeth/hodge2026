# Sections of a rank-five lift at a quadratic twist

Let \(X\) be the fixed central fourfold. Use its fixed very ample
polar power \(H\) as twist unit. Let \(V\) have rank five,
trivial determinant and character \(5+bZ|_X\), and normalize
slopes by \(\int_X H^4\). Let \(M\) bound its maximal slope.
Then there is a positive integer
\[
                            t=O((1+M)^2)
\]
depending only on this bound and the fixed geometry and character,
with the following property. Given any lift of the bundle on a
polarized deformation over \(K[x]/x^h\), for any \(h\) and
field extension \(K/\mathbb C\), the sections at twist \(t\)
that lift through the whole jet generate \(V_K(t)\) off
codimension at least two. No choice of the deformation of \(V\)
enters the twist estimate.

In particular for trivial determinant on the jet there are two
lifted frames sharing four columns whose determinants have
degree \(5t\) and have no common divisor on the center. This is
the condition for [the fraction calculation](FRAME_RESIDUE.md).
In this application differentiate relatively to the period jet,
so **no period order is lost**.

## Constants on a surface

Take a very general flag \(X=X_4\supset X_3\supset X_2\supset X_1\)
cut by \(H\). Write \(V_i=V|_{X_i}\), \(a=\int_X H^4\),
\(\delta=\int_X c_2(V)H^2/a\), and \(K_{X_2}\equiv\kappa H\)
on the surface. Put
\[
\begin{split}
 w&=\left\lceil\sqrt{3125M^2+124|\delta|}\right\rceil,\qquad
 q=w+\lceil\kappa\rceil+3,\\
 B&=\left\lceil 10(2q+1)(aq+1)+a|\delta|+5a\kappa^2/8\right\rceil,
       \qquad U=q+B+1 .
\end{split}
\]
The restriction bound in [the vanishing calculation](VANISHING.md)
gives spread at most \(w\) on the whole flag. Indeed the initial
spread is at most \(5M\), and each step takes a squared bound
\(R\) to \(5R+4|\delta|\), by
[Langer's one-step estimate in the proof of Theorem 4.1 prime](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n3-p10.pdf#page=3).
Apply [the two surface tail estimates](SLOPE_COST.md) with
this \(w\) for both the surface and curve. Thus \(V_2(U)\)
is generated and
\[
       C=\sum_j h^1(V_2(j))\le B(B+2q)<U^2,\qquad
       h^1(V_2(j))=0\quad(|j|\ge U).
\]

## Two sums of restriction losses

For \(i=3,4\), write \(K_i(j)=h^1(V_i(j))\), also using this
notation for the surface, and let \(u_i(j)\) be the codimension
of the image on sections for restriction to \(X_{i-1}\).
The restriction sequence gives
\[
          u_i(j)\le K_i(j-1)-K_i(j)+K_{i-1}(j).
\]
First cohomology is zero far enough to the left by duality.
Consequently
\[
     \sum_{j\le k}u_i(j)+K_i(k)
                     \ \le\ \sum_{j\le k}K_{i-1}(j).
\]
In particular \(K_3(k)\le C\) and vanishes for \(k\le-U\).
For \(k\ge0\) we get
\[
                     \sum_{j\le k}u_4(j)+K_4(k)\le C(k+U).           \tag{1}
\]

The sections on \(X_3\) at \(3U\) generate away from codimension
two. If rank dropped along a divisor it would drop on a curve
in \(X_2\). The same failure would hold there at every degree
from \(U\) to \(3U\), since sections multiply by forms nonzero
generically on the curve. Choose a quotient line at the generic
point missed by the image at \(3U\). A section on \(X_2\) in
degree \(U\) hits this line. Its products in degree \(j\) give at
least \(j-U+1\) independent images using two linear forms with
nonconstant ratio. Therefore the sum of the \(u_3(j)\) would be
at least \(\binom{2U+2}2>C\), a contradiction.

Apply the same argument on \(X_4\) at twist \(7U\).
Any lost divisor would meet \(X_3\) in a surface where
\(V_3(3U)\) is generated at the generic point. Use three
linear forms giving a finite projection of that surface.
The sum of \(u_4(j)\) from \(3U\) to \(7U\) would be at least
\[
                            \binom{4U+3}3>8U^3 ,
\]
contrary to (1). Thus \(V(7U)\) generates off codimension two.
The dimension arguments also exclude generic failure on the
whole variety, by restricting to any divisor.

## Cost of all the period orders at once

Set \(t=12U\). Compute cohomology over \(K[x]/x^h\) by a
perfect complex and cancel all unit entries of its differential.
The free modules left in degrees zero and one have ranks
\(h^0(V(t))\) and \(K_4(t)\) by reduction to the center. There
is no earlier term. The first differential admits Smith form
over the principal ideal ring. At most \(K_4(t)\) columns of
the central space can therefore fail to have lifts to the kernel
over the whole ring. This holds even if every nonzero diagonal
power vanishes on the center. A corresponding bound with several
independent parameters would be false for general matrices.

If the liftable subspace failed to generate at a divisor, take
a missed generic line there. A section of \(V(7U)\) hits it.
With four linear forms defining a finite projection of the
divisor we get at least
\[
                   \binom{5U+3}3>13U^3>C(t+U)
\]
independent images, contrary to (1). This proves the claim.
The estimates are invariant under extension of the central field.

[Check 243](receipts/243_lifted_frames.json) checks the three
dimension margins, the sums over both restrictions and the
Smith calculation. It includes a two-variable one-row example
losing two independent central columns.
