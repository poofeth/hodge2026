# A quadratic test for losing a positive line

This test works on a smooth projective surface \(S\) with ample
line \(H\). It applies to the joint neighborhoods in
[the surface criterion](SURFACE_TUBE.md), including the period
variables. Write \(N_h\) for the neighborhood modulo the \(h\)-th
power of the ideal of the central \(S\), so \(N_1=S\).
Assume that this ideal has associated graded algebra the polynomial
algebra on
\[
                      \mathcal O_S^u\oplus (H^{-v})^p,\qquad v>0.
\]
Allow \(u=0\) or \(p=0\). Suppose flat twists on \(S\) lift across
successive neighborhoods and that arbitrary first corrections of
them in the \(u\) trivial directions can be so lifted. These conditions
hold for the product and fourfold here. The seven period parameters
and the \(p\) equations of the surface give the indicated conormal.
The flat lines come from the abelian variety, by weak Lefschetz and
the exponential sequence. Its relative dual is smooth, allowing
arbitrary higher coefficients in local formal coordinates. The
assertion also holds with a single external parameter on a fixed
surface. In all these cases \(H\) is given on the total space.

Suppose \(E\) is a rank-two bundle on \(N_h\), whose restriction
\(E_0\) to \(S\) has a line map
\[
          A\longrightarrow E_0,\qquad
          A=H^w\otimes P_0,\quad M=\det E_0\otimes A^{-2}.
\]
Here \(P_0\) is flat, \(\det E_0\) is flat, and \(w>0\).
The associated section \(s\) of \(F=E_0\otimes A^{-1}\) has a
finite **reduced** zero scheme \(P\). Suppose
\[
         H^0(S,\omega_S M^{-1})\longrightarrow
                     H^0(P,\omega_S M^{-1}|_P)
                                  \quad\text{is onto}.                \tag{1}
\]
We require also that the same holds after twisting by \(H^{2jv}\)
for \(j\ge0\). This follows from (1) if \(H^{2v}\) is generated,
by multiplying by a section nonzero on all of \(P\).

Then this specific line map survives on \(N_{\lceil h/2\rceil}\),
up to varying its flat part. No lift of a presentation of \(E_0\)
is required. With an actual formal family the line survives to
**all orders compatibly**. In particular an actual deformation over
a smooth pointed curve cannot lower its maximal slope on nearby
fibers. The positive line is the unique maximal saturated line,
since the quotient is the ideal of points tensored with a negative
line. In a family over a curve the formal line and map algebraize
over the completed local ring by proper existence, giving the
generic lower bound there. The bound descends by field extension,
or by the relative Quot scheme. Upper semicontinuity gives equality
near the given point.

## Two computations with local sections

We write line factors multiplicatively and use Cech cochains on
an affine cover. First consider any \(a\in H^1(F)\). In the sequence
\[
                 0\to\mathcal O_S\xrightarrow{s}F
                      \xrightarrow{s\wedge} I_P M\to0
\]
the image of \(a\) is represented by a section
\(\lambda\in H^0(P,M|_P)\), since \(H^0(M)=H^1(M)=0\) by
negativity and duality with Kodaira vanishing. In local frames
choose \(g_i\) in \(M\) with \(g_j-g_i=s\wedge a_{ij}\).
Their restrictions to the zero scheme give \(\lambda\).

Now the composite boundary of
\[
       0\to M\xrightarrow{s}F M\xrightarrow{s\wedge}
                                  M^2\to M^2|_P\to0
\]
sends \(\lambda^2\) to \(-[a\wedge a]\in H^2(M)\).
Indeed lift \(\lambda^2\) by \(g_i^2\) and lift the differences
by \((g_i+g_j)a_{ij}\). Their boundary on a triple is
\[
       -(s\wedge a_{jk})a_{ij}+(s\wedge a_{ij})a_{jk}
                          =-(a_{ij}\wedge a_{jk})s .
\]
The composite boundary is injective by (1). Under duality its
dual is restriction of \(\omega_S M^{-1}\), by the dual Koszul
resolution. In detail \(\omega_P=(\omega_S M)|_P\) and the
dual of \(M^2|_P\) for the finite trace is \(\omega_S M^{-1}|_P\).
Dualizing the two-step complex puts the map from the dual of
its leftmost line at the last position, giving precisely this
restriction. Thus if the square vanishes, \(\lambda^2=0\), hence
\(\lambda=0\) by reducedness. The class \(a\) then comes from
\(H^1(\mathcal O_S)\).

The same computation applies to a polynomial of such classes of
homogeneous degree \(k\) in the conormal directions, with the
appropriate line twists on each coefficient. A coefficient with
\(j\) normal factors among the last \(p\) has the extra twist
\(H^{-jv}\). At degree \(2k\) in the square the extra twist may
have an odd number of normal factors. It suffices to look at the
square of a single coefficient of \(\lambda\), chosen with largest
nonzero exponent in lexicographic order. No other surviving product
contributes at that doubled exponent. The boundary is injective there
by the condition with \(2jv\), as needed. This avoids assuming
surjectivity at intermediate exponents.

## Why the square vanishes

Suppose the line map has been lifted modulo the \(k\)-th power of
the ideal for \(k\ge1\), with the source obtained by changing the
flat part only, and \(2k<h\). Extend the source line, and work in
\(E\) twisted by its inverse. Lift the section arbitrarily on each
affine through degree \(2k\), obtaining \(s_i\). Their differences
give at degree \(k\) a class \(a\) as above. It is the actual
obstruction to extending this section one order further with that
choice of line.

Consider \(B_{ij}=s_i\wedge s_j\) in the determinant. It starts in
degree \(k\). Its Cech boundary is
\[
                 (s_j-s_i)\wedge(s_k-s_j),
\]
where the last index here is a chart index. It therefore vanishes
below degree \(2k\). Modulo the \(2k\)-th ideal power, the cochain
\(B\) is a boundary in the determinant times the \(k\)-th ideal
power. Indeed all its graded pieces are sums of \(M H^{-jv}\)
with vanishing first cohomology. Lift any such local primitives
one degree further and subtract their boundary. We have made \(B\)
start in degree \(2k\) without changing its boundary. That boundary
in degree \(2k\) represents \(a\wedge a\), so its class is zero.

By the first computation \(a\) comes from first cohomology of the
conormal polynomials of degree \(k\) via multiplication by \(s\).
Only pure period terms can contribute, since \(H^1(H^{-jv})=0\)
for \(j>0\). Change the degree \(k\) coefficients of the flat
twist to remove precisely those classes. This kills the obstruction
without changing any smaller jet. Induction proves the result. The
proof also works for \(w\) in units of a smaller ample generator
when the indicated twists are lines and the same vanishings hold.

A first-order test alone would miss the quadratic restriction.
At finite order the proof does not detect a failure in degree
\(k\) when \(2k\ge h\). A nonreduced zero or a missing evaluation
condition can also defeat the implication from the square.

[Check 234](receipts/234_section_square.json) verifies the two
identities on 2,187 triples, the doubled coefficient argument in
both conormal dimensions, and the loss of jet order. It tests a
wrong sign, an undetected nilpotent and a missed evaluation.
