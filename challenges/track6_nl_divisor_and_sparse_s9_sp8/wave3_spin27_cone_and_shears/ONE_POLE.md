# One equation on a surface neighborhood

One section suffices for a test that formerly used
[two equations](CLOSED_RESIDUE.md). There is no smoothness,
reducedness or proper intersection condition on its divisor.
The section may vanish identically on the **reduced** testing
surface. The class must be followed through the de Rham complex,
since allowing a pole in the sheaf of two-forms alone loses
the required information.

Let \(Y/R\) be the smooth projective fourfold or sixteenfold
over a characteristic-zero field or a local Artin period jet.
Use relative differentials and powers of a fixed sufficiently
high very ample polar line \(L\), in parentheses. We require
\[
      H^i(Y,\Omega_Y^j(-l))=0\qquad
                 (i<d=\dim(Y/R),\ l\ge1,\ 0\le j\le d).
\]
Serre vanishing and duality on the center, then the base
filtration, give this. Let \(p=d-2\) sections \(s_i\) cut the
smooth relative surface. Write \(Z_k\) for either the scheme
of their \(k\)-th powers or the \(k\)-th ideal power of the
surface. Use the same convention throughout one application.
Use the empty scheme for \(k\le0\).

Suppose \(f\in H^0(Y,L^m)\) is nonzero on the central variety,
where \(m>0\). Set
\[
                       n\ \ge\ 3m+4.                                 \tag{1}
\]
There is a test for a class \(z\in H^2(Y,\Omega_Y^2)\).
For example suppose its restriction with ambient forms to
\(Z_{n-1}\) is the sum of the codimension-two residues of finite
relative local complete intersections on \(Z_n\), with any
rational weights. Require \(f\) to vanish on these schemes on
the **whole** \(Z_n\). Then \(z\) has a lift to
\(F^2H^4_{\rm dR}(Y/R)\) whose restriction to \(Y\setminus V(f)\)
is zero. We prove a more precise statement that uses finite
equations even on jets. [A single frame](FRAME_POLE.md) gives
another input to exactly the same test. The [return argument](SUPPORTED_PERIODS.md)
explains how to use the conclusion on a family.

## The complexes and the two restriction maps

Use the complexes starting in degree two
\[
    A^j=\Omega_Y^j,\qquad
    B^j=\Omega_Y^j((j-1)m),\qquad 2\le j\le d .
\]
The first differential is exterior differentiation. Read a local
section of the second as a numerator over \(f^{j-1}\), so its
differential in numerator notation is
\[
              D_j(\omega)=f\,d\omega-(j-1)df\wedge\omega .
\]
It is independent of the frame for \(L\). The map \(A\to B\)
in degree \(j\) multiplies by \(f^{j-1}\). The numerator
description also works if the restriction of \(f\) is a zero
divisor. In particular it uses no division on a thickening.

Put \(k_j=n+1-j\). Form quotient complexes \(A_n,B_n\) by
restricting term \(j\) to \(Z_{k_j}\), keeping **ambient**
forms. These maps respect the differentials since differentiation
lowers the order by at most one. The complexes are complexes
of sheaves of \(R\)-modules, with coherent terms. Denote their
respective restriction kernels by \(J_A,J_B\).

Here are the needed vanishings:
\[
   H^i(Y,J_A^j)=H^i(Y,J_B^j)=0
                \quad(j=2,3,4,\ i\le2).                              \tag{2}
\]
For the separate powers, the resolution of the ideal has length
\(p-1\) and exponents at most \(-k_j\) by Koszul. For the ideal
power the same bounds hold. One proof uses induction on \(p,k\)
for \(I=(s_1,\ldots,s_p)\). Writing \(I'=(s_1,\ldots,s_{p-1})\),
\[
              I^k=I'^k+s_pI^{k-1},\qquad
              I'^k\cap s_pI^{k-1}=s_p I'^k .
\]
Indeed \(s_p\) is regular modulo \(I'^k\) by the free symmetric
layers of a regular sequence. The identities also hold where
an earlier section is a unit. In the resulting exact sequence
for \(I^k\), the two middle summands are \(I'^k\) and
\(I^{k-1}(-1)\), and the kernel is \(I'^k(-1)\). Induction
gives (2) directly by the cohomology sequence. More explicitly,
for \(a\) sections the vanishings hold in degrees \(<d-a+1\)
after tensoring \(I^k\) by \(\Omega^j(l)\) with \(l<k\).
Use \(I^0=\mathcal O\) and the one-section case to start.
Here \(k_j>(j-1)m\) for every indicated \(j\) by (1).

It follows that restriction is injective on degree-four
hypercohomology for **both** complexes. Indeed all entries of
total degree four of the kernels vanish. Moreover a class
\(c\in\mathbb H^4(A_n)\) lifts uniquely if its projection to
\(H^2(Z_{n-1},\Omega_Y^2|_{Z_{n-1}})\) comes from \(z\).
Its lifting obstruction in \(\mathbb H^5(J_A)\) injects into
\(H^3(Y,J_A^2)\). To see this discard term two and use (2)
on terms three and four. In degree five one needs also
\(H^0(Y,J_A^5)=0\) if \(d\ge5\), since \(k_5=n-4>0\).
The projected obstruction vanishes by the assumed extension
of the two-form class. The projection of the lift is exactly
\(z\) by (2).

Consequently the two conditions
\[
  c\ \text{projects to the restriction of }z,\qquad
                 c\longmapsto0\ \text{in }\mathbb H^4(B_n)             \tag{3}
\]
give a class in \(\mathbb H^4(A)\) mapping to zero in
\(\mathbb H^4(B)\). On the complement of the divisor the map
of complexes is an isomorphism. This proves the support assertion
and gives the finite pole bound. Only the lift in the filtered
complex and its projection are needed over the Artin base.

## Input from points

On \(Z_n\) use a finite local complete intersection with local
regular equations \(u,v\) as in [the point formula](POINT_TRACES.md).
Its two-form residue on \(Z_{n-1}\) with ambient forms is
\[
                          [du\wedge dv/(u,v)] .
\]
The equations still form a regular sequence on the smaller
neighborhoods when they cut a finite set on the central surface.
This follows by the conormal filtration with locally free layers
and the same regularity on the surface. The numerator uses one
normal order. Its differential is zero in local cohomology on the
next neighborhood by differentiating the fraction. The rule
for changing local equations is the Koszul determinant rule.
These assertions apply also to finite schemes with multiple points.

For detail take local cohomology with support in the finite set,
on the central surface underlying these Artin neighborhoods.
For each nonzero term of \(A_n,B_n\) it is concentrated in degree
two. The lower groups vanish by depth and the higher ones by the
two equations. The associated local cohomology sheaves have no
higher cohomology since the support is finite. Thus in degree
four the hypercohomology **with support** is exactly the kernel
of the first differential on degree-two local cohomology.
The closed residue gives such a class for \(A_n\). Multiplication
by \(f\) kills this local cohomology class since \(f\in(u,v)\)
on the box. Its entire degree-four image with support in \(B_n\)
is therefore zero. Add the contributions and forget the supports
to get (3). Disjointness is unnecessary.

In particular the projection hypothesis holds when a rank-zero
determinant-trivial ambient K-class restricts to the indicated
sum of point complexes, by the two-symbol calculation
[in the earlier proof](POINT_TRACES.md). With the common sign
fixed on a product of two divisors, the two-form class on a smooth
central variety is the second character. For example the
degree-two descent map on a smooth variety is the usual cycle
map on this graded piece by the Gersten resolution and the two
boundaries of the local parameters at generic points. Equivalently
one can pull a difference of bundles back to their flag bundles,
use the line products there and apply injectivity on Hodge cohomology.
Only the central value of the ambient two-form is used in the
return argument.

[Check 246](receipts/246_one_pole.json) verifies the pole powers,
the derivative and signs, both ideal filtrations, the restriction
ranges and the local annihilation including nonreduced intersections.
It tests failure with a simple pole in every degree, a missed
nilpotent equation and the first unprotected order.
