# Equations for a closed fraction on the fourfold

Use the seven-dimensional [algebraic period chart](SPIN_CHART.md).
Allow the twelve cutting equations to vary algebraically and
restrict to the open set of smooth fourfolds \(X\). Include the
lines and their flat parts as parameters if needed. This is a
fixed finite type family. Choose a sufficiently high fixed very
ample polar power \(H\) as unit. All twists here are by \(H\).
Choose five sections \(x_0,\ldots,x_4\) of \(H\) without common
zeros, also as parameters. They give a finite projection
\(X\to\mathbb P^4\). Indeed the ample pullback of \(\mathcal O(1)\)
excludes positive dimensional fibers, and the map is proper.

For each sufficiently large \(m\) we describe an affine polynomial
system over \(\mathbb C\), on one of a **fixed finite list** of
charts, with the following size bounds.
\[
           \#\text{variables},\ \#\text{equations}\le C(m+1)^4,\qquad
           \text{total degree of each equation}\le D .                \tag{1}
\]
The constants are independent of \(m\). Include the parameter
space coordinates and base equations in the count. On an open
set of solutions it gives two sections \(f,g\) of degree \(m\)
and a closed local cohomology fraction with these denominators
as in [the closed residue proof](CLOSED_RESIDUE.md). Its
ordinary image in \(H^2(X,\Omega_X^2)\) varies as a regular
section of the pulled-back Hodge bundle.

Conversely a pair meeting properly and such a fraction are
represented on this system, also over a local Artin base, if
each \(x_i\) avoids the associated generic points of the central
intersection. One can choose the five sections after the pair.
All differential forms are relative to the base. The count (1)
concerns the degree in the **unknown scalar coefficients**, not
the twist degrees on \(X\).

## A finite cochain formula

Write \(E=\Omega_X^2,\ G=\Omega_X^3\). Fix one high integer \(s\)
so higher cohomology of all the fixed ambient sheaves used below
vanishes in all twists at least \(s\), uniformly on the base.
For \(k\ge0\) compute \(H^*(X,E(k))\) by the complex
\[
       C^j(k)=\bigoplus_{|I|=j+1} H^0(X,E(k+(j+1)s)),
           \qquad 0\le j\le4 .
\]
Its differential \(\partial\) is the alternating sum multiplying
by \(x_i^s\) on insertion of the index \(i\).
This is the exact sheaf Koszul resolution by acyclic terms
after removing its initial \(E(k)\). It can also be read as
Cech numerators with denominator \(\prod_{i\in I}x_i^s\).
The description holds after base change.

Use variables
\[
       c\in C^2(0),\qquad u,v\in C^1(m),\qquad w\in C^0(2m)
\]
and impose
\[
       \partial c=0,\qquad \partial u=-g c,\qquad
       \partial v=f c,\qquad \partial w=f u+g v.                     \tag{2}
\]
On the proper intersection \(T=V(f,g)\), the \(w_i/x_i^s\)
give the numerator in \(E(2m)|_T\). The Koszul boundary class
is represented by \(c\) with the choice of signs in (2).
Conversely the length-two resolution
\[
       E\xrightarrow{(-g,f)} E(m)^2
                      \xrightarrow{(f,g)} E(2m)
\]
of the restricted sheaf, with the rightmost term in degree zero,
is computed by taking the above three cochain complexes. A
degree-zero cocycle in the total complex gives exactly (2),
with the signs fixed by the displayed equations. Thus all
sections on \(T\) are included. The class of \(c\) is regular
in the coefficients by this complex of vector bundles and
smooth projective cohomology with base change.

The derivative condition has just five more section equations.
For suitable unknown \(a_i,b_i\in H^0(X,G(2m+s+1))\), require
\[
 \begin{split}
 x_i fg\,dw_i-sfg\,dx_i\wedge w_i
            -x_i(g\,df+f\,dg)\wedge w_i
                     = f^2 a_i+g^2 b_i .                            \tag{3}
 \end{split}
\]
The left side is a section in \(G(4m+s+1)\). The frame derivatives
cancel because \(2m+s=m+m+s\). It is the differentiated numerator
cleared by \(x_i^{s+1}\). On \(x_i\ne0\) this is exactly closedness
modulo \(f^2,g^2\). Conversely for a closed fraction the left side
vanishes on this squared intersection everywhere. Indeed the
chosen \(x_i\) is regular on it, by the central complete intersection
condition and flatness over the Artin base. For the global expression
on the right use the two-equation resolution for the squares with
\(H^1(X,G(s+1))=0\). This proves the converse. The proper intersection
and avoidance conditions are open by properness and fiber dimension.
For bounding degrees below it suffices to retain them on an open
neighborhood of the given solution.

## Keeping the degree of the equations fixed

Here are details ensuring (1) even for a varying fourfold.
Use a finite cover of the fixed parameter space by affine charts.
For a fixed bundle \(B\) on the family, push it down by the chosen
finite projection. The result is locally free on relative
\(\mathbb P^4\), by flatness of a finite map between the smooth
fibers of equal dimension and the fiberwise flatness criterion.
Present this fixed sheaf by sums of line bundles on the projective
space. Two steps suffice. After one surjection the kernel is
locally free, so one can generate that kernel after a further
fixed twist, all on affine base charts. In high twists this gives
a presentation on sections with arbitrary base change by Serre
vanishing applied to the kernels. Thus section variables use
a fixed number of homogeneous polynomials in the **five**
projection coordinates. An equality to zero is imposed by writing
the resulting polynomial tuple as a combination of the fixed
relations. The auxiliary polynomials for that purpose use the
same type of count. Twists of fixed bounded size can be handled
by enlarging the fixed presentations or chart list.

For precision about products and differentials, the following
implementation does not use any reduction of monomials of growing
degree by formulas of growing degree in the base parameters.
Work on the bundle of nonzero vectors of \(H^{-1}\) over \(X\).
A weight-\(k\) function is a section of \(H^k\). A weight-\(k\)
form on this bundle is a section of a **fixed** bundle of
weight-zero forms on \(X\) twisted by \(H^k\). This follows by
local trivialization, using \(dz/z\) for the extra direction.
Forms from \(X\) with a twist are its horizontal subbundle.
Exterior differentiation on the nonzero vectors preserves
weight. Thus (3) can be calculated there, with equality tested
in the larger bundle. Its extra component cancels as above.

Each polynomial tuple uses fixed generating sections multiplied
by projection monomials. In all the equations one multiplies a
bounded number of them, or differentiates once, using the product
rule. Only a fixed list of products of generating sections and
their derivatives and \(dx_i\) occurs. They can be written in
fixed presentations, since all their degrees are fixed. For
example one can add these as redundant generators before choosing
the presentation of the target module. Ordinary differentiation
of the projection monomials merely changes integer coefficients
and exponents. The matrices of the presentations have fixed
degrees in the base parameters on the chosen affine charts.
This proves the asserted uniform degree bound without requiring
polynomial dependence of a chosen normal form on those parameters.

There are 47 section variables before presentation, including
the two equations of \(T\) and the ten on the right of (3).
All auxiliary polynomial counts are bounded by a fixed multiple
of the monomial count in degree \(4m+O(1)\) in five homogeneous
variables, of order \((m+1)^4\). This proves (1).

[Check 244](receipts/244_residue_chart.json) tests both cochain
signs, interchange of the two equations, the frame derivative
and the degree-four monomial count. The equation sizes include
the base coordinates on a fixed chart. They are not a bound
on the number of sections of the original lifted bundle.
