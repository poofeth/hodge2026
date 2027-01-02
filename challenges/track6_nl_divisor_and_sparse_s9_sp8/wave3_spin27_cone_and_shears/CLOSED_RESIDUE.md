# Two equations on a single normal thickness

There is a second way to use [one normal box](FINITE_POINTS.md).
The thickness needed in this test depends on the degrees of two
equations through the points. **It has no dependence on the number
of points or their multiplicities.** It recovers the ordinary
primitive class, without asserting that each prescribed graph is
algebraic.

Let \(\mathcal Y\) be the smooth projective family over
\(A=\mathbb C[[t_0,\ldots,t_6]]\) in [the surface test](SURFACE_TUBE.md).
Use either dimension \(d=4,16\), and \(p=d-2\).
Write \(L=H^v\) and \((j)\) for the \(j\)-th power of \(L\).
Use a sufficiently large fixed \(v\), so that on the center for
\(q=2,3\)
\[
       H^i(Y,\Omega_Y^q(-l))=0\qquad (i<d,\ l\ge1).                   \tag{1}
\]
This follows from duality and Serre vanishing. It persists on
the period jets by the base ideal filtration. Take
\[
            S=V(s_1,\ldots,s_p),\qquad
            Z_m=V(s_1^m,\ldots,s_p^m)
\]
using the same \(p\) relative sections of \(L\) cutting out the
smooth surface. We use the same notation after base change.

Fix positive integers \(a,b,n\) with
\[
                        \boxed{\quad n\ge 2(a+b)+3 .\quad}            \tag{2}
\]
Over arbitrarily high period jets suppose the following data exist.

* There is an ambient rank-zero determinant-trivial K-class with
  central second character \(z=\alpha Z_{\rm spin}+c\theta^2\),
  where \(Z_{\rm spin}=\Xi+L_{\rm spin}^2,\ \alpha\ne0\) and the
  coefficients are fixed rational numbers. Its restriction to \(Z_n\)
  is a signed sum of classes of finite relative complete intersections
  of codimension two there. Local regular sequences suffice. In
  particular one may use the graphs in [the point test](POINT_TRACES.md).
* Two sections \(f,g\) of degrees \(a,b\) vanish scheme-theoretically
  on every one of those finite schemes. On the central surface their
  common zero set is finite. The equations must contain the schemes
  on the **entire box over the period jet**.

Then the [ordinary class criterion](GAUSSIAN_PROJECTOR.md) holds.
In particular some fixed multiple gives the specified integral
point-jet classes and a rank-five representative with bounded
central slope over all point orders. As there, this conclusion
does not identify the prescribed K-classes on the full branches.
One may use the ordinary period jets or cofinal rectangular jets.
The hypotheses work for rational K-classes too. There is no
hypothesis that \(V(f,g)\) be generically reduced.

The converse for existence of some such fixed degrees and thickness
also holds. Use the actual class over \(A\) and the general maximal
minors construction of [the finite point proof](FINITE_POINTS.md).
The degeneracy scheme meets \(S\) in finitely many transverse points
and is cut by two equations locally there. Its ideal on the full
family is generated after sufficiently high twisting. Choose two
general sections of a generating twist through that scheme whose
restrictions to \(S\) have no common curve. This is possible since
there is no base locus on \(S\) away from those points. Restrict to
any box satisfying (2). In the converse the primitive coefficient
can change by a nonzero factor and a polar term is allowed.

## A fraction on the intersection

Work first at a fixed period order. All differentials are relative
to that base. Write
\[
   T=V(f,g),\quad T_2=V(f^2,g^2),\quad W_m=T\cap Z_m,
   \qquad M=\Omega^2_{\mathcal Y}(a+b).
\]
The full list of equations is regular at the intersection, in any
order, since its central common locus is finite in dimension \(d\).
The pair \(f,g\) cuts a relative complete intersection everywhere.
Indeed any common divisor on the center would meet the ample
surface section in dimension at least one. Use the regular sequence
criterion for flatness to pass to the jets. The same arguments
hold with the indicated powers.

A section of \(M|_T\) gives a local cohomology section denoted
\([\eta/(f,g)]\) in \(\mathcal H_T^2(\Omega^2_{\mathcal Y})\).
The notation means the class modulo fractions with just one
denominator, in local frames of the lines. The numerator is read
modulo \(f,g\). The same notation works on \(Z_m\) with ambient
forms restricted to it. The map from numerators is injective by
regularity of the sequence. In the direct system of Koszul
fractions the transition raises both powers by multiplying by
\(fg\). The colon ideal calculation for a regular sequence gives
injectivity at every step.

Put \(m=n-1\). We obtain a section
\[
                         \eta_m\in H^0(W_m,M|_{W_m}).                 \tag{3}
\]
Indeed for a local pair of equations \(u,v'\) of one of the finite
schemes on \(Z_n\), its class has residue
\[
                         [du\wedge dv'/(u,v')] .
\]
This is the Koszul and \(d\log\) calculation in
[the point proof](POINT_TRACES.md). It also follows by taking the
two support boundaries of the symbol of the equations. The formula
applies to regular sequences without reducedness. If
\((f,g)^t=B(u,v')^t\) locally on \(Z_n\), its numerator for
denominators \(f,g\) is
\[
                          \det(B)\,du\wedge dv'.
\]
The determinant rule follows by the comparison of the two Koszul
complexes, taking the top exterior power. Use ambient differential
forms on \(Z_m\), which is well defined because differentiating a
relation \(s_i^n\) gives zero there. The residue is independent of
the local equations by the same determinant rule, so injectivity
glues the numerators. Sum with the given signs. The class obtained
by forgetting supports on \(Z_m\) is in the image of
\(H^2(\mathcal Y,\Omega^2_{\mathcal Y})\) by the assumed ambient
K-class. The normalization of this class is the ordinary second
character up to the common residue sign, which we fix by the
product of two divisor classes. Only a nonzero rational multiple
is needed.

## Extending the numerator and testing its derivative

The section (3) extends uniquely to \(H^0(T,M|_T)\). Here is
the cohomology calculation. The Koszul resolution on \(T\) for
the \(p\) surface equations of power \(m\) has terms
\(M|_T(-jm)\) with \(1\le j\le p\). They have zero cohomology
in degrees below \(p\) by (1), since \(m>a+b\) and the resolution
for \(T\) has length two. Thus restriction is injective and
the only obstruction to extending (3) is its iterated boundary in
\[
                  H^p(T,M|_T(-pm)).
\]
This group injects by the two further Koszul boundaries into
\(H^d(\mathcal Y,\Omega^2_{\mathcal Y}(-pm))\), again by (1).
The full boundary is unchanged up to sign if the two blocks of
Koszul equations are reversed. This follows by taking the total
complex of their tensor product. In the reversed order the first
two boundaries give exactly the class of the residue with supports
forgotten on \(Z_m\). That class restricts from the ambient family,
so the next boundary is zero. This proves the extension. Call the
extended numerator \(\eta\).

It is important that **closedness can also be tested on the box**.
The derivative of the local cohomology section is represented
with denominators \(f^2,g^2\) by
\[
       fg\,d\eta-g\,df\wedge\eta-f\,dg\wedge\eta
                  \quad\bmod(f^2,g^2).                              \tag{4}
\]
Changing a lift of the numerator by a multiple of \(f\) or \(g\)
does not affect this expression modulo the squared equations.
It defines a section of
\(\Omega^3_{\mathcal Y}(2a+2b)|_{T_2}\).
On \(Z_{m-1}\) it vanishes. To see this, differentiation of the
localized ambient forms on \(Z_m\) is well defined on \(Z_{m-1}\)
and respects the single-denominator subspaces. Differentiate the
original fractions in \(u,v'\). Each derivative is zero since
the numerator is \(du\wedge dv'\). Injectivity for the squared
denominators gives the claimed vanishing. Restriction of sections
of the indicated bundle on \(T_2\) to \(T_2\cap Z_{m-1}\) is
injective by the same negative-twist argument, now using
\(m-1>2a+2b\). This proves (4) is zero globally.

Therefore at each given period order we have two equations and
a **closed** section of local cohomology with these denominators.
Its image in \(H^2(\mathcal Y,\Omega^2_{\mathcal Y})\) has the
desired central value. Indeed this can be checked on the central
\(S\), with ambient forms, by the injectivity in
[the first normal test](SURFACE_TUBE.md). The boundary of the
fraction commutes with this restriction, by the two Koszul
resolutions and regularity after the restriction.

## Keeping bounded data over the whole period ring

We pass to a simultaneous solution for \(f,g,\eta\) and (4) over
\(A\). We no longer need the point schemes. Here are details of
the finiteness required in this step.

The equations \(f,g\) are parametrized by finite spaces of
sections with base change, using large \(v\) also for positive
line powers. Work on the open set where the two equations meet
the surface properly. The universal \(T,T_2\) are flat there.
Their two indicated bundles of forms have perfect derived direct
images, with base change. The map (4) between the direct images
is induced by a linear differential operator relative to the
parameter space. Although it is not linear over functions on
\(\mathcal Y\), it **is** linear over the parameter ring and
commutes with base change. For example take a fixed finite
affine cover on the projective family on an affine parameter
chart. The two Cech complexes consist of flat modules over the
parameter ring by flatness and affine intersections. Formula (4)
defines the map on these complexes, also after tensoring with
any parameter algebra. The forgetful Koszul boundary likewise
gives a map to the direct image of the ambient forms shifted by
two. Represent the perfect complexes locally by bounded finite
free complexes and the maps by matrices. This represents their
derived base changes as well.

A section is now represented by a degree-zero cocycle, and
vanishing of its derivative by a boundary equation with extra
variables. Prescribe its central cohomology class by one more
boundary equation on the center. We may work on a fixed one of
finitely many charts occurring at arbitrarily high orders. The
coefficient equations over the complete base, including the
open condition on the center, have a simultaneous solution by
the countable argument of [the surface test](SURFACE_TUBE.md).
In detail, include inverse variables for the open conditions.
Every finite subset of the coefficient equations has a solution
from one of the high orders. The countably generated polynomial
algebra over the countable field of coefficients modulo these
equations has a prime quotient, whose fraction field embeds in
\(\mathbb C\) over that field. This supplies all coefficients.
In particular there is no uniformity assumption on the input
K-theory representatives.

## Why a closed fraction gives an ordinary class

Use the geometric generic fiber over
\(\overline{\operatorname{Frac}(A)}\). The sheaves of differential
forms have local cohomology supported on \(T\) only in degree two
by the regular sequence and the two denominators. Thus the complex
computing algebraic de Rham cohomology with this support is the
complex of those local cohomology sheaves shifted by two. This
follows directly from the two-open Cech complexes with support,
or by truncation in their cohomology direction. A global section
in form degree two satisfying (4) gives a degree-four de Rham
class with support. The construction works also with the form
complex truncated to start at degree two. Its projection to form
degree two after forgetting supports is exactly the Koszul class
in \(H^2(\Omega^2)\) used above.

Top-dimensional de Rham homology of the support is spanned by
the fundamental classes of its irreducible components. Here the
degree is \(2d-4=2\dim T\). This follows by removing intersections
and singular sets of smaller dimension and using degree zero on
the smooth parts, as in [Hartshorne, II, Sections 3 and 7](https://www.numdam.org/item/PMIHES_1975__45__5_0.pdf#page=53).
Equivalently descend the data to a finitely generated field and
embed in \(\mathbb C\). Comparison on the smooth ambient space
and its open complement identifies the image with that from
ordinary cohomology with support. By duality this image is spanned
by the classes of the components. On the smooth projective ambient
space, Hodge to de Rham degeneration gives the same statement after
projection to \(H^2(\Omega^2)\). The classes of the components
are of type \((2,2)\). This is the step allowing multiple or
singular components of \(T\). An arbitrary numerator without (4)
does not give this conclusion.

Finally these generic component classes span the central target
after passage to ordinary perfect classes over \(A\). For clarity
take each geometric generic component over a finite field extension,
push its structure sheaf to the generic fiber and extend coherently
over the regular projective total space as in
[the finite extension argument](GENERIC_RETURN.md). Divide its
K-class by the degree of the extension. All conjugates have the
same rational \(\ell\)-adic class by the constant marking there.
They have the same class in \(H^2(\Omega^2)\) as well. For this
use comparison on the finite collection of cycle data after descent
and embedding in \(\mathbb C\), where a cycle class is rational
and is of type \((2,2)\). The same comparison shows that the
dimension of the span of these ordinary second characters is
unchanged between generic and central fibers. It equals the
rational rank of the marked cycle classes on each fiber.

Relative \(H^2(\Omega^2)\) is a vector bundle with base change by
smooth projective Hodge theory in characteristic zero. Choose a
basis from the ordinary characters independent also on the center.
A corresponding minor is a unit, so their span is a direct summand
over \(A\). The global Koszul class belongs to it generically and
hence over \(A\). This gives the required central membership in
the complex span. Since the target and the ordinary cycle classes
are rational in Betti cohomology, rational coefficients suffice.
This proves the criterion.

[Check 236](receipts/236_closed_residue.json) verifies the two
order losses, the Koszul degrees and the two differentiated
denominators. It includes 87 nonreduced local examples, a frame
change and a nonconstant coefficient that would give a false
conclusion without the derivative test. The global geometric
argument is the proof above.
