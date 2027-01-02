# A single period jet and a quantitative slope alternative

Use the fixed family of fourfolds and the very ample polar unit
\(H\) of [the lifted frame calculation](LIFTED_FRAMES.md).
Normalize slopes by \(\int_X H^4\). There is a constant \(C>0\)
depending only on the fixed family, polarization and positive
coefficient \(b\), with the following implication.

Suppose one rank-five bundle with trivial determinant over the
full period jet \(A/\mathfrak m^h\) has central character
\(5+bZ|_X\) and central maximal slope \(M\). Then
\[
             \boxed{\quad \log h>C(1+M)^8
                \quad\Longrightarrow\quad
                    \text{the ordinary class criterion} .\quad}        \tag{1}
\]
In particular this applies to **any representative of the
specified joined class**, by restricting to its full point jet.
The same implication holds for a lift over the single generic
direction in the algebraic coordinates used below. The natural
logarithm is used. A finite chart formula before taking a common
asymptotic constant is given below.

Thus a subsequence with \(M=o((\log h)^{1/8})\) suffices for
a seven-variable ordinary class. It yields the bounded
rank-five representatives on all point jets after a possible
fixed multiplier by [the Gaussian projector](GAUSSIAN_PROJECTOR.md).
If the ordinary class criterion fails, **every** lift in (1)
satisfies \(M\ge(\log h/C)^{1/8}-1\). The two orders in
[the finite neighborhood result](FINITE_TUBE.md) no longer
appear here. This is a quantitative alternative. It has not
been determined which side holds for the given nonzero class.
The exponent and constant are sufficient bounds from the proof.

## The order of contact with the image

Here is the algebraic estimate we need. Use an affine scheme
over \(\mathbb C\) described in \(N\) variables by polynomial
equations of positive degrees \(d_i\). Put \(D=\prod_i d_i\),
ignoring identically zero equations. Include seven designated
coordinate functions \(z_1,\ldots,z_7\), adding graph equations
if necessary. Work over a field containing independent
indeterminates \(u_i\) over \(\mathbb C\). Suppose a length \(h\)
jet on this scheme satisfies
\[
                   z_i=u_i x\qquad\bmod x^h .
\]
If \(h>ND^2\), a component **containing the given central point**
dominates the affine space of the seven coordinates.

Indeed the sum of degrees of the reduced components is at most
\(D\). This follows by successive hypersurface intersections,
keeping a contained component unchanged. A linear projection
of an irreducible variety has image closure of no higher degree.
For example take general linear cuts to the dimension of the
image, and cut the fibers further by general affine hyperplanes
to get at least one point above each general point counted in
the degree. For any proper image in seven-space there is a
nonzero vanishing polynomial of degree at most the component
degree. Use a further general projection to a hypersurface in
one dimension more than the image dimension.

If all components through the point had proper images, multiply
one such polynomial per component to get \(P(z)\ne0\) with
\(\deg P\le D\). Use components over \(\mathbb C\), which remain
irreducible over the larger algebraically closed field. For each
other component choose a polynomial vanishing on it but nonzero
at the central point, and let \(B\) be their product. The element
\(P B\) lies in the radical of the ideal of the equations.
By [Kollar's algebraic Bezout theorem, Theorem 6.1](https://arxiv.org/pdf/math/9805091#page=19)
applied to the principal ideals, \((P B)^{ND}\) belongs to the
ideal. Indeed the product of the corresponding powers of primes
lies in the ideal and their exponents sum to at most \(ND\).
Each principal arithmetic degree is at most the polynomial degree.
On the given jet \(B\) is a unit and the order of \(P(u x)\)
is the least degree of a nonzero homogeneous term, at most \(D\)
by independence. This contradicts \(h>ND^2\).
This proof allows nilpotent parameters and embedded components.

## Producing a jet of closed fractions

Take algebraic local coordinates on [the spin chart](SPIN_CHART.md)
at the Gaussian point, centered there. Use seven regular functions
which are etale coordinates, after shrinking the chart. The
completed coordinates change the original full jet by an
isomorphism. Map them to the independent multiples \(u_i x\)
in \(K[x]/x^h\), with \(K=\overline{\mathbb C(u_1,\ldots,u_7)}\).
Allow the fourfold cuts to move as parameters in the fixed
algebraic parameter space. The actual cuts on this jet give
one such choice, even if their original dependence on the
periods was only formal.

By [the lifted frame bound](LIFTED_FRAMES.md) there are two
frames at twist \(t=12U=O((1+M)^2)\), with four common columns,
on this one-parameter jet. Their determinant sections \(f,g\)
have degree \(m=5t\) with no common divisor on the center. One
can increase \(U\) by a fixed amount to meet all lower bounds
on twists. The [frame formula](FRAME_RESIDUE.md) with relative
differentials gives a closed fraction representing, after the
choice of boundary sign and division by two, the second character
of the twisted bundle. No normal orders or period orders have
been lost in this use of the formula. The central class is
\[
                       bZ|_X + 5t^2 c_1(H)^2/2 .                     \tag{2}
\]
Thus the [equations for the residue](RESIDUE_CHART.md) have a
jet with this center. Choose the finite projection coordinates
of that calculation generally over \(K\) and lift them. All
the good open conditions hold at the center.

The affine systems on the fixed chart list have
\(N,\#\{i\}\le C_1(m+1)^4\) and degrees at most \(C_2\).
Include the seven regular functions as coordinates. It suffices
to take
\[
                       h>\max_{\rm charts}
                                N\left(\prod_i d_i\right)^2 .          \tag{3}
\]
The constants of the projective presentations in the chart
construction are fixed. The logarithm of the right side is at
most \(C_3(m+1)^4\). This proves the order estimate in (1)
once we justify the return from a dominating component. In (3)
the chart formula is given in terms of a chosen polynomial
presentation. No numerical size for a minimal presentation is
claimed.

## Retaining the central point and the marking

Let \(U_0\) be the integral smooth seven-dimensional spin chart.
Take the reduced irreducible component of the equations from
the order argument and restrict to the open containing the
specified central point on which the pair is proper and the
fraction formulas apply. Call this scheme \(T\). Its map to
\(U_0\) is dominant since the composite with the seven coordinates
is dominant and \(\dim U_0=7\).

Base change \(T\) to the completed period local ring \(A\).
There is an integral subscheme of \(T_A\) through the given
field-valued point dominating \(\operatorname{Spec}A\). To
verify this, the projection \(T_A\to T\) is flat by completion
and localization on the base. Use going down to generize the
given point to one over the generic point of \(T\). Its image
on \(U_0\) is the generic point. The fiber of \(T_A\) over that
point of \(U_0\) is obtained from a scheme over the field
\(\mathbb C(U_0)\) by extension to the localization of \(A\)
inverting the nonzero functions of the chart. It is flat over
that localization. Use going down once more to the generic
point of \(A\), and take the reduced closure of the resulting
point. Denote the integral scheme so obtained by \(T'\).
In particular the central point has not been exchanged for an
unrelated specialization.

## An ordinary class on the product

On \(T'\) use the regular degree-two Hodge class of the fraction,
that is, its image in \(R^2\pi_*\Omega^2\) of the fourfold family.
It need not be rational at every point. Apply fiberwise Gysin to
the abelian family followed by the polar Fourier correspondence,
dividing by the fixed scalar \(12!\) times the twelfth power of
the cutting degree. This is a regular map of the Hodge bundles.
For the Gysin map use the dual of restriction under the relative
cup products and traces, and for the Fourier map use the class
of the Poincare line. Subtract the known polar term of (2) before
this operation. By [the Fourier formula](GAUSSIAN_PROJECTOR.md)
the result on the center is \(b(Z-144\theta^2)\). Correct by the
polar square and divide by \(b\), obtaining a section with central
value exactly \(Z\) in the Hodge bundle pulled back from the
abelian family over \(A\). This procedure does not need the cuts
to be the original ones away from the center.

On the geometric generic fiber of \(T'\) that section is in
the span of algebraic classes. Indeed the closed fraction gives
a degree-four de Rham class with support in the intersection,
so the top homology argument of [the fraction proof](CLOSED_RESIDUE.md)
applies. Gysin, Fourier and the correction preserve this property.

For clarity, the same span can be formed using ordinary classes
on the abelian scheme over \(A\). There are only finitely many
generic component classes involved. Spread each structure sheaf
or a bundle resolution over a finite type integral scheme over
\(\operatorname{Frac}(A)\), shrinking to retain the resolution,
and choose a closed point. Its residue field is a finite extension.
The marked rational \(\ell\)-adic classes are unchanged, by
smooth proper base change on the abelian family over the strictly
henselian \(A\), as in [the generic return](GENERIC_RETURN.md).
Push each class down the finite field extension, divide by the
degree, extend coherently and resolve on the regular total space.
All conjugate marked classes agree. These operations also preserve
the generic Hodge classes after field extension. Indeed for a
finite collection of algebraic classes one can descend to a
finitely generated field and embed in \(\mathbb C\). Comparison
with their rational Betti classes identifies both equality and
linear rank in the two cohomologies, since their Betti classes
have type \((2,2)\).

The span of these ordinary classes in the Hodge bundle has
constant rank from the generic point of \(A\) to its center by
the same comparison and constant marking. Choose independent
columns at the center, giving a direct summand over \(A\) by
a unit minor. The section over \(T'\) is in that summand
generically, hence everywhere by integrality. At the specified
central point \(Z\) is therefore in their span. The Betti data
there are rational, so one can solve for rational coefficients.
This gives the ordinary class on \(\mathcal B_A\) and proves (1).

[Check 245](receipts/245_order_bound.json) tests the first
polynomial order, the role of a disjoint dominating component,
the effect of nilpotent powers and the exponent eight. A chain
of equations of degree two already permits contact exponential
in the number of variables. A bound ignoring the nilpotent
scheme structure would therefore be unjustified.
