# Returning from a pole on a singular divisor

Fix the [algebraic spin chart](SPIN_CHART.md). Work with the
abelian family or the family of smooth fourfold cuts, allowing
the cuts and their coefficients to vary. Write \(d=16\) or
\(4\) respectively. Use the line \(L\) of the [one-equation
test](ONE_POLE.md), with a fixed sufficiently high power chosen
throughout the chart. The following sufficient condition concerns
one jet only.

Take \(R=K[x]/x^h\), with
\(K=\overline{\mathbb C(u_1,\ldots,u_7)}\), on the line
\(z_i=u_i x\) in centered algebraic etale period coordinates.
On this jet suppose there is a nonzero central section extended
to a section \(f\) of \(L^m\), and a class \(c\in\mathbb H^4(A)\)
with zero image in \(\mathbb H^4(B)\) for its pole complex.
Here \(A\) starts with ordinary two-forms and \(B\) allows pole
order \(j-1\) in form degree \(j\), as in the one-equation test.
Suppose the **two-form projection on the center** is
\[
                          \alpha Z+\beta\theta^2,\qquad\alpha\ne0       \tag{1}
\]
with rational coefficients, restricted to the cuts in the
fourfold case. The condition includes a polar twist by
any prescribed rational amount. No condition on rationality of
the total de Rham lift is imposed.

There is a constant \(C\) depending only on the fixed family
and chart choices for which
\[
             \log h>C(m+1)^d
        \quad\Longrightarrow\quad
             \text{the ordinary class criterion of }
                    \text{the Gaussian projector}.                   \tag{2}
\]
In particular for fixed \(m\), arbitrarily high such jets suffice.
The statement allows the section to vary with the order. It applies
to data on the full period jets by restriction. The condition in
(1) can be stated only on the given jet center, with no equation
imposed on the other fibers of the parameter scheme.

## How many equations

The proof of [the earlier order estimate](ORDER_BOUND.md)
needs a finite type scheme of bounded equation degrees. Here
one can use the following cochains instead of the two-denominator
ones. Choose \(d+1\) sections \(x_0,\ldots,x_d\) of \(L\) giving
a finite projection to \(\mathbb P^d\). In form degree \(j\)
and Cech degree \(a\) use sections
\[
 \bigoplus_{|I|=a+1}
 H^0\big(Y,\Omega^j((a+1)(s+j)+b_j)\big),
 \quad b_j=0\text{ for }A,\qquad b_j=(j-1)m\text{ for }B .
\]
Use a fixed large \(s\) and the alternating insertion of
\(x_i^{s+j}\) for the Cech differential. This is an acyclic
resolution in each form degree by the Koszul complex with no
common zero. To apply the exterior differential read a section as
a numerator over
\[
            \left(\prod_{i\in I}x_i\right)^{s+j}
                 \quad\text{times}\quad f^{j-1}
                   \ \text{in the pole case},
\]
omitting the factor \(f^{j-1}\) for ordinary forms. Clear the
next denominator after differentiation. For \(X_I=\prod_{i\in I}x_i\)
the pole formula is
\[
 fX_I\,d\omega-(s+j)f\,dX_I\wedge\omega
                     -(j-1)X_I\,df\wedge\omega .
\]
For ordinary forms use \(X_I d\omega-(s+j)dX_I\wedge\omega\).
The insertion operations commute with these derivatives since
the sections represent the same fractions. This also follows
as a polynomial identity. The total differential uses the
usual sign on the form differential. The map \(A\to B\)
multiplies by \(f^{j-1}\) on each term. These complexes compute
hypercohomology by the two Koszul resolutions and the acyclicity
of their terms, also over local Artin bases.

Use a degree-four cocycle for \(A\) and a degree-three primitive
for its image in \(B\), and include \(f\) as a variable. All
equations are section equalities of twist at most \(3m+O(1)\).
In fact the input form degrees are two through four and in
the primitive just two and three. There are
\[
          1+{d+1\choose3}+2{d+1\choose2}+2(d+1)
\]
section variables before taking their scalar coefficients.
Nonvanishing of \(f\) is an open condition on this parameter
space. The projection of the cocycle to \(H^2(Y,\Omega^2)\)
is a regular section by base change for smooth projective Hodge
cohomology.

As in [the finite presentation argument](RESIDUE_CHART.md),
push the fixed form bundles down by the finite projection and
use presentations by sums of line bundles on \(\mathbb P^d\)
over a finite list of affine charts. Use also the bundle of
weight-zero forms on the nonzero vectors of \(L^{-1}\) for
taking derivatives of twisted sections. The displayed formulas
are horizontal there since the frame terms cancel. All products
involve boundedly many fixed generators and homogeneous monomials.
Only the integer coefficients and the exponents of the
monomials grow under differentiation. Section equalities can be
imposed by adding coefficient variables for the fixed relations.
Thus the number of variables and equations is \(O((m+1)^d)\)
and the scalar degrees of the equations are bounded independently
of \(m\). The argument includes the finite number of lower twists
by choosing separate presentations if needed.

One can use
\[
                          h>\max N\left(\prod_i d_i\right)^2           \tag{3}
\]
over the fixed presentation charts, with \(N\) the number of
scalar variables and \(d_i\) the positive equation degrees. Include
the seven period coordinates in the chart as variables.
The [component estimate](ORDER_BOUND.md) then gives a reduced
irreducible component \(T\) through the given point dominating
the seven-dimensional spin base. This proves the order bound
in (2) once the return is shown. On \(T\) restrict to the open
on which the covering sections have no common zero, the variety
is smooth and \(f\) is nonzero on each fiber. We may take a
**complex** point \(o\) of \(T\) with exactly the required
central variety, coordinates and value (1). Indeed these
conditions on the specified central fiber are algebraic over
\(\mathbb C\) and already have a point over the field extension.
Only the Hodge bundle value in (1) is imposed at this stage.

## The rational subspace with support

Use a small analytic neighborhood of \(o\) where the marked local
system of the smooth projective varieties \(Y\) is trivial,
coming from a neighborhood in the smooth parameter space of the
periods and cuts. On a local irreducible analytic branch of \(T\)
through \(o\), take a connected open set \(V\) in its smooth
locus with \(o\) in its closure, where the map to the spin base
is a submersion. Such a set exists by generic smoothness and
the local dimension of a reduced irreducible algebraic variety.
The complement of the dense algebraic smooth submersion locus
has lower dimension and cannot contain a whole local branch.
One may remove that proper analytic subset in a sufficiently
small irreducible representative of the branch.

On \(V\) the total class of the cocycle in \(H^4_{\rm dR}(Y)\)
vanishes on the complement of the fiber divisor. By algebraic
de Rham comparison it is in the complexification of the rational
kernel of restriction to that complement. Thus it lies in
\[
           N^1 H^4(Y,\mathbb Q)\otimes\mathbb C ,
\]
where \(N^1\) is the sum of rational subspaces supported on
proper algebraic subsets. This is a rational Hodge substructure.
By [Deligne's equality of rational coniveau and strong coniveau,
as stated in Benoist and Ottem, Theorem 2.1](https://arxiv.org/pdf/2003.02199#page=4),
it is a sum of proper pushforwards from smooth varieties. In
degree four the inputs are degree two with one Tate shift and
degree zero with two shifts. One may use smooth projective
sources by resolution. In particular every rational \((2,2)\)
class in this subspace is algebraic. Indeed choose finitely many
summands spanning the image. A rational Hodge preimage exists
by taking the polarization orthogonal complement of the kernel.
Use [Lefschetz on rational classes of type \((1,1)\)](https://cmsa.fas.harvard.edu/media/Voisin_HSTAVharvardrevision.pdf#page=23)
and the fundamental classes in degree zero, then push forward.

We must still identify a **rational** class in this subspace.
The cocycle itself can have arbitrary complex coefficients.
Take its projection in \(H^2(Y,\Omega^2)\) and identify it with
the \((2,2)\) component in the flat complex marking. Denote
the resulting function on \(V\) by \(w\). It is real analytic
by the Hodge filtration and its conjugate and extends continuously
to \(o\) with value (1). It belongs to the complexification of
the displayed subspace on each fiber because the latter is a
Hodge substructure.

There are countably many rational subspaces in the marking.
By Baire's theorem one fixed subspace \(U\) occurs as \(N^1\)
on a nonmeagre subset \(E\) of \(V\). The condition \(w\in
U_{\mathbb C}\) is a system of real analytic identities.
A real analytic function on a connected manifold that vanishes
on a nonmeagre subset vanishes everywhere. Thus \(w(o)\in
U_{\mathbb C}\) by continuity. It is rational, so \(w(o)\in U\).
The **flat transport of (1)** is rational Hodge on the whole
neighborhood by the spin condition and restriction to the moving
cuts. Consequently on every fiber in \(E\) this transported
class is algebraic. No simultaneous resolution of the divisors,
or comparison of arbitrary complex classes with rational
classes, was assumed.

## From these fibers to the prescribed period ring

On \(E\) remove the polar correction and divide by \(\alpha\).
For the cuts use Gysin followed by the Fourier correspondence and
polar correction of [the Gaussian projector](GAUSSIAN_PROJECTOR.md).
This gives \(Z\) as a rational algebraic class on the abelian
variety at each of the corresponding periods.

For completeness take a small connected contractible open
neighborhood of the central period containing the projection
of \(V\). The locus where the marked \(Z\) is algebraic is a
countable union of closed analytic images there. Use finite
products of relative Hilbert schemes for codimension-two
subschemes and rational linear combinations. On each product
the marked character condition is a union of connected components
by local constancy of the cycle class in a flat family. The
projections are proper, so the selected images are closed analytic.
A proper analytic subset pulls back to a nowhere dense subset of
\(V\) by submersivity. The union contains the image of the
nonmeagre set \(E\). Hence one selected image is the entire
neighborhood.

In particular there is a point over the prescribed center on
a dominating algebraic component with the correct marking.
To see this last detail discard all nondominating algebraic
components of that one finite type product over the spin chart
when choosing nearby periods. Their images are a finite union
of proper algebraic subsets. Approach the center through the
remaining periods and take a limit by properness. The union of
dominating components is closed, and the marked condition is
closed over the contractible neighborhood. Thus both hold at
the same limiting point.

Base change to the completed period ring. The [going down
argument](ORDER_BOUND.md) retains a generization over its generic
point on an integral scheme through this point. The universal
cycles have constant marked rational cohomology there by smooth
proper base change for the abelian scheme over the strictly
henselian ring, as in [the generic return](GENERIC_RETURN.md).
Take a closed point on the generic fiber, push down along the
finite extension and divide by its degree. Coherent extension
and a finite bundle resolution over the regular total space
give the required rational ordinary class. This proves (2).
The conclusion yields a rank-five bundle on the point jets
after a possible fixed multiplier, without prescribing the
ordinary classes on the full branches.

[Check 248](receipts/248_supported_periods.json) verifies the
section counts, the changing denominator rule, the finite
presentation growth and examples distinguishing the complex
lift, its Hodge projection and the marked subspace. The
coniveau and analytic arguments are in the proof.
