# One determinant on any finite set of six-dimensional period slices

Fix any finite set of rational spin rotations of the six-plane in [the critical calculation](SIX.md). There is a smooth complete-intersection fourfold \(X\) in the marked Gaussian sixteenfold and a nodal determinant on \(X\) such that **each entire chosen six-plane germ** belongs to its equisingular period image. The central equation, the resolution and its extra divisor class are the same for all the germs. The determinant has defect one. It admits a four by four presentation.

In particular the image can include all seven coordinate hyperplanes simultaneously. Across the seventh direction it then contains each family where **five of the first six parameters and the seventh** vary freely. This is a genuine deformation statement on the fourfold, with base changes. A neighborhood of a general six-coordinate point in all seven periods remains a separate question.

## Transport to the chosen hyperplanes

Begin with the split central sum of [the paired twist construction](PAIRED_TWISTS.md). Its entire character is invariant under the compact spin rotations, its first character is zero, and its second has strictly positive coefficient on \(P_0\) modulo \(\theta^2\). All central lines are symmetric squares in a common integral scale. It lifts over a germ mapping onto the six-plane.

Use the chart matrix \(T\) of [check 03](receipts/03_orbit.json). It satisfies \(TT^\dagger=8I,\ T\epsilon'=\epsilon\bar T,\ g_j T=Tg'_j\), so
\[
                     T g'_j\epsilon' T^t=8g_j\epsilon .
\]
Dividing \(T\) by \(2+2i\) makes it unitary over the Gaussian rationals. The resulting common phase in the graph is immaterial for a complex subspace. This map preserves the normalized \(Z\) since the phase acts trivially on classes of type \((p,p)\). Use the real Clifford words of [the first chart](TRACE_BOUND.md) from here on. We number the coordinates from 0 through 6. The six-plane omits 6.

For a rational unit spin map \(F\) use the ordinary antilinear tangent matrices. The graph changes as \(A\mapsto F A F^t\). A common integer multiple of \(F^\dagger\) defines an isogeny from the new torus to the old one over these graphs. Thus pulling back gives the rotated central lines at a common scale for the finite set. In the notation of [the list calculation](LISTS.md), \(M\) changes to \(F M F^\dagger\) up to this square scale. All rotated lists have exactly equal moments in every degree. The same reasoning applies to a Gaussian unitary spin map times a scalar phase.

For \(j\ne6\), choose two other indices \(a,b\) distinct from each other and from \(j,6\). Then
\[
                \tfrac12(1+g_6g_j)(1+g_a g_b)
\]
is rational orthogonal and sends the omitted coordinate to \(j\). The identity supplies the seventh hyperplane. There are also infinitely many different rational rotations in a fixed pencil. For integer \(k\ge5\) take
\[
                  F_k=\frac{(k^2-1)I+2k g_6g_0}{k^2+1}.
\]
The normal in coordinates \(0,6\) is proportional to
\[
                         (4k(k^2-1),\ k^4-6k^2+1).
\]
The angle is \(4\arctan(1/k)\), strictly decreasing in this range and between zero and \(\pi/2\). [Check 98](receipts/98_hyperplanes.json) uses the actual sixteen-dimensional matrices, tests the seven coordinate omissions and the first 32 members of this pencil, and checks the use of transpose in the chart transfer.

## A single central equation

Twist all lists by the same sufficiently negative power of the principal polarization to put their negatives in the positive semidefinite cone. Apply (6) of LISTS. The positive terms added on each side move even over the entire polarized graph. Clear the common repetition and line scales, and reverse the uniform twist if desired. We now have the same central sum \(D_0\) up to isomorphism on every one of the period germs. Its first character is polar. Write
\[
                     \operatorname{ch}_2(D_0)=q\theta^2+cP_0,
                            \qquad c>0.
\]
The coefficient is the positive primitive term of (5) in PAIRED_TWISTS with the rank and scale factors of the original list. Only the polar term changes under the additions and twists. Equality holds as classes, including at the special Gaussian point.

Use the determinant construction of [the coordinate calculation](COORDINATES.md). Choose twelve smooth general cuts of a sufficiently high multiple \(t\theta\) to define \(X\). For a common large integer \(n\) take a general square matrix of sections from a trivial rank \(R\) source to \(D_0(n\theta)|_X\), where \(R=\operatorname{rk}D_0\). The node count is positive by its leading coefficient in \(n\). The corank-two stratum is transverse, the corank-three stratum empty, and the kernel incidence is a smooth small resolution. Its hyperplane class \(H\) has degree one on every exceptional line. Lefschetz on the complete intersection gives defect one, as in [the determinant argument](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The first \(R-4\) columns are everywhere independent, so quotient by their image for a four by four presentation with the same tautological class.

For the resolution map \(p\) to \(X\) the Gysin formulas are
\[
                 (p_*H)_{\rm prim}=-c P_0|_X,\qquad
                 \int H\,p^*P_0=-c\,t^{12}12!\,161280\ne0 .
\]
Indeed \(p_*H=c_2(D_0(n\theta)|_X)\) and \(c_1\) is polar. Choose common families of the cuts in the ambient polarized family. High twist gives vanishing of first cohomology for the chosen columns at the center. Over every base through that center the columns therefore extend locally, and the nodes and resolution persist by transversality. The classes and the nonzero pairing persist on each of these germs. The local lifts can be different away from the center. There is no requirement to lift a bundle over a neighborhood of the full seven-dimensional period point.

## What the union implies about an equation

If the chosen hyperplanes have pairwise nonproportional defining forms \(l_1,\ldots,l_N\), any convergent power series in the seven period coordinates vanishing on the projected equisingular germ is divisible by
\[
                                 \prod_{i=1}^N l_i .
\]
Indeed each hyperplane belongs to the period image as a germ. Division by its linear coordinate is exact. On every other hyperplane the quotient still vanishes, first off the intersections and then everywhere. Iterate. The same conclusion holds for a formal equation pulling back to zero on every lifted family, since each chosen parametrization is injective on the power series ring of its hyperplane. The substitution \(t_j=u x_j\) is injective by monomials, and finite root covers can be made by monic equations. Even after reduction a base element becoming nilpotent must be zero.

For the seven coordinate hyperplanes every nonzero monomial must involve all seven variables. In particular the 1,716 coefficients of total degree at most six vanish. For any specified integer \(N\) the pencil gives a central determinant for which there is no nonzero period equation of order below \(N\).

This is a bound for equations **in the period variables after projection**. It is not a solution over the full truncated base of that order. In particular the determinant and the fourfold can depend on \(N\), and the matrices after quotient can change their bundles with \(N\). A fixed matrix size four gives no fixed degree bound on the period image in this proof. One would need an additional uniformity or deformation argument for seven simultaneous directions.
