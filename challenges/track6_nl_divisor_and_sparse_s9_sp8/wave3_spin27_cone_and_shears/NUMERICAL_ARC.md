# A numerical one-variable slope test for the fourfold

There is a one-variable test over \(\mathbb C\) with all seven parameters given by rational polynomials. Use
\[
              (t_0,\ldots,t_6)=(x,x^2,\ldots,x^7).                     \tag{1}
\]
Alternatively take the straight line
\[
 t_j=z_j x,\qquad z_0,\ldots,z_6\text{ independent over }\mathbb Q,
          \qquad \sum_j z_j^2\ne0.                                    \tag{2}
\]
For instance one can use \(z_j=2^{j/7}\). The polynomial \(X^7-2\) is Eisenstein. In (2) the coefficients can even be complex, under the same two conditions.

On either one of these **fixed** arcs test the following assertion. At arbitrarily high orders \(h\) there are rank-five bundles on the fourfold over \(\mathbb C[x]/(x^h)\) with central character \(5+dZ|_X\) for one fixed \(d>0\), and the maximal slopes of the central bundles have a common bound. As in [the curve test](CURVE.md), a common bound on the number of sections after restriction to one fixed complete intersection curve would suffice. The integral tower supplies such jets before imposing boundedness.

The assertion is equivalent to the three conditions of [the Gaussian projector](GAUSSIAN_PROJECTOR.md). In particular it suffices for a single ordinary bundle over the seven-variable disk with the prescribed point-jet classes after one fixed multiplier. This is a criterion for the character and boundedness problem. No hyperholomorphic filtration on a general bundle is assumed or obtained.

Neither arc induces an injection on the completed ring of the period graph. For instance (1) kills \(t_1-t_0^2\). The ingredient making the return possible is the hyperbolic Ax-Lindemann theorem in the **algebraic moduli of the abelian varieties**. No algebraicity of an analytic period image of vector bundles is being assumed.

## The image in the Siegel moduli space

Use a full symplectic level at least three, with the marking fixed locally. Write \(S\) for the connected Siegel moduli space and \(\pi\) for its uniformization. In the bounded matrix domain centered at the Gaussian point the holomorphic graphs of [our marking](TRACE_BOUND.md) are linear in \(t\). The seven symmetric matrix directions are \(g_j\epsilon\) up to a fixed sign or transpose. The coordinates on cohomology used here differ from rational ones by a matrix over \(\mathbb Q(i)\) up to a common scale.

Let \(W\) be the Zariski closure in \(S\) of the image of the germ (1) or (2). We show that the entire seven-variable germ maps into \(W\). In the bounded domain each of the given curves is a germ of an irreducible algebraic subvariety in the sense of [Klingler, Ullmo and Yafaev, Definition 1.5 and Theorem 1.6](https://www.numdam.org/item/10.1007/s10240-015-0078-9.pdf#page=2). Take the component through the center. It lies in \(\pi^{-1}W\) by analytic continuation. Enlarge it to a maximal irreducible algebraic subvariety of that preimage. The theorem makes this a preimage component of a weakly special subvariety.

Such a component is the orbit of a semisimple rational subgroup \(H\) with Lie algebra stable by the Cartan involution at the base point, by [Pila and Tsimerman, Lemma 2.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v179-n2-p05-p.pdf#page=5). Use the Gaussian point as the base point, which is possible by transitivity and conjugating the Cartan involution inside the subgroup. A change of lift by the arithmetic group preserves rationality.

We give details about linearity and the rational coordinates, since ordinary complex linear independence alone would not suffice in (2). At the Gaussian point split cohomology into holomorphic and antiholomorphic columns. The Cartan decomposition of the symplectic Lie algebra splits the diagonal and off-diagonal blocks. For the subgroup the off-diagonal part acts as its real tangent space. The orbit is complex. For each tangent matrix \(D\), the real off-diagonal matrices for \(D\) and \(iD\) therefore both belong to its Lie algebra. Combining them over \(\mathbb C\) separates the lower matrix \(N_D\) alone, and the conjugate upper matrix. Thus the complex tangent space consists exactly of the \(D\) with \(N_D\in\operatorname{Lie}(H)_{\mathbb C}\). These are linear equations over \(\mathbb Q(i)\). Moreover \(\exp(N_D)=1+N_D\) sends the base point to the graph of \(D\), in this chart. For small \(D\) the resulting point belongs to the orbit. Indeed the local equations of the orbit vanish on the real subgroup acting on the base point, hence on its local complexification by the identity theorem. The complex dimensions agree, so the whole orbit germ is linear in the graph chart.

For (1) the seven Taylor coefficients span the seven directions. For (2) the Lie algebra contains both the lowering by \(g(z)\) and the conjugate raising. As in [the numerical ray calculation](DIRECTIONS.md), their double bracket supplies the lowering by
\[
       g(z)g(\bar z)g(z)=(z\cdot z) g(\bar z)-2(z\cdot\bar z)g(z).
\]
Thus the tangent contains both \(z,\bar z\) in the seven coordinates. A row over \(\mathbb Q(i)\) killing both must vanish, by conjugating the second equality and separating rational real and imaginary rows in the first. This puts the entire seven-plane in the tangent space. This argument includes real directions without requiring independence over a transcendental field.

It follows that the seven-variable germ maps into \(W\). The formal map from the complete ring \(A\) factors through this algebraic \(W\) as well. Crucially the generic point of the arc maps to the **generic point of \(W\)**. Indeed an algebraic equation vanishing in its field \(\mathbb C((x))\) vanishes as an analytic germ and hence on \(W\). This concerns algebraic functions on the moduli space, even when the equation on the graph has a nonalgebraic power series expansion.

## Moving the class while preserving the marking

Boundedness in the test gives a bundle throughout \(\mathbb C[[x]]\) by the same Quot and strong approximation argument as in [the generic return](GENERIC_RETURN.md). Push to the abelian scheme, correct and transform as in equation (1) of [the Gaussian projector](GAUSSIAN_PROJECTOR.md). The operations needed at this point use only the polarization and the cuts on the arc. They give an ordinary rational K-class on the abelian scheme over the arc with central second character \(Z\). The zero rank and first character before the push are obtained by subtracting five or by the Adams projection. The Gaussian endomorphism of the total family will only be used after returning to all variables.

Write this class on the generic fiber as a rational linear combination of bundles. Spread these data from \(\mathbb C((x))\) to an integral finite type scheme \(U\) over \(F_0=\mathbb C(W)\) with a map from \(\operatorname{Spec}\mathbb C((x))\). This uses only the universal abelian scheme over the generic point of \(W\). One can spread presentations and restrict to the open of local freeness as in the generic return. In particular the fourfold need not descend to \(F_0\).

Let \(\mathfrak p\) be the kernel of \(A\to\mathbb C[[x]]\). The ring \(A_{\mathfrak p}\) is an \(F_0\)-algebra by the generic-point assertion. The scheme \(U_{A_{\mathfrak p}}\) contains the chosen field point over \(\mathfrak p\). It is flat over \(A_{\mathfrak p}\), by base change from the field \(F_0\). By going down there is a generization of that point over the generic point of \(A\). This is the step in which mere containment of the arc in an arbitrary larger algebraic locus would not suffice.

Over this pulled-back scheme the marked cohomology comes from the abelian scheme over the strictly henselian \(A\). Its sections given by Chern classes are constant on a connected component by [the proper smooth base change argument](GENERIC_RETURN.md). Take the closure of the generization. On this irreducible scheme we have the correct marked second character at the chosen field point, hence also at the generic point. In the nonempty generic fiber of this closure take a closed point over a finite extension of \(\operatorname{Frac}(A)\). The character remains \(Z\). Push down that finite extension and extend the class by coherent resolutions on the regular total space, as in the generic return. After dividing by the field degree this gives condition 1 of the Gaussian projector. The converse comes by restriction from its condition 2.

[Check 191](receipts/191_numerical_arc.json) tests the graph symmetries, every ordered Clifford triple, the rank of the polynomial arc, the square sum for the specified numerical direction and the two-block tangent calculation.
