# On a shorter jet the equation need only kill cohomology

Use the [local homotopy test](CARTIER_COST.md) on the generic algebraic line. Suppose the given perfect complex is supported in codimension at least two. Write
\[
              R_h=K[x]/x^h,\qquad l=\lceil h/2\rceil .
\]
The following condition suffices for the same bound \(\log h>C(1+m)^4\) on the fourfold, with a changed constant.

* At the generic point of **each** surface of support, a common equation \(f\) of degree \(m\) kills every cohomology module of the **derived restriction** to \(R_l\). The equation is defined over \(R_l\) and is nonzero on the central variety.

There is no dependence on the ranks, amplitude, generic lengths, number of components or their degrees. One may instead use any \(l\) with \(2l-1\le h\) and the test \(\log l>C'(1+m)^4\). In dimension sixteen the same replacement holds with exponent sixteen and the generic points of codimension two. The shortening matters, as shown by [an explicit family of complexes](LAST_LAYER.md).

## A decomposition over a principal Artin ring

Let \(P\) be a bounded complex of finite free modules over \(k[x]/x^h\), for any field \(k\). If \(2l-1\le h\), then its reduction to length \(l\) is isomorphic as a complex to a direct sum of shifts of single free modules and two-term free complexes.

To see this, start at the leftmost differential. Use elementary operations over the length \(h\) ring to diagonalize. For every nonzero diagonal \(x^a\) with \(a<l\), the corresponding column of the following differential is divisible by \(x^{h-a}\), hence is zero at length \(l\). The diagonal pairs split off at that length. The remaining leftmost entries vanish there. Project away the selected columns at the **source** of the next differential over the long ring, retaining the rest of the complex. Its products are still zero. Repeat. This proves the claim even though the splitting need not hold at length \(h\).

Call a morphism zero on cohomology if every cohomology map is zero. Two successive such morphisms out of the reduced object have zero composite in the derived category of the length \(l\) ring. For a single free shift this holds with just one morphism, by the definition of cohomology. For a two-term summand restrict the first morphism to the terminal free shift. Since that restriction vanishes, the morphism factors through the remaining free shift by the triangle. Composing with the second gives zero. This is the only fact about such maps that we need.

## Returning to the ambient local ring

At a generic point of codimension-two support complete the local ring of the length \(h\) family. It has the form
\[
            B_h=S_h[[u,v]],\qquad S_h=k[x]/x^h ,
\]
with \(k\) the residue field of that point. Here the symbol \(S_h\) is local to this calculation. For instance choose a coefficient field containing \(K\) by lifting a separating transcendence basis and then the separable algebraic extension by Hensel lifting. Lift parameters \(u,v\) of the regular completed center. The indicated homomorphism is an isomorphism modulo \(x\) and hence on the filtered rings by flatness over the period ring. This uses smoothness and the local dimension two of the center at the point.

The completed complex \(P_h\) is perfect even as an \(S_h\)-complex. Its cohomology is finite over \(S_h\) by the support condition. The terms are flat over \(S_h\), so its Tor amplitude is finite. Equivalently take a minimal bounded-above finite free resolution over \(S_h\). Reduction to the residue field has bounded cohomology, so the resolution stops. The derived restriction \(P_l\) can be formed on either side since the ambient ring is flat. By the preceding decomposition, multiplication by \(f^2\) on it is zero in the derived category of \(S_l\)-modules, after trivializing the polar line.

We spell out the step from \(S_l\)-linearity to \(B_l\)-linearity. Restrict first to the polynomial ring \(D=S_l[u,v]\). The given perfect complex over the power series ring is the completion of a complex over the polynomial ring in the derived sense. Indeed take that very object by restriction of scalars. Its cohomology has finite length supported at the origin. The natural counit after derived extension to the completion is an isomorphism by flatness and the finite lengths.

Resolve the diagonal of \(D/S_l\) by its two coordinate differences. Tensor this three-term resolution on the right with \(P_l\). It produces the object over \(D\) in three successive terms, each a sum of copies of \(D\otimes_{S_l}^{\mathbf L} P_l\). The coordinate differences form a regular sequence even over \(S_l\), by changing polynomial variables. Exactness on the right is split before tensoring since the diagonal ring and resolution terms are right free. By adjunction, a morphism zero after restriction to \(S_l\) kills every map from any shift of one of these terms. Three successive such morphisms therefore have zero composite out of \(P_l\). Indeed factor the first through the quotient by the terminal term, as in the preceding two-term argument, then repeat. Taking all three maps to be multiplication by \(f^2\) proves
\[
                      f^6\operatorname{id}_{P_l}=0
                         \quad\text{over } B_l.                         \tag{1}
\]
The conclusion descends to the original stalk by faithful flatness of completion, since the group of maps is computed by a bounded Hom complex of finite free modules. Thus the local homotopy hypothesis holds on the shorter jet with equation \(f^6\), and [the pole argument](CARTIER_COST.md) applies.

[Check 272](receipts/272_half_jet.json) verifies the splitting range, tests changes of basis, gives the failed split immediately past the range, and checks the exponent accounting. This is a sufficient exponent. No minimality of six is claimed.
