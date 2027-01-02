# An actual monad deformation lowering the maximal slope

There are rank-two examples with nonzero primitive coefficient on **each** of the joined bases where the positive line disappears in an actual deformation on the complement of a curve. The slope decreases from an arbitrarily large \(p\) to \(4a\), with \(4a\) the slope in [the known presentation](OPEN_TWO.md). The construction works with that \(a\) fixed and all sufficiently large \(p\). It preserves the determinant and the whole K-class on the open set. It does not give a bound on \(a\) independent of the period order.

The curve being omitted contains a double curve in the singular scheme of the new special sheaf. The surface itself can stay smooth. Thus [the surface obstruction](ROW_RESCUE.md) cannot be extended to all nonreduced singular curves by assuming only a smooth surface. Its last vanishing condition has a concrete role.

## Constructing the data

Write \(D\) for the rank-two sheaf in [the two-row resolution](OPEN_TWO.md), \(C_0\) for its relative singular curve, and \(0\to T\to E\to D\to0\) for that resolution by bundles. Use \(L=H^p\). For all sufficiently large \(p>4a\) choose a general column \(\widetilde s:L^{-1}\to E\). The induced column \(s:L^{-1}\to D\) fits into
\[
                  0\to L^{-1}\xrightarrow{s}D
                        \xrightarrow{b} I_S L\to0                    \tag{1}
\]
for a smooth relative surface \(S\) containing \(C_0\). Regard \(b\) also as a map to \(L\). It agrees up to the determinant convention with wedging by \(s\).

Here are details concerning the general section. The new matrix \((T,L^{-1})\to E\) has one more row than columns. Away from \(C_0\) the column is a general section of a generated rank-two bundle after twisting. On the central curve the cokernel of \(T\to E\) on the fibers has dimension three, so a general column is nonzero in those fibers everywhere on the curve. This follows by the codimension three of failure in the section space at each point. Locally reduce the old matrix to a column \(d=(f,g,z)^t\) defining the old curve. The new column can be made \(e_3\) by a change of frame, changing the three entries by an invertible matrix. The surface has equations \(f,g\) and \(z\) cuts out the curve in it. The three differentials are independent there. Thus the expected surface is smooth on the central fiber, also along \(C_0\). Generation of \(E(p)\) and the usual relative Jacobian criterion give the assertion over the base, by properness. The local Koszul identification of the cokernel of the enlarged matrix gives (1) with the determinant line indicated. This proof works also when the base has nilpotents.

Put \(N=\det N_{S/X}\), using the relative surface in the family. The extension in (1) gives a section \(u\) of \(N L^{-2}\) cutting out \(C_0\) on \(S\), by the three-entry chart. Take a general \(k\in H^0(X,L^2)\) on the family. Write \(T_k=V(k)|_S\), a relative curve, and remove the closed set \(C_0\cup T_k\) from the fourfold family. Denote the resulting open by \(U\). The cut on the surface is smooth on the center and has no common component with the old curve. In particular \(k\) is a unit locally along \(S\cap U\).

## The product is zero on the whole base

With an independent scalar parameter \(t\), use the complex
\[
 L^{-1}\xrightarrow{\alpha} D\oplus L\oplus L^{-1}
                              \xrightarrow{\beta}L,\qquad
       \alpha=(s,-k,-t)^t,\quad \beta=(b,t,-k).                       \tag{2}
\]
Thus \(\beta\alpha=bs-tk+kt=0\). For a complex of **bundles** on the entire family replace the source by \(T\oplus L^{-1}\), the first middle term by \(E\), add the old columns \(T\to E\) and use \(\widetilde s\) and \(b\circ(E\to D)\). The same product is zero, including on those old columns. On \(U\) this is a monad for every \(t\). The older columns are injective as a subbundle there. For the remaining row and column, where \(k\) is invertible both rank conditions follow at once. Where \(k\) vanishes the open misses \(S\), so \(s\) is a subbundle inclusion and \(b\) is surjective. The cohomology is a bundle of rank two with the class and determinant of \(D|_U\) in the whole family with parameter.

For \(t\ne0\), eliminate the third summand of the middle term by the column and then solve the row for its second summand. Explicitly the representative \((v,l,y)\) in the kernel gives \(v+t^{-1}s y\) in \(D\), invariant under the column. Thus these fibers have the original maximal slope \(4a\) on their central fourfold.

## The fiber at zero

At \(t=0\) the class of \((0,l,0)\) embeds \(L\) in the cohomology as a sheaf on \(U\). Projection to the last entry gives its quotient \(I_S L^{-1}\) on this open. Indeed the equation is \(bv=ky\). Off \(S\) the map \(b\) is onto, and on \(S\cap U\) multiplication by \(k\) is invertible. When \(y=0\) one uses \((s,-k,0)\) to reduce to the claimed line.

More precisely the extension on \(U\) is the restriction of the pullback of (1) by \(k:I_S L^{-1}\to I_S L\), followed by pushout by \(k:L^{-1}\to L\). Both operations can be made on the whole family. Its local class is
\[
                            w=k^2 u\in H^0(S,N L^2).
\]
On the center the middle sheaf of this extension is the reflexive extension from \(U\), by the local length-one resolution with column \((f,g,w)\). Its singular scheme on the surface is the divisor \(C_0+2T_k\). The line \(L\) is saturated and the quotient has degree \(-p\), so the central maximal slope is **exactly \(p\)**. The second character is \(b_{\rm coeff}Z|_X\), where \(b_{\rm coeff}>0\) denotes the fixed tower integer, with no dependence on \(p\). This follows also by (1), since the two end terms just exchange the roles of the line twists in the two extensions. The character in degree two does not see the missing curve.

The square relation of [the row test](ROW_RESCUE.md) is now \(v^2=w u\) with \(v=ku\). On the double curve away from \(C_0\) its class modulo \(w\) is nonzero with zero square. The local ambiguity is realized by an actual loss of the positive line. No new bounded family has been presumed in this example. Both the high and the lower slopes are measured on the central fourfold at the same period order.

[Check 266](receipts/266_double_curve.json) checks the product with the old columns, the quotient for nonzero parameter, the two local charts, the multiplicity of the new curve and a sign change that leaves the two special terms unchanged but breaks the product in the family.
