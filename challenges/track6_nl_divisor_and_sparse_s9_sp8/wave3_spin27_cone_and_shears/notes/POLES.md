# A local test at the critical inverse

No sublist of the 86 orbits of [the Wave 2r graph](TURNS.md) gives a nonzero equality case by the critical inverse of an irreducible square-zero flag system. The result holds with arbitrary multiplicities and matrix loops. It uses the second character alone. The numerical tests on the positive weights for the second and fourth characters in Wave 2r do not supply the local equations required here.

We state the test carefully since the critical transform has singular inputs. A lower bound for ordinary bundles on the regular locus need not be strict at a limit. We use a necessary equation at every input with just one lost rank.

## The operation and the conclusion

Use \(C_1,\ldots,C_5=(XII,ZII,JJI,JXJ,JZJ)\), \(P=C_4\), and the four remaining matrices \(C\). Put \(S=2P_U-I\). As in [the direction calculation](DIRECTIONS.md), a real symmetric spatial slope \(S\) means \(H\otimes S\) in the two elliptic groups. Use split lines or stable projectively flat vertices split by a common multiplication cover. Allow a common slope twist and common nonzero rational scaling before the operation, removed in the following normalization.

Let \(r_S>0\) be the total input rank at \(S\). Set
\[
 X_S(t)=S+tP,\quad d_S(t)=\det X_S(t),\quad
 V_S(t)=X_S(t)^{-1},\quad F(t)=\sum_S r_S d_S(t)^2,\quad
 \mu(t)=\sum_S r_S d_S(t)^2 V_S(t)/F(t).
\]
For \(t>1\) the output has normalized second character
\[
                K(t)=\frac1{2F(t)}
                   \sum_S r_S d_S(t)^2 h_{V_S(t)-\mu(t)}^2 .          \tag{1}
\]
Use \(F(1)>0\). The mean and (1) then have well-defined limits. Indeed \(d_S V_S\) is the adjugate. Keeping this term when \(d_S=0\) is essential. In the centered normalization of the 86-orbit calculation one uses \(P-2V_S\), giving \(4K\) after centering.

**Claim.** Given an irreducible \(b^2=0\) on any sublist of these flags, if \(\ell(K(1))=0\), then the support has just one slope and \(K(1)=0\). In particular if \(K(1)\ne0\) then \(7\tau_0+2\tau_1+\tau_3>0\). This also excludes equality after the trace average. The conclusion concerns this input graph and operation. It does not address arbitrary higher-rank stable bundles, or a new graph with additional flags.

## A necessary approximation at every vertex

For rational \(t>1\) we can apply the [regular Fourier transform](RETURN.md), Section "The inverse transform preserves the equation." For completeness, take a common multiplication cover to split the lines and clear denominators. Irreducibility may split on a cover. Choose a minimal nonzero invariant family. Its translates by the finite deck group span, since the span descends by averaging a projector and injectivity of Ext pullback. The sum is a direct sum of some of these translates by simplicity. All translates have the same rank at each slope, so the chosen family has the same rank proportions. This applies also after any additional common cover.

Twist by \(tP\) in the chosen units. The nondegenerate input lines all have index eight. The Poincare equivalence carries them with a common shift to simple projectively flat bundles with ranks proportional to \(d_S^2\), and slopes proportional to \(-V_S\). Indeed pulling back by the polarization isogeny of each line gives copies of its inverse, as in [Mukai, Theorem 2.2, (3.1) and Proposition 3.11](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf). The equivalence preserves the square and the coefficient subspace test. Split again on a common cover and select a simple factor as above. Center by a common line, using a further multiplication cover if necessary. Dividing by the resulting common rank and slope units gives exactly (1). The input and output have the same undirected slope steps by the inverse difference identity. We may use the full set of allowed steps even if actual coefficients on some steps vanish.

Put \(u_e u_e^t\), up to a nonzero scalar, for the spatial change on an edge \(e\) at \(S\). Define the fixed space
\[
              E_S=\operatorname{span}_{\mathbb R}\{u_e u_e^t:e
                       \text{ allowed at }S\}.
\]
On an output edge the spatial direction is \(X_S(t)^{-1}u_e\), since inversion changes a rank-one difference by this congruence up to a scalar. Apply the sum of squares [in the trace proof](TRACE_BOUND.md), equations (5) and (6). For a generator \(C\) the spatial matrix of the obstruction at this output slope is, in fixed units,
\[
             O_S(t)=\{C,V_S(t)-\mu(t)\},\qquad \{C,T\}=CT+TC .
\]
This is the symmetric-chart anticommutator of [the layer calculation](LAYER_MASSES.md). The other term in the residual is \(dd'h\). Its diagonal **trace at this slope** belongs to \(V_S(t)E_S V_S(t)\) in the same coordinates. Indeed every term uses a return along a single edge, hence a top two-form from that surface. Loop commutators have trace zero. Trace over all flat types and multiplicities at \(S\) and divide by their combined rank. The norm squared of this average is bounded by the average of the squared norms by Cauchy-Schwarz. The spatial-to-form linear map has a fixed positive norm comparison independent of \(t\), and complex coefficients can be replaced with their real parts for a real target.

It follows that, if \(\ell(K(1))=0\), there are \(D_S(t)\in E_S\) such that for each \(S,C\)
\[
         |d_S(t)|\,\|O_S(t)-V_S(t)D_S(t)V_S(t)\|\longrightarrow0.     \tag{2}
\]
Indeed the rank fraction is \(r_S d_S(t)^2/F(t)\) and the total squared residual in the same units tends to zero. It suffices throughout to take rational \(t\downarrow1\). This argument also gives \(\ell(K(1))\ge0\) by continuity. It needs no Fourier equivalence at a singular slope.

## An invertible vertex needs eight directions unless its centered slope is zero

Write \(X=X_S(1)\), \(V=X^{-1}\) at an invertible vertex. Both \(S\) and \(P\) are involutions with \(P\) of signature \((4,4)\). Thus \(U\) has dimension four here. In fact \(U\cap P_-\) and \(U^\perp\cap P_+\) lie in \(\ker X\), where \(P_\pm\) denote the two eigenspaces. Every neighbor has dimension three or five, so its matrix is singular, of rank exactly seven by the rank-one change. For an edge direction \(u\), \(Vu\) spans the kernel at the neighbor, by applying the update to \(Vu\) or the determinant lemma. Such a kernel line is in one \(P\)-eigenspace. More generally any kernel of \(S+P\) is stable under \(P\), since \(S v=-P v\) implies \(S P v=-v\).

We have \(\{P,V\}=I\), by multiplying \(XP+PX=X^2\) on both sides by \(V\). The limiting mean uses only invertible vertices. Therefore \(A=V-\mu(1)\) anticommutes with \(P\). Multiplying (2) on both sides by \(X_S(t)\) shows that
\[
                      \{C,A\}\in V E_S V                             \tag{3}
\]
for all four \(C\)'s, since \(E_S\) is closed.

If the edge images do not span both four-spaces, choose a nonzero \(x\) in one eigenspace orthogonal to every image. Then \(\{C,A\}x=0\) for all four \(C\). Taking its inner product with \(x\) gives \(\langle Cx,Ax\rangle=0\). The four vectors \(Cx\) are an orthogonal basis of the other eigenspace by the Clifford identities. Since \(Ax\) belongs there, \(Ax=0\). The original equations then give \(A Cx=0\) on that basis. Symmetry and anticommutation with \(P\) imply \(A=0\). Thus any regular vertex with fewer than eight incident directions must have **exactly** \(V=\mu(1)\). Inversion is injective, so at most one distinct regular vertex of this kind can occur.

## A vertex of rank seven needs five invertible neighbors

Suppose \(X=X_S(1)\) has kernel spanned by a unit vector \(k\). Write \(Pk=\varepsilon k\). On \(k^\perp\) the inverse remains bounded as \(t\to1\). Also \(X_S(t) k=(t-1)\varepsilon k\), so \(|d_S(t)|\) has a simple zero. Multiply the difference in (2) on its left by \(k^t X_S(t)\) and its right by \(X_S(t)\). The result tends to zero. Since
\[
 X_S(t)O_S(t)X_S(t)
       =X_S(t)C+C X_S(t)-X_S(t)\{C,\mu(t)\}X_S(t),
\]
we obtain the necessary inclusion
\[
              k^t C X\ \in\
                \operatorname{span}\{(k^t u_e) u_e^t\}_e .             \tag{4}
\]
The four rows on the left are independent. Indeed \(Ck\) form a basis of the opposite eigenspace, and \(X\) is injective there. All four rows annihilate \(k\). On the right every nonzero generator has strictly positive value on \(k\). Hence their span needs dimension at least five. A rank-one update \(X+\lambda u u^t\), \(\lambda\ne0\), is invertible precisely when \(k^t u\ne0\). This follows by expanding its determinant, since \(\operatorname{adj}X\) is a nonzero multiple of \(kk^t\). Thus **at least five distinct invertible neighbors** are necessary. This includes the extra dimension from the coefficient on \(k\) itself. Counting the four mixed directions alone would lose that dimension.

## The two counts on the largest component

By [the partition proof](TURNS.md), all used edges belong to one component. On any of the smaller components every vertex has degree below eight, so at most one invertible vertex can occur. That precludes a rank-seven neighbor by (4).

[Check 104](verify_104_poles.py) regenerates the largest component independently using its thirteen named representatives, the signed Pauli action, and both signs. It finds 6,020 vertices with 23,808 internal edges. Those counts equal the number of vertices and edges in the component of [check 103](receipts/103_turns.json), so even the full induced graph suffices here. Among all thirteen orbits only two contain rank-seven vertices. The [two-sign calculation](receipts/104_poles.json) gives the following exact bounds.

| Rank-seven orbit | Regular neighbors with full degree at least eight | Regular neighbors with full degree below eight | Maximum compatible regular neighbors |
| --- | ---: | ---: | ---: |
| B8_012 | 2 | 6 | 3 |
| B8_014 | 2 | 0 | 2 |

The six low-degree neighbors in the first row are DG_0123 flags. Each has just two incident edges within the component. Their inverses cannot all equal the same mean. In the second row even retaining both regular neighbors is insufficient. In either case (4) fails. Both signs are checked because conjugation may carry \(P\) to \(-P\).

Finally \(F(1)>0\) requires a regular vertex. Its only possible neighbors have rank seven. None are possible, so the connected support of an irreducible system is one slope and (1) vanishes after centering. This proves the claim. It rules out the suggested repair by changing the matrix kernels on this support, without requiring the weights from the orbit optimization or any precision assumption about that calculation.
