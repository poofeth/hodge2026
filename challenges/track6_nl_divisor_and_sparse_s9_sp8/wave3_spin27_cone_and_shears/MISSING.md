# The first common obstruction on the fixed fourfold

There is a single monomial to test after [the common six-jet](JETS.md), with a **vector** of obstruction coefficients. For the [rank-eight choice](FIXED.md), vanishing of that vector is equivalent to unramified extension of the two original ambient bundles representing the integral class through degree seven. The equivalence concerns the given jets of those bundles. It is stronger than extending their difference in \(K_0\). It does not decide that vector for an arbitrary preimage in the descent theorem.

## One missing monomial

Put \(m=t_0\cdots t_6\), using \(\mathfrak m\) for the maximal ideal. The extension in question is
\[
            C=A/\mathfrak m^8\longrightarrow C'=C/(m)
\]
with kernel \(\mathbb C m\) killed by the maximal ideal. There is a map \(R\to C'\) compatible with the period coordinates. Use the common polynomial through degree six. For each degree-seven monomial except \(m\), take its coefficient on the branch omitting the least index absent from the monomial. This is multiplicative. For terms involving a private seventh-degree coefficient the other factor contributes only its common constant, and every other product uses the shared lower terms. The composite from \(A\) is the natural quotient. In particular this gives an actual \(C'\)-lift of all chosen data with no change in the common rank or sections. It selects coefficients and need not agree in degree seven with every branch on an overlap.

The obstruction to extending to \(C\) is independent of this selection. In a local system of analytic equations for the data, any change in degree seven affects that homogeneous part only via the same central derivative, coefficient by coefficient. Thus changing other degree-seven coefficients leaves the class at \(m\) unchanged. The identical argument applies in local bundle transition matrices and their triple products.

For the determinant, use the fixed polar line \(L=H^{8l}\) on the chosen family of cuts. Near each central node \(z\) solve the four gradient equations in relative coordinates. Their point derivative is invertible. Take the critical value of the section at the resulting point and keep its coefficient at \(m\), using the common polynomial of sections with any lift to \(C\). Denote the resulting list by \(v\). Lower-degree critical values and all other coefficients in degree seven already vanish. Changing the lift by \(m\) times a global central section changes \(v\) by its evaluation at the nodes. Indeed the change in critical point multiplies the central gradient, which is zero. Thus the test is
\[
     [v]=0\quad\text{in}\quad
     \operatorname{coker}\big(H^0(X,L)\longrightarrow
                       \bigoplus_{z\in\Sigma}L_z\big)
                  = H^1(X,I_\Sigma L).                               \tag{1}
\]
The equality uses the high twist. This cokernel is distinct from the one-dimensional defect for \(K_X L^2\). For example a translation of local Schur coordinates can give a nonzero coefficient at the old origin with zero critical value. [Check 110](receipts/110_mixed.json) has the values \(-4\) and zero there. Adding \(m\) by itself escapes all seven branch tests. The sample evaluation matrix detects it in the joint problem. This is a planted local failure, not an evaluation on the actual global determinant.

## Which bundle obstructions give the vector

Choose an integral representative
\[
                         y_R=[D_+]-[D_-]
\]
on the abelian scheme from [the fixed class argument](FIXED.md). Choose the cuts sufficiently high **after** fixing these two bundles. Use the Koszul combination in that argument to make both sides \(E,F\) globally generated on the fourfold, taking the auxiliary powers sufficiently high after the cuts. Thus every summand is a polar twist of \(D_+|_X\) or \(D_-|_X\). At the center
\[
   H^{>0}(E)=H^{>0}(F)=0,\qquad
   H^q(E^\vee)=H^q(F^\vee)=0\quad(q<4).
\]
Serre vanishing and duality give these simultaneously. Write \(U,K\) for the two rank-four summands of \(V\) in (1) of that proof. They have presentations
\[
          0\to\mathcal O^k\to E\to U\to0,\qquad
          0\to K\to\mathcal O^h\to F\to0 ,
             \qquad k=r-4,\quad h=r+4 .
\]
Every object over \(C'\) here comes by the same choices from \(R\).

For a bundle \(D\) write \(o(D)\in H^2(\operatorname{End}D_0)\) for its obstruction at \(m\), suppressing the one-dimensional kernel. One gets this class by lifting transition matrices and taking the errors of their triple products. Vanishing is equivalent to lifting by correcting overlaps. For a lifted morphism over \(C'\), its central map intertwines the two obstructions. This follows by comparing local lifts around a triple overlap, and applies to a shifted connecting map of complexes as well. We spell out both compression tests.

* If \(E\) lifts, the columns lift by \(H^1(E)=0\), giving a lift of \(U\). Conversely, if \(U\) lifts, the image of \(o(E)\) in \(\operatorname{Ext}^2(E,U)\) is zero. The map from \(\operatorname{Ext}^2(E,E)\) there is injective since \(\operatorname{Ext}^2(E,\mathcal O^k)=0\).
* If \(F\) lifts, the rows lift by \(H^1(F)=0\), giving a lift of \(K\). Conversely one can use the two-term complex \([\mathcal O^h\to F]\) in degrees zero and one representing \(K\). In its endomorphism complex the term of internal degree minus one is \((F^\vee)^h\), that of degree one is \(F^h\), and the middle is \(\operatorname{End}(\mathcal O^h)\oplus\operatorname{End}F\). Thus total degree two has only the middle cohomology of sheaf degree two in the first cohomology table. There is no incoming or outgoing differential there since \(H^2(F^\vee)=H^2(F)=0\) and the complex has width two. The obstruction maps to \((0,o(F))\) at this term. Indeed one lifts the two bundles locally and the displayed map locally. The overlap errors of the map are in internal degree one and the triple errors in degree zero. They are a total cocycle, whose degree-zero projection gives precisely the two bundle obstructions. Equivalently the derived connecting map \(F\to K[1]\) takes \(o(F)\) to the obstruction of \(K\) composed with that map, and the kernel comes from the zero group \(\operatorname{Ext}^2(F,\mathcal O^h)\). Hence \(o(K)=0\) forces \(o(F)=0\).

The obstruction of the split sum is diagonal even when off-diagonal corrections are allowed in the lift. The positive polar twists already lift, so they do not change the endomorphism obstructions. Finally
\[
 H^2(B,\operatorname{End}D_{\pm,0})
          \ \longrightarrow\ H^2(X,\operatorname{End}D_{\pm,0}|_X)
\]
is an isomorphism. In the Koszul resolution for the cuts the terms with negative twists have cohomology only in degree 16 by the high choice of \(t\). They contribute in total degrees at least four. The ambient errors restrict to the fourfold errors even when the cuts move. Combining these facts yields
\[
                o(V)=0
           \quad\Longleftrightarrow\quad
                o(D_+)=o(D_-)=0 .                                    \tag{2}
\]

For the last step take \(l\) sufficiently large after all these choices. Use the original eight by eight presentation with source \(\mathcal O^8\), target \(V\otimes H^l\), and line \(L\). The source lifts. The trace of the target obstruction vanishes since its determinant lifts. The injection of [the determinant resolution, Section 2](../../../docs/WAVE2_SPIN27_FIVEPLANE_BUNDLE_AND_FOURFOLD_GYSIN.md) applies to the small extension \(C\to C'\), using \(H^1(V\otimes H^l)=H^2(V^\vee\otimes H^{-l})=0\). It takes the bundle obstruction to the boundary of the local determinant discrepancies. Thus an equisingular lift forces \(o(V)=0\). Conversely, vanishing lifts the matrix by the first cohomology condition. One can keep the prescribed determinant isomorphism by the trace splitting in characteristic zero. The reduction to four columns changes neither the divisor nor (1). In particular
\[
                   [v]=0
                \quad\Longleftrightarrow\quad
                  o(D_+)=o(D_-)=0.                                   \tag{3}
\]
This equivalence tests the fixed six-jet, allowing the free degree-seven changes of sections. It does not exclude a different six-jet on the same central determinant.

The compatible \(K_0\) extension says that the two ambient obstructions have the same image under the boundary of their **classes** in relative \(K_{-1}\). It does not supply (3). The degree-seven obstacle cannot be removed just by increasing the last twist, modifying the polar generators, or taking the rank-four presentation of this same jet.
