# A four by four determinant with vanishing obstruction square

On the fourfold \(X\) of [the slice construction](SLICE.md) one can obtain all of the following at once.

* The determinant is a \(4\) by \(4\) map \(\mathcal O_X^4\to V\). It is transverse, with one node relation, and the primitive pairing has magnitude \(c\,t^{12}12!\,161280/5\).
* The reverse group \(H^2(X,\mathcal Hom(V,\mathcal O_X^4))\) has dimension **3,840**. The square \(o_V^2\) in degree four vanishes for every spin direction.
* The determinant lifts over the six coordinates. A deformation retaining defect still forces the seventh coordinate to vanish, even on a ramified analytic arc.

The last assertion has a different reason from the vanishing of the reverse group. The same divisor has a presentation by a quotient of a sheaf with singularities at points. The order of the twists in that presentation matters. The construction uses only restrictions of the regular input in the first step.

## Removing endomorphisms visible after the canonical twist

Take \(T=V_0|_X\) of the preceding construction, before the high determinant twist. Set \(K_X=\omega\) and \(H=\theta|_X\). We will write \((n)\) for the \(nH\) twist. Use a sufficiently large cut degree \(t\) as in that construction, so that the cross first Ext groups vanish. First take the kernel
\[
                0\longrightarrow G_0\longrightarrow T
                    \longrightarrow\bigoplus_{x\in Z_0} k_x\longrightarrow0
\]
at a finite set of distinct points. Choose the quotient rows so that
\[
                  \operatorname{Hom}(G_0,G_0\omega)=H^0(\omega)1 .
\]
Indeed such a map extends off the points to a unique map on \(T\) by Hartogs. At each point the kernel hyperplane of the row must be preserved. Any nonscalar section of \(\operatorname{End}(T)\omega\) fails this for some row at a fresh point, so one can cut down the finite-dimensional space until only scalars remain. This process uses at most \(h^0(\operatorname{End}(T)\omega)-h^0(\omega)\) points. The modification leaves the first three characters unchanged.

Successively take kernels for \(j=1,2,3\):
\[
       0\longrightarrow G_j\longrightarrow P_j
          \longrightarrow G_{j-1}(n_j)\longrightarrow 0,\qquad
       P_j=\mathcal O_X^{\,\operatorname{rk}G_{j-1}+4}.
                                                               \tag{1}
\]
Take \(n_j\) sufficiently large after all earlier choices, and use general sections. The bundles or sheaves \(G_j\) for \(j\ge1\) have rank four. Outside the points, failure of surjectivity has expected codimension five, so is avoided by the incidence dimension bound. At each point the minimal free resolution ranks, starting with the number of generators, are successively
\[
          (R+3,6,4,1),\qquad (7,4,1),\qquad(5,1),\qquad (4).
\]
The first row comes from the Koszul resolution of the ideal of a point with \(R-1\) free summands. At each step the excess generators give a free summand in the kernel. Thus the available sections suffice, and \(K=G_3\) is locally free.

The identity \(\operatorname{Hom}(G_j,G_j\omega)=H^0(\omega)1\) persists. For \(A=G_{j-1}(n_j)\) we have \(\operatorname{Ext}^1(A,P_j\omega)=0\) by Serre duality and vanishing. Extend the composite \(G_j\to G_j\omega\to P_j\omega\) to \(P_j\). The endomorphism induced on \(A\) is scalar by induction. After subtracting that scalar section the extension takes values in \(G_j\omega\). We may arrange \(H^0(G_j\omega)=0\). Indeed choose disjoint finite sets of ordinary points, one set per generator, each detecting all sections of \(\omega\) by evaluation. For large \(n_j\) prescribe values of the generators with only the specified generator nonzero on its set. There is then no relation with coefficients in \(H^0(\omega)\). This is an open condition and hence holds simultaneously with general surjectivity. The same argument works with the trivial twist, or one can multiply by a nonzero canonical section.

Set \(V=K^\vee\). Its first character is polar. Modulo \(H^2\) in the sense of multiples of the polarization square, its second is \(-cZ\), by the three subtractions. For every spin direction \(o_V\) has zero trace and its square has zero trace, by the character identities. The trace of the square here uses the intrinsic first-order deformation of \(X\). Indeed the obstruction is contraction of the Atiyah class with that Kodaira-Spencer class, so its squared trace is the twice contracted second character. Both the polarization and the restricted \(Z\) remain Hodge, and the contraction commutes with restriction from the ambient simultaneous deformation. Alternatively use the two traces on (1) and the corresponding traces on \(T\), since the points contribute nothing in these degrees. By Serre duality \(\operatorname{Ext}^4(V,V)_0=0\), from the preceding Hom calculation. Hence \(o_V^2=0\).

## The two presentations of the divisor

Write \(A=G_2(n_3)\), \(P=P_3=\mathcal O_X^8\). Project \(P\) generally onto \(\mathcal O_X^4\) with constant kernel \(Q_0\simeq\mathcal O_X^4\). Restrict the projection to \(K\), and take the dual for the stated determinant. The same cokernel \(C\) of the map before dualizing has two resolutions
\[
             0\to K\to\mathcal O_X^4\to C\to0,\qquad
             0\to Q_0\to A\to C\to0.                                \tag{2}
\]
Indeed both cokernels are \(P/(Q_0+K)\). The maps are generically injective and the sources are torsion free.

Off \(Z_0\) the general projection is transverse to the rank strata by fiberwise surjectivity of the parameter space. At a point in \(Z_0\) the inclusion \(K\to P\) has three free identity columns and one column of four regular parameters, in local frames. This follows from the last Koszul differential and the three excess generators. A general projection gives rank three there, and its determinant has nonzero differential. Variations of the local frames contribute nothing further to the linear term in the determinant, since the parameter column vanishes at the point. Thus the only singularities are ordinary nodes away from \(Z_0\).

The reverse group has dimension \(4\cdot8\binom{16}{2}\) since \(H^2(K)\simeq H^2(P)\) by (1), and weak Lefschetz applies. Still, the nodes have just one relation for the adjoint evaluation. Here are details of the vanishings needed to count them. Write \(L=\det V\) and \(M=\omega L\). The degree of \(L\) as a twist grows as \(4n_3\) plus a fixed constant, up to a fixed line. In particular \(L\) is ample. For all sufficiently large \(n_3\) one has
\[
   H^{>0}(K^\vee M)=0,\qquad
   H^{\ge2}(K M)=H^{\ge2}(\operatorname{End}(K) M)=0 .
\]
For the first, dualize (1) to the sequence
\(0\to A^\vee\to P^\vee\to K^\vee\to T_0\to0\), where \(T_0\) is supported on the finite set. After twisting, positive cohomology of \(A^\vee M\) and \(P^\vee M\) vanishes. The second assertion for \(K M\) follows directly from (1). For the endomorphisms tensor the dual sequence by \(K M\), using \(H^{\ge3}(K M A^\vee)=0\). To see the latter use (1) tensored by \(M A^\vee\). The Tor error is supported at the finite set, and both other terms have vanishing positive cohomology since their fixed sheaves are twisted by degrees tending to infinity. The stated groups now follow from the short exact sequences of images.

In the determinant resolution twisted by \(M\), the only contributor to degree one is \(H^4(\omega)\) in position \(-3\), and all its possible differential targets vanish. This gives defect one, with full support by [local duality as in Wave 2](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The number of nodes is positive for large \(n_3\). Indeed \(c_2(V)^2-c_1(V)c_3(V)=c_2(A)^2-c_1(A)c_3(A)\), with leading term \(20n_3^4 H^4\). The kernel incidence of the dual map gives \(p:Y\to X\), the small resolution followed by inclusion. With \(\mathcal L=\mathcal O_Y(1)\) we have \(p_*c_1(\mathcal L)=c_2(V)\). The primitive component is \(cP_0/5\), and \(\mathcal L\) pushes to \(C\) with no higher direct images. For the last assertion push the Koszul complex on \(X\times\mathbb P^3\) twisted by \(\mathcal O(1)\). Only the terms \(K\to\mathcal O^4\) survive.

[The integer and fraction check](verify_81_kernel_slice.py) computes the resolution ranks, a local Jacobian and a failed projection, the Chern formula by both presentations, and the cohomological degree ranges. [Its examples](receipts/81_kernel_slice.json) evaluate the polynomial counts, without asserting effective Serre thresholds.

## What a persisting relation would lift

Over the six coordinates, lift the points and their quotient rows, then the generators in (1) by Serre vanishing. The determinant and its nodes lift by the same local transversality. Conversely consider any small analytic arc retaining the defect. It preserves all nodes by the full-support argument. We first show that \(C\) lifts along that arc.

Locally at a node, the critical point varies and the analytic Morse lemma with parameters identifies the equation with the fixed ordinary node. Here one can translate the critical point and diagonalize the resulting nonsingular analytic quadratic matrix by an analytic change of variables. Insert the chosen small resolution in those disjoint neighborhoods and glue along the smooth locus. This gives a proper smooth analytic family of resolutions. Properness is local on the target of the modification, and the hypersurface family is proper.

For each nearby resolution \(p_s:Y_s\to X_s\) the pullback
\[
                        H^2(X_s,\mathcal O)\to H^2(Y_s,\mathcal O)
\]
is an isomorphism, and likewise in degree one. Indeed a small resolution of a node has direct image the structure sheaf with vanishing higher direct images. Locally this follows from the model of the total space of \(\mathcal O(-1)^{\oplus2}\) on a projective line by the homogeneous expansion, or from the same incidence Koszul complex at the node. Use the divisor restriction sequence and Kodaira vanishing on the fourfold.

Transport \(x=c_1(\mathcal L)\) in this smooth family. Its pushforward stays of type \((2,2)\) because it is the fixed combination of the polarization square and \(Z\). Its image in \(H^2(Y_s,\mathcal O)\) vanishes. Indeed pair with every pullback of \(H\) times a holomorphic two-form on \(X_s\). The integrals vanish by the pushforward. On \(H^2(X_s,\mathcal O)\) the resulting pairing is the integral against \(H[D_s]\), a positive multiple of \(H^2\), and is nondegenerate by hard Lefschetz. These integrals test the image in structure sheaf cohomology by taking the \((0,2)\) component. This proves the assertion.

The exponential sequence now lifts the line locally in the base. For detail, shrink to a contractible Stein disk. The structure sheaf cohomology in degrees one and two gives locally free direct images commuting with base change, by the constant dimensions just proved. Thus \(x\) maps to zero in the total structure sheaf cohomology by the Leray sequence. Choose a line with class \(x\) and correct its central restriction by lifting a class in \(H^1(\mathcal O)\). This gives the specified line at the center. Pushing over successive thickenings gives flat lifts of \(C\). Indeed its higher direct images at the center vanish, so exactness under small extensions and flatness follow by induction.

## Passing the lift back through (2) and (1)

Here is the elementary deformation argument we need. Suppose \(0\to Q\to A\to C\to0\) on the smaller base, and \(\operatorname{Ext}^2(A,Q)=0\) on the central fiber. A lift of \(C\) across a small extension allows a lift of the exact sequence. Also for \(0\to K\to P\to A\to0\) with \(\operatorname{Ext}^2(A,P)=0\), a lift of \(K\) allows a lift of that sequence. All sheaves in these assertions are flat over the respective bases.

For clarity, the usual obstruction of a flat sheaf \(D\) across a small extension \(i\) with kernel \(J\) is the natural boundary from \(D\) to \(D_{\rm central}\otimes J[2]\) in \(Li^* i_*D\) truncated to degrees \(-1,0\). Vanishing permits a lift. Indeed by adjunction a lift is an extension of \(i_*D\) by the kernel sheaf inducing the identity on the Tor term. The exact sequence for the truncation gives that condition and the free transitive action of the first Ext group. Flatness follows by the square-zero flatness criterion. These are also the obstruction and difference constructions in [Stacks, deformation theory](https://stacks.math.columbia.edu/tag/0DIS). The boundary commutes with morphisms and with extension classes. For the latter, take the triangle of the short exact sequence after derived pullback. Its cohomology sequences in degrees zero and minus one are short exact by base flatness. Truncating therefore gives the triangle of two-term truncations, and the connecting morphisms commute up to sign.

In the first assertion the obstruction of \(Q\) composed with the extension class of \(C\) by \(Q\) is zero, since \(C\) lifts. This composition is injective on the possible obstructions by \(\operatorname{Ext}^2(A,Q)=0\). Lift \(Q\). The remaining obstruction to lifting the extension is in \(\operatorname{Ext}^2(C,Q)\otimes J\). Varying the lift of \(Q\) changes it by composition from \(\operatorname{Ext}^1(Q,Q)\otimes J\), which surjects by the same vanishing. This follows directly by taking the boundary for the lifted \(Q\) and using additivity of extensions. In the second assertion use the inclusion of \(K\) to detect the obstruction of \(P\), by injectivity into \(\operatorname{Ext}^2(K,P)\otimes J\). After lifting \(P\), change the lift by \(\operatorname{Ext}^1(P,P)\otimes J\) to kill the lifting error of the inclusion in \(\operatorname{Ext}^1(K,P)\otimes J\), again a surjection. Its cokernel stays flat by reduction to the smaller base and the flatness criterion.

Apply the first assertion to the second sequence in (2). The required group vanishes by Serre duality and large \(n_3\). We get a lift of \(G_2\). Apply the second assertion to (1) for \(j=2,1\) successively, undoing each polar twist. Finally \(\operatorname{Ext}^2(\bigoplus k_x,T)=0\) by codimension four, giving the lift of \(T\). This works at every order, starting with the specified central sequences. By the [line projector argument](SLICE.md) the seventh period parameter is zero. Thus the second presentation of this very small matrix retains the earlier lifting constraint even though the displayed reverse group is large and the obstruction square vanishes.
