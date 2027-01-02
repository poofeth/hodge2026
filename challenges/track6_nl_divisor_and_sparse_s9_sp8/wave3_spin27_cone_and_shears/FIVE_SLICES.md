# A common fourfold determinant for any finite collection of five-planes

For every finite collection of rational rotations of the five-coordinate slice below there exists **one** nodal fourfold determinant whose equisingular period image contains a neighborhood in **each** chosen slice. Here the determinant divisor is on a smooth fourfold \(X\) in the marked sixteenfold. Its small resolution has a divisor whose Gysin pushforward has a nonzero primitive part on the line of \(P_0|_X\). The determinant reduces to a four by four matrix. The rotations can be taken from a dense rational group acting on the seven period coordinates.

This includes all 21 coordinate five-planes on one central equation. In particular it allows four old coordinates and the seventh to vary independently, in all 15 ways. The [triple result](COORDINATES.md) used a common grid. Here the grids differ by slice. [The exchange identity](EXCHANGE.md) makes the central line bundle list agree exactly.

The order of the quantifiers is important. The central bundle, the cuts and the determinant can depend on the finite collection. The proof gives no uniform complexity bound as the number of chosen slices grows.

## Start from the moving split sum

Use the second spin chart of [Wave 2](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The graph axes in ordinary coordinates are, up to constants, \(Z_2\otimes I,\ I_{16},\ X_2\otimes C_j\) for \(1\le j\le5\). Here \(Z_2=\operatorname{diag}(1,-1)\) and \(C_j\) are the real words \(XII,ZII,JJI,JXJ,JZJ\). Take the first five graph axes. Write \(K\) for the invariant Hermitian matrices of this slice, as in EXCHANGE.

Take the six rank-448 systems of [the five-coordinate calculation](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md), Sections 3 to 5. The use of the **split** systems is deliberate. With \(u\) on the constant arrows and \(x_1,x_2,x_3\) on the other arrows, the split sum lifts over the graph with the last three active coordinates \(ux_1,ux_2,ux_3\). The two automatic coordinates are free. This is the step before the weight conjugation in Section 4 there, using [the ordinary curved equation](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). Its Chern characters are the same as those of the later filtered bundle.

One can work analytically here. Choose a large central twist, generators, and a local relative Quot space as in [the stable return](RETURN.md). The formal lift gives a formal point on the open bundle locus over the prescribed graph in variables \(u,x_1,x_2,x_3\) and the two free variables. Apply [analytic Artin approximation](https://arxiv.org/abs/1506.04717) to the local equations after substituting that graph, keeping the independent variables fixed. Agreement at the origin suffices. This gives an analytic lift of the split sum. Use the same variables on the six blocks. The image contains a neighborhood on the five-plane, since for nonzero \(t=(t_1,t_2,t_3)\) one may take \(u=\sqrt{\max |t_j|}\) and \(x_j=t_j/u\). These preimages approach the specified center. This is a surjection of germs and does not amount to an unramified section in the five variables.

## Four-dimensional supports

Write the six eight-by-four embeddings as \(D=I_4\otimes a+IJ\otimes b\) with \(kD^tD=2I\). Use the six rows of Section 5 of the five-coordinate calculation. Their images in both elliptic groups give orthogonal projectors
\[
                  J_D= I_2\otimes(k DD^t/2)\in K .
\]
For the 48 spatial reflections \(T\), of individual bundle ranks \(r_T\) with sum 448, let
\[
      M_{D,T}=-2k Z_2\otimes D T D^t,\qquad
      P_{D,T}=(4J_D-M_{D,T})/8 .
\]
The symbol \(T\) in these subscripts denotes a reflection, separate from the bivector operator \(T(Z)\). Each \(M\) is real and has eigenvalues \(4,-4\) on its support, each four times. It vanishes on the orthogonal complement. Thus \(P_{D,T}\) is a rank-four orthogonal projector. We have \(\sum_T r_T M_{D,T}=0\) for each \(D\). Set \(N_j=Z_2\otimes C_j\), \(j=4,5\). These two matrices also lie in \(K\).

In the matrix convention on \(\Lambda^2\) the identity is
\[
 \boxed{
   64\sum_{D,T}r_T\Lambda^2 P_{D,T}
      -7168\sum_D\Lambda^2 J_D
      +1536\sum_{j=4,5}\Lambda^2 N_j
        =-512\,T(Z).}                                                     \tag{1}
\]
Indeed replacing \(M\) by \(4J_D-M\) adds \(16\cdot448\,\Lambda^2J_D\) after summation. The mixed term vanishes by the zero means. The two remaining neutral families have six terms each at absolute scale sixteen. The sign on the right is the sign of second minors versus the character operator. [Verifier 94](verify_94_fourspaces.py) reconstructs the 48 projectors from the long and short roots and checks the entire matrix against the independent Clifford expansion. Dropping a support correction changes 28 entries. Reversing the sign within one projected vertex changes 90.

The last two sums on the left of (1) are signed products of invariant Hermitian matrices, hence are available in the correction part of (4) in EXCHANGE. Indeed every Gaussian Hermitian matrix is the moment of a signed rational ray list by polarization. The first sum requires a genuine moving construction. We give it next.

## From the split input to structure sheaves

Twist each of the six split moving blocks by the invariant scalar-on-support class \(-4J_D\). One may take multiplication pullbacks first and scale this twist accordingly, clearing denominators. Such an even invariant line extends along the graph, by the constant integral alternating form of type \((1,1)\) and a choice of symmetric representative. The central projectively flat blocks split into lines after a common multiplication. Specifically the input in Section 3 of the five-coordinate calculation is built from symmetric integral twists and normalized Poincare transforms, so the polarization pullback gives equal copies of symmetric lines after splitting. Any torsion choices can be cleared at the same time. Alternatively choose symmetric twists from the outset in the subtorus construction. Thus the central slopes are \(-\lambda P_{D,T}\) for a common positive integer \(\lambda\) equal to eight times a square, with multiplicities \(r_T\).

Take the relative Poincare transform along the full sixteenfold with its principal identification. For one such line let \(U=\operatorname{im}P_{D,T}\). After choosing \(\lambda\) sufficiently divisible the line is pulled back along the dual restriction \(B\to\widehat T_U\) from a negative line on \(\widehat T_U\). In Gaussian coordinates with lattice basis matrix \(D_U\) of \(U\) it has quotient matrix \(-\lambda(D_U^\dagger D_U)^{-1}\) in the real frame, so its pullback is \(-\lambda P_{D,T}\). All the supports here are real rational subspaces extended to \(\mathbb C\). Put \(d_U=\det(D_U^\dagger D_U)\).

The transform is a vector bundle on the embedded \(T_U\), pushed forward with shift \([-16]\), of rank \(\lambda^4/d_U\) and normalized class \(\theta|_{T_U}/\lambda\). One proof is to transform the quotient negative line first, using the negative inverse formula and index four. Pullback from the quotient adds the shift \([-12]\) and the embedding of its dual. This last assertion also follows directly by applying the inverse transform to the embedded bundle, restricting the kernel to the subtorus and using [Mukai's inversion theorem and polarization formula](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf).

Shift the complex back and pull by a common multiplication \(l\) clearing all polarization isogenies and denominators. The preimages are \(l^{24}\) translates of \(T_U\) by torsion points. The bundle splits there into equal lines with slope \(l^2\theta|_{T_U}/\lambda\). A common ambient twist removes this slope, leaving structure sheaves up to flat torsion. In particular, the normalized weight in the homology tensor of this list is proportional to \(r_T\) on the unit four-vector of \(U\). The factor \(d_U\) in the lattice volume exactly cancels the denominator in \(\lambda^4/d_U\). The additional factor \(l^{24}\lambda^4\) is common.

These operations are relative at the level of perfect complexes. When the derived central fiber is a sheaf in degree zero the complex is a flat sheaf near that fiber. One may prove the assertion on a finite locally free resolution by first canceling the terms above zero and then using the [local flatness criterion](https://stacks.math.columbia.edu/tag/00ME) from the left. The transforms on the initial smooth parameter chart and the smooth relative tori are perfect. On finite covers used below one can pull perfect complexes back and use the same criterion. Equivalently the explicit curve sheaves there have length-one resolutions on the transverse surface charts followed by the other regular equations. All direct images used for the Poincare transform are along proper smooth tori with a line kernel.

## Two transverse cuts by moving lists of hyperplanes

One needs cuts whose individual central components are subtori. The following construction supplies them with split central sheaf, including all contacts. On a moving auxiliary principally polarized sixteenfold use the complete-intersection curve and its flat sheaf from [the coordinate construction](COORDINATES.md), now using fifteen distinct torsion translates. Its central components are translates of the coordinate elliptic curves, with \(15!\) copies of each direction. The Poincare transform of an elliptic coordinate sheaf is the sheaf of the dual coordinate hyperplane shifted by \([-1]\), up to flat torsion for a translated curve. This follows by the product formula, or by transforming the embedded structure sheaf and restricting the kernel to the elliptic curve. Apply the shift \([1]\).

For a rational orthogonal frame use the transformed period on that auxiliary torus and pull the resulting complex back along the isogeny given by an integral multiple of the change of frame. This supplies a moving list of hyperplane sheaves. At the center it is the direct sum of structure sheaves of torsion translates of the kernels of the integral rows, up to torsion flat lines. The total divisor class is \(15!c^2\theta\) for a frame cleared by \(c\). This follows either from the sum of row projectors or from the degree of the isogeny on the polarization.

Choose two frames with every pair of rows, one from each, independent on every \(U\). These are finitely many nonempty open conditions. [Check 94](receipts/94_fourspaces.json) tests explicit integer frames with length multipliers 193,673 and 187,135. It checks all \(288\cdot16^2=73,728\) projected two-by-two Gram determinants strictly positive.

Tensor the four-space complex with the two hyperplane complexes over a common base. At the center every intersection is transverse and nonempty, since the map of a four-torus to the two elliptic quotients is surjective. The derived tensor product is the split sum of the structure sheaves of the resulting translated abelian surfaces with flat torsion twists. This statement holds for each choice of summands separately, even if different intersections coincide. No simultaneous embedding of the entire union in a smooth fourfold is needed.

The resulting plane measure, including the squared primitive lattice volumes, maps under \(\Omega\) to a positive multiple of
\[
                          \sum_{D,T} r_T\Lambda^2 P_{D,T}.
\]
Indeed the two total hyperplane classes restrict to multiples of \(\theta\) on \(T_U\). Integrating a degree-four test against their product there takes twice the trace of its wedge matrix on the unit two-planes in \(U\), with the sign convention of the integration tensor. In orthonormal coordinates this is just the sum over the six complementary pairs. Equivalently the dual tensor of \(\theta^2|_{T_U}\) is \(2\Lambda^2\pi_U\) with the lattice-volume factor already accounted for above.

Twist now by the ambient principal polarization and transform again. On each central surface the positive restricted polarization has index zero and rank of sections equal to its squared lattice volume. The pullback computation of [the projected curve product](EXCHANGE.md) turns it into precisely that many copies of the common line \(M_U\) for the resulting two-plane, after a common sufficiently divisible multiplication. Flat and translation torsion disappear. The final complex is a bundle by the central fiber criterion. This realizes the required plane measure by positive multiplicities. The first term of (1) is obtained after rational scaling, which is harmless because all copies will be cleared together.

## A finite collection of slices

Equation (1) now gives (4) of EXCHANGE with the fixed tensor \(W_0=-512T(Z)\). The same holds after rational spin rotations. More explicitly products of even numbers of Clifford unit vectors with rational coefficients preserve the marking's quaternionic structure and the tensor \(Z\). Coordinate permutations can be implemented up to signs by the usual products of Clifford plane rotations with an even number of quarter-turns, with additional signs immaterial for the subspaces. A rational similitude suffices, since a common integral multiple realizes it by an isogeny and its scale enters only the common line scale. The second chart is carried to the first by [the explicit intertwiner](verify_03_orbit.py), with scale squared eight and the same axis order. For a unitary map \(F\), the antilinear tangent transforms as \(A\mapsto F A F^t\), and a projected tangent plane transforms as \(U\mapsto F U\). Thus the plane measure and the invariant corrections rotate by the same unitary action. All matrices of the transported projectors remain Gaussian rational. One may transport the final line lists by multiplication pullbacks, making the final scales agree. If the chart or rotation has nonsquare similitude factor, multiply its matrix by a Gaussian rational scalar of reciprocal squared modulus where available. For the scale eight use \((2+2i)^{-1}\). This changes the common phase of all the tangent directions and leaves the subspaces unchanged.

The exchange construction makes one list for all the chosen slices. The polar addition changes none of the primitive pairing. The determinant on \(X\) of [the coordinate construction](COORDINATES.md), with sufficiently high twists after the common list has been chosen, has the asserted lift and defect one. The primitive coefficient on the resolution pushforward is a nonzero multiple of \(-512/5\) in the normalization \(P_0=5Z+8\theta^2\), with the positive multiple coming from the cleared square of the line scale and the integer repetitions.

In particular, for the 21 coordinate five-planes every local holomorphic equation in the seven period coordinates vanishing on the equisingular image must use at least six distinct variables in each monomial. All germs in this assertion have the same central determinant for that finite choice. The argument does not assert a smooth simultaneous seven-coordinate deformation.
