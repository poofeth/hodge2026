# A six-direction lift with a split sum of lines at the center

There is an ordinary bundle moving on the six-plane whose **central fiber splits into lines** and whose entire character is invariant under all seven period directions. Its first character vanishes. Its second has strictly positive coefficient on the primitive class \(P_0=5Z+8\theta^2\), modulo \(\theta^2\). This construction allows a base mapping onto the six-plane as a germ. It does not assert stability or a lift over all seven periods.

The reason to seek a split center is [the matching argument](LISTS.md). The [stable rotation](ROTATION.md) gives a different six-direction result. Its split presentation uses a distinguished equation direction. Here we need the simultaneous six-direction motion **before** passing to a stable or filtered center.

## The split complex

Use [the critical transform](SIX.md) with the three active parameters \(u x_j\), the two automatic parameters and the new parameter along \(P\). Keep the split input at the origin by stopping **before** the weight conjugation. The [all-orders calculation](TRANSFORM.md) applies over this substituted graph. Its image contains a neighborhood of the six-plane as a germ, since \(u\) and all three \(x_j\) can be made small simultaneously as in [the five-plane proof](FIVE_SLICES.md). The shift of the transform by eight is included. Its normalized character is \(\chi\).

We spell out two facts about the central summands. Fix the real order of the two elliptic blocks in the symmetric chart. A central summand is the pushforward of a projectively flat bundle on a torsion translate of a subtorus, shifted by \([-h]\). Its tangent space is two copies of a real rational space \(U\) of dimension \(8-h\), extended to complex scalars. Its normalized first class on that space has matrix \(H\otimes F\), for a real symmetric rational form \(F\) on \(U\), with \(H=\operatorname{diag}(1,-1)\). The bundle splits after a multiplication pullback on that subtorus into lines of this slope in the new scale, up to flat torsion.

For a direct verification, split the projectively flat inputs of [Wave 2](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) by a common source multiplication \(l\). Use symmetric twists and normalized kernels from the start, so that only torsion flat choices occur in this splitting. One can use this enlarged source directly in the transform. Replace \(E,R,d\) there by \(l^2 E,l^2 R,ld\), leaving \(T\) fixed. The matrix \(B\) in the transfer divides by \(l^2\), \(b\) stays unchanged and the curvature on each block multiplies by \(l^2\). Pullback of the original Ext classes has precisely this effect on the square. The change of source scales the integrated character by \(l^{32}\) and preserves the normalized character.

On each split input the spatial matrix after the source twist is proportional to \(Y=S+P\) of SIX. Write \(h=\dim\ker Y\), \(U=\operatorname{im}Y\). The full source line has index \(8-h\) off its connected kernel. The latter has dimension \(2h\). Up to a torsion twist the line descends to the quotient by the kernel, by restriction to the kernel and the dual quotient sequence. The descended line is nondegenerate. Its Fourier transform on the dual quotient has index \(8-h\), with opposite inverse slope. Pullback from the quotient adds the shift \([-2h]\) and the embedding of the dual quotient. This follows by inverse transform of the pushed bundle using the restricted Poincare kernel and [Mukai's inversion and polarization formulas](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf). The multiplication \(d\) on the target in the kernel takes preimages of these supports. The target twist adds \(H\otimes P\) on them. Subtracting the total shift by eight leaves exactly \([-h]\), and
\[
                     F=P|_U-2(Y^+)|_U ,
\]
where \(Y^+\) is the inverse on the image extended by zero. This formula follows equally by completing the square on the quotient. The polarization pullback formula applies to a nondegenerate line in its one nonzero cohomological degree. It gives the stated splitting, since a multiplication factors through the polarization isogeny. Torsion translations preserve the assertion about flat choices.

Now take the finite positive combination in [the exponential construction](BALANCE.md). It uses this very character, color changes of frame, the exchange of elliptic blocks, common isogenies, tensor products, translations and the \(h_Q\) twists. The symbols \(h\) for a corank and \(h_Q\) for a two-form are distinct. All color changes are real spatial maps acting identically on the elliptic groups. The exchange changes the sign of \(H\). The twists have the same two-block form. Thus all these operations preserve the paired spatial shape.

Translate factors of each tensor product by general **torsion** points. One can do so because only finitely many proper incidence conditions must be avoided. For every selection of supports the intersections are now transverse or empty, by the quotient maps in the last section of BALANCE. Nonempty intersections are torsion translates, possibly several components. On a transverse intersection the derived tensor product is the ordinary product of the restricted bundles with shifts added. The dimensions and signs above persist with \(h\) the sum of the coranks, \(0\le h\le8\). All central sums are still direct. After common multiplication we may use split lines on the supports. Intersections, restrictions and the preimages under multiplication keep flat choices torsion. The normalized character of the whole complex is now
\[
                             \exp(\lambda Z),\qquad \lambda>0.            \tag{1}
\]
We include any common multiplication already used in \(\lambda\).

The formal lift can be taken over the same substituted graph. Sign changes from exchanging groups preserve the substitution, and the color maps commute with the graph. For the passage to an analytic family, the negative self-Ext calculation at the end of BALANCE only uses the displayed dimensions, shifts and transverse products. It applies here also. More explicitly, between pieces of codimensions \(2h,2j\) the unshifted local Ext vanishes in degrees below \(\max(0,2h-2j)\) by the restricted Koszul resolution. The shifts give vanishing below \(|h-j|\). Thus one can use the smooth atlas and analytic approximation in TRANSFORM with independent variables \(u,x_1,x_2,x_3\) and the three other parameters fixed in the equations. This gives an analytic perfect family through the split central complex.

## A common twist that resolves every index

For a central piece on the support of dimension \(2r\), write \(r=8-h\) and \(a=\dim\ker F\). The inertia of its slope is
\[
                           (r-a,r-a,2a)
\]
in positive, negative and zero counts. Only the \(2a\) zeros require attention. A twist by a small scalar would change all of them with the same sign.

We use sixteen lists of rank-one forms. In each list take all 256 cyclic shifts and Hadamard sign changes of a single nonzero rational real vector in dimension 16. The signs are the 16 rows of the matrix \((-1)^{i\cdot j}\) for four-bit indices. Use the unit projector \(p_x=xx^t/(x^t x)\) for each vector in the list. The mean projector is \(I/16\). Choose the sixteen initial vectors so that for every kernel of dimension \(2a\) above, the restrictions of the first \(2a\) selected covectors form a basis for **every** choice of one element per list. Such choices exist over the rationals. For each selection the determinant is a nonzero polynomial since the changes of frame are invertible and the initial vectors independent variables. The simultaneous complement of the finitely many zero sets contains rational points. Equivalently, for each new vector avoid the finitely many proper linear subspaces on which a required projected span fails to grow.

Take a small positive rational \(s\). The correction to a slope is
\[
                 N=\sum_{b=1}^8 s^b(p_{x_{2b-1}}-p_{x_{2b}}).          \tag{2}
\]
This whole list moves over the polarized graph. For each of the sixteen factors use (2) of LISTS with one source and scalar source twist, clearing the norm and the scale there. The columns in each list have equal norm. The one-factor law is uniform, and its sign can be reversed by taking the dual bundle. Use a common multiplication \(m\) on the original complex and the line scale \(m^2\) for (2), so their slopes add in the same units. Tensor the sixteen bundles with the complex over the common base. The normalized character in the original units is
\[
          Y_s=\exp(\lambda Z)\prod_{b=1}^8
                                  (1-s^{2b}\theta^2/256).              \tag{3}
\]
Indeed the exponential of a rank-one form has just its first two terms, and averaging a single list replaces the projector by \(I/16\). The actual character has the additional action of multiplication by \(m\).

Here is an inertia proof valid for all selections. Choose a complement to the original kernel. On the kernel use the first \(2a\) restricted covectors as a coordinate system. In the matrix of the form rescale kernel coordinates \(2b-1,2b\) by \(s^{-b/2}\). The original kernel block stays zero, and the first \(a\) pairs of (2) tend there to \(\operatorname{diag}(1,-1,\ldots,1,-1)\). Their cross entries with the complement are \(O(s^{b/2})\). All higher terms tend to zero in every block. The original complement stays nondegenerate of inertia \((r-a,r-a)\). Thus after twisting every restriction has inertia \((r,r)\) for all sufficiently small \(s>0\). This also handles \(a=0\) and the point support. The list is finite, so the same \(s\) works for every summand.

[Check 96](receipts/96_indices.json) tests the initial 2,304 supports. With \(12Y\) integral, use an independent set \(C\) of its columns indexed by \(I\). The pulled spatial form is \(C^t P C-24(12Y)_{I,I}\). Its nullity is \(h\) on this list. Twisting only by twice the missing axis leaves 1,680 singular full transforms. The check includes exact congruences with opposite signs on representatives of every corank and all 45 possible pairs \(h,a\). Changing one sign lowers the total index to seven in each singular representative. The finite checks illustrate the inertia proof. They do not enumerate the tensor powers used in (1).

Apply the relative Poincare transform to the twisted complex and shift by eight. For each summand the transform of the line on its support has index \(r\), and the earlier shift contributes \(h\). Thus **all** terms have \(r+h=8\). Transform of a pushed line on a subtorus is the pullback from its dual by the restriction map. Translations add only torsion flat factors at the center. The resulting central complex is therefore a vector bundle. The family is a bundle near the central fiber since a perfect complex with locally free fibers concentrated in degree zero there is locally a bundle, by canceling the invertible terms of a free complex and using compactness. After one more common multiplication \(l'\) the central summands split into symmetric squares of lines, by the nondegenerate polarization formula and removal of the finitely many torsion factors. These are ordinary lines with rational slopes before the common scaling.

## The primitive coefficient after the transform

Use \(\mathcal F\) for the cohomological Poincare transform with principal identification. It is self-adjoint for the integration pairing on even cohomology by symmetry of the kernel. It commutes with the compact spin rotations, and with the polarized period action, since the alternating form defining the Poincare kernel is the mixed term of the principal form. Hence the transformed character is invariant in every degree. Its odd character degrees vanish by (3). In degree two the invariant space is spanned by \(P_0,\theta^2\) by [the trace calculation](TRACE_BOUND.md).

We need
\[
                       \mathcal F(P_0\theta^{12})=12!\,P_0 .           \tag{4}
\]
For a direct check write \(E_M=h_M^2/2\) in full Hermitian matrix notation. Use the coefficient of \(t^2\) in the second character of \(\mathcal F(\exp(\theta+t h_M))\). The exterior determinant formula gives the matrix of \(\det(I+tM)\Lambda^2((I+tM)^{-1})\) in the coefficient convention for \(E_M\). For a trace-zero involution this coefficient is \(\Lambda^2M-6I\), and for the identity it is \(91I\). By [the symmetric marking](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md), \(Z\) is a sum of the \(E_M\) on trace-zero involutions with total weight 48. Thus \(P_0=5Z+16E_I\) gives (4) since \(-6\cdot5\cdot48+91\cdot16=16\).

Let \(e_j\) denote the elementary symmetric functions of \(s^{2b}/256\) for \(1\le b\le8\). Put
\[
       R_j=\frac{\int Z^j\theta^{16-2j}}{16!}
           =(-1)^j\prod_{i=0}^{j-1}\frac{24-2i}{15-2i}.
\]
This follows from the Laplacian formula in BALANCE with \(L=i\theta\). Then
\[
 \begin{split}
 M_s&=\operatorname{rk}\mathcal F(Y_s)
      =16!\sum_{j=0}^8\frac{(-1)^{8-j}e_{8-j}\lambda^j}{j!}\,R_j,\\
 D_s&=\frac{\int \mathcal F(Y_s)P_0\theta^{12}}{12!\,161280}
      =\frac{16!}{161280}\sum_{j=0}^7
        \frac{(-1)^{7-j}e_{7-j}\lambda^j}{j!}\,(5R_{j+1}+8R_j).
 \end{split}                                                           \tag{5}
\]
The second equality uses (4), including the factorial. In the first line all terms are positive. In the second line the \(j=0\) term vanishes and all others are positive. Indeed \(5R_{j+1}+8R_j=-6j R_j/(15-2j)\). [Check 97](receipts/97_pairing.json) recomputes the 14,400 entries of (4), the primitive norm and the full coefficient lists in (5). At \(s=0\) the ratio \(D_s/M_s\) is \(1/(4800\lambda)\). The bundle construction uses **positive** \(s\), where the ratio stays positive.

Consequently the normalized primitive coefficient of the final split bundle is
\[
                         (l'/m)^4 D_s/M_s>0 .
\]
The factor \(m\) appears in the denominator since the rank uses input degree 16 and the second character uses degree 14. The slope rescaling and both transforms preserve equality of the full characters under any common compact spin rotation. This is the input to [the six-plane matching](SIX_SLICES.md).
