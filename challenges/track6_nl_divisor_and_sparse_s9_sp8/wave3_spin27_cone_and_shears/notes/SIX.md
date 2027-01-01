# A six-dimensional lift of the exact character

The critical parameter from [the pair calculation](RETURN.md) gives an actual formal lift in **six of the seven** spin-period directions. The central object is a perfect complex on the marked Gaussian torus. With 14 opposite pairs of neutral lines included, its virtual rank is \(124\,554\,051\,612\) and its first two characters are
\[
                 \operatorname{ch}_1=0,\qquad
                 \operatorname{ch}_2=11\,811\,160\,064\, Z .
\]
The lift is simultaneous and unramified. In particular the class \(\Xi\) is algebraic on the connected six-dimensional slice described below. The seventh direction remains obstructed on this presentation, even after ramification. This result does not exhibit a stable bundle realizing \(Z\) on the Gaussian fiber. The use of a complex is important.

## Source and kernel

Use the symmetric chart of [the direction argument](DIRECTIONS.md) in the order
\[
 C_1=XII,\quad C_2=ZII,\quad C_3=JJI,\quad P=C_4=JXJ,\quad Q=C_5=JZJ .
\]
The letter Z in matrix words stands for \(H=\operatorname{diag}(1,-1)\). For a symmetric spatial matrix \(S\) use \(h_S\) for the class of the Hermitian matrix \(H\otimes S\). Write \(W=H\otimes P\). Use \(X_0,Y_0\) for source and target copies of the marked Gaussian sixteenfold.

Take the two copies on complementary last-bit spaces from [the rank-448 construction](RETURN.md), keeping their projectively flat vertices with multiplicities. Use the Gaussian covers of [Wave 2, Section 3](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) with \(k=1\). Exchange the two elliptic groups to make the slope sign positive. The exterior product has rank \(448^2\) and its vertices have slope matrices
\[
          E=2H\otimes S,\qquad
          S=T_U\otimes e_1e_1^t+T_V\otimes e_2e_2^t,\qquad S^2=I.
\]
Here \(T_U=2P_U-I_4\). We use the full pullbacks of the arrows and do not need simplicity after these covers. The kernel in [the all-orders transform](TRANSFORM.md) has
\[
                  R=2W,\qquad d=2,\qquad T=W.
\]
All blocks are integral. This is a source twist, a Poincare kernel with multiplication by two and a target twist.

In the unrotated antiholomorphic frames the symmetric matrices \(a\) describing the seven graph coordinates are, up to nonzero constant factors and a common graph sign,
\[
        H\otimes I_8,\quad I_{16},\quad X\otimes C_j\quad (1\le j\le5).
\]
Indeed one changes from \(q=(J\otimes I_8)\bar p\) by multiplying the transposed lowering by \(J\otimes I_8\). We use the **first six** matrices. This slice is defined by omitting the rational last direction. It is the type IV subdomain for the orthogonal complement of that negative vector, with the same marked polarization and invariant \(Z\).

## Transferring the square

Compute \(B,b,H_0\) by (1) of [the transform proof](TRANSFORM.md).

* The two automatic generators commute with \(W\), so \(B=H_0=0,\ b=a\). They commute with \(E\) as well, giving zero curvature.
* For the first three active generators both tensor letters anticommute with the respective letters of \(W\). Again \(B=H_0=0,\ b=a\). Their commutators with \(E\) are the three original anticommutator equations on the two complementary four-spaces.
* For \(a=X\otimes P\) one has \(aW=-Wa,\ 2B=aW=-J\otimes I_8,\ b=0,\ H_0=2aW\). The source term \(E B E=-2aW\) cancels \(H_0\) **on every vertex** by \(S^2=I\). This is the extra direction. Keeping only the mixed term of a curvature transfer would miss it.
* For \(X\otimes Q\) the two tensor letters again give commutation with \(W\). The resulting commutator with \(E\) mixes the last-bit spaces. It is nonzero on 2,296 of 2,304 corners. The two separate pencils give no such entries.

The [transfer calculation](../verify_24_six.py) checks every one of these identities, including the full kernel matrix of order 32 and the mixed terms.

The first three equations are solved **as a polynomial pencil** by the original 50 by 50 matrices. [Verifier 23](../verify_23_pencil.py) includes their 320 nonzero linear entries, after multiplication by 60, and the weights. It tests the ten coefficient products of the ordinary square, the 5,184 entries of the two returning equations and both directions of the weight rule. The identification with the actual Ext products uses the saturated flag and returning computations of [Wave 2, Sections 2 to 4](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). The [independent lattice checks](../receipts/16_pair.json) count 228 saturated diamonds in each copy. Multiplication by a common scalar on the three decreasing matrices absorbs the common curvature normalization and the sign of the exchanged groups. On the exterior product take the sum of the two odd pencils. The cross terms cancel by the graded tensor sign. Each of the three active matrices is \(c_j\otimes I_2\) so the sum gives exactly the full obstruction. This proves equation (2) of the transform proof when the three parameters are \(u x_1,u x_2,u x_3\). The two automatic parameters and the new parameter along \(P\) are free.

For clarity, the substitution can be removed. Give \(u\) weight 1, the \(x_j\) weight \(-1\), and the other parameters weight zero. On the vertices take the sums of the two recorded weights, between \(-4\) and 4. Each entry of the initial pencil has weight equal to the target weight minus the source weight. All period expressions and the derivatives in the product (4) have weight zero, and the harmonic lifts and the Green primitives can be taken block by block. Thus the same rule holds to every order in (5). Conjugate by \(u^{-j}\) at weight \(j\). A monomial \(u^l x^\alpha\) on the block from \(i\) to \(j\) has \(l-|\alpha|=j-i\), so becomes \((u x)^\alpha\). This is well defined coefficientwise since \(l+|\alpha|\le2|\alpha|+8\). Setting the actual period parameters to zero leaves only positive raising corrections to the original Dolbeault operator on \(X_0\). The star product is then ordinary and the source is a filtered holomorphic vector bundle \(D_{\rm fil}\) with the stated graded pieces. Integrability follows from the same equation at the center. Its character is unchanged.

Consequently the perfect complex
\[
                     \mathcal P=Rp_{Y_0*}(p_{X_0}^*D_{\rm fil}\otimes K)[8]
\]
has a simultaneous formal lift on the six-coordinate graph. The shift is even. The only use of \(D_{\rm fil}\) is at the central period. Away from it the lift is constructed by (5), without asserting there is an ordinary source bundle at every parameter.

## The character at the singular value

The kernel is a line, and the Todd class of the torus is one. Integrating the exponential in the source variables gives the determinant of \(E+R\) times the exponential of \(T-4(E+R)^{-1}\) when the matrix is invertible. This is the exterior version of block elimination, by completing the square in the two sets of generators. Each integrated coefficient is a polynomial on all inputs by the original exterior expansion. With \(A=S+P\) the resulting mass and slope on the invertible locus are
\[
                  2^{16}\det(A)^2,\qquad H\otimes(P-2A^{-1}).
\]
At singular inputs the integrated character is still evaluated by polynomial continuation, not by setting that entire term to zero. In the second moment, use the matrix \(\det(A)P-2\operatorname{adj}(A)\) in each factor instead. The 864 rank-seven terms supply the entire coefficient on the spatial identity axis. This is an ordinary cohomology calculation of the derived direct image and needs no limiting sheaf.

[Verifier 24](../verify_24_six.py) recomputes the 1,296 covariance entries using direct seven-row minors, independently of the characteristic polynomial recursion in [16](../verify_16_pair.py). The virtual rank is \(r=2^{28}\cdot464\), the first character zero. The covariance per unit rank is \(11/116\) times the Gaussian covariance for \(Z\) except for the change from \(3\) to \(5/11\) in direction \(Q\). Thus
\[
     \operatorname{ch}_2(\mathcal P)=
        11\cdot 2^{30} Z -28\cdot 2^{30} h_Q^2/2.
\]
Add 14 copies of each of the two lines of class \(\pm2^{15}h_Q\). They are integral and lift on the six-plane, since both classes are killed by each of its lowerings. Equivalently, use their constant connections with the changed scalar symbol. The only curvature is the mixed commutator, zero here. This gives the claimed normalized class without taking a limit.

## Negative self-Ext and the missing direction

The negative self-Ext groups of \(\mathcal P\) vanish. Up to a twist and shift, it is the pullback by multiplication by two of the Poincare transform of a vector bundle. By projection formula for this finite etale map, self-Ext is the sum of Ext against the transforms twisted by the flat kernel characters. By [Mukai's equivalence and translation formula](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf/duality-between-dx-and-with-its-application-to-picard-sheaves.pdf) the terms are Ext between vector bundles and their translates. The shifts cancel.

The mixed Ext between \(\mathcal P\) and either additional line vanishes below degree four in both orders. To see this, write \(m=\pm2^{15}\) and compute cohomology of \(\mathcal P\) after the negative of that line twist. Integrating first over \(Y_0\) now uses \(W-mH\otimes Q\), a nondegenerate line matrix of index eight. Its cohomological shift cancels the displayed shift by eight. The resulting kernel contribution on \(X_0\) is projectively flat, by pulling back along the polarization isogeny of the line. After tensoring with a graded piece, the slope is
\[
       2H\otimes\left(S+\frac{m^2-1}{m^2+1}P+\frac{2m}{m^2+1}Q\right).
\]
The combination of \(P,Q\) is an orthogonal involution interchanging the two last-bit spaces. Its off-diagonal four by four block has full rank, while \(S\) is block diagonal. Thus the spatial rank is at least four. On a splitting isogeny each such slope is a line with at least four negative and four positive directions. Diagonalize its rational spatial matrix by congruence and use the elliptic cohomology formula, allowing arbitrary flat twists. Cohomology is confined to degrees 4 through 12. Descent and the filtration preserve these vanishings, and Serre duality gives the other order. Between the two different neutral lines the index is eight. These computations also verify the negative Ext hypothesis of [the passage to an algebraic family](TRANSFORM.md).

For any putative lift on a one-parameter deformation through the center, the projector separating either line group lifts to all orders. For a square-zero base step the obstruction to lifting an endomorphism is in self-\(\operatorname{Ext}^1\) tensored with the small ideal. The connecting map respects the product rule, as seen by lifting local representatives in a derived Hom complex. Applied to an idempotent it has only off-diagonal blocks. These vanish by the preceding calculation. Correct the lifted endomorphism to an idempotent modulo the square-zero error by the polynomial \(3x^2-2x^3\). This gives a compatible summand, using idempotent completeness of perfect complexes. Its determinant must still be of Hodge type. But the lowering in direction \(Q\) on \(h_Q\) is nonzero and the other six vanish. The exact condition on a degree-two mixed form in the linear graph is linear, since the lowering kills the new antiholomorphic entries on the next application. A nonzero seventh parameter of any order fails the determinant equation. This proves the claimed exclusion for this presentation.

Together with the algebraicity argument of [the transform proof](TRANSFORM.md), the construction propagates \(Z\) and hence \(\Xi=Z-L^2\) across this six-plane. It leaves the full seven-dimensional question open.
