# Returning the balanced family to vector bundles

There is an ordinary filtered bundle with positive rank on the Gaussian sixteenfold, with the full invariant character
\[
       F_{2a}=\sum_{k=0}^8
         \frac{(2a)^{2k}Z^k}{4^k k!\,12\cdot11\cdots(13-k)}
       \qquad\text{after division by rank}.                            \tag{1}
\]
Here \(a\) is a positive integer and the empty product is one. Its graded pieces are projectively flat hyperholomorphic bundles. The filtered bundle lifts simultaneously on the two automatic directions and \(C_1,C_2,C_3\). On the graded sum, the curved equation is therefore soluble on this subspace. The equation for \(C_4=P\) is replaced by a quadratic curvature identity on every piece. This is exactly the identity needed to restore that direction under the critical kernel. The remaining ordinary equation in \(C_5=Q\) still needs to be solved to reach seven that way. This construction uses reducible systems.

## Choosing nine rescalings

Choose the integer \(N\) in [the positive correction](BALANCE.md) to be a square \(s^2\), keeping the divisibility and lower bound there. Put \(a=(21sM)^2\). Pull the resulting object back by the nine scalar multipliers
\[
                       5,10,11,12,13,14,15,17,18 .
\]
For multiplier \(l\) its normalized character is \(\exp(t_l a^2 Z)\), with \(t_l=(33/116)(l/21)^4\). Use probabilities obtained by interpolation on these nine nodes from the moments
\[
                m_k=\frac{1}{4^k\,12\cdot11\cdots(13-k)},\qquad
                0\le k\le 8.
\]
[Verifier 30](../verify_30_bundle.py) applies the moment functional to each cardinal polynomial. All probabilities are positive rational numbers given in [the receipt](../receipts/30_bundle.json). They sum to one and realize the nine assigned moments. Hence a positive direct sum has normalized character \(F_a\) defined by the same expression as (1) with \(a\) in place of \(2a\). It retains the six-dimensional lift.

## Recovering bundles at each corner

Use the line kernel with blocks
\[
                -a H\otimes P,\qquad 2a I,\qquad -2a H\otimes P
\]
in the order source, mixed, target. Apply the derived pushforward with shift \([8]\). The source and target twists are of type \((1,1)\) along the first five directions. The standard mixed block also stays of type \((1,1)\), since the graph matrices are symmetric. Equivalently one can apply the relative Poincare construction with the polarization. Thus this is an ordinary relative integral transform on the five-dimensional family.

Use the corner description in [the product proof](BALANCE.md). Each piece has support a translate on two copies of the same real rational subspace \(V\), of spatial codimension \(c\). The shift is \([-c]\). The subspace is \(P\)-invariant, and on it the slope is \(aH\otimes R\) with \(RP+PR=0\). Here the scale is absorbed in \(R\). To see this initially, \(\ker(S+P)\) is \(P\)-invariant by \(S^2=P^2=1\), and so is its orthogonal complement \(V\). On \(V\) the critical transform gives the compression \(P-2(S+P)^{-1}\). Its anticommutator with \(P\) is zero because
\[
                (S+P)P+P(S+P)=(S+P)^2 .
\]
The kernel contributes flat data on that support. The color maps commute with \(P\), and the twists use \(Q\) which anticommutes with \(P\). Intersections of the supports are \(P\)-invariant. Compression to an invariant intersection commutes with the anticommutator computation. This proves the description after all products and pullbacks.

On \(V\) the twisted matrix has spatial part \(a(R-P)\), with
\[
                          (R-P)^2=R^2+I .
\]
It is nondegenerate and the two elliptic signs give index \(8-c\). Thus the index shift together with \([-c]\) cancels \([8]\), including at a point support. The result for this piece is a projectively flat bundle. Indeed on a splitting cover the nondegenerate transform on the support is projectively flat by the polarization pullback formula in [the return proof](RETURN.md). The mixed block pulls it back along the induced map to the dual support. The flat translates have no effect on slopes. Finite isogeny pushforward or descent preserves the projectively flat description here, as one sees on a common further cover with identical curvatures.

The output slope is \(2aH\otimes T\) where
\[
               T|_V=-P-2(R-P)^{-1},\qquad T|_{V^\perp}=-P .
\]
On \(V\) the anticommutator of \(P\) with \(R-P\) is \(-2I\), so \(T^2=I\). This also handles supports of smaller dimension with different positive and negative \(P\)-dimensions. These slopes are hyperholomorphic and have degree zero. Exact triangles on the pieces therefore give a filtered bundle, by the long exact cohomology sequence. Its relative perfect lift on the five-plane is locally free near the center by the local free-complex criterion, or by reducing a minimal free complex at each point of the central fiber. The [filtered-bundle argument of Wave 2](../../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) applies to its graded sum. In particular one obtains an ordinary Ext square on every one-parameter restriction. For the additional direction, after dividing the common slope scale out, the identity \(T^2=I\) gives the same pure quadratic cancellation as in [the critical kernel](SIX.md).

## Computing the full character

Write \(D=h_P\) and let \(L_D\) denote multiplication by \(D\). Let \(\Lambda_D\) contract with the inverse alternating form in the Lefschetz convention \(\Lambda_D D=16\). Write \(\mathcal D_r\) for multiplication by \(r^j\) in character degree \(j\). By integration of the kernel, on inputs of the form \(\mathcal D_a u\) the result is
\[
        a^{16}\mathcal D_{2a}
                   \exp(L_D)\,\mathcal D_2\,\exp(-\Lambda_D)\,u .      \tag{2}
\]
It suffices to check on exponentials of symmetric slopes, since every \(Z^k\) is spanned by their coefficients by the covariance identity. On \(u=\exp h_S\) the last operator gives
\[
         \exp(-\Lambda_D) u
         =\det(I-PS)^2\exp h_{S(I-PS)^{-1}} .
\]
This is the contraction version of block elimination. It follows also by differentiating in a scalar on \(\Lambda_D\), using the contraction rule on an exponential of a two-form. The net slope after the next two operators is \(P+2S(I-PS)^{-1}=-P-2(S-P)^{-1}\), the required Schur complement. The original integration gives polynomial continuation everywhere.

For the ten two-forms in [the pairing calculation](BALANCE.md), choose the sign so one is \(D\). With \(B=\sum t_j\beta_j\) and the coordinate on \(D\) denoted by \(t_1\), the same Clifford identities give
\[
      \Lambda_D e^B=(16t_1-2t_1 B+|t|^2D)e^B .
\]
The scalar comes from contracting one factor. The two-form from contracting across factors is the negative of \(B D^{-1}B=2t_1 B-|t|^2D\) in matrix notation. Average formally in independent Gaussians of variance \(2z\). Since \(\mathbb E e^B=e^{z Z}\), differentiation of the exponential in each mean gives
\[
           \Lambda_D e^{z Z}=(48z-4z^2 Z)D e^{z Z},\qquad
           \Lambda_D Z^k=4k(13-k)D Z^{k-1}.
\]
It follows term by term that \((L_D-\Lambda_D)F_1=0\). The three middle operators in (2) are the Lefschetz rotation
\[
        \exp(L_D)\mathcal D_2\exp(-\Lambda_D)
              =2^8 \exp\big((\pi/4)(L_D-\Lambda_D)\big).
\]
This follows in the standard two-dimensional representation by multiplying the triangular matrices and the diagonal with entries \(\sqrt2,1/\sqrt2\). The scalar corrects for the middle degree eight. Alternatively [30](../receipts/30_bundle.json) expands the lowering on all \(D^pZ^q\) and checks 45 pairings with complementary degrees. Formula (2) now gives the factor \(2^8 a^{16}\) on rank and precisely \(F_{2a}\) on normalized character. In particular the first character is zero and the second is \(a^2 Z/12\) per unit rank.

This gives an actual bundle with the full scalar character and five ordinary directions, and a positive six-dimensional construction before the last transform. The operation preserves the separate summands of the nine-node law and of the grid. It supplies no irreducibility statement.
