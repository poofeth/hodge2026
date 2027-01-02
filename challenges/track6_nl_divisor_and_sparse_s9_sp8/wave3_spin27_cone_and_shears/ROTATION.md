# A regular critical transform with six exact directions

There is a **slope-stable hyperholomorphic vector bundle** \(B\) on the marked Gaussian sixteenfold with \(c_1=0\) and normalized second character, up to a common positive square,
\[
          \boxed{\qquad \frac{11}{116}Z-\frac{28}{116}\frac{h_Q^2}{2}.\qquad}     \tag{1}
\]
It has exactly six horizontal period directions. The six lift simultaneously. In fact its entire normalized character, up to the common scaling of slopes, is the character \(\chi\) of the critical transform in [SIX](SIX.md) **before** the neutral correction. All 2,304 corner transforms giving this character can be taken regular. The [exact check](receipts/34_rotation.json) gives the least absolute spatial determinant \(64/10675\). Without the rotation 1,936 of those determinants vanish.

One can also obtain finite stable bundles with **exactly six horizontal directions and averaged squared projection above 99.89797076 percent at the same time**, before any averaging tensor. The last section explains this additional use of the construction. The seventh direction is still missing.

## Turning just the first block

Use \(C_1,C_2,C_3,P,Q\) from [the first return](RETURN.md). In four spatial coordinates set
\[
        D=3XI+4ZI+5JJ,\qquad A=3XI+4ZI-5JJ .
\]
Both square to 50 times the identity and \(DA+AD=0\). Use the rank-448 system of [16](verify_16_pair.py) on each of the two blocks. Write \(S\) for a first-block spatial reflection, \(T\) for one on the second block, and \(p_S,p_T\) for their original rank probabilities. Use last-bit order so that \(P\) has off-diagonal blocks \(K=JX,K^t\) and zero diagonal blocks.

Take \(t=2/5\), so \(1+50t^2=9\). Change only the first block by
\[
 \begin{split}
 R(S)&=tA+9(S-tA)^{-1}
       =(S-tA)^{-1}(I+tSA),\\
 p'_S&=p_S\,\det(S-tA)^2/3^8 .
 \end{split}                                                        \tag{2}
\]
The first inverses exist since \(S\) is orthogonal and \(tA\) multiplies lengths by \(\sqrt8\). The second identity for \(R\) follows by left multiplication by \(S-tA\).

This is a permitted operation on the **irreducible curved arrows** for \(D\). To see the scales, invert \(S\) first, which leaves it unchanged and has determinant weight one. Twist by \(-tA\), invert again, multiply the slope by nine and twist by \(tA\). Each twist anticommutes with \(D\). Use the inverse transformation of [RETURN](RETURN.md), in spatial dimension four, without any automatic subtraction of a mean between steps. Its proof of the square uses the twist and the inverse before mean subtraction. Both indices are four. Signs from inversion can be removed by exchanging the elliptic groups, with a common rescaling of arrows. The extra factor nine is the square of three.

For precision about isogenies, start both blocks in the same integral slope unit. At a multiplication cover the unit changes by an integer square, and a Fourier inverse replaces it by its reciprocal, up to sign. Two such inverses restore the original unit up to a rational square. Before a rational twist take a further multiplication cover clearing its denominators. Any line splitting can use another such cover. Thus the two blocks can be put into one common unit exactly. At every splitting select an irreducible subsystem with the same rank probabilities by the deck argument in [RETURN](RETURN.md). Different slope matrices remain distinct. The same construction applies to the arrow-free common twists on all vertices, without a hypothesis on their individual first characters.

## Why the whole character agrees

For the slope \(H\otimes S\), the exponential records products of two minors of \(S\), including minors of size zero. This follows by expanding in each elliptic group separately. Equivalently take the 70 maximal minors of the stack \(\binom{I}{S}\) and all their pairwise products. Exchanging complementary rows has a fixed sign on each coordinate, independent of \(S\).

Set
\[
      L=60(S-tA),\qquad M=60(I+tSA),\qquad R=L^{-1}M .
\]
The matrices \(L,M\) are integral on the list, \(L=L^t\), and \(R=R^t\). Consequently
\[
                   \binom L{M^t}=\binom I R L .
\]
[Verifier 34](verify_34_rotation.py) compares the sums of all 4,900 minor products of \(\binom L{M^t}\) and \(180\binom I S\) with the **original** ranks. They agree over the integers. The transposition on \(M\) matters. The top minor gives precisely the normalization of \(p'_S\) in (2). All the others prove equality of the complete normalized characters, degree by degree. This calculation uses only the 48 input matrices and ranks, embedded in the verifier.

Take the exterior product with the second rank-448 system. Its odd arrows give an irreducible curved system for \(D\otimes I_2\) in the original spatial order, by the product proof of [RETURN](RETURN.md). The character still agrees with the unrotated exterior product. This statement would in general fail if the weights in (2) were held fixed.

## The second inverse

Put \(Y=\operatorname{diag}(R,T)+P\). Direct calculation gives \(\det Y\ne0\) for **every** pair. The reader checks the integral identity
\[
             \begin{pmatrix}L&0\\0&60I\end{pmatrix}Y
               =\begin{pmatrix}M&LK\\60K^t&60T\end{pmatrix}.
\]
It tests each determinant by fraction-free elimination and a characteristic polynomial recurrence. The output variable and relative mass are
\[
                  U=P-2Y^{-1},\qquad p'_S p_T\,\det(Y)^2 .              \tag{3}
\]
Here as in [SIX](SIX.md) the factor two can be absorbed in the final common unit. Equivalently use \(Y^{-1}-P/2\). All required twists anticommute with the chosen equation direction. No singular sheaf is used. The weighted mean is zero and the total mass relative to the paired input is \(464/49\).

The normalized character of (3) is \(\chi\). Indeed the same twist, integral transform and target twist act linearly on the two equal input characters. This identity also follows just by row operations on the stacks. For any invertible spatial input \(Y\), each minor of \(P-2Y^{-1}\), multiplied by \(\det Y\), is a signed maximal minor of \(\binom{Y}{PY-2I}\). Pairing two such minors implements the weight \(\det(Y)^2\). The stack is obtained from the original stack by fixed linear operations. Thus the identity applies to the **polynomial continuation** at all the unrotated singular corners as well. It gives equality with every term included.

Independently of this argument the reader recomputes the 36 first moments and all 1,296 second moments. In the three-letter Pauli basis the centered covariance is diagonal with entries
\[
       \frac1{116}
          \begin{cases}
             33& III,XII,ZII,JJI,JXJ,\\
              5& JZJ,\\
             11&\text{otherwise}.
          \end{cases}
\]
This proves (1). It has six null directions because \(Z\) has seven and \(h_Q\) is killed by precisely the six perpendicular ones. In the seventh, \(N_Q h_Q\) is a nonzero multiple of \(F\), and \(Fh_Q\ne0\) by symplectic injectivity in antiholomorphic degree one.

## Stability and the six simultaneous parameters

The two steps preserve the curved square and irreducibility. Apply the rational graph and isogeny return in [RETURN](RETURN.md), with the same \(D\otimes I_2\) used throughout. This gives \(B\) slope-stable and hyperholomorphic on the Gaussian torus. The normalized character is unchanged up to a common slope scale. In particular the normalized character assertion here concerns a stable factor itself, using the deck argument on every character degree.

For a stable bundle, degree-zero endomorphisms are scalars. The contractions of the six Atiyah obstructions are zero since their traces vanish by \(c_1=0\). They have zero quadratic norm by (1) and the twice-applied character identity. Hence all six vanish in Ext, by the primitive identity in [the trace proof](TRACE_BOUND.md). Their linear combination can be used with zero degree-one input in the [ordinary flat-torus lifting argument](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md). It gives the simultaneous formal lift without a base substitution. The nonzero seventh lowering already prevents that direction at first order.

There are two immediate consequences.

* The [positive correction](BALANCE.md) can now use \(B\) throughout in place of the perfect complex with character \(\chi\). If the common slope unit is \(u>0\), replace \(Z,h\) by \(u^2 Z,u h\) in the character algebra. Clear the rational unit in the line twists by a common multiplication cover. All operations give **ordinary polystable hyperholomorphic bundles**. Indeed the maps in the positive correction are polarized quaternionic similitudes, tensor products of the connections are Hermitian-Einstein of slope zero, and direct sums have the same slope. All lift on the six-plane. Thus one obtains \(\exp(\lambda Z)\) on an ordinary polystable bundle over this slice. This argument does not identify distinct direct summands by a deformation.
* The six directions can also be kept throughout the last Gaussian operation. Use finitely many copies of the rotated **line systems before the graph return** and the tensor, perturbation and inverse operations of [RETURN](RETURN.md), shifting on \(Q\). The character of each input is horizontal on the six-plane, including in higher degrees by [SIX](SIX.md) or the stable-bundle argument just given. Tensor products and individual isotropic rescalings of slopes preserve this. Twists on \(Q\) preserve it, as does the Poincare transform. Indeed the kernel is of type \((1,1)\) on the paired family of a polarized torus and its dual, and integration preserves type. The period matrices are symmetric in the unrotated antiholomorphic coordinates, so the principal identification is the one used here. Equivalently its cohomological transform commutes with the six lowering operations. Centering uses the degree-one character divided by rank, which has the same invariance. All finite inverses can be made regular by an arbitrarily small rational perturbation of the last shift. The closed limit computation in [17](receipts/17_return.json) now uses the exact input covariance above, so the extra first limit \(s\downarrow1\) is unnecessary. The stable return has all six liftable directions for the same reason as \(B\). Taking sufficiently close finite parameters keeps both the strict projection bound and a nonzero seventh lowering. This gives the stated simultaneous finite result.
