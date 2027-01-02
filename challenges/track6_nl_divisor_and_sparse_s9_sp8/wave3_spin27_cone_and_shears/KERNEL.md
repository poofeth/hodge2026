# A bounded-rank realization of the critical character

The same character \(\chi\) as in [the regular critical transform](ROTATION.md) occurs on an irreducible curved system of split lines with total multiplicity in the set
\[
                \{290000,580000,1160000,2320000,4640000\}.             \tag{1}
\]
It satisfies the [isolated-difference test](LIE.md). These ranks refer to the system **before** the symmetric power and the final inversion. The [new projection estimate](SYMMETRIC_POWER.md) works for every case of (1).

The smaller ranks come from applying just one transform to the original subtori. We give the kernel and check its square because replacing an intermediate rank by the least common denominator of the probabilities alone would have no geometric justification.

## The target slopes

In the last-bit-first order write \(P=C_4\) and \(D=3C_1+4C_2+5C_3\). Let
\[
    H_1=(XI-2ZI+JJ)/2,\qquad E=\operatorname{diag}(H_1,0).
\]
One has \(H_1^2=3I/2\) and \(DE+ED=0\). For a pair of reflections \(S,T\) in the [original list](verify_16_pair.py), put
\[
  S'=(S-H_1)^{-1}(I+S H_1),\qquad
  Y=\operatorname{diag}(S',T)+P,\qquad V=P-2Y^{-1}.                   \tag{2}
\]
We want slopes \(H\otimes V\) with the usual \(H=\operatorname{diag}(1,-1)\), up to a single common scale. If the original ranks are \(r_S,r_T\), set
\[
       w_{ST}=r_S r_T\, \det(Y)^2\,\det(S-H_1)^2/(5/2)^4 .            \tag{3}
\]
The [exact verifier](verify_41_kernel.py) checks all 2,304 inverses and the 4,900 minor products as in [34](verify_34_rotation.py), using \(2H_1\) instead of its earlier numerator. The integer stacks now use \(24(S-H_1),24(I+S H_1)\). Their paired minors agree in weighted sum with those of \(12\binom I S\) multiplied by \(10^4\). Consequently the law proportional to (3) gives exactly \(\chi\). In particular it is centered. Its 36 slope coordinates are independent, with unequal extreme magnitudes in the first coordinate. The step from \((0,1)\) to \((1,1)\) has an isolated difference.

## A single transformation

Use the original [subtorus arrows of Wave 2](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) on each of two sites, before the individual transforms. Their exterior product has supports
\[
                A_L\times\widehat A_{L^\perp},\qquad
                L=\ker(S-I)\oplus\ker(T-I),
\]
where \(A\) has Gaussian lattice \(\Lambda[i]\), \(\Lambda=D_4\oplus D_4\). Its dual uses \(\Lambda^*[i]\). Use the same real orientation in both sites. The arrow coefficient representation is simple by the exterior product argument. Its square at distinct endpoints vanishes. At one support it is the sum of the two mixed classes in the last section below.

Write a Hermitian form on column coordinates as \(z^\dagger Rz\). We identify the dual vector space by the Euclidean pairing, so a Hermitian matrix acts on a translation vector by left multiplication to give a flat-line vector. Denote Hermitian adjoint by \(\dagger\). Define
\[
 U=\operatorname{diag}((1-3i)I_4/5,I_4),\quad
 A_0=\tfrac12\{PU(I-E)+U(I+E)\},\quad
 B_0=\tfrac12\{U(I-E)-PU(I+E)\}.
\]
Thus the factor acting on the first block in \(U\) has squared modulus \(2/5\). Let
\[
 G=B_0^{-1},\qquad R=G A_0,\qquad V_0=A_0 G .
\]
The following identities are checked over the integers by realifying the matrices:
\[
 \begin{gathered}
 A_0^\dagger A_0+B_0^\dagger B_0=I,\quad
 A_0^\dagger B_0=B_0^\dagger A_0,\qquad
 D A_0=B_0 D,\quad D B_0=A_0 D,\\
 R^\dagger=R,\quad \det R=1,\quad
 |\det B_0|^2=81/160000,\quad V_0^t=V_0=\bar V_0,\\
 RDR=D,\qquad RDG=GD,\qquad
 G^\dagger DG=DV_0+V_0D .                                            \tag{4}
 \end{gathered}
\]
For the determinant sign use the Hermitian signature \((4,4)\) of \(R\), also checked.

Denote orthogonal projection onto \(L\) by \(\Pi\). The image of \(L\oplus L^\perp\) under
\(\left(\begin{smallmatrix}A_0&B_0\\-B_0&A_0\end{smallmatrix}\right)\)
is the graph of (2). Indeed first take the orthogonal sum and difference of the two inputs to get the graph of \(\operatorname{diag}(S,T)\). Next apply the two block rows \((U,-UE),(UE,U)\). This produces \(\operatorname{diag}(S',T)\), since \((S+H_1)(I-H_1 S)^{-1}=S'\). Finally apply \((P,I),(-I,P)\), both divided by \(\sqrt 2\). The two factors \(1/\sqrt2\) give the displayed \(A_0,B_0\). [The reader](receipts/41_kernel.json) also checks the graph identity by direct multiplication for each corner.

The first row on \(L\oplus L^\perp\) is invertible. Hence \(R|_L\) is nondegenerate, by factoring out \(B_0\). Denote by \(T_L\) the inverse of this restriction padded by zero on \(L^\perp\). Block elimination gives
\[
 V=V_0-G^\dagger T_L G,\qquad
 (R^{-1}|_{L^\perp})_{\rm padded}^{-1}=R-RT_L R .                   \tag{5}
\]
For the first formula, given output coordinate \(z=A_0 u+B_0 v\), \(u\in L,\ v\in L^\perp\), solve \(u=T_L Gz\). The second coordinate is \(V_0z-(B_0+A_0 R)u\), with \(B_0+A_0R=G^\dagger\) by (4).

Use the two source twists
\[
                          R,\qquad 2\bar R^{-1}.
\]
They are integral on a product cover of degree 81 as specified below. On a support the two restrictions have combined index four. Indeed the complementary Schur block of \(R|_L\) is the inverse of \(R^{-1}|_{L^\perp}\), and complex conjugation and positive scaling preserve inertia. This works equally for every translate in the preimage of the support. The full Poincare transform thus gives projectively flat bundles after the same shift. To see this, first restrict the kernel to the supporting torus. Its transform is pulled back from the dual of that torus, up to a flat line for a translate. Pullback by the polarization isogeny of the nondegenerate restriction gives copies of its inverse line by the addition formula, as in [the Fourier step of the return](RETURN.md). This calculation applies also to the mixed signature, using the cohomology in the index degree.

On the two target factors use pullback matrices \(G,\ (1+i)\bar R^{-1}\bar G\). Take a single large integer multiplier on both to obtain an isogeny and clear the remaining twists. Ignoring its common square, the first slope is \(-G^\dagger T_L G\). The second is
\(-\overline{G^\dagger(R^{-1}-T_L)G}\) by (5). Add respective common twists \(V_0\) and \(\overline{G^\dagger R^{-1}G}-V_0\). This gives \(V,-V\) since \(V\) is real. All pullback matrices and twists here are Gaussian rational, as are the coordinates of the lattices. The final step can include any further multiplication needed to split the bundles into lines.

## The cover and the ranks

For one \(D_4\) take the columns of
\[
                   \begin{pmatrix}
                    1&0&0&0\\ -1&1&0&0\\0&-1&1&1\\0&0&-1&1
                   \end{pmatrix}.
\]
Use two copies and their inverse transpose on the dual. In these Gaussian lattice coordinates impose one linear equation modulo 3 on each side. The rows are
\[
\begin{split}
 &(1,1+i,2+i,2i,1+2i,i,1,1+i),\\
 &(1,2i,1+2i,1+i,i,1,1+i,2+i).
\end{split}
\]
Each kernel has index nine. The two Hermitian matrices are integral on these lattices. The verifier checks all entries on bases, and checks failure without the cover and after deleting the imaginary part of the first row.

On the original lattice, the formal product of the two restricted top degrees, in absolute value including multiplicities, is
\[
                  r_S r_T\det(R|_L)^2 .
\]
In fact the ambient lattice factors are exactly those of the two original twists \(I,2I\) in the earlier subtorus construction. The determinant changes are \(\det(R|_L)\) and its conjugate divided by \(\det R=1\), by complementary minors. Pulling to the cover multiplies the summed degrees by 81, including all translated components. This follows by integration on the full preimage. The first graph row on orthonormal columns of \(L,L^\perp\) has squared determinant
\[
     |\det B_0|^2\det(R|_L)^2
       = \det(Y)^2\det(S-H_1)^2 /\big(2^{16}(5/2)^4\big).
\]
This follows by multiplying the three graph steps above. Thus the total rank at \((S,T)\) before choosing a simple system is exactly \((625/256)w_{ST}\). These are integers of sum 4,640,000 and gcd 16.

Here is why the calculation allows passage to simple arrows. On the first cover, before twisting, the supports are unions of translates. Degree-zero maps between different irreducible supports vanish since they are pure of the same dimension. Maps of an individual structure sheaf to itself are scalar. Choose a simple coefficient subrepresentation. Its deck translates span, by descent of their sum and simplicity downstairs. This sum is a direct sum of some of those translates. At each original pair of indices the total transformed rank of every selected summand is the same, since the components there are translates with the same restricted degree. Tensoring by the line and applying the equivalence preserve simplicity. After the final splitting isogeny repeat the [deck argument](RETURN.md) on lines. Distinct original slopes stay distinct. All these choices multiply the rank vector by the reciprocal of one integer. That integer divides the gcd 16, proving (1). Subsequent common line twists do not change any arrow products.

## Transport of the curved square

At a source support, in the first group a flat class is a vector \(u\in L\), and a normal translation is \(v\in L^\perp\). In the second group these roles are exchanged. The two diagonal relations of [the original arrow calculation](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) give the mixed products
\[
            \tfrac12\Pi D\Pi,\qquad -(I-\Pi)D(I-\Pi)                  \tag{6}
\]
before twisting, up to a common nonzero constant. The first uses a flat class on the first group and a normal translation on the second. The second uses the opposite types. The \(1/2\) is the coefficient in the first returning identity, and the minus is the exterior interchange. The [input verifier](verify_16_pair.py) checks these two identities for the chosen generator. They apply at each copy, so also after restriction to the chosen subrepresentation.

Ignoring common units, the map to scalar degree-one classes after the new transform and target pullback is
\[
\begin{array}{c|cc}
 &u&v\\ \hline
 x&-G^\dagger T_L u&G^\dagger(I-T_L R)v\\
 y&(1-i)G^t\bar T_L u&-\tfrac{1-i}{2}G^t(I-\bar T_L\bar R)v .
\end{array}
\]
Indeed on the first side a flat variation translates the transformed bundle, so it acts by the slope \(-T_L\). Moving the support by \(v\) contributes the flat Poincare variation \(v\) and the extra flat twist \(Rv\) on the source, giving \(v-T_L Rv\). For the second side replace \(R\) by \(2\bar R^{-1}\) and use (5) with the complementary projection. The displayed target matrices act on flat parameters by their adjoints. This differentiation argument works on translates too, and the scalar identities may be checked on a splitting cover and injected back by trace.

Substitution in (6) leaves a common factor and the matrix
\[
    G^\dagger\left[T_L D T_L-(I-T_LR)D(I-RT_L)\right]G=-(DV+VD).
\]
In particular the middle quadratic term cancels by \(RDR=D\). The linear and constant terms are exactly (4) and (5). We have obtained the required curved square up to a single arrow scaling. The nonzero changes still join different slopes. The resulting simple system therefore meets every hypothesis of [the symmetric-power argument](LIE.md).
