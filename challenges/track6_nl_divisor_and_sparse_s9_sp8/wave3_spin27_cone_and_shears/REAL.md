# A trace on the original sites for real graph parameters

The [coupled obstruction](REDUCTION.md) extends to **real numerical parameters**, even if the graph matrices cannot be applied to the lattice. No assumption on existence of an output bundle at those parameters is needed. This matters because a strict inequality on rational data alone would not exclude an irrational zero.

Use the original product of \(m\ge2\) sites and the same pencils. In \(4m\) spatial coordinates let
\[
    X_S=a+b_0 S,\qquad T_S=(c+dS)X_S^{-1}
\]
be the first row and the slope under a real symplectic change of graph coordinates, allowing a common nonzero multiplier on the symplectic form. Here \(S\) is block diagonal with the original four by four reflection at each site. Require every \(X_S\) invertible. For a real matrix \(U\) with eight independent columns put
\[
 Z_S=X_S^{-1}U,\qquad \delta_S=\det(X_S)^2,\qquad
 V_S=U^t T_S U-E'(U^t T_SU).
\]
Use the original rank weights multiplied by \(\delta_S\) and renormalized for \(E'\). Assume each four-row block of \(Z_S\) has rank four, for every corner. This is the individual site condition in [the reduction proof](REDUCTION.md). The matrix \(Z_S\) here is a row map and \(Z\) without subscript is the target class.

For any real symmetric \(C\) in the five active axes let
\[
         q(C)=E'\{\operatorname{tr}(\{C,V_S\}^2)
                         -(\operatorname{tr}\{C,V_S\})^2\},
           \qquad \{C,V\}=CV+VC.
\]
Then \(q\) is positive semidefinite and **not identically zero**. In particular the centered second character is off the target. The same positivity proof works for an arbitrary symmetric spatial \(C\).

## Change the trace only

Use the original graded Ext algebra \(\mathcal A\) of the product, before any graph operations, and its original differential \(d_b=[b,-]\) from the sum \(b\) of the odd arrows. Its square as a differential is zero. For an endomorphism class \(y\) use the scalar exterior trace
\[
           \tau(y)=\sum_S\delta_S\,Z_S^*\operatorname{tr}_S(y_{SS}).      \tag{1}
\]
The pullback uses the same matrix on both elliptic groups. In particular it commutes with the real quaternionic operation. This is a linear operation on exterior coefficients. It requires no actual pullback of the Ext classes. The trace of the identity is the positive mass before renormalization.

The trace (1) is graded cyclic. To see this for a pair of endpoints \(S,T\), set \(L=\operatorname{im}(T-S)\) of dimension \(l\). A scalar trace of a product going between them and back contains the top exterior factor on the two copies of \(L\). On a common splitting cover the difference line has complex rank \(2l\), index \(l\) off its kernel. Pass to a product isogeny separating kernel and complement. A nontrivial flat restriction on the kernel gives zero cohomology. Otherwise the cohomology on the complement is concentrated in degree \(l\) by the nondegenerate line calculation. Each direction of the product uses degree \(l\) there, giving the top factor. The assertion descends by injectivity on scalar cohomology. All these assertions are on the **original** rational sites.

Now \(Z_T=(I+X_S^{-1}b_0(T-S))^{-1}Z_S\). On covectors the transpose of the extra inverse preserves \(L\), acts trivially modulo \(L\), and has determinant \(\det X_S/\det X_T\) on \(L\). On the top factor it therefore gives the square of this ratio. Any extra covectors are unchanged modulo the occupied factor. This gives precisely (1) on both sides of the original cyclic identity. [Verifier 62](verify_62_trace.py) tests this transport including extra covectors, the square, and a collapsed rank-two projection.

## Positivity in degrees one and two

Use \(\nu_j\) from [the norm proof](TRACE_BOUND.md) with (1) and the output symplectic form, dividing by the total mass if desired. The degree-one norm from \(\nu_1(y y^\natural)\) is positive on the edge spaces. On the two copies of an edge covector the change is conformal. On a split line the lowest-degree cohomology on the quotient surface has its original pairing multiplied by the ratio of the squared lengths of the pulled and original covectors, and by the positive weight. This ratio is nonzero by the individual site condition. Splitting and summing proves the assertion for the original arrow spaces.

For degree two consider only products of two edge classes. On a diagonal vertex the class is a scalar two-form with multiplicity matrices, because each original simple projectively flat factor has only scalar endomorphism cohomology. In fact the endomorphism connection is flat, and its invariant part consists of scalars. Applying the trace pairing gives the usual
\(\|Z_S^* y\|^2-\|\Lambda Z_S^* y\|^2\)
with positive rank weights. Here \(\Lambda\) uses the output symplectic form. For distinct endpoints at distance two the class is in the lowest possible degree. It is primitive on the original torus since there is no degree-zero Hom between the two vertices. Its pairing after the trace change is multiplied by the ratio of the Gram determinants of the two pulled and original covectors, as follows from the top factor above. Indeed the contraction of the exterior volume of two real spatial directions in both elliptic groups is their squared area in the fixed orientation. Equivalently orthogonalize the two directions and use the product symplectic form. The ratio is positive unless the two directions become proportional. There is no block between adjacent endpoints in a two-step product by bipartiteness.

Thus \(\mathcal Q(y)=-\nu_2(y y^\natural)\) is nonnegative on these degree-two classes if the pulled diagonals are primitive. The same conclusion holds if arbitrary output diagonal forms are added directly to the pulled blocks. In the zero case each pulled diagonal vanishes and all distinct-endpoint blocks vanish except possible collisions. If \(y=d_b z\) for an edge cochain \(z\), the matching argument and local calculation of [the reduction proof](REDUCTION.md) apply to the original algebra. Here and below the condition on the diagonals can be imposed after adding an output decoration. The remaining statement about distinct endpoints is unaffected. In particular \(d_b z\) in such a zero case is diagonal and scalar on multiplicities, with exactly the local form (3) there.

## Balance and solve the diagonal problem

Minimize the modified edge norm of \(b\) under the original multiplicity changes. The coefficient representation of the original product is irreducible. Each pencil is irreducible and the product algebra is obtained by summing the arrows over the unchanged labels with the tuple projectors. Thus the singular-value argument of [the trace proof](TRACE_BOUND.md) applies with any positive edge weights. Put \(b'=b^\natural,\ d'=[b',-]\) in these bases.

At the minimum the pulled diagonal blocks of \(C_0=bb'+b'b\) are primitive by differentiating with respect to every Hermitian multiplicity change. The same cyclic calculation gives
\[
              \nu_2(C_0^2)=-2\nu_2(b^2(b')^2)=0 .
\]
For the last vanishing \((b')^2\) is central, since the original square is central. Moving one \(b\) around the trace therefore changes only its sign. Since \(C_0^\natural=C_0\) and \(C_0=d_b b'\), the preceding zero case applies. In particular \(C_0\) is central in the original algebra. This is enough for \(d_b,d'\) to anticommute. We do not need to infer \(C_0=0\) upstairs from vanishing on the output.

On the degree-zero vertex matrices use the operator
\[
                  \mathcal L h=\big(\Lambda Z_S^*(d_b d'h)_{SS}\big)_S .
\]
Its pairing with \(h^*\), using the weighted rank trace, is \(\|d_b h^*\|^2\). This follows from (1) by cyclicity exactly as for the ordinary trace. It has kernel the scalars and image the weighted traceless subspace.

Assign the output diagonal forms \(o_S=F(\{C,V_S\})\). Here \(F\) is the spatial two-form of the reduction proof. We have \(E'o=0\). Solve \(\mathcal L h=(\Lambda o_S)_S\). In the quadratic pairing of the decorated difference \(o-d_b d'h\), the term quadratic in the exact class vanishes by anticommutation and cyclicity. The mixed term also vanishes. Indeed on a return across an edge the pulled scalar trace contains both covectors of the projected step. The factors \(o_S\) and \(o_T\) agree modulo this direction, because \(V_S-V_T\) is a multiple of the outer square of that covector by the inverse difference identity. Therefore the decoration can be carried around the cyclic trace of the commutator. The same holds for its conjugate.

The resulting value is precisely \(q(C)\) by the determinant pairing. The decorated diagonals are primitive by construction. This proves \(q(C)\ge0\). If equality holds, the original exact class is a sum of the local three-axis terms in [the reduction proof](REDUCTION.md), with diagonal pulls equal to \(o_S\). If this holds for all five axes we obtain (4) there. The quadratic descent on the coisotropic space and the rank-five contradiction use only real linear algebra. This proves strictness of the sum of the five tests.

## Reading the numerical test

For a unit Clifford axis \(C\) define \(H_C\) by averaging the second derivative of \(\det(C+tV_S)^2\) at zero. Expanding that determinant gives
\[
   H_C=E'\{4(\operatorname{tr} CV_S)^2-2\operatorname{tr}(CV_S CV_S)\},
   \qquad q(C)=2E'\operatorname{tr}(V_S^2)-H_C .                     \tag{2}
\]
The [integer reader](receipts/62_trace.json) checks the polarized signs. This is an identity for the centered output. The [regularity argument](REGULAR.md) uses it for the coupled skew matrices.
