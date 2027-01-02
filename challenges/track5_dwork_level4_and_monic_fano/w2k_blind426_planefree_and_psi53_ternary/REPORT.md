# Two inverse problems on sextic fourfolds

**[T4] B is recovered.** Two dense changes of coordinates give sums of 92 and 118 explicit factorizations. Both residuals vanish in degree 12. The search works for every change of coordinates in \(\mathrm{GL}_6(\mathbf F_{13})\) on the specified pair.

**[T2] A has an obstruction for ternary pullbacks.** The Dwork projection vanishes for every matrix size in this class. Two examples over the field of 97 elements have nonzero characters and nonzero action of the product monomial. The symmetric subclass has zero projection for every permutation-invariant functional. This distinction matters because the stated uniqueness needs an extra symmetry.

Run `python3 verify_wave2k_t5k_amnesia.py` in this directory. The four grades below match the keys in `receipts/wave2k_t5k_receipt.json`. Each grade gives the scope of its claim. The verifier uses only local inputs, Python's standard library and a C++20 compiler.

## [T1] Matrix convention and exact quotient calculations

Use an ordered list of polynomials \((f_1,b_1,f_2,b_2,f_3,b_3)\) with \(F=\sum f_i b_i\). The matrices for every such list in the receipt are

\[
 Q=\begin{pmatrix}
 b_1&b_2&b_3&0\\
 -f_2&f_1&0&b_3\\
 -f_3&0&f_1&-b_2\\
 0&-f_3&f_2&b_1
 \end{pmatrix},\qquad
 R=\begin{pmatrix}
 f_1&-b_2&-b_3&0\\
 f_2&b_1&0&-b_3\\
 f_3&0&b_1&b_2\\
 0&f_3&-f_2&f_1
 \end{pmatrix}.
\]

Both products are \(FI_4\). Put \(D=\left(\begin{smallmatrix}0&Q\\R&0\end{smallmatrix}\right)\) on the exterior algebra of a three-dimensional space, with even part first. The six constant operators multiplying the entries are alternately exterior multiplication and contraction. In the displayed order their product projects onto the odd top vector. Its supertrace is \(-1\). The verifier evaluates all 720 orders, including the exterior signs. With the coefficient of the standard volume form understood,

\[
 J=\det\frac{\partial(f_1,b_1,f_2,b_2,f_3,b_3)}{\partial(x_0,\ldots,x_5)}
   =-\operatorname{STr}((dD)^6)/720 .
\]

Weights in the receipt multiply \(J\). For the raw exterior supertrace use \(-w/720\) for each recorded weight \(w\). Both primes admit this division. In each example the six entries generate a homogeneous parameter ideal. Their simultaneous zero would annihilate the gradient of the smooth sextic. Consequently they form a regular sequence, as does the subsequence of the three \(f_i\).

### Which functional is fixed?

Write \(m=\prod x_i\). For A over \(k=\mathbf F_{97}\), \(\psi=34\) and \(\psi^6=70\ne1\). A zero of the gradient with one coordinate zero must have all coordinates zero. Otherwise multiplying \(x_i^6=\psi m\) over the six indices would force \(\psi^6=1\). This proves smoothness over the algebraic closure.

We use all 4,752 degree-12 multiples of the six binomials \(x_i^5-\psi\prod_{j\ne i}x_j\). Link the two monomials of each relation by its scalar ratio. A component with inconsistent ratios is zero. In every other component the calculation finds exactly one monomial with exponents at most four. These 1,751 representatives form a basis. The reduction commutes with every adjacent transposition.

There are **18** permutation orbits of that basis. Thus killing the Jacobian ideal and imposing \(S_6\) invariance leaves 18 dimensions in the dual. Prescribing the value at \(m^2\) still leaves 17 free parameters. If the intended symmetry includes

\[
 T=\{(t_i)\in\mu_6^6:\prod t_i=1\},
\]

the only fixed basis monomial is \(m^2\). Indeed the exponents must all agree modulo six. Write \(\lambda_D\) for the coefficient of this representative after reduction. It is the unique normalized functional with this additional invariance. We give results with and without that hypothesis.

## [T2] Obstruction for ternary pullbacks of matrix factorizations

Partition the coordinates into triples \(x,y\), and put \(u=x_0x_1x_2\), \(v=y_0y_1y_2\), so \(m=uv\). For forms \(q,b\) in the second triple of positive degrees adding to six assume

\[
 qb=\sum y_i^6-3v^2 .
\]

Define a map and a weighted sextic by

\[
 \pi(x,y)=(x,Z=v,A=q,B=b),\qquad
 W=\sum x_i^6+3Z^2-10uZ+AB .
\]

Then \(F=\pi^* W\). Consider all polynomial matrix factorizations of \(W\) pulled back by \(\pi\), including their even polynomial changes of basis. This class allows arbitrary ranks and arbitrary dependence on the six base variables. The non-product examples below have \((\deg q,\deg b)=(2,4)\).

**Theorem.** The degree-12 part of the top character of every such pullback pairs to zero with \(\lambda_D\). If a transposition of the second triple fixes \(q,b\), it pairs to zero with every \(S_6\)-invariant functional. The proof works over either stated prime field or in characteristic zero for the indicated symmetries.

**Proof.** Pullback of top differential forms multiplies their coefficients by \(j=\det \partial(v,q,b)/\partial y\). The gradient chain rule and the adjugate matrix imply

\[
 j\,\pi^*(\operatorname{Jac} W)\subseteq\operatorname{Jac} F .
\]

Hence in a coefficient multiplied by \(j\) we may set \(A=B=0\) and \(Z=5u/3\), using the last three derivatives of \(W\). Every resulting top character in degree 12 is represented by \(j(y)h(x)\) with \(\deg h=6\).

Average over the subgroup of \(T\) acting on the second triple alone. A fixed degree-six monomial there has exponents \((2,2,2)\) or a permutation of \((6,0,0)\). Every term of \(j\) has two different variables from a derivative of \(v\), excluding pure powers. For monomials of \(q,b\) with exponent rows \(a,c\), the coefficient in the differential determinant is the determinant of the rows \(\mathbf1,a,c\). To contribute to \(v^2\) requires \(a+c=2\mathbf1\), which makes this determinant zero. Thus the average vanishes already as a polynomial. In the transposition case \(j\) is alternating under that transposition and \(h\) is fixed, giving the stronger assertion.

The argument is independent of matrix bases. Modulo the gradient ideal the differentiated odd operator anticommutes with the original operator, by differentiating its square. Under an even change of basis, after conjugating back, each partial derivative changes by a supercommutator with the original operator. These corrections are exact for the differential \([D,-]_{\rm s}\), and the other derivative factors are closed. Products therefore change by supercommutators, whose supertraces vanish. This also explains why the proof uses only the map on top forms. \(\square\)

For both maps below the verifier tests the entire space of 71 monomials of weight six for weights \((1,1,1,3,2,4)\). Their products with \(j\) after substitution have rank 19 in the quotient and rank zero under \(\lambda_D\). This is a bound on all possible characters. It does not assert that all 19 dimensions are realized.

### Two coupled factorizations at 97

Let \(a_i=x_i(x_i^2-2\sum_{j\ne i}x_j^2)\) in the first triple, \(h=10(v-34u)\) and \(I=22\), so \(I^2=-1\). Write

\[
 S=y_0^2+y_1^2+y_2^2,\quad
 L=y_0^2+35y_1^2+61y_2^2,\quad
 N=y_0^2+61y_1^2+35y_2^2.
\]

Use either \((q,b)=(S,LN)\) or \((L,SN)\). The ordered entries are

\[
 (a_0+I a_1,\ a_0-I a_1,\ a_2+I h,\ a_2-I h,\ q,\ b).
\]

Indeed \(SLN=\sum y_i^6-3v^2\), \(\sum a_i^2=\sum x_i^6+24u^2\), and \(h^2=3v^2-10uv-24u^2\) in this field. Replacing \((v,q,b)\) by \((Z,A,B)\) gives the base factorization. Each surface has degrees \((3,3,2)\). The two characters each have **42 nonzero terms after reduction**.

**Non-product certificate.** For this exterior factorization the scalar homotopy ideal equals the ideal \(K\) of the six entries. Each entry acts null-homotopically via its paired constant exterior operator. Conversely, reducing \(DH+HD=c\,1\) modulo \(K\) forces \(c\in K\). In both cases \(K_6\) has rank 340 in 462 columns. Adjoining \(m\) raises it to 341.

There is a short dual certificate. On ternary sextics let \(l\) take values \(-8,-2,1\) on exponent permutations of \((6,0,0),(4,2,0),(2,2,2)\) respectively and zero elsewhere. It kills every cubic multiple of each \(a_i\). Take \(\beta=(1,35,61)\) for the first map and \((1,1,1)\) for the second. At these points \(q=b=0\) and \(v=1\). For a degree-six monomial \(r(x)s(y)\) with \(\deg s=3d\), use

\[
 \ell(rs)=34^d l(ru^d)s(\beta),
\]

and use zero for other second degrees. This kills every multiple of the six entries in degree six, including those of \(v-34u\). It takes value 34 at \(m\).

Even a linear change of variables cannot split \(K\) into two independent ternary ideals. Its unique quadratic up to scalar has rank three and determines the second triple as its space of first derivatives. In any such split this space must be one entire summand. On killing it the four cubics restrict independently to the span of \(a_0,a_1,a_2,u\). All four minimal cubic generators would therefore have to come from the other summand. At most a quadratic and one quartic would remain on the second summand, insufficient for height three. This contradicts the finite colength of \(K\).

**The ambiguity is measurable.** For the symmetric map all permutation orbit sums vanish. For the cyclic map the only nonzero orbit sums of the normalized character are 22 at sorted exponents \((0,0,2,2,4,4)\) and 41 at \((0,2,2,2,2,4)\). Adding the first orbit-sum functional to \(\lambda_D\) preserves the stated permutation symmetry and normalization and gives 22 on this example. This value is not a witness for the diagonal-invariant Dwork functional. The obstruction above concerns the specified pullbacks and leaves other constructions open.

## [T3] Geometry recovered from the blinded sextic

Only the two expanded forms were extracted from the allowed receipt, into `pair.json`. The solver `blind.cpp` reads two polynomials on standard input. It has no file input, no coordinate matrix argument and no surface data. The Python harness substitutes \(Gx\) into the two forms before invoking it. The following search uses only the first polynomial \(F'\).

1. For each of the 402,234 projective directions \(w\) with a normalized first nonzero coordinate, skip \(F'(w)=0\). The only possible reflection negating \(w\) has fixed hyperplane \(\ker dF'_w\). Invariance gives this condition by differentiation at \(w\) and \(-w\). Euler's identity gives the candidate \(s=1-w\,dF'_w/(3F'(w))\). After testing its columns, verify \(F'\circ s=F'\) as polynomials.
2. The counts by Hessian rank at \(w\) are 2, 6, 1, 3 at ranks 1, 2, 3, 4. Keep ranks 3 and 4 followed by rank 1. Their six columns form \(E\). In \(x=Ez\), every exponent is even. Write \(F'(Ez)=C(z_0^2,\ldots,z_5^2)\).
3. The rank-one Hessian locus of the cubic gives six independent projective directions. Invert the matrix of these columns and scale each dual row by a cube root of the cubic's value at its column. The solver checks the full identity \(C=\sum U_i^3\) with the resulting linear forms. For this identity Hessian rank is exactly the number of nonzero \(U_i\). The last two isolated sextic terms split off.
4. Pair the six \(U_i\) in 15 ways. In each pair take \(q=U_i+tU_j\) for \(t^3=1\), with companion \(U_i^2-tU_iU_j+t^2 U_j^2\). This gives 405 planes **in the cubic**. Pull back to the squares and test each entire three-dimensional equation space for \(z_i^2-s^2z_j^2\), using all 90 possibilities. The counts with zero, one, two independent splits are 144, 198, 63.
5. Complete the split equations to a basis. If it changes by \(B\), change companions by \(B^{-t}\). For every split choose one linear factor as the equation and multiply the other into its companion. This gives \(198\cdot2=396\) lists of type \((1,2,2)\) and \(63\cdot4=252\) of type \((1,1,2)\). Check \(\sum f_i b_i=F'(Ez)\) for all 648. Their characters span 199 dimensions modulo the gradient ideal.

### Independent checks of smoothness and absence of geometric planes

Write the recovered sextic as \(A(z_0,\ldots,z_3)+c z_4^6+d z_5^6\) with \(cd\ne0\). All degree-17 monomials in the first four variables reduce to zero modulo the four derivatives of \(A\). Thus their only common affine zero over the algebraic closure is the origin. The two isolated powers give smoothness of the fourfold.

A plane would project onto a line or plane in the first four variables. Indeed its vector space intersects the last two coordinates in at most a one-dimensional space, since the binary sextic is nonzero. In the line case a nonzero kernel vector is a root of the binary sextic. Varying along this vector, the coefficient of the fifth power of the parameter forces the binary coordinates of every plane point to be proportional to this root. Here both coordinates of the root are nonzero and 6 is invertible. Hence \(A\) vanishes along the projected line. In the plane case \(A\) on the projected plane is a sum of two sixth powers of linear forms up to scalars. It vanishes on a line over the algebraic closure, including when the restriction is zero.

It suffices to exclude lines on \(A=0\). The square map takes such a line to a line or a smooth conic on the recovered four-variable Fermat cubic in \(U\)-coordinates. Two independent linear forms on the original line have independent squares. Three pairwise nonproportional forms have independent squares, giving the conic case. In the line case the four original square coordinates on the image have at most two projective directions among their nonzero restrictions.

The cubic has 27 lines. To see exhaustiveness choose two independent coordinate restrictions on a line. The sum of their cubes has three distinct roots and Hessian determinant proportional to their product. The remaining two restrictions must also be independent and give the same Hessian up to scalar. Unique factorization pairs the coordinates with cube phases. On each of these 27 lines the four square coordinates have at least three directions.

A conic spans a plane whose residual cubic-section component is a line. For each such line set \(U_0=a-\xi, U_j=\xi/r, U_k=b-\eta, U_l=\eta/t\) with \(r^3=t^3=1\). Its plane pencil is \((a,b)=(Ah,Bh)\). Dividing by \(h\) leaves the quadratic

\[
 (A^3+B^3)h^2-3A^2h\xi-3B^2h\eta+3A\xi^2+3B\eta^2 .
\]

For a smooth conic every square coordinate \(l\) must vanish identically or cut a double point, so \(l^t\operatorname{adj}(Q)l=0\) for twice the conic matrix \(Q\). On \((A,B)=(1,s)\) the four polynomials have degree at most eight. Exact interpolation and polynomial gcd give 1 in every pencil. At \((0,1)\) at least one test is nonzero in every pencil. These checks exclude all conics that could come from a line, including those defined only over extensions. This proves geometric plane-freeness.

## [T4] Inversion and its scope

Only now is \(P'\) used for the span solve. In the recovered frame eliminate the character columns against

\[
 \det(E)\,P'(Ez)\pmod {\operatorname{Jac}(F'(Ez))}.
\]

The rule for reading each output matrix is to substitute \(z=E^{-1}x\) into the six stored entries and use [T1]. The chain rule contributes \(1/\det E\) to the character in \(x\). Thus the signed integer weights in the receipt give exactly \(P'\) in the quotient. These weights lift residues to integers between \(-6\) and 6. The equality is over \(\mathbf F_{13}\).

| Dense trial | Terms of \(F',P'\) | \(\det E\) | Type 112 | Type 122 | Residual terms | Rank |
|---|---|---:|---:|---:|---:|---:|
| a | 435, 5699 | 4 | 61 | 31 | 0 | 426 |
| b | 425, 5711 | 6 | 62 | 56 | 0 | 426 |

Python recomputes the two products of each returned pair and their determinant sum using a different substitution and opposite pivot order from C++. The actual multiplication by a degree-12 form goes from \(R_6\) to \(R_{18}\). The dimensions in degrees 6, 12 and 18 are 426, 1751 and 426. Equivalently the middle pairing is obtained by multiplying two sextics and the character into the socle in degree 24. The verifier directly builds the degree-18 multiplication matrix. Its full rank proves the vanishing of the degree-six kernel. A map to degree 12 by ordinary multiplication by this class would have the wrong grading.

**Why every invertible scramble works.** Reflection directions and Hessian ranks are equivariant under \(\mathrm{GL}_6\). The selected frame therefore changes only by transport, rescaling and permutation. In the square variables these changes are again monomial. The cubic directions and dual forms are determined up to permutations and cube phases, all absorbed by the enumeration. Square rescaling preserves the set of split differences. The chosen linear factors and remaining quadrics define the same transported ideals. For completeness, changing the remaining basis of quadrics adds multiples of the chosen linear factors and makes an invertible constant change among the remaining quadrics.

Here is the determinant argument behind independence of those choices. Put the equations and companions in a column \(g\), and let \(S\) exchange the two members of each pair. Then \(\nabla F=(dg)^t Sg\). An invertible triangular change on the equations together with its inverse transpose on the companions has determinant one on the full list. Any further difference of companions is a syzygy of the regular sequence of equations, hence a skew combination of them, also a determinant-one change. Write \(g'=Ug\) for the combined change. The matrices \((dg)^t S\) and \((dg')^t S U\) both take \(g\) to \(\nabla F\). Their determinants agree modulo \(\operatorname{Jac}F\). Indeed change one row at a time. Each row difference is a sum of Koszul relations \(g_i e_j-g_j e_i\). Expanding the determinant with such a row expresses it in the ideal of the other rows dotted with \(g\), by Laplace expansion. Thus the character span transports independently of the chosen complements. Target membership is preserved, including under a nonzero overall scalar or a Jacobian shift. This proves the orbit claim. Recovery does not imply uniqueness of the decomposition.

**Rank test.** In trial a, the first returned 112 character has rank 32 and every \(P'-cJ\) has rank 426. The first 122 character has rank 54 and drops to 425 only at \(c=1,3\). Their actual weights are \(-3,5\) respectively. Deleting either summand leaves rank 426. These two tests rule out identifying those weights by a necessary rank drop. The recovery uses the symmetry of the sextic and a linear span solve.
