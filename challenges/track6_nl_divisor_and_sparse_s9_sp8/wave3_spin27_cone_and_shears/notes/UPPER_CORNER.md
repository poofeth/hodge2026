# A rational certificate for the third vertex

This completes the sharpness assertion of [the metric triangle](TRIANGLE.md). Use its real \(8\) by \(8\) variables \(X,Y\) and the corner \(B=(8,35,21,0)\) divided by eight. The corresponding quadratic test is denoted \(q_B(X,Y)\). We prove it is nonnegative whenever \(X\) is a quaternionic orthonormal frame, for every real \(Y\). The proof is a finite sum of squares identity. Its rational coefficients and the entire integer check are in [the standalone reader](../verify_07_sharp.py) and [its receipt](../receipts/07_sharp.json).

## Polynomial to check

It is legitimate to express this corner by a signed combination of the four grade rows. In order the coefficients are \((0,-1,25,40)/64\). The sign is only used to express a linear functional in a basis. No negative multiplicities are used in the construction.

Flatten \(X,Y\) to 64-vectors \(x,y\) in row order. Use three commuting groups of anticommuting letters acting on them. On the left are the seven spatial letters of the marking. On the right are the five traceless symmetric quaternionic letters \(\mathcal H\) and the three color letters \(\mathcal C\) from the triangle proof. Reversals in a product due to right action only change the sign of a word. For subset sizes \(s=(s_1,s_2,s_3)\) use \(0\le s_i\le (3,2,1)_i\). A word is an operator \(A\) labeled by three subsets \(S_A\) of these sizes. The product of all letters in each group is scalar, so the complementary subset gives the same operator up to sign. These short words yield 4,096 orthogonal matrices in the 64 by 64 matrix space, each with squared Frobenius norm 64. Exactly 2,080 are symmetric. Write \(\mathcal S\) for this last list. This enumeration can be checked by encoding a real Pauli word by two six-bit masks for shift and sign.

The frame equations include \(x^t A x=0\) for the five words of type \((0,1,0)\). The formula for \(q_M\) in the triangle proof gives
\[
 2688 q_B=\sum_D r_D (y^t D x)^2 .
\]
For grade \(k\) use the coefficient \(0,-3,25,8\), respectively. Use the color letters in grades zero and three, and identity color otherwise. Multiply by each of the five right symmetric letters with the indicated coefficient, and include the identity right factor with the opposite coefficient. This specifies every \(r_D\).

Expand \(xx^t\) on the symmetric words. For two words let \(\chi(A,D)\) be \(+1\) if they commute and \(-1\) otherwise. Then
\[
 (y^t D x)^2=\frac1{64}\sum_{A\in\mathcal S}\chi(A,D)(x^t A x)(y^t A y).
\]
Consequently \(128\cdot2688\,\|x\|^2q_B\) is the polynomial \(P(w)\) below with weights supported on \(A=I\) or \(B'=I\),
\[
 P(w)=\sum_{\substack{A,B'\in\mathcal S\\ AB'=B'A}}
 w(A,B')(x^t A x)(x^t B' x)(y^t AB' y).
\]
Count ordered pairs. Give \((I,A)\) and \((A,I)\) weight \(\sum_D r_D\chi(A,D)\) each, adding the two for \((I,I)\). The letters \(B'\) in this calculation are matrix words, separate from the corner \(B\).

## How each nonnegative block works

A block in the certificate contains a triple \(d\), an integer row matrix \(R\), a positive denominator and the lower triangle of a symmetric integer matrix. Dividing by the denominator gives \(M\). All leading principal minors of each \(M\) are strictly positive, checked by fraction-free determinants.

For a type \(s\ge d\) of symmetric words and a triple \(D\) of subsets of sizes \(d\), form the 64-vector
\[
       f_s(D)=\sum_{\substack{A\in\mathcal S,\ \operatorname{type}(A)=s\\
                               D\subset S_A}} (x^t A x) A y .
\]
Order the types lexicographically. For one ground set of size \(n\), on its \(d\)-subsets use the symmetric matrix
\[
       K(U,V)=\sum_{i=0}^d
          \frac{(-1)^{d-i}\binom{|U\cap V|}{i}}{\binom{n-d-i+1}{d-i}} .
\]
For the triples take the tensor product \(\Pi\) of the three such matrices. The reader verifies \(K^2=K\) directly in every size used. The largest single matrix has order 35. Hence these are orthogonal projections.

Apply \(\Pi\) to the subset index of \(f\) and \(R\) to its type index. Pair the resulting rows with \(M\), summing over subsets and vector entries. This quantity is nonnegative. The term from a pair of anticommuting words vanishes since \(y^t AB'y=0\). For a commuting pair of types \(s,t\) and intersection sizes \(j\), its contribution to the weight in \(P\) is
\[
 (R^tMR)_{s,t}\prod_{\alpha=1}^3
 \sum_{i=0}^{d_\alpha}
 \frac{(-1)^{d_\alpha-i}
  \binom{j_\alpha}{i}\binom{s_\alpha-i}{d_\alpha-i}
                   \binom{t_\alpha-i}{d_\alpha-i}}
      {\binom{n_\alpha-d_\alpha-i+1}{d_\alpha-i}}.
\]
This is the inner product of the two projected inclusion columns. The formula follows by first choosing the common \(i\)-subset and then completing the two \(d_\alpha\)-subsets. The reader also verifies it by direct summation.

## Why the residual is identically zero

Subtract the weights of all 14 blocks from the target weights. Also subtract the 12 coefficient entries marked as frame terms, all supported on a pair with one type \((0,1,0)\). Those terms vanish by the frame equations. Call the residual \(w\). It is symmetric in the pair. All weights depend only on the two types and the three intersection sizes. This leaves 167 cases.

For a symmetric commuting pair \(C,D\) it suffices to check
\[
 32w(C,D)+\sum_{\substack{A\in\mathcal S\\B'=A\oplus C\oplus D\in\mathcal S}}
                 \chi(A,D)\,w(A,B')=0 .                               \tag{1}
\]
Here \(\oplus\) is word multiplication ignoring overall sign, or xor of the two masks. To see sufficiency, polarize the four \(x\) indices of \(P\). There are three pair partitions. Contract the first two and last two indices with \(C,D\) in the symmetric word basis. The direct partition yields \(64^2 w(C,D)y^t CD y\). Each crossed partition uses \(\operatorname{tr}(C A D B')\), which vanishes unless \(AB'=\pm CD\). Moving \(D\) past \(A\) gives \(64\chi(A,D)\) times that sign, which cancels the sign in \(y^t AB' y\). For noncommuting \(C,D\) there is no such symmetric product. Dividing the commuting case by 128 gives (1). Since the symmetric words span all symmetric matrices, this checks all fully polarized coefficients. A permutation of the letters preserves commutation, products up to sign, and the type data, so one representative per case suffices.

All 167 left sides vanish after clearing denominators. A changed coefficient spoils 12 cases, and dropping the first frame term spoils eight. The 32 strict principal-minor checks also reject a reversed diagonal sign in each block. This proves \(q_B\ge0\) on every normalized frame, with no numerical feasibility assumption. Combined with the other two corners this proves that the metric tests cut out exactly the triangle.
