# Four further determinant calculations

The [Gaussian operation](LIMIT.md) for finite binary systems gives a stronger lower bound if we use finite shear parameters and keep the last three variances separate. The resulting limit of squared projection fractions is
\[
 \frac{983222021285706920004044836}{1001900100549013650005056045}
      =0.9813573436582433\ldots .
\]
In particular finite quivers on the marked Gaussian sixteenfold exceed **98.13573436 percent**. As with the earlier limit, this is an existence bound. The proof does not specify a small finite rank achieving the quoted threshold. It also does not count period directions.

## Input and operation

Use the Pauli coefficients in [the two-variable calculation](LIMIT.md). We need variance 3 on III, XII, ZII, variance \(y_1,y_2,y_3\) on JJI, JXJ, JZJ, and variance 1 on all remaining words. All covariances between different coefficients vanish. The initial choice is \(y_1=y_2=y_3=1\). Here is why it is available. In the notation of the earlier calculation the closed covariance cone contains \((3,0,0,1)\) and \((3,y_*,1,1)\) with \(y_*>1\). Reversing orientation on the spatial four-space by the reflection \(\operatorname{diag}(-1,1,1,1)\) exchanges groups \(B,D\), preserving \(A,T\). Thus it contains \((3,1,y_*,1)\) too. Average the last two and interpolate with the first. This gives \((3,1,1,1)\).

For a centered Gaussian \(S\) with these variances, let \(P=C_3=\mathrm{JJI}\). At shift \(s>0\) use the inverse \(R=(S+s P)^{-1}\) with weight \(\det(S+sP)^2\). Take its centered covariance. Indeed this is operation (2) in the earlier proof with \(U=P/s\), since
\[
               S(I+PS/s)^{-1}=sP-s^2 P R P .
\]
The common shift, scale and orthogonal congruence can be removed. Every determinant-weighted moment through order two is polynomial before division by the total weight. This is why the finite-system approximation proof applies even though inverses are unbounded near a singular matrix.

Conjugation by any real three-letter Pauli word acts by a sign on each coefficient. Multiply the result by its sign on \(P\) so it preserves the shift as well. These 64 operations preserve the law of \(R\) with its weight. The twisted signs are distinct on all 36 axes, with just \(P\) having trivial sign. Thus the covariance is diagonal and the mean is along \(P\).

## Exact derivatives of a determinant average

Set
\[
              F(M)=\mathbb E\det(S+M)^2,\qquad F=F(sP).
\]
Denote first and second derivatives at \(sP\) in word direction \(L\) by \(F'_L,H_L\). Let \(r_L\) be the coefficient of \(L\) in \(R\), and \(u_L\) its weighted raw second moment. Differentiating gives
\[
 \mathbb E_w r_L=\frac{F'_L}{16F},\qquad
 \frac{H_L}{F}=256u_L-16\sum_Q\chi(L,Q)u_Q,
\]
where \(LQ=\chi(L,Q) QL\). In the second identity use \(4\operatorname{tr}(RL)^2-2\operatorname{tr}(RLRL)\) and the trace orthogonality of the Pauli basis. On the symmetric words \(\chi^2=32I+4\chi\). The reader verifies all entries, giving the inverse formula
\[
                     u=(12I+\chi)H/(2560 F).                          \tag{1}
\]
Subtract the squared mean on \(P\). Divide by one third of the resulting variance on the identity axis. The [rational check](../receipts/11_shears.json) confirms the 33 fixed variances at all four steps.

Here are details of computing the derivatives without sampling. The unit variances on all symmetric Pauli coefficients form an orthogonally invariant symmetric Gaussian \(G\), with independent entries on and above the diagonal, variance 8 on the diagonal and 4 off it. Indeed the words divided by \(\sqrt8\) are orthonormal for the trace pairing. Add independent shifts to get
\[
                   G+x I_8 +\sum_{j=1}^5 v_j C_j.
\]
The variance of \(x\) is 2. The entries of \(v\) have variances \(2,2,y_1-1,y_2-1,y_3-1\), with mean \(s\) in coordinate three and zero elsewhere. The non-Gaussian-matrix part has eigenvalues \(x\pm r\) four times each, \(r=|v|\).

The heat operator for averaging over \(G\) on symmetric functions of the eight eigenvalues is
\[
 \exp(4\mathcal D),\qquad
 \mathcal D=\sum_i\partial_i^2+
        \sum_{i<j}\frac{\partial_i-\partial_j}{\lambda_i-\lambda_j}.
\]
For a proof, Gaussian averaging on polynomial functions of entries is the exponential of the sum of the second derivatives times half their variances. At diagonal input an off-diagonal entry in positions \(i,j\) has zero first variations of the two eigenvalues. Their second variations are \(2/(\lambda_i-\lambda_j)\) and its negative, by the two by two characteristic polynomial. This gives the displayed radial operator. Every iterate remains conjugation invariant and polynomial, so repeated eigenvalues cause no problem.

Let \(m_{a,b}\) sum all distinct monomials with \(a\) exponents two and \(b\) exponents one. Start at \(m_{8,0}\). Direct differentiation and pairing exchanged monomials gives
\[
 \mathcal D m_{a,b}
  =(9-a-b)(10-a-2b)m_{a-1,b}
    -2\binom{b+2}{2}m_{a-2,b+2}
    -\binom{10-a-b}{2}m_{a,b-2} .
\]
Terms outside the index range vanish. For instance a pair of squares contributes \(-2\lambda_i\lambda_j\), and the sum of the two patterns with exponents two and one gives \(-\lambda_i-\lambda_j\) for that pair term. The series stops at order eight.

Evaluate the heat polynomial on the eight eigenvalues \(x\pm r\pm t\), two of each choice of signs. Write \(g(x,r)\) for the value at \(t=0\) and \(d_\parallel(x,r)\) for its second \(t\)-derivative there. The identity direction differentiates \(g\) in \(x\). For \(C_j\) differentiate in \(v_j\). In particular the transverse second derivative is \(d_\perp=g_r/r\). For any of the other 30 words use
\[
                 d_\perp+
            \frac{d_\parallel-d_\perp}{r^2}
                   \sum_{j:\chi(L,C_j)=1} v_j^2 .                     \tag{2}
\]
To verify (2), decompose \(L\) into commuting and anticommuting parts with the involution \(E=\sum v_j C_j/r\). The squared trace-norm fraction of the commuting part is the displayed sum divided by \(r^2\), by expanding \(\operatorname{tr}(LELE)\). Both diagonal four by four blocks are traceless since \(\operatorname{tr}L=\operatorname{tr}(LE)=0\). They have equal squared norm since \(L^2=I\) and the two off-diagonal blocks are transposes. On each diagonal block the spectral Hessian is a multiple of squared norm on the traceless space. Indeed diagonalize there and use permutation symmetry of the four diagonal positions. Cross terms between the two diagonal blocks use their traces and vanish. The off-diagonal quadratic form is a multiple of squared norm by independent sign changes and permutations in the two blocks. Its pairing with a diagonal variation vanishes by block sign. A unit involution commuting with \(E\) and splitting each four-space two plus two gives \(d_\parallel\). An anticommuting unit involution replaces \(r\) by \(\sqrt{r^2+t^2}\), giving \(d_\perp\). This proves the formula. The numerator in the quotient is divisible by \(r^2\), also checked coefficientwise.

Finally average the polynomials in \(x,v\) by independent scalar Gaussian moments. The centered even moment of order \(2k\) with variance \(b\) is \((2k-1)!!b^k\). Only the shifted coordinate needs the binomial expansion. All of (1) is then rational for the chosen shifts and input variances.

## The four steps

Rotate the three entries cyclically to the left between rows. This can be done by a spatial orthogonal change of coordinates. For example the products of the Clifford rotations \((1+C_i C_j)/\sqrt2\) for \(3\le i<j\le5\) give signed permutations and preserve the two other active axes. Signs have no effect on the diagonal covariance.

| Shift | Output variance on JJI | JXJ | JZJ | Squared projection |
|---:|---:|---:|---:|---:|
| \(613/100\) | 1.737480618495 | 1 | 1 | 0.96910751 |
| \(313/50\) | 1.726317968695 | 1 | 1.545006889455 | 0.97659124 |
| \(27/4\) | 1.706719453440 | 1.400959438829 | 1.553601074860 | 0.98117414 |
| \(9\) | 1.614839709621 | 1.462333913309 | 1.601012028523 | 0.98135734 |

The listed variances are exact decimals after a small rational interpolation. Its purpose is to keep denominators short. The first raw output has first entry greater than \(3/2\) and the other two exactly one. Thus we can use any of the three points with one entry \(3/2\) and two entries one, by initial-point interpolation and rotation. For each raw output \(u\) put \(\epsilon=10^{-10}\). Multiply \(u-(1,1,1)\) by \(1-\epsilon\). Round each resulting coordinate up to the next multiple of \(10^{-12}\), leaving exact multiples fixed, and add back \((1,1,1)\). This is exactly the convex combination with weight \(1-\epsilon\) on \(u\), twice the three rounding increments on the three available points, and the rest on the initial point. The increments together cost less than \(\epsilon\). It is an operation in the closed covariance cone.

The traces depend only on \(\bar y=(y_1+y_2+y_3)/3\) by the signed permutations. Use the readout of [the preceding limit proof](LIMIT.md) with \(y=\bar y,z=1\). The final ray in those units is
\[
 (43.678185651453,-103.172784771795,387.311012589231,21.609071742735).
\]
The rational value in the opening follows. The [standalone verifier](../verify_11_shears.py) uses exact integer and fraction arithmetic. The [binary obstruction](BINARY.md) continues to apply to all the finite approximants. The gain in squared projection supplies no additional period directions.
