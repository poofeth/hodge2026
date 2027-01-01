# The sharper trace bound from varying the metric

Write \(t=\tau_0,\ u=\tau_1,\ v=\tau_3\). For every system in the [trace theorem](TRACE_BOUND.md) the following inequalities hold simultaneously.
\[
 \boxed{\quad v\ge0,\qquad 7t+2u-v\ge0,\qquad 35t-8u-5v\ge0 .\quad}        \tag{1}
\]
Together with \(\tau_2=7t-u-v\) these give a closed triangular region for the normalized traces. Its three extremal rays are
\[
              A=(2,-7,21,0),\qquad B=(8,35,21,0),\qquad C=(1,0,0,7).
\]
In order \(A,B,C\), the barycentric coefficients after normalizing each ray to first entry one are
\[
   \frac{35t-8u-5v}{63t},\qquad
   \frac{4(7t+2u-v)}{63t},\qquad \frac{v}{7t}.                             \tag{2}
\]
They sum to one. Equality in both first tests is equivalent to the nonnegative target ray, and by the trace theorem it forces the original unaveraged character to lie on that ray as well. There is no need to restrict the slopes to quaternionic rank two. The centered statement for nonsimple systems follows by applying (1) to each simple factor with its own central twist.

The triangle is necessary for the quivers and is **exact for all mixed degree-two metric tests**. In particular \(u\ge(v-7t)/2\) is the **exact lower bound supplied by all the mixed degree-two metric tests**, for every \(0\le v\le7t\). We prove sharpness at the two lower endpoints below and give a separate [rational certificate at the upper corner](UPPER_CORNER.md). Realization by actual quivers is a separate question.

## Why every quaternionic two-plane gives a test

Keep the quaternionic structure fixed and change the flat metric through positive quaternionic Hermitian metrics. The connections remain unitary and hyperholomorphic. The Laplacian calculation, minimization and primitivity proof of (5) in the trace theorem work for each metric. The endomorphism algebra, central classes and multiplicity irreducibility are unchanged. For \(o_A\) with any complex matrix \(A\), its scalar trace is zero because \(c_1=0\). Thus \(\mathcal Q(o_A)\ge0\) for all these metrics.

The conjugation on scalar forms stays fixed. On graded products it gives the same maps on the central curvature classes, by the fixed quaternionic action and unitarity. So the metric dependence of the traced pairing is just contraction against the sixth divided power of the metric symplectic form, divided by positive volume. Choose a quaternionic orthonormal frame and let six metric eigenvalues be 1 and the last two tend to zero. Clear the positive denominator first. The limit is exactly the negative top pairing on the remaining quaternionic two-plane \(W\). Equivalently use the contraction to \(W\) in exterior indices. Conversely, diagonalizing a positive metric expresses the numerator as a positive weighted sum over such two-planes. This argument never requires a restriction of a stable bundle to be stable.

Here are direct coordinates for the resulting family. Let \(L,V\) be complex \(16\) by \(4\) quaternionic matrices, meaning \(L\epsilon_2=\epsilon\bar L\) and likewise for \(V\), where \(\epsilon_2=I_2\otimes J\). First use \(L^\dagger L=I_4\). The two-plane is the column span of \(L\). For a quaternionic matrix of lowerings \(A\), set \(V=A^\dagger L\). Every \(V\) occurs by extending the map from those columns. It suffices to test quaternionic \(A\), since they form a real structure on the complex matrix space, and the polarized pairing is real there. More explicitly \(o_A^\natural=o_A\) on that real space, so a general complex combination gives the sum of the real and imaginary quadratic forms.

For a Hermitian hyperholomorphic slope \(M\) put
\[
 H=\tfrac{i}{2}(V^\dagger M L-L^\dagger M V),\qquad
 q_M(L,V)=\tfrac12\operatorname{tr}(H^2)-\tfrac14(\operatorname{tr}H)^2 .
\]
Here \(H\) is quaternionic Hermitian. Compressing the skew matrix of \(N_A h_M\) gives \(-2H\epsilon_2\), so the compressed test equals \(4q_M\). This also allows \(L^\dagger L=dI\) with \(d>0\) by homogeneity. For general curvature use the same pointwise sum in Hermitian coefficient axes as before. Alternatively the pairing only depends on \(\operatorname{ch}_2\) by the twice-applied trace formula. In particular it is linear on second characters.

## Three small witnesses

It is enough to apply these linear tests to the finite Clifford-color average. Each conjugate still satisfies every test, by transforming the metric and the lowering. One can work on real differential forms without any isogeny. The sign average kills all mixed slope covariances. Even Clifford permutations and the color cycle make the remaining weights uniform on each of the four slope grades. Equivalently, use the four rows of the trace table and evaluate only their uniform averages. Denote by \(q_k\) the average of \(q_M\) on the \(k\)-th slope grade.

To specify \(L\) by two complex columns \(w,z\), append \(-\epsilon\bar w,-\epsilon\bar z\) immediately after their respective columns. Use zero-based indices. The first two tests take \(V=g_0L\). The last takes \(V=(I_8\otimes iH_2)L\) with \(H_2=\operatorname{diag}(1,-1)\).

| Test | \(w,z\) | \((q_0,q_1,q_2,q_3)\) | Value on any averaged character |
|---|---|---|---|
| 1 | \(e_0,e_8\) | \(2,-2/7,-2/7,6/35\) | \(2v/35\) |
| 2 | \(e_0+i e_8,e_2+i e_{10}\) | \(-8/3,-8/7,40/21,8/21\) | \(4(7t+2u-v)/63\) |
| 3 | \(e_0+i e_2+i e_5+e_7,e_8+i e_{10}-i e_{13}-e_{15}\) | \(-32/3,160/7,-32/21,32/21\) | \(8(35t-8u-5v)/63\) |

Substitution of the four grade rows verifies the last column. These three tests prove (1). The [integer calculation](../receipts/06_triangle.json) also perturbs each test and supplies traces that violate just one inequality each.

## Why all metric tests still allow the target

The following identity makes the sharpness of the lower bound precise. Encode \(L,V\) by real \(8\) by \(8\) matrices \(X,Y\). For each spatial row take the real and imaginary parts of the two color entries in the first chosen complex column followed by those for the second. In this paragraph the letters in a tensor word still denote the two by two matrices. Let \(\mathcal G\) be the identity and the seven spatial Clifford words of the first marking. On the right put
\[
  \mathcal H=\{XII,JIJ,JJX,JJZ,ZII\},\qquad
  \mathcal C=\{IXJ,IJI,IZJ\}.
\]
These are the five real traceless quaternionic Hermitian axes on two columns and the three commuting-with-them color units, respectively. Use the real Frobenius pairing. A slope axis is \(iR\) times a color unit, where \(R\) is a spatial word. Its real skew action uses \(X\mapsto R X c\) with \(c\in\mathcal C\) for grades 0 and 3, \(c=I\) for grades 1 and 2, up to an irrelevant overall sign. Decomposing \(H\) above in the identity and the five Hermitian axes gives
\[
  q_M=\tfrac12\left(\sum_{h\in\mathcal H}\langle R X c h,Y\rangle^2
                                -\langle R X c,Y\rangle^2\right).
\]

The target with \(t=1\) has one representative with grade weights \((0,5,1,10)/16\), as the trace table shows. Let \(q_A\) be its average. For arbitrary \(X,Y\), including unnormalized ones,
\[
\begin{split}
48 q_A={}&\|X\|^2\|Y\|^2-\sum_{g\in\mathcal G}\langle gX,Y\rangle^2\\
 &+\sum_{g\in\mathcal G,h\in\mathcal H}\langle gXh,Y\rangle^2
       -\sum_{h\in\mathcal H}\langle Xh,X\rangle\langle Yh,Y\rangle .       \tag{3}
\end{split}
\]
This is a finite polynomial identity. [The standalone check](../verify_06_triangle.py) expands both sides multiplied by 14, with integer weights \(15,1,2\) on the signed square lists of grades 1, 2, 3. It collects unordered monomials in \(X\) and \(Y\) separately. Of the \(2080^2\) possible coefficients, 45,568 are nonzero on both sides and all coincide. This is a coefficient proof for arbitrary real inputs.

For a quaternionic orthonormal frame \(L\), the last sum is zero since \(\langle Xh,X\rangle=0\). The eight vectors \(gX\) are orthogonal of norm \(\|X\|\) by the Clifford identities. The first line is therefore nonnegative by orthogonal projection, and the remaining terms are squares. This proves the full family of tests at \(A\). In fact the only null \(Y\) are in the real span of the eight \(gX\). For these inputs each remaining square vanishes as well, by skew symmetry when the two Clifford words differ and by the normalization otherwise.

At \(C\) use a real spatial quaternionic line. For example \(M=e_0 e_0^t\otimes H_2\) with \(e_0\) now the first spatial axis has a rank-two range. Its exterior projector has grade powers \(1/8,0,0,7/8\) in the four exterior blocks. The traces are proportional to \(C\). It is realized by an opposite line pair after an even scaling, with nonzero arrows on disjoint dual labels of the quotient surface. Its average passes all tests. By linearity the full segment \(AC\) passes, which gives the lower envelope claim. In particular a strict gap from the target would require information beyond these metric inequalities.
