# Why a Schur functor cannot remove the two-class obstruction

This completes the [axial obstruction](AXIAL.md). At a centered split node of line rank \(r\) with positive definite Gram \(G\), every nonconstant irreducible Schur representation on the coefficients has positive definite Gram again. Here a power of the determinant counts as constant because the input mean is zero. The statement concerns the resulting character even if a separate check is needed for irreducibility of the arrows.

The centered law has covariance rank at least 35. Thus \(r\ge36\), as the \(r\) slope vectors sum to zero. The calculation uses this rank bound in just one estimate. The [exact tests](receipts/58_schur.json) include the self-dual case of the middle exterior power, where the cubic trace vanishes and the single fourth-trace coefficient is negative.

## Four scalar indices

Write \(\tau\) for normalized matrix trace on the indicated representation, and \(T\) for the differential of the Schur representation on traceless matrices. Use a unitary form, so \(T(X^*)=T(X)^*\). Define \(u,v,f,b\) by
\[
 \begin{split}
     \tau T(X)^2&=u\,\tau X^2,\qquad
     \tau T(X)^3=v\,\tau X^3,\\
     \tau T(X)^4&=f\,\tau X^4+3b(\tau X^2)^2 .
 \end{split}                                                       \tag{1}
\]
These formulas follow by symmetric polynomials in the eigenvalues on traceless diagonals, then by conjugation and density. We have \(u>0\) for a nontrivial restriction to \(\mathfrak{sl}_r\). We will use nonnegative \(b_+,b_-\) such that
\[
 \begin{split}
 b&=b_++b_-,\\
 u^2&=f+b-2b_+/(r+1)+2b_-/(r-1),\\
 v^2/u&\le j=f-2b_+/(r+2)+2b_-/(r-2).                              \tag{2}
 \end{split}
\]
Here is a proof by three reference representations.

Every **reversed-word symmetric** trace of four letters is linear in \(u,f,b\). Indeed the fully symmetrized trace is given by (1). In the difference of two neighboring orders, adding the reversed words yields, up to cyclic ordering, the trace of a product of two commutators. This is bilinear trace on the Lie algebra, given by \(u\). Adjacent transpositions suffice. In particular the assertion applies to squared norms of symmetrized quadratic operators and the squared Casimir.

Take the standard representation and its symmetric and exterior squares. For the standard one the triple \((u,f,b)\) is \((1,1,0)\). For the two squares put \(\sigma=1,-1\), respectively. Direct summation over \(x_i+x_j\) for \(i\le j\) or \(i<j\) gives
\[
  u=\frac{2(r+2\sigma)}{r+\sigma},\quad
  v=\frac{2(r+4\sigma)}{r+\sigma},\quad
  f=\frac{2(r+8\sigma)}{r+\sigma},\quad
  b=\frac{2r}{r+\sigma}.
\]
In particular these three triples are independent and \(b\) is positive on both squares.

Define \(b_+\) as the linear functional vanishing on the standard and exterior triples and equal to \(b\) on the symmetric one. Define \(b_-\) by exchanging the two squares. Both are nonnegative on every representation. Indeed use the squared normalized Hilbert-Schmidt norms of
\[
 T(E_{1r})^2,\qquad
 T(E_{1r})T(E_{2,r-1})-T(E_{1,r-1})T(E_{2r}).
\]
The matrix units in each product commute, so the reversed-word test applies. Both operators vanish on the standard module. The first vanishes on the exterior square and takes \(e_r^2\) to \(2e_1^2\) on the symmetric square. The second vanishes on the symmetric square by commuting polynomial derivatives. It takes \(e_r\wedge e_{r-1}\) to \(2e_1\wedge e_2\) on the exterior square. These are positive multiples of the defining functionals.

For a normalized trace orthonormal Hermitian basis \(A_i\) of traceless matrices the sum \(\sum T(A_i)^2\) commutes with the full action by invariance of the pairing, and hence equals \((r^2-1)u I\). Thus \(u^2\) is linear in the same triple. Its expression in (2) follows by testing the three reference modules.

For a real nonzero traceless diagonal \(X=\operatorname{diag}(x_i)\) put \(T_{ij}=T(E_{ij}-\delta_{ij} I/r)\), and
\[
 J_X=\frac{2r}{r^2-4}\sum_{i,l}\frac{x_i+x_l}{2}T_{il}T_{li}.
\]
On the standard representation \(J_X=X\). The trace pairing \(\tau(J_X T(X))\) is \(v\tau X^2\), since reversing the first two letters is already included and the trace is cyclic. The ratio \(j=\tau J_X^2/\tau X^2\) is linear in \(u,f,b\). It is one on the standard module. On the two squares \(J_X=(v/u)T(X)\). To verify this on occupation numbers \(n_i\), the off-diagonal product has entry \(n_i(1+\sigma n_l)\) and the diagonal product has entry \((n_i-2/r)^2\). Substitution gives the displayed factor. Evaluation on the three modules now gives the last formula of (2) by Cauchy-Schwarz.

[Verifier 58](verify_58_schur.py) checks the two matrix-unit tests, diagonal operator and all four traces by actual weights. It also tests the adjoint and the representation of partition \((2,1)\), using the weights of the standard tensor symmetric square with those of the symmetric cube removed. These examples test both nonzero coefficients at once.

## Transfer of the Gram

A weight of the representation replaces the input slope list by the corresponding linear combination. Evaluate (1) on every traceless diagonal of coefficients of these slopes, then polarize. The second and third moments acquire factors \(u,v\). The fourth moment is \(f\) times the input fourth moment plus \(b\) times the Gaussian Wick tensor with the input covariance. The term with three pairings accounts for the factor 3 in (1).

Use \(D,M,L,A,D_{\rm G}\) of [the two-class calculation](AXIAL.md). This gives
\[
       L'=uL,\qquad M'=vM,\qquad
       D'=fD+(u^2-f-b)A+bD_{\rm G}.
\]
Inserting (2) yields
\[
 D'= jD
    +b_+\left(D_{\rm G}+\frac{2D}{r+2}-\frac{2A}{r+1}\right)
    +b_-\left(D_{\rm G}-\frac{2D}{r-2}+\frac{2A}{r-1}\right).
\]
Both parentheses are strictly positive. Indeed \(0\le D\le A\), \(A\le56\cdot48^2 w^2\), \(D_{\rm G}\ge9744 w^2\), and \(r\ge36\). Even the smaller lower bound is \(102480 w^2/37\). Hence if \(v\ne0\), then \(D'>v^2 M^2/(uL)\) by \(D>M^2/L\). When \(v=0\) it suffices to have \(b>0\) or \(j>0\). If \(b=0\), both nonnegative coefficients vanish and \(j=f=u^2>0\). This proves positive definiteness in every case.
