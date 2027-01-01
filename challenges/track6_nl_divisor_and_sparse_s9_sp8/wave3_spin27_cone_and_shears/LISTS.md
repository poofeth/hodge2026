# Matching lists of arbitrary Hermitian slopes

Suppose two sums of lines on a marked Gaussian torus have equal Chern characters in every degree. Assume we can clear torsion and choose the same symmetric representatives. We can make the two lists of lines exactly equal by adding bundles to each side. All the additions lift over the **whole polarized graph**, allowing a ramified base. We allow common repetition and a common multiplication pullback. A common polar twist before the construction puts every line on the negative semidefinite side. This is useful when different lists with the same character move on different subspaces of periods.

The result concerns a finite number of lists. It can use large additions, and does not give a common finite addition for infinitely many lists. Below we prove the result as a rational span statement with explicit positive generators.

## Lists and the polarized graph

Let \(V=\mathbb Q(i)^n\). For every positive semidefinite Hermitian \(M\) on \(V\), use an independent rational basis symbol \([M]\). In this note \([0]\) is the unit. The algebra \(\mathcal A\) has product \([M][N]=[M+N]\). Set
\[
 \Omega_j\Big(\sum w_M[M]\Big)=\sum w_M\Lambda^j M,\qquad 0\le j\le n .
\]
Call a list polar if every \(\Omega_j\) is scalar. Indeed, in the convention of [the trace proof](TRACE_BOUND.md) use a line of class \(-m^2 h_{\bar M}\) for the symbol \([M]\), with common sufficiently divisible \(m\). The coefficient matrices of its exponential in exterior degree \((j,j)\) are the conjugates of these minors times fixed nonzero scalars. Thus a polar list has character in the powers of the product polarization \(\theta\). The product of lists corresponds to tensor product, including at these same scales.

Use the period graph with any small symmetric \(A:\bar V_\mathbb C\to V_\mathbb C\). We will use a subalgebra \(\mathcal U\) spanned by explicit positive lists. They are \([0]\), the lists below and their finite products. Every generator gives a moving bundle over this entire graph up to a positive repetition and a cover. At the center we get the specified lines, counting every multiplicity. We will show
\[
            \mathcal U=\{\mu\in\mathcal A:\Omega_j\mu
                         \text{ is scalar for every }j\}.                \tag{1}
\]
The positive lists alone need not fill the polar cone. The rational span in (1) suffices for matching.

## A positive construction

Use \(k\) factors with \(1\le k\le n\). On factor \(e\) take an \(n\) by \(m_e\) Gaussian integral matrix \(X_e\) with \(X_e X_e^\dagger=c_e I,\ c_e>0\). Write \(X\) for their horizontal concatenation. On the orthogonal direct sum of the source spaces take a positive definite rational Hermitian matrix \(B\) as follows.

* It acts by a positive scalar \(a_e\) on \(\operatorname{im}X_e^\dagger\) in each factor.
* On the direct sum of the kernels it can be any positive definite Hermitian matrix, with entries in \(\mathbb Q(i)\). It can mix different factors there.

Select one coordinate from each factor. For such a selection \(I\) let \(X_I\) be the matrix of those columns, \(B_I\) the corresponding principal matrix. Our generator is
\[
             \sum_I \det B_I\ [X_I B_I^{-1}X_I^\dagger].                 \tag{2}
\]
No independence condition is imposed on the selected columns.

To see that (2) is polar, introduce an arbitrary test matrix \(L\). For \(D=\bigoplus z_e I_{m_e}\), the coefficient of \(z_1\cdots z_k\) in
\[
 \begin{split}
  \det(I+D(B+X^\dagger L X))
    &=\det(I+DB)\det(I+L X(I+DB)^{-1}D X^\dagger)\\
    &=\det(I+DB)\det\!\left(I+\sum_e
                      \frac{z_ec_e}{1+z_e a_e}L\right)
 \end{split}
\]
is a linear combination of sums of principal minors of \(L\) of each order. On the left it is \(\sum_I\det B_I\det(I+L X_I B_I^{-1}X_I^\dagger)\). The minors of \(L\) of fixed order with given row and column sets are linearly independent, by their different sets of variables in each monomial. Comparison gives the scalar property in every degree.

Here are the moving bundles. Use the auxiliary graph \(A_e=X_e^\dagger A\bar X_e/c_e\). It is symmetric and satisfies \(X_e A_e=A\bar X_e\), so addition by \(X\) is holomorphic on the moving tori. On the source product, with \(A_*=\bigoplus A_e\), we have \(B A_*=A_*\bar B\). In fact each \(A_e\) maps into the specified scalar space and kills the conjugate of the kernel. This is exactly the type condition for \(h_{\bar B}\). Choose a square \(d^2\) that clears the denominators and gives an even integral polarization. Its symmetric line extends along the graph. For instance one can use the local relative polarization homomorphism with this integral alternating form and pull the Poincare line back along its graph for half the polarization.

On each factor take the complete intersection of \(m_e-1\) translated theta divisors and the flat sheaf with split central normalization from [the coordinate calculation](COORDINATES.md). In dimension one just use the elliptic curve. Each central elliptic coordinate occurs \((m_e-1)!\) times, up to torsion translation. Tensor the exterior product of these sheaves by the source polarization of matrix \(d^2 B\) and by the relative Poincare line using \(X\) and the dual target. Use the principal target identification. Push to this target over the common local base, with the roots at the nodes adjoined as in that calculation.

On every central summand and for every flat parameter the line has polarization \(d^2 B_I>0\) on a product of \(k\) elliptic curves. The higher cohomology vanishes, and the number of sections is \(d^{2k}\det B_I\). This holds even if \(X_I\) has a kernel. Proper cohomology and base change, over a neighborhood of the compact central dual, give a vector bundle. The formula for the central summand follows from [Mukai's polarization pullback and translation formulas](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BDBEBAC584BE15236C2D62C383A34245/S002776300001922Xa.pdf). Indeed \(dmX_I^\dagger\) factors through \(d^2 B_I\) for sufficiently divisible \(m\). After pulling the target back by \(dm\), the line matrix is
\[
                  -m^2\overline{X_I B_I^{-1}X_I^\dagger}.
\]
Torsion translates and flat torsion twists disappear after enlarging \(m\). We use the square of a symmetric line of half the class, independent of its two-torsion choice. The common factor \(d^{2k}\prod_e(m_e-1)!\) is harmless. Products and sums use common multiples and fiber products of the covers. This proves the positive construction and the inclusion from left to right in (1).

## Isolating a matrix difference

Fix a rational linear functional \(f\) annihilating \(\mathcal U\). Write \(f(M)=f([M])\). For an \(n\) by \(k\) Gaussian matrix \(Y=(y_1,\ldots,y_k)\) of rank \(k\), put
\[
                g_Y(K)=\det K\,f(YK^{-1}Y^\dagger)
\]
on positive definite rational Hermitian \(K\). For a positive semidefinite step \(P\) write \(\Delta_P g(K)=g(K+P)-g(K)\). We claim
\[
              \Delta_{s_1E_{11}}\cdots\Delta_{s_kE_{kk}}g_Y(K)=0
                     \quad(s_i>0\text{ rational}).                       \tag{3}
\]

First assume \(Y\) integral. Include two identical distinguished columns \(y_e\) in factor \(e\) of (2). Complete to \(X_e X_e^\dagger=c_e I\) with the remaining columns alone spanning \(V\). For example use enough copies of the orbit under signs and coordinate permutations. Projection of the \(2k\) distinguished coordinate vectors onto the direct sum of the kernels is injective on their span. Indeed a vector supported there in \(\bigoplus\operatorname{im}X_e^\dagger\) vanishes by the spanning property.

Prescribe the compression of \(B\) to these \(2k\) coordinates. Use \(K_{ee}\) on both diagonal entries of a pair, \(K_{ee}-\delta\) between them and \(K_{ej}\) on all four entries from pair \(e\) to pair \(j\). For small positive rational \(\delta\) this form is positive definite, with matrices \(2K-\delta I\) and \(\delta I\) on the equal and opposite subspaces. Subtract the compression of a sufficiently small positive scalar times the projector onto the active spaces \(\operatorname{im}X_e^\dagger\). Realize the remaining positive form on the projected vectors in the kernels, using injectivity. Extend it positively on a rational complement. Restoring the active scalar gives an allowed \(B\) with precisely the prescribed compression.

Change it independently by the \(k\) steps \(s_e(v_e-v'_e)(v_e-v'_e)^\dagger\), where \(v_e,v'_e\) are the two distinguished coordinate vectors. These differences lie in the kernels. In the alternating sum of the \(2^k\) lists, any selection omitting the distinguished pair in some factor cancels. Every other selection has the same \(X_I=Y\), and its \(B_I\) changes exactly by the indicated diagonal steps. Thus \(2^k\) copies of (3) vanish. Clearing \(Y\) by \(b\) and scaling \(K\) and the steps by \(b^2\) proves (3) for rational \(Y\).

[Check 95](receipts/95_lists.json) works in three complex dimensions with three factors of six columns each. It compares all the actual rational atoms before applying a functional. The mixed sum has eight terms of signed total mass 240. One extra cross entry and its conjugate change this to 15 terms and give nonscalar minors.

## Why finite differences imply a polynomial here

Since \(g_{YR}(R^\dagger K R)=|\det R|^2 g_Y(K)\) for invertible Gaussian rational \(R\), (3) holds for any \(k\) rank-one steps whose underlying vectors are independent. It holds for dependent steps too. In a dependence choose \(x\) in the span of the others and \(y\) outside the whole span. Up to the same positive step scale use
\[
        xx^\dagger+yy^\dagger
         =\tfrac12(x+y)(x+y)^\dagger+\tfrac12(x-y)(x-y)^\dagger .
\]
Apply the other \(k-1\) differences first. By downward induction on the span dimension, the resulting function is unchanged by each of the last three steps involving \(y\). Evaluating it after the two equal sums proves invariance under the first step as well. All shifts stay in the positive cone.

It follows that \(g_Y\) is a polynomial of total degree less than \(k\). To see this without any regularity assumption choose a real coordinate basis of rational Hermitian matrices consisting of rank-one steps, from \(e_j,e_j+e_l,e_j+i e_l\). On the nonnegative rational coordinate cone from any positive definite starting point, use the ordinary binomial expansion of the commuting translations on a mesh \(1/b\). All terms of total difference order \(k\) or higher vanish. This gives a polynomial of degree below \(k\) on that grid. The polynomials agree on the integer grid and so agree on all the rational mesh points. Cones from any two starting points overlap on a full translated grid, proving the assertion globally.

For \(k=1\) we obtain \(f(sxx^\dagger)=s f(xx^\dagger)\). Moreover all signed lists of rank at most one with zero first moment belong to \(\mathcal U\). Indeed \(f(0)=0\). For integral columns a signed relation can be made the difference of two positive lists of scalar moment by adding enough signed-permutation orbits to both sides. These positive lists occur in (2) with \(k=1,\ B=I\), using repetitions. Clear rational columns by the scaling identity. The same proof gives that \(f\) annihilates any signed rank-one list with scalar first moment. Since this holds for every annihilator \(f\), extension of a vector space basis proves the claimed membership. This use of duality is purely algebraic.

## Classifying the functionals by rank

We prove by induction that on matrices of rank at most \(k\) every annihilator has the form
\[
                    f(M)=\sum_{j=1}^k
                        \operatorname{tr}(W_j\Lambda^j M),              \tag{4}
\]
with \(W_j\) rational Hermitian and traceless. Rank zero and rank one follow from the preceding paragraph. All the terms in (4) annihilate \(\mathcal U\) on the entire cone by the scalar property. Subtract the terms obtained through rank \(k-1\). We may thus assume \(k\ge2\) and \(f=0\) below rank \(k\).

Let \(\nu\) be any signed rank at most one list of zero first moment. Then \(f_\nu(M)=f(\nu[M])\) is again an annihilator, since \(\mathcal U\) is an algebra. It vanishes below rank \(k-1\), so on rank \(k-1\) it is a linear functional of \(\Lambda^{k-1} M\) alone. Here one can remove every lower term successively. A Hermitian form on \(\Lambda^j V\) is determined by its values on decomposable vectors. Indeed expand on arbitrary \(x_1\wedge\cdots\wedge x_j\) and compare barred and unbarred coefficients. Polynomial identities on Gaussian rational inputs hold in independent real and imaginary variables.

Use \(p=y_1y_1^\dagger,\ M=\sum_{i>1}y_i y_i^\dagger/t_i\), and
\[
                 \nu=[p/t_1]-[p]/t_1+(1/t_1-1)[0] .
\]
Then
\[
         g_Y(\operatorname{diag} t)-g_Y(\operatorname{diag}(1,t_2,\ldots,t_k))
                     =\Big(\prod t_i\Big) f_\nu(M).
\]
The right side depends only on \(t_1\), since \(\Lambda^{k-1}M\) scales by \(1/\prod_{i>1}t_i\). The same holds for each position and in every congruence basis. Thus the polynomial \(g_Y\) is a sum of univariate polynomials on every such diagonal.

Every homogeneous part \(G\) of degree \(j\ge2\) is zero. Indeed the diagonal assertion, continued to zero entries, gives \(G(aa^\dagger+bb^\dagger)=G(aa^\dagger)+G(bb^\dagger)\) for independent \(a,b\). By polynomial continuation take \(b=a\). The factor \(2^j-2\) gives \(G(aa^\dagger)=0\). The diagonal assertion now gives zero everywhere by rational Hermitian elimination. Hence \(g_Y\) is affine.

Write \(U=\operatorname{im}Y\). In this fixed basis of \(U\), the formula for \(f\) on the full rank cone is now
\[
              f(Y D Y^\dagger)=a\det D+L(\operatorname{adj}D),          \tag{5}
\]
where \(L\) is linear. We have to remove the second term. For \(p=Yxx^\dagger Y^\dagger\), take \(\nu=[2p]-2[p]+[0]\). On positive semidefinite \(D\) of rank \(k-1\) with \(x\) outside its image, the rank-one update of every minor is affine in the step. Using the vanishing of \(f\) below rank \(k\) gives
\[
                 f_\nu(Y D Y^\dagger)=-L(\operatorname{adj}D).
\]
The left side is a polynomial there by the induction hypothesis. For fixed nonzero \(x\), the identity extends to all such \(D\) by writing \(D=RR^\dagger\) or using sums of \(k-1\) weighted columns and varying them. If \(x\) lies in the image, the left side is zero. Vary \(x\) in each image. Every rank-one direction occurs as the adjugate up to positive scale, by choosing the kernel of \(D\). Hence \(L=0\). This rules out, in particular, a lower minor supported just on the rank \(k\) stratum.

## The last exchange

For arbitrary \(x_i\in V\) consider
\[
                 F(x_1,\ldots,x_k)=f\Big(\sum_i x_i x_i^\dagger\Big).
\]
By (5) this is zero for dependent vectors and otherwise a coefficient depending only on their plane times \(\|x_1\wedge\cdots\wedge x_k\|^2\). Thus it acts multilinearly on the **ray spaces** of [the exchange formula](EXCHANGE.md) in the \(k\) entries. In those spaces the zero vector is zero. There is no ambiguity from the unit \([0]\) of the present algebra because a zero column gives rank below \(k\).

Write \(R\) for the ray space and \(N\) for its zero-moment subspace. The value on \(N^{\otimes k}\) vanishes. Indeed lift each signed relation to a signed sum of rank-one symbols of zero first moment, multiply the lists and use \(f|_{\mathcal U}=0\). The subspace \(N\) is spanned by the defects \(n(x,y)=[x+y]+[x-y]-2[x]-2[y]\). To check this, a functional on rays killing the defects obeys the parallelogram law and the \(i\)-invariance. Rational polarization gives a Hermitian form, so the functional factors through the first moment.

Hold all entries except two fixed. Their contribution to \(F\) depends only on the ray and squared scale of their wedge. Equation (3) of EXCHANGE therefore replaces a defect and one free ray by a sum of pairs of defects, without changing the value. Repeating this operation changes a term with one defect and \(k-1\) free entries to terms with \(k\) defects. Their values vanish. Hence \(F\) satisfies the parallelogram law in every entry separately. The polarization argument gives one barred and one unbarred coordinate per entry in a polynomial for \(F\). Replacing \(x_i\) by \(x_i+s x_j\) leaves the value fixed. Comparing the coefficients of \(s,\bar s\) gives alternation separately in the unbarred and barred entries. We have a Hermitian form \(W_k\) on \(\Lambda^k V\). This proves (4) on sums of \(k\) rank-one matrices. The determinant formula on each plane gives the result for every rational positive form there, without needing its eigenvectors or their square roots to be rational.

Finally \(\sum_i[e_i e_i^\dagger]\in\mathcal U\). Its \(k\)-th power has \(k\)-th moment \(k!I\). Evaluation by the residual \(f\) gives \(\operatorname{tr} W_k=0\). This proves the induction. All annihilators kill the polar lists. Extending a basis proves (1).

## Turning the span into one central bundle

Let \(\mu_i\) be finitely many positive rational lists with the same character in every degree, each admitting a split lift over its specified period germ, up to common scales. Each difference \(\mu_i-\mu_1\) has zero moments of **all** orders. By (1) write it as \(P_i-Q_i\) where both \(P_i,Q_i\) are positive sums of products of (2) and the unit. Use zero for \(P_1,Q_1\). Then the single list
\[
                  \mu_1+\sum_j P_j
               = \mu_i+Q_i+\sum_{j\ne i}P_j                              \tag{6}
\]
has a lift over every one of the chosen germs. All terms on each side have nonnegative multiplicities. All the additions have polar character. There is also a finite search procedure. Enumerate the rational generators along with finite products, and use rational linear algebra on the union of the supports at each stage. Equality (1) proves termination for every prescribed finite difference. The proof gives no small upper bound.

If initially some slopes have either sign, first twist every list by the same sufficiently negative multiple of \(\theta\). Use (6) after this change. Clear denominators, all required repetitions and all line scales together. Symmetric squares and multiplication pullbacks ensure that the central bundles are isomorphic, including their flat parts. An inverse common twist is allowed. None of these polar additions or twists changes the primitive part of the second character when the first character is polar, apart from the common positive scale.

This proves equality of the central bundles. There is no identification here of the local deformations away from their centers. That distinction is relevant even for two transverse period subspaces.
