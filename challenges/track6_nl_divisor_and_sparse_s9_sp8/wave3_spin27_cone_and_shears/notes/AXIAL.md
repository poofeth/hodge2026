# A strict obstruction for iterated products with a common inverse

Start from any number of the regular critical pairs of [the integral calculation](INTEGRAL.md). Allow products, nonzero slope rescalings, twists along the missing axis, common inverses, centering, and irreducible Schur functors, in **any finite order**. Keep only nonflat centered outputs. Require the systems at each centered stage to be irreducible with the square and symmetry hypotheses below. Then the remaining variance is strictly less than three. No finite tree of these operations closes the last direction.

This result concerns a particular way of coupling many sites. It allows the whole nonlinear operation used to obtain the [best finite fraction](SYMMETRIC_POWER.md). It leaves open coupling several internal coordinates at once, or changing the arrows between positive summands as in [the common inverse correction](COMMON.md).

## Hypotheses and the two central classes

Write \(S\) for a real symmetric eight by eight matrix in the rank law. Slopes have class \(h_S\) in [the symmetric chart](../w2_t1_astra_residual_spin27_q1_b4_and_x4_gysin/SYMMETRIC.md). Put \(Q=C_5,\ h=h_Q\), and \(F(B)=q^t(J\otimes B)q/2\) for symmetric \(B\). The hypotheses at a centered node are

* \(E S=0\), and the normalized second character is \(w(Z+(a-3)h^2/2)\), \(w>0\).
* The character comes from an irreducible square-zero system, or an irreducible curved system with central square of zero \(\mathcal Q\) as in [the norm proof](TRACE_BOUND.md). Equivalently for the tests here one may supply a stable hyperholomorphic bundle with this normalized character.

The last alternative is sufficient because the tests use only the character. In particular [the return argument](RETURN.md) suffices, accounting for the common scale. The criterion applies to an inverse through regular corners, or to a realization with the same transformed character. A twist and its following inverse can be performed as a single step with no hypothesis on the intermediate mean.

By the six-axis covariance identity, the 36 real word coordinates of \(S\) have diagonal covariance \(w\) times the weights
\[
              3\ \text{on }I,C_1,\ldots,C_4,\qquad
              a\ \text{on }Q,\qquad 1\ \text{elsewhere}.
\]
The opposite elliptic blocks recover the full symmetric covariance. This gives \(a\ge0\). In the degree-two pairing use
\[
  B\cdot D=\operatorname{tr}(BD)-\operatorname{tr}(B)\operatorname{tr}(D),
  \qquad \mathcal Q(F(B))=B\cdot B.
\]
Indeed \(F(B)^\natural=F(B)\) and the mixed coefficient in the top power is obtained by polarizing a determinant. Set
\[
  \beta=(45+a)w,\quad U=S^2-\beta I,\quad R=QS+SQ,\qquad
  G=E\begin{pmatrix} U\cdot U&U\cdot R\\ U\cdot R&R\cdot R\end{pmatrix}.       \tag{1}
\]
Both matrix variables have mean zero. Write the entries of \(G\) as \(D,M,L\), with \(M\) the off-diagonal entry.

Here is the key point. The classes \(F(U),F(R)\) are **central** at the level of Ext. The second is the negative lowering obstruction and the first is
\[
                   z^t\epsilon z/2-\beta F(I),
\]
where \(z\) is the vector of normalized Atiyah evaluations. On a line, \(z=-i(X\otimes S)q\), giving the formula immediately. In general \(z^\natural=\epsilon z\) by the hyperholomorphic curvature condition. Thus the first class has the same reality sign, and the normalized traces of all the products used here are read from the character by antisymmetry. This also follows by contracting the holomorphic slots in the identity for \(\sigma_k\) of [the norm proof](TRACE_BOUND.md). A common scalar rescaling of the slopes just rescales the two rows and columns.

Consequently \(G\) is positive semidefinite by (5) there. More precisely \(G\) is singular exactly when there is a nontrivial relation
\[
 E\big[e^{h_S}F(c I+u S^2+v(QS+SQ))\big]=0 .                      \tag{2}
\]
The constant is forced by the degree with no holomorphic slots to be \(c=-\beta u\). A null combination is exact under \([b,-]\) by that same norm identity, so all its central trace pairings vanish. Conversely contracting up to two holomorphic slots of (2), and multiplying by scalar forms, gives its self-pairing zero. In particular (2) is intrinsic even if the system providing positivity and the rank law used to compute it are different.

The entries have the bounds
\[
       0\le D\le A=56\beta^2,\qquad L=224(3-a)w .
\]
For the upper bound subtract \(E((\operatorname{tr}S^2)^2-\operatorname{tr} S^4)\) from \(A\). The last expectation is nonnegative on each real slope. For \(L\) use the covariance above. This proves \(a\le3\), with equality impossible when \(G\) is positive definite. In [verifier 57](verify_57_pencil_norm.py) the regular integral pair gives
\[
                  \beta=125/29,\qquad
             G=\begin{pmatrix}243264/841&0\\0&1568/29\end{pmatrix}.
\]
The [receipt](receipts/57_pencil_norm.json) also records the uncentered moment for \(D\). Dropping the scalar correction would give a negative diagonal.

## Changes of graph coordinates

A shift \(S\mapsto S+tQ\) preserves the three-dimensional space of expressions in (2), by a triangular change of basis. So does scaling by a nonzero scalar. For inversion the exterior Fourier map on the character takes a line exponential to the weighted inverse line exponential as in [the determinant proof](COMMON.md). The two inserted antiholomorphic indices transform by the same inverse congruence. To see this, expand the generating exponential with two extra linear forms on the antiholomorphic slots and complete the square in the source variables. There is no contraction between two such forms because the inverse of the source alternating matrix is block off diagonal. The two new factors are obtained by the inverse slope map on antiholomorphic generators. In the present chart that map is a common scalar times \(H\otimes S^{-1}\), up to the fixed exchange of elliptic groups used to choose the sign. The \(J\) factor changes by a common sign. Thus the three spatial coefficients \(I,S^2,\{Q,S\}\) become \(S^{-2},I,\{Q,S^{-1}\}\) respectively. The rank weight is the same determinant square in all three cases.

Equivalently, for \(X=S+tQ,\ V=X^{-1}-sQ\), the three output tests pulled back to the source have matrix parts
\[
                X^2,\qquad I-s\{Q,X\}+s^2 X^2,\qquad
                              \{Q,X\}-2sX^2 .
\]
Here curly brackets mean the anticommutator. These identities are also tested on actual corners in [57](receipts/57_pencil_norm.json). All these changes are invertible on the three coefficients. Hence a nontrivial relation cannot appear under them. This argument covers odd higher characters and arbitrary final means along \(Q\).

## Products

For two independent centered factors the linear terms in (1) add, and \(U\) also acquires \(\{S_1,S_2\}\). This term pairs to zero with every term of just one variable. Its own pairing is
\[
        w_1w_2\big(21504-224(a_1-3)(a_2-3)\big)
                    \ \ge\ 19488 w_1w_2 .                          \tag{3}
\]
For a pair of words \(T,V\), \(\{T,V\}\) contributes zero if they anticommute, \(-224\) if equal, and \(32\) otherwise. Apply the two lists of variances. [Verifier 57](verify_57_pencil_norm.py) checks all these pairings. Thus the two Gram matrices add with a strictly positive extra term in the first diagonal. This proves preservation of positive definiteness. It also rules out a common inverse with nonzero final twist on **any** product of two such nonflat systems, even without positive definiteness of the separate Grams. The pullback of the last test would have nonzero quadratic coefficient \(-2s\).

For a Gaussian of the same covariance, Wick pairing gives
\[
     D_{\rm G}=1344(8-(a-3)^2/12)w^2 .
\]
For instance its mixed contribution with an identical copy is twice this value. When the degree-four part of the logarithm after color averaging is \(w^2(BZ^2+C Z h^2+E_4 h^4)\), the corresponding value is
\[
          D=D_{\rm G}-1344 w^2(176B+8C+E_4).
\]
This follows by comparing the Gaussian coefficients of \(w^2,w^2(a-3),w^2(a-3)^2\) in the uncentered fourth moment. A positive direct sum need not preserve the bound from independent factors. Indeed the [common inverse examples](COMMON.md) have \(D=0\) before inversion.

The [Schur calculation](SCHUR.md) proves the final closure property for positive definiteness. Together these statements give the assertion by induction. They give no uniform positive lower bound on the final variance defect for arbitrarily long trees.
