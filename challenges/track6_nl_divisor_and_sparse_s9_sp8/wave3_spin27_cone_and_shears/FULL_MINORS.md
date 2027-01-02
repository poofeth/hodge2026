# A full minor somewhere after every rational shift

Let \(D\) be a finite irreducible square-zero system of projectively flat hyperholomorphic vertices on the marked Gaussian torus. Allow arbitrary positive multiplicities, ranks and flat parts. Denote the Hermitian matrices of the slopes \(c_1(D_i)/\operatorname{rk}D_i\) by \(M_i\). At first one may assume \(c_1(D)=0\).

On **any rational quaternionic subspace** \(W\), let \(B_i\) be the compression of \(M_i\). Use the induced metric to regard a form also as an operator. For every rational hyperholomorphic Hermitian matrix \(S\) there,
\[
    \boxed{\quad
       \max_i\operatorname{rank}_{\mathbb C}(B_i+S)
        =\dim_{\mathbb C}\sum_i\operatorname{im}(B_i+S).\quad}          \tag{1}
\]
Both dimensions are even. In particular a single vertex attains the rank of the **joint** image even if the list is arbitrarily long. There is no assertion that one fixed vertex works for all shifts.

At nonzero [trace equality](TRACE_BOUND.md) the right side is \(\dim_{\mathbb C}W\) for every \(W,S\). In that case the support has the following properties.

* After every such compression and shift, at least one shifted slope is invertible.
* From **every** vertex there is a vertex at full rank difference 16. Consequently the eccentricity of each vertex in the underlying undirected rank-two-step graph is at least eight. A path of exactly eight edges to such a vertex must have eight independent quaternionic difference images.
* In the real symmetric reflection model \(H\otimes(2P_U-I)\), for every rational \(j\)-plane \(A\subset\mathbb Q^8\), some vertex \(U\) of dimension \(8-j\) is complementary to \(A\). Indeed shift by minus the reflection at \(A\). The kernel of \(P_U-P_A\) is \((U\cap A)\oplus(U+A)^\perp\), by taking their common projection. In particular the support must meet every dimension layer. On a monotone incidence graph from the bottom to the top, any path of length eight gives an orthogonal flag.

These are necessary conditions. They can be checked before considering matrix coefficients or theta products. In contrast to a lower bound on the number of distinct slopes, (1) tests their relative positions.

## Proof of the common image rule

Use [Wave 2 stability](../../../docs/SPIN27_ALL_ORDERS_YONEDA_AND_4_OF_7_EXTENSION.md) to realize the character by a stable hyperholomorphic bundle \(G\) on the fixed marked torus. Only the fixed-period deformation and the first Chern and second Chern hyperholomorphic criterion are needed here. The entire character is preserved on the connected family. For nonzero first class the fixed-period argument is unchanged. The first two classes are still quaternionically invariant because the original summands are, so the same hyperholomorphic criterion applies.

We recall the restriction fact from [the semistability proof](SEMISTABLE.md). On a general translate of the subtorus corresponding to \(W\), the induced hyperholomorphic connection is polystable. Every stable component has the same Chern character per rank as the restriction. Indeed, over an open subset of the quotient torus, the fiber endomorphism algebras form a bundle by base change. Their centers have constant dimension after shrinking, and the primitive central idempotents give local holomorphic families by the invertibility of the derivative of \(e^2-e\) in the center. These idempotents are self-adjoint by unitary polystability on each fiber. Hence they are parallel in the full family, since their \((0,1)\) covariant derivative is zero and the connection is unitary. All holonomy permutes the projectors by approximation of loops away from the removed fibers. The permutation action factors through the fundamental group, by continuous variation under homotopy. It is transitive by simplicity of \(G\). On a finite isogeny cover killing this action the parallel summands have equal characters and ranks by deck translations. Restricting back to a good fiber and using injectivity of cohomology pullback gives the claim. The argument works in all degrees. A further multiplication pullback on the subtorus preserves equality of characters per rank of the stable components by the same deck transitivity on the isotypic summands of each stable bundle.

Pull back by a sufficiently divisible multiplication on the subtorus so that the shifted class \(S\) is integral after pullback and twist by that hyperholomorphic line. Ignore the common positive scale in the rank test. On a subtorus of dimension \(2d\), the index of this bundle times \((-1)^d\) is a positive common volume factor times
\[
                       \sum_i n_i(-1)^d\det(B_i+S),
\]
where \(n_i\) counts the total rank of vertex \(i\). This follows by Riemann-Roch, using the exponential formula for projectively flat characters and the constant representative. Each summand is nonnegative by eigenvalue pairing. Suppose all the matrices are singular and \(d>0\). Then each stable component has zero index by the common character. By [the flat-twist support theorem](FLAT_LOCUS.md), its character has zero contraction in a nonzero quaternionic translation direction.

In particular the contraction of the sum of the shifted second characters in that direction is zero. This forces a common kernel. Here is the linear algebra. For a hyperholomorphic Hermitian matrix \(M\), contraction of \(T(h_M^2/2)=-\Lambda^2 M\) on the symplectic pair vector gives the skew matrix
\[
                         -M\epsilon M^t=M^2\epsilon .
\]
Equivalently contract the antiholomorphic slots and identify the resulting pair by the metric. A zero holomorphic contraction of the original form forces the corresponding direction to vanish for \(\sum_i n_i(B_i+S)^2\), with complex conjugation if switching between vectors and covectors. Thus all the operators kill a common nonzero vector, and also its quaternionic partner. This proves that a list with full joint image contains an invertible member.

In general take the orthogonal complement of the common kernel of the shifted matrices. It is a rational quaternionic subspace in \(W\). All images are in it and their sum is the full complement. Apply the just-proved assertion to this further compression, with the restricted shift. The zero-dimensional case is immediate. This proves (1).

## Strict sign at the target, including higher-rank vertices

In fact at trace equality with \(a>0\) the following assertion works for **any** hyperholomorphic vertices. For the restricted and shifted character on \(W\) of dimension \(2d>0\),
\[
              (-1)^d\int_W\operatorname{ch}(G)|_W\,\exp(h_S)>0 .      \tag{2}
\]
Here integration means on the rational subtorus, and multiplication covers clear rational denominators. If the index were zero, the common stable restriction character has a nonzero null direction as above. Its first component implies that \(S\) kills that direction because \(c_1(G)=0\). Its second component then implies that \(Z|_W\) contracts to zero on this quaternionic line.

This is impossible. On a unit quaternionic line \(x,J_0x\) the negative coefficient of \(Z\) in a paired frame is
\[
                     6+2\sum_{j=0}^6
                      \det\big(g_j|_{\text{compressed line}}\big)
                               \ \ge 6 .
\]
Indeed use \(T(Z)=2(I+\sum_j\Lambda^2 g_j)+4ff^t\) from [the triple proof](TRIPLES.md). Each compressed generator is a skew-Hermitian quaternionic scalar, with nonnegative complex determinant. This proves (2), and therefore the full rank claims for projectively flat vertices. Rank subadditivity gives the path assertion. In particular the unshifted even characters have strictly signed integrals on every rational quaternionic subtorus of matching dimension. The proof gives a weak inequality by continuity for real subspaces and shifts.

[Check 177](receipts/177_full_minors.json) verifies the pair contraction, tests the line estimate in nonreal coordinates and checks the reflection rule on a rational family. A connected list of rank-two steps can fail (1) despite full joint image. Connectivity alone would not justify this argument.
