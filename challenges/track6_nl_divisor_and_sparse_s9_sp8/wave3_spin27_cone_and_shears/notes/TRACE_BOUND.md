# A trace inequality for finite arrow systems

## Statement

Work on the marked Gaussian sixteenfold with its fixed flat metric. Use a polystable hyperholomorphic bundle \(D=\bigoplus D_i\otimes V_i\), with pairwise nonisomorphic stable slope-zero \(D_i\). The multiplicity spaces are finite. Write \(b\in\operatorname{Ext}^1(D,D)\) as coefficient matrices in any bases of the individual Ext spaces. Irreducibility means that the only families of subspaces preserved by all those matrices, including loops, are zero and the full family.

Suppose \(b^2=0\), \(b\) is irreducible and \(c_1(D)=0\). On the four block traces of \(\operatorname{ch}_2(D)\) we have
\[
 \boxed{\quad \tau_1+\tau_2+\tau_3=7\tau_0,\qquad
 \ell=7\tau_0+2\tau_1+\tau_3\ \geq 0.\quad}                         \tag{1}
\]
There is an exact sum of squares for \(8\ell\) below. Equality holds precisely when the **original** second character equals \(aZ\), with \(a\geq 0\). In that case the entire character is killed by all seven lowerings. In particular no positive combination of off-target rays can give the target, even after arbitrary Clifford-color averaging. The proof includes arbitrary multiplicities, ranks and loops. It works in particular for every finite complex-rank-two-step line quiver meeting the hypotheses. No bound on the number or height of vertices is involved.

For a reducible system one must center each simple subquotient. The exact correction is given below. A condition just on the sum of their first characters would be too weak.

## Marking and normalization

Let \(p_a=dz_a/\sqrt{2}\) and \(q=\epsilon\bar p\) in column notation with \(\epsilon=I_8\otimes J\). Put \(X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\), \(J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\), \(H=\operatorname{diag}(1,-1)\). In tensor words Z denotes \(H\). Use the seven real skew words
\[
 (JII,XJI,XXJ,XZJ,ZIJ,ZJX,ZJZ)\otimes I_2
\]
as \(g_j\). For \(A:P=H^{1,0}\to Q=H^{0,1}\) write \(N_A\) for the derivation taking \(p_i\) to \(\sum_j A_{ji}q_j\) and killing \(Q\). Set
\[
 E=p^t\epsilon p/2,\quad F=q^t\epsilon q/2,\quad L=p^t\epsilon q,\qquad
 Z=\sum_j (N_{g_j}E)^2-4EF+L^2 .
\]
The operator \(T\) on \(\Lambda^2 P\) uses the negative of the coefficient matrix in \(pp\bar p\bar p\) order. Thus a normalized line curvature \(h_M=i p^t M\bar p=-i p^t M\epsilon q\) gives \(T(h_M^2/2)=-\Lambda^2 M\). The quaternionic condition is \(M^\dagger=M,\ M\epsilon=-\epsilon\bar M\). The trace \(\tau_k\) is the sum of diagonal entries on the skew axes \(g_S w\epsilon\) with \(|S|=k\), \(w\) a color word acting on the last factor. Take the skew matrices as bivectors using the entries above their diagonals and normalize each to norm one. Here \(w=I\) for grades 0 and 3, and \(X,J,H\) for grades 1 and 2, with harmless overall phases. The multiplicities are \(1,21,63,35\). The eigenvalues of \(T(Z)\) in order are \(48,-8,8,0\).

We use the graded algebra \(\mathcal A=\operatorname{Ext}^*(D,D)\) with harmonic representatives. Products are Yoneda products. Write \(z_i\) for the Chern-normalized Atiyah evaluations on the constant dual vectors and
\[
 o_A=\sum A(p_i) z_i,\qquad
 \sigma_k(x)=(-1)^{k(k-1)/2}\sum_{|I|=k}p_I\operatorname{tr}(z_I x).
\]
The \(z_i\) are odd central. Indeed before normalization \(z_i=[\bar\partial_D,\nabla_i]\), and the commutator with any closed endomorphism \(x\) is the boundary of \([\nabla_i,x]\). The scalar \(Q\) classes are odd central too. Moving odd factors past the holomorphic entries in the exponential gives
\[
 \sigma_k(1)=\operatorname{ch}_k(D),\qquad
 \sigma_k(o_A x)=N_A\sigma_{k+1}(x).
                                                                    \tag{2}
\]
These identities use the full trace and still hold when \(x\) is an arbitrary Ext class. They follow by inserting one index into each increasing word. The sign for moving the final letter to position \(j\) is \((-1)^{k+1-j}\), and the ratio of the two prefactors is \((-1)^k\).

## The norm and the trace calculation

On the exterior indices let \(\natural\) be antilinear, sending \(q_{2j}\) to \(q_{2j+1}\) and \(q_{2j+1}\) to \(-q_{2j}\). Use Hermitian adjoint on coefficients. On degree \(s\), its square is \((-1)^s\), and
\[
 (xy)^\natural=(-1)^{|x||y|}y^\natural x^\natural.
\]
Let \(\Lambda\) be contraction adjoint to wedging by \(F\). Both operations preserve harmonicity. In flat unitary coordinates the Dolbeault Laplacian has a rough term \(-\sum D_iD_{\bar i}\) and a term \(\sum e_j\iota_i[D_i,D_{\bar j}]\), where \(e_j\) wedges the corresponding antiholomorphic basis form. The rough term commutes with adjoint because the mean curvature on the endomorphism bundle vanishes. Expand the curvature in real invariant forms times skew-Hermitian coefficient matrices. On form indices the transposed mixed matrix of each real invariant form is skew-Hermitian symplectic, so commutes with quaternionic conjugation and preserves the symplectic wedge and contraction. Commutator by a skew-Hermitian coefficient commutes with adjoint. This proves the assertions, including compatibility with harmonic projection of products. The bilinear trace on cohomology is graded cyclic.

For degree \(2k\) use
\[
 \nu_k(x)=[\operatorname{tr}(x)F^{8-k}/(8-k)!]_{F^8/8!}.
\]
Take the scalar cohomology coefficient, equivalently average the top coefficient over normalized volume. In a unitary paired basis,
\[
 \nu_1(x y^\natural)=\langle x,y\rangle\quad (|x|=|y|=1),\qquad
 \mathcal Q(x)=-\nu_2(x x^\natural)=\|x\|^2-\|\Lambda x\|^2\quad (|x|=2).
                                                                    \tag{3}
\]
For example, before conjugation the exterior pairing on degree two is \(FF^t-\Lambda^2\epsilon\), with \(F\) read as a column. After conjugation it is \(FF^t-I\). The identical calculation works entrywise with the Hilbert-Schmidt inner product. A primitive class, meaning \(\Lambda x=0\), has \(\mathcal Q(x)=\|x\|^2\).

Write \(o_j=o_{g_j}\). With the stated Chern normalization \(o_j^\natural=o_j\). This can be checked on \(N_{g_j}h_M\) before harmonic projection. For a general connection expand the normalized curvature pointwise in a real orthonormal basis of Hermitian coefficient matrices. The real form multiplying each coefficient is of this same type. The trace removes cross terms between distinct coefficient matrices. Consequently \(\mathcal Q(o_j)\) can be computed with closed curvature representatives and averaged over the base, using the fixed reality sign. The two individual norms in (3) refer to harmonic representatives.

The orthogonal Hermitian axes for the slopes are the remaining words \(g_S w\), those for which \(g_S w\epsilon\) is symmetric. Multiply skew words by \(i\). Each has squared norm 16. Here is the calculation per such axis.

| Grade | Count | \(\tau_0,\tau_1,\tau_2,\tau_3\) | \(\sum_j\mathcal Q(o_j)\) |
|---|---:|---|---:|
| 0 | 3 | \(1,-7,-21,35\) | 224 |
| 1 | 7 | \(1,-15,27,-5\) | -224 |
| 2 | 21 | \(1,9,3,-5\) | 160 |
| 3 | 105 | \(1,1,3,3\) | 96 |

The eight conjugation signs of \(g_0,\ldots,g_5,iX,J\), using the last two on color, distinguish all 256 words. They preserve the four blocks and the sum over the seven directions. Polarizing therefore introduces no cross terms. [The trace calculation](../receipts/01_trace.json) also verifies all 9,180 mixed norm pairs directly. Both the hyperplane and
\[
                       8\ell=\sum_j\mathcal Q(o_j)                    \tag{4}
\]
follow pointwise and then by integration. In particular \(\tau_0\) is curvature energy in these units, and can vanish only for a flat system. The negative entry in the table explains why the arrow hypotheses matter.

## From the square to nonnegative norms

We prove a little more for use with a moving period. Suppose \(b^2\) is central, \(\mathcal Q(b^2)=0\), and \(b\) is irreducible. These assumptions include the uncurved case.

First minimize \(\|b\|^2\) under changes of multiplicity bases. A minimum exists. Divide out a common scalar to normalize the product of singular values. If the logarithms are unbounded on a minimizing sequence, pass to a subsequence with fixed ordering, a successive gap tending to infinity and converging unitary factors in the singular value decompositions. Every arrow entry from the lower to the higher part must tend to zero before singular-value scaling because the scaled norms stay bounded. In the limiting unitary bases the lower part is a nonzero proper invariant family, a contradiction. Thus a bounded subsequence suffices. The central square is unchanged.

At a minimum set \(b'=b^\natural\), \(C=bb'+b'b\). Differentiation in every Hermitian direction \(h\) gives \(2\operatorname{Re}\nu_1(h C)=0\). As \(C^\natural=C\), this says \(\Lambda C=0\) in \(\mathcal A^0=\bigoplus\operatorname{End}V_i\). The trace pairing there uses positive bundle ranks. The alternating terms in the cyclic trace of \(C^2\) cancel, and
\[
 \nu_2(C^2)=-2\nu_2(b^2(b')^2)=-2\mathcal Q(b^2)=0.
\]
By (3) the entire class \(C\) vanishes. Hence the two supercommutators \(d=[b,-]\) and \(d'=[b',-]\) square to zero and anticommute. For all \(x\) we have
\[
 (dx)^\natural=-d'x^\natural,\quad (d'x)^\natural=dx^\natural,\quad
 (dd'h)^\natural=dd'h^\natural .
\]

On degree zero put \(\mathcal L h=\Lambda dd'h\). For \(k=h\), graded cyclicity gives
\[
 \operatorname{tr}(h^*\mathcal L h)=\nu_1(h^*dd'h)
             =-\nu_1((d h^*)d'h)=\|d h^*\|^2 .
\]
The kernel is the scalars by irreducibility and Schur's lemma. The image is traceless by cyclicity, so it is the entire traceless part. For any central degree-two \(o\) with zero scalar trace, solve \(\mathcal L h=\Lambda o\) uniquely in the traceless part. Then \(o-dd'h\) is primitive. Every term in its polarized pairing involving \(dd'h\) vanishes by graded cyclicity, since this class and its conjugate are \(d\)-exact and \(o,o^\natural\) are \(d\)-closed. Thus
\[
                  \mathcal Q(o)=\|o-dd'h\|^2 .                         \tag{5}
\]
For \(c_1(D)=0\), all \(o_j\) are traceless by (2). The promised formula is
\[
              8\ell=\sum_{j=0}^6\|o_j-dd'h_j\|^2 .                    \tag{6}
\]
In particular it bounds the cone before taking any tensor products. All quantities scale together if divided by the rank.

## Equality and centering

If equality holds, every \(o_j\) is \(d\)-exact. The trace of its product with every central word vanishes. By (2), \(N_{g_j}\operatorname{ch}_k(D)=0\) for every \(j,k\). Reality adds the conjugate upperings. With Hodge rotation these generate the complex spin Lie algebra of type \(B_4\), by the Clifford anticommutators and the 21 compact brackets. The degree-four invariants are exactly the span of \(Z,L^2\). Indeed they are independent invariant forms and the alternating Weyl sum on exterior weights of two copies of the spin representation gives dimension two, as checked in [01](../receipts/01_trace.json). Hyperholomorphicity already gives \(N_I\operatorname{ch}=0\). Since \(N_I L^2\ne0\) and \(N_I Z=0\), the second character is \(aZ\). The sign follows from \(\tau_0=48a\). Conversely its block traces give \(\ell=0\).

In particular equality is impossible with nonzero character supported on a proper common quaternionic subspace. Contracting \(Z\) in the two holomorphic slots by the symplectic bivector gives a nonzero multiple of the full-rank form \(F\). A character supported on a proper subspace cannot have this contraction. This excludes an exact repair by positive sums of lower-dimensional pullbacks, even when their supports differ.

For a general finite square-zero system choose a composition series of its coefficient representation. The diagonal factors still solve the square. For a factor \(D_s\) of rank \(r_s\), subtract the central rational curvature \(c_1(D_s)/r_s\) from its normalized connection curvature in the preceding calculations. All endomorphism operations stay unchanged and the trace formula uses \(e^{-c_1(D_s)/r_s}\operatorname{ch}(D_s)\). Equivalently make a common multiplication cover to realize the formal twist for Chern-Weil calculations, keeping the original coefficient algebra. Add the inequalities to obtain
\[
 \ell\left(\operatorname{ch}_2(D)-\sum_s\frac{c_1(D_s)^2}{2r_s}\right)\ge0 .
\]
The right correction cannot in general be dropped. Two opposite grade-one integral lines with zero arrows have total first character zero and strictly negative uncorrected \(\ell\). This is also why an unrestricted cone of line sums is a different problem from the irreducible cone.
