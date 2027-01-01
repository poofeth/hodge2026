# A four-direction ceiling for products of any number of binary factors

The [large product construction](LIMIT.md) cannot close the final gap by any finite choice of its matrices. There is an exact obstruction even if the shear and the projection have quaternionic entries. The obstruction concerns the following whole family of second characters. It requires no genericity assumption on the chosen matrices.

Let \(K\) be a skew-Hermitian quaternionic \(n\) by \(n\) matrix and \(V\) a quaternionic eight by \(n\) matrix. Write \(^{*}\) for quaternionic adjoint. Use the usual complex two by two representation of each quaternion. At each subset \(I\) set
\[
 w_I=\det_{\mathbb C}K_{II},\qquad H_I=\operatorname{pad}(K_{II}^{-1}),\qquad
 S_I=V H_I V^*,\qquad M_I=i(S_I-\mu),\qquad
 \mu=\frac{\sum w_I S_I}{\sum w_I}.                                     \tag{1}
\]
The \(i\) in \(M_I\) is the ordinary complex scalar. Empty determinant and inverse mean 1 and zero, respectively. First take all principal blocks invertible. All weights are positive since quaternionic matrices have nonnegative complex determinant. This also follows by elimination with two by two quaternion blocks, since scalar quaternion determinants are squared norms and block permutations have positive sign.

Read the weighted centered character \(Y\) by averaging \(-\Lambda^2 M_I\) with these weights. Then
\[
 \boxed{\quad Y\ne0\ \Longrightarrow\
   \dim_{\mathbb C}\{z:N_{g(z)} Y=0\}\le4,\quad \ell(Y)>0 .\quad}         \tag{2}
\]
Here \(N\) acts on the associated quartic. The first four directions are attained in number by [the explicit cube](CUBE.md). This is a sharp period count for (1). The bound is strict at each fixed size. We do not have a positive lower bound on \(\ell/\tau_0\) uniform in \(n\).

The real symmetric formulas of the limit construction are contained in (1). Take \(K\) to be the real matrix times a fixed unit imaginary quaternion and \(V\) real. In paired complex coordinates this gives the two opposite blocks, after choosing the quaternionic axis and ordering the basis. Any fixed additional quaternionic congruence can be included in \(V\). Multiplying the weights by \(\prod_{i\in I}c_i\) for \(c_i>0\) is also allowed. Replace \(K,V\) by \(RKR,VR\) with \(R\) diagonal of entries \(c_i^{1/4}\). This leaves the slopes unchanged. The proof is a numerical character obstruction. It does not assume a realization of every quaternionic matrix law by a bundle.

## The vertex and face identity

The quaternionic trace below is the real part of the sum of the diagonal entries, denoted \(\mathrm{tr}\). It is cyclic. Put \(Q(A)=\mathrm{tr}(A^2)-(\mathrm{tr}A)^2\) on Hermitian matrices. For a skew-Hermitian quaternionic matrix \(C\), take
\[
                 A_I=C(S_I-\mu)+(S_I-\mu)C .
\]
In the first marking the skew matrix of \(N_C h_{M_I}\) is \(A_I\epsilon\). Indeed \(C\epsilon=-\epsilon C^t\) and the same holds for \(S_I\). Thus \(Q(A_I)\) is exactly the [degree-two test](TRACE_BOUND.md), with the complex trace equal to twice this real trace on Hermitian matrices.

For each bit \(j\) define columns
\[
 r_{Ij}=
 \begin{cases}
 V(1-H_I K)e_j& j\notin I,\\
 V H_I e_j& j\in I .
 \end{cases}
 \qquad P_{Ij}=r_{Ij}r_{Ij}^{*}.
\]
On adding \(j\) let \(k=K_{jj}-K_{jI}K_{II}^{-1}K_{Ij}\) be the imaginary quaternion Schur complement. Inverting a bordered block gives
\[
 w_{I+j}=w_I|k|^2,\qquad S_{I+j}-S_I=r_{Ij} k^{-1}r_{Ij}^*,\qquad
 r_{I+j,j}=r_{Ij} k^{-1}.
\]
For any other bit the column changes just by adding a right multiple of \(r_{Ij}\). Consequently \(w_I P_{Ij}\) is the same at both ends of an edge. On a coordinate square in bits \(j,l\) the following number is the same at all four corners,
\[
 W_{I;jl}=w_I\big(|r_{Ij}|^2 |r_{Il}|^2-|r_{Ij}^*r_{Il}|^2\big).
\]
The determinant here is the squared area over the quaternions. It is positive exactly when the two columns are right-linearly independent.

Temporarily assume every edge and square is nondegenerate. For real numbers \(h_I\) define
\[
 (Lh)_I=\sum_j(h_I-h_{I\triangle\{j\}}) P_{Ij}.
\]
Choose \(h\) by \(\mathrm{tr}(Lh)_I=\mathrm{tr}A_I\). After multiplying by \(w_I\) this is a connected graph Laplacian with positive edge weights and zero-sum right side. It has a solution unique modulo constants. With \(\Delta_{jl}h=h_{00}+h_{11}-h_{01}-h_{10}\) on each square,
\[
 \sum_I w_I Q(A_I)
  =\sum_I w_I\|A_I-(Lh)_I\|^2+
                   2\sum_{\text{squares}} W_{I;jl}(\Delta_{jl}h)^2.       \tag{3}
\]
The norm is the real quaternionic Hilbert-Schmidt norm.

To prove (3), polarize \(Q\). In the pairing of \(A\) with \(Lh\), subtract the two endpoints on each edge. With \(R=r k^{-1}r^*\), the matrix \(CR+RC\) has zero polarized pairing with \(rr^*\). Indeed its compression to the orthogonal complement of \(r\) vanishes. In \(Q(Lh)\) each individual projector contributes zero. Pairing two different ones gives minus their squared area. Summing the products of the two incident differences of \(h\) over a square gives exactly \((\Delta_{jl}h)^2\). Finally \(A-Lh\) has zero trace at each corner. This proves the identity including the factor two.

## Why five null directions cannot coexist

If the left side of (3) is zero, every square difference vanishes. Hence \(h\) is a constant plus a sum of functions of individual bits. Put \(D=\operatorname{diag}(h_\varnothing-h_{\{j\}})\), real diagonal. By (3) we get at each vertex
\[
 A_I=V\big[(1-H_I K)D(1-K H_I)+H_I D H_I\big]V^* .                     \tag{4}
\]
The plus sign of the last term uses \(H_I^*=-H_I\) and the change of sign of the bit difference. Subtract the empty vertex and put \(W=CV+VDK\). Then
\[
          W H_I V^*- V H_I W^*= V H_I(KDK+D)H_I V^* .                    \tag{5}
\]
On singleton sets, multiplication on the left by the orthogonal projection off \(v_j=Ve_j\) shows \(W e_j=v_j l_j\) for a quaternion \(l_j\). Write \(L_0=\operatorname{diag}(l_j)\). On each pair the two columns of \(V\) are independent by the square assumption at the empty vertex. Substituting \(W=VL_0\) in (5) and canceling those columns and the principal inverses gives the corresponding principal block of the second identity here,
\[
          C V=V(L_0-DK),\qquad K L_0-L_0^* K=K D K+D .                 \tag{6}
\]
The singletons give the diagonal entries as well.

The block matrix
\[
                 \begin{pmatrix} L_0&-D\\ D&L_0^*\end{pmatrix}
\]
preserves the graph \((x,Kx)\) by (6). On that graph its action in \(x\) is \(L_0-DK\), inducing \(C\) on the nonzero image of \(V\). It acts separately on every quaternionic pair of bit coordinates. On each such pair it is a real scalar plus a skew-Hermitian two by two matrix. Those matrices form a real Lie algebra of dimension \(1+3+3+4=11\).

Suppose five orthonormal real linear combinations of the seven Clifford generators have zero test. Lift them by (6). The Lie algebra they generate upstairs is a subalgebra of a product of the eleven-dimensional algebras, and induces the algebra of the five Clifford generators on \(\operatorname{im}V\). This latter algebra is simple of dimension 15. To see it directly, write its generators \(C_i\). The five \(C_i\) and ten \(C_i C_j,\ i<j\), close under brackets. Even sign flips of the five letters are implemented by conjugation by products \(C_i C_j=\exp(\pi C_i C_j/2)\). They preserve every ideal. All fifteen axes are nonzero on the image since they square to minus the identity. Their sign characters are distinct because two different subsets of sizes one or two cannot be complements in a five-set. Projecting by those signs proves linear independence and extracts an axis from any nonzero ideal. Its brackets generate every axis. This proves simplicity.

No subalgebra of the product above surjects onto this simple algebra. Filter by the ideals that vanish on the first \(m\) factors. Each successive quotient embeds into one eleven-dimensional algebra. Their images in a simple quotient would have to jump from all 15 dimensions to zero in one step, a contradiction.

For complex periods, \(N_{g(z)}Y=0\) implies the polarized test against \(g(\bar z)\) vanishes, by the twice-applied trace identity. This is the sum of the real and imaginary tests, both nonnegative by (3). The real zero set of the resulting quadratic form is a linear space. Thus the complex kernel lies in the complexification of a space of dimension at most four. The sum over seven tests gives strict positivity of \(\ell\) by the trace calculation. This finishes the proof for nondegenerate data.

## Removing degenerate bits and squares

In this step it helps to allow singular principal blocks. Interpret the mass, weighted first moment and weighted second exterior minor by polynomial continuation. These are polynomial because the determinant clears inverse minors of orders one and two by complementary minors, also after multiplying by the rectangular \(V\). The empty weight keeps the total mass positive. The centered character is the mean of \(\Lambda^2 S_I\) minus \(\Lambda^2\mu\), so is continuous everywhere. Choose a presentation with the least number of bits for the same nonzero centered character, allowing this continuation.

### Local changes of coordinates

One can rotate each bit by a real \(a\) and an imaginary quaternion \(p\) with \(a^2+|p|^2=1\). The change on its graph coordinates is
\[
                (x_j,y_j)\mapsto(a x_j+p y_j,\ p x_j+a y_j).
\]
With diagonal \(A,P\) collecting the coefficients on all bits and \(T=A+PK\), set
\[
       K'=(P+AK)T^{-1},\qquad V'=VT^{-1}.
\]
For invertible \(T\), \(K'\) is skew-Hermitian since the rotation preserves the form \(x^*y+y^*x\). The centered character is unchanged.

Here is a verification of invariance. First rotate one bit and fix a subset of the others. Write \(w,S,k,r\) for the mass, slope, Schur complement and column at the endpoint without that bit. Before rotation the two masses are \(w(1,|k|^2)\) and the slopes \(S+r u r^*\) use \(u=0,k^{-1}\). After rotation, multiply both masses by the global \(\det_{\mathbb C}T\) and add the common matrix \(VT^{-1}P V^*\) to both new slopes. The formulas become
\[
       q=a+p k,\qquad h=p+a k,\qquad
       w(|q|^2,|h|^2),\qquad u=q^{-1}p,\ h^{-1}a .
\]
For instance, if \(A_0,B_0\) select the absent and present coordinates, the original padded inverse is \((A_0+B_0K)^{-1}B_0\). Replace \(A_0,B_0\) by \(A_0 A+B_0P,A_0 P+B_0 A\). The denominator matrix becomes \((A_0+B_0 K')T\), and \(A-K'P=T^{-*}\). This gives the common shift and weight factor. Eliminating the fixed subset gives the stated two endpoints.

The sums of the masses and their first and squared-norm moments in \(u\), divided by \(w\), are unchanged. They are \(1+|k|^2,-k,1\). In particular \(\bar q p+\bar h a=-k\). This suffices for the centered second character, because \(\Lambda^2(ru r^*)\) is \(|u|^2\) times a fixed matrix by the two complex columns of \(r\). Mixed terms with \(S\) use just the first moment. Polynomial continuation then gives invariance even at singular individual endpoints. Independent rotations follow by composition. We also allow left multiplication of both coordinates on a bit by a common unit quaternion. This just conjugates \(K\) by a diagonal unitary and changes the column of \(V\) by a unit on the right. Together the changes form the connected group of blocks \(\left(\begin{smallmatrix}a&p\\p&a\end{smallmatrix}\right)\) for which \(a+p,a-p\) are unit quaternions. Indeed a common left multiplier makes \(a\) real and \(p\) imaginary. When \(a=0\) choose the multiplier to make \(p\) imaginary. In the sum and difference coordinates the two unit quaternions act independently.

Generic rotations make all principal blocks invertible. In the original graph each rotated choice of one endpoint on every bit gives a determinant of a matrix of rows. For each specified corner this determinant is a nonzero function of the rotations. One can select just the \(x\) rows up to invertible left multiples by exchanging those bits where necessary. Thus simultaneous nonvanishing holds off finitely many proper real analytic zero sets in the connected product of unit three-spheres. Include the empty choice, which tests \(T\). We also choose a rotation at which the number of nonzero columns and independent column pairs at every corner is maximal in this same sense.

For clarity, the possible ranks of these columns and pairs are the same at each corner. To put a corner at the empty one, exchange the two endpoints on its present bits by using \(a=0,\ |p|=1\). After the exchange, the columns of \(VT^{-1}\) outside the exchanged bits are \(V(1-H_I K)e_j\). On the exchanged bits they are \(V H_I e_j\) times units. The allowed rotations form a group, so the same maximal ranks apply at every corner. It now suffices to rule out a zero column or a dependent pair at the empty corner of a minimal presentation.

### A reduction to fewer bits

At this generic choice, dependence persists for all small further rotations. Differentiating at the identity in bit \(k\) changes column \(v_i\) by \(-v_k p K_{ki}\) for arbitrary imaginary \(p\). If any columns are zero, they are therefore uncoupled from all nonzero columns in \(K\). Dropping the zero group just divides out a common mass factor. This contradicts minimality.

Suppose instead a maximal proportionality class \(U\) of nonzero columns has at least two members. Write \(V_U=v\alpha^*\). For \(k\) outside the class the derivative just computed, modulo the line of \(v\), requires \(K_{ki}(\bar\alpha_i)^{-1}\) to be constant over \(i\in U\). Indeed the change of each coefficient of proportionality contributes only in the line of \(v\), and \(v_k\) is independent of \(v\). Thus the block from the class to the remaining rows is \(K_{R U}=c\alpha^*\).

For the internal choices \(I\subset U\) put
\[
   w_I=\det_{\mathbb C} K_{II},\qquad
   u_I=\alpha_I^* K_{II}^{-1}\alpha_I,\qquad
   (m_0,m_1,m_2)=\sum_{I\subset U}w_I(1,u_I,|u_I|^2).
\]
The \(u_I\) are imaginary. For fixed remaining choice \(J\subset R\) let
\[
             \gamma=c_J^* K_{JJ}^{-1}c_J,\qquad
             r=v-V_J K_{JJ}^{-1}c_J .
\]
Schur elimination gives the combined weights \(w_J w_I |1+\gamma u_I|^2\) and slopes
\[
              S_J+r u_I(1+\gamma u_I)^{-1}r^* .
\]
The three weighted moments needed after this step depend only on \(m_0,m_1,m_2\). In fact \(|1+\gamma u|^2=1+2\operatorname{Re}(\gamma u)+|\gamma|^2|u|^2\), the weighted inner slope is \(u-|u|^2\gamma\), and its weighted squared norm is \(|u|^2\).

The entire class can now be replaced by one bit. We have \(m_2>0\) and \(b=m_0-|m_1|^2/m_2>0\) from the empty choice and a nonzero singleton. Take
\[
         \alpha'=(m_2/b)^{1/4},\qquad K'_{11}=-m_1/\sqrt{b m_2}.
\]
Use the same \(v,c\) to define the column and cross block. The three moments for this one bit are
\[
              (1+|K'_{11}|^2,-(\alpha')^2 K'_{11},(\alpha')^4)
                           =(m_0,m_1,m_2)/b .
\]
This identity includes \(K'_{11}=0\) by continuation. The same common factor divides out for every \(J\). Hence the centered character is unchanged, contradicting minimality. This completes the reduction and the proof of (2).

## Strict separation at fixed size

Fix \(n\). Exchange endpoints so that the original corner of largest weight is empty. This only permutes and rescales the weights, by the endpoint formulas at \(a=0\). Thus \(w_I\le1\) for every subset. Each diagonal quaternion has norm at most one, and each off-diagonal entry has squared norm at most two. Indeed for diagonal entries \(k,l\) and off-diagonal \(b\), the square root of the pair weight is
\[
                   |k|\ |l+\bar b k^{-1} b|\ \ge\ |b|^2-|k|\,|l|,
\]
with the singular case following by continuity. Normalize \(\sum_j|v_j|^2=1\) by scaling \(V\). The resulting parameters lie in a compact set when singular minors are admitted. The mass is at most \(2^n\). In the pair formula for the centered variance retain just pairs of the empty corner with singletons. This gives
\[
       \tau_0=\tfrac18\,\mathbb E\|S-\mu\|^2
          \ \ge\ \frac{\sum_j |v_j|^4}{8(\sum_I w_I)^2}
          \ \ge\ \frac1{8n\,4^n}.
\]
The equality of the singleton contribution with \(|v_j|^4\) uses the cancellation of \(|K_{jj}|^2\) against its inverse norm squared. Again the inequality extends by continuity. Thus the continuous ratio \(\ell/\tau_0\) has strictly positive minimum on the compact set by (2). The same separation holds for positive sums of systems with at most \(n\) bits. In particular approaching the target inside this family would require unbounded numbers of bits. This qualitative result does not compute the minimum.

[The finite tests](../receipts/10_binary.json) check the vertex and square identity, a sharp two-direction lift on two spatial coordinates, the quaternionic rotation and compression identities, and the Lie calculation. They supplement the argument for arbitrary \(n\). The proof does not cover arbitrary graph weights or other quiver incidence relations.
