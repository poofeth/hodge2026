# A finite plane list with multiple partitions

This gives a common starting point for [a determinant on a fourfold](COORDINATES.md) that moves on every three-coordinate subspace of the seven periods. The same list works for all 35 subspaces. Its two choices of coefficients give opposite primitive signs. Here we check the finite partitions and their characters. The geometric argument needs the partitions themselves, beyond equality of the characters.

## Small surface representative

In the conventions of [the surface calculation](SURFACES.md), another effective degree-four homology tensor is
\[
      W=16I+2T(Z)=\tfrac{112}5 I+\tfrac25 P,\qquad P=T(P_0).
\]
It has eigenvalues \(112,0,32,16\), rank 99 and pairing \(-64512\) with \(P_0\). Its realization uses 168 different Gaussian surfaces, each with multiplicity one and degree 16 against \(\theta^2/2\). For comparison the first list had 56,509,440 copies with the opposite primitive sign.

Here is an explicit recipe. For \(v=e_0+i e_2+i e_5-e_7\) take the pair \(p=(v,-\epsilon\bar v)\). Apply spatial matrices to both entries. Put \(\mathcal B=\{p,g_0g_1p,g_0g_2p,g_0g_3p\}\). One configuration consists of the eight planes with pairs \(\mathcal B,g_0\mathcal B\). A second consists of the eight planes \(\langle x,g_0 x\rangle\) as \(x\) ranges over all entries of \(\mathcal B\).

Use these three words, respectively on the first configuration, the second and the second again.
\[
       (2,4,5,6,0,1,3),\qquad (0,5,3,6,1,2,4),\qquad (0,1,6,5,2,3,4).
\]
Exchange positions 2 and 3, add any residue modulo seven to all letters, then apply the permutation with values \(0,1,2,6,4,3,5\). For each resulting word move \(0,1,\ldots,6\) to that order by putting each entry in place from left to right. Exchanging letters \(i,j\) acts by \(I+g_i g_j\) on vectors, up to projective scale, with \(i\) the old letter at the current slot. Use the primitive wedge for each plane.

[Check 89](receipts/89_frames.json) finds sixteen unit entries in every primitive wedge. The eight vectors per configuration are an orthogonal basis on eight axes of the [bivector basis](TRACE_BOUND.md). Each grade-zero axis occurs seven times, each grade-two axis twice, and each grade-three axis once. The grade-one axes are absent. The script also reconstructs every ordinary matrix entry and applies the seven periods. Replacing one joining plane with another base plane of the same degree breaks six directions.

This short list has no elliptic contacts. For every pair of distinct planes the sum of the two squared principal cosines is at most \(1/2\). We therefore enlarge the list and allow a positive increment of the polar term. The next construction uses all the needed contact types on isogenous coordinates.

## Binary description of the eigenspaces

Use the symplectic vector space
\[
 W_2=\{(s,c)\in\mathbb F_2^7\oplus\mathbb F_2^2:\ |s|\text{ even}\},
 \qquad q(s,c)=|s|/2+[c\ne0]\pmod 2 .
\]
The alternating form \(b\) is the polarization of \(q\). It is the dot product on even spatial words plus the symplectic plane on colors. It is nondegenerate since the seven-bit constant vector has odd weight. The code of \((s,c)\) is \(4\sum s_i 2^i+c\), with colors numbered from zero through three.

Let \(D_x\) be the product of the increasing spatial generators in \(s\) and the color unit among \(I,J,iX,iH\) with index \(c\). The four words act on the last binary coordinate. Then \(D_x^2=(-1)^{q(x)}I\), and \(D_x\) commutes with \(\epsilon\) followed by complex conjugation. The Hermitian matrices \(H_x=i^{q(x)}D_x\) are involutions. Their commutation signs are \((-1)^{b(x,y)}\). For the antiunitary \(A_j=g_j\epsilon\) followed by conjugation the sign against \(H_x\) is
\[
                  (-1)^{a_j(x)},\qquad a_j(x)=q(x)+s_j .
\]
These statements include the conjugation of \(i^{q(x)}\). [The matrix check](receipts/92_coordinates.json) uses all 256 signed matrices. In the following, \(A_j\) also denotes the linear map from the conjugate space.

For any three-dimensional \(b\)-isotropic subspace \(L\) take the eight simultaneous eigenspaces of three basis involutions. Each is a complex plane. Indeed every nonidentity word is traceless and the eight projectors have trace two. A change of basis just relabels the eigenspaces. Write \(\pi_U\) for the orthogonal projector of a plane \(U\) and \(p_U\) for its **unit** wedge for the rest of this note. We will realize the normalized projectors by isogenies, so primitive lattice norms do not intervene as extra weights.

The sum \(\sum_{U\,\mathrm{over}\,L}p_U p_U^\dagger\) is the orthogonal projector onto eight of the 120 axes \(D_v\epsilon\) with \(q(v)=0\). Specifically the criterion is
\[
                         q(v+x)=0\quad(x\in L).
\]
To see this, view a bivector matrix as an antilinear map by composing with conjugation. Each of the eight wedges is supported on its own plane. A skew matrix preserving each eigenspace in this sense is a sum of those wedges, since a two-space has just one alternating matrix up to scale. For \(D_v\epsilon\) the commutation sign against \(H_x\), including conjugation, has exponent \(b(v,x)+q(x)\). These axes are an orthogonal basis, giving the criterion. The spatial sizes \(0,6,2,4\) give grades \(0,1,2,3\) since the product of all seven spatial generators is scalar.

## A partition for one velocity at a time

The four allowed types below are the counts of the eight axes contributed by \(L\), in grade order.
  
| Counts | Number of labels \(L\) | Copies per plane |
| --- | ---: | ---: |
| \(1,0,6,1\) | 210 | 6 |
| \(0,0,6,2\) | 1,260 | 2 |
| \(1,1,3,3\) | 315 | 1 |
| \(0,1,5,2\) | 1,890 | 1 |

The 47,880 unit wedges sum as projectors to \(315I+(105/4)T(Z)\). Fix \(j\). If \(a_j|_L=0\), all eight planes are preserved by that velocity. Otherwise its kernel \(R\) on \(L\) has dimension two. Pair the moving labels over each \(R\) as follows. Write \(L=R+\langle x\rangle\). With one fixed \(x_0\) among the choices, put \(x_0\) and all \(x\) with \(b(x_0,x)=1\) on one side and the others on the second. Representatives differing by \(R\) are counted once. Totals on the two sides agree. The weight patterns are
\[
             (6)\mid(2,2,2),\quad(2)\mid(1,1),\quad(1,1)\mid(1,1)
\]
in 120, 540 and 135 cases, respectively. Pair copies across the sides in numerical order. [Check 90](receipts/90_regroup.json) checks orthogonality across each actual pair and all totals independently on all seven axes. The two-type law with weights 3 and 1 that gives zero grade one instead misses 540 groups per axis.

For a pair \(x,y\) take \(K=R+\langle x,y\rangle\). The four eigenspaces after fixing signs on \(R\) are lines, indexed by two more signs. The period velocity flips both. The two planes from the first label are the rows of the square and those from the other are the columns. Each row or column is the span of one line from each diagonal. Thus the four planes are precisely the product choices for two pairs interchanged by the velocity. This gives 8,280 squares and 14,760 fixed planes per axis. The next partition includes generalizations of these products.

## Simultaneous triples

There are 11,475 labels \(L\) and 2,295 maximal \(b\)-isotropic spaces \(K\) of dimension four. Order subspaces by the increasing tuples of their binary codes. Each maximal space has a basis at zero-based positions \(1,2,4,8\). The sixteen simultaneous eigenspaces of this basis are lines indexed by \(K^*\), using four sign bits. Choices of signs for the basis change only the origin. A label \(L\subset K\) is the kernel of a unique nonzero \(d\in K^*\). Its planes are the eight unordered pairs of lines at difference \(d\).

For a set \(J\) of three velocity indices put
\[
                D=\langle a_j|_K:j\in J\rangle\subset K^*,\qquad h=|D|.
\]
Each restriction is linear, by isotropy of \(K\). The cosets of \(D\) group the sixteen coordinate lines into mutually orthogonal spaces preserved along the whole three-coordinate period chart. The graph description is linear, so block preservation here holds at all orders. For a coset \(d+D\) take all labels that are kernels of its nonzero elements.

* If \(d\notin D\), this gives every pair of coordinates between distinct cosets \(C,C+d\), taken once for each unordered pair of cosets.
* If \(d\in D\), it gives every unordered pair of distinct coordinates within each coset.

Both descriptions follow simply by taking the difference of the two line labels. The group sizes \(h\) used here are \(2,4,8\). A product of two curve families realizes either case, including the second case where coincident coordinate factors have to be removed.

Here is how to reproduce the integer certificate in [verifier 91](verify_91_triples.py). Divide the labels \(L\) into the sixteen orbits under permutations of the seven spatial indices and of the three nonzero colors. Order orbits by their smallest label. The two multiplicity rows are
\[
\begin{split}
 &(24,12,16,12,16,24,16,12,36,18,18,24,20,14,18,14),\\
 &(12,24,8,24,12,20,32,12,18,36,6,6,16,12,0,10).
\end{split}
\]
For \(J=\{0,1,2\}\) split the orbits using only permutations preserving \(J\) and the same color group. This gives 93 orbits. Label a coset group by the sorted multiset of these finer orbit numbers for its \(L\)'s. Order the resulting 53 keys by first appearance, running through increasing \(K\) and then least unused positive difference. The rows named BLOCK in the verifier count copies for **each** occurrence of a key. The check sums the 7,020 groups separately at every original \(L\), giving the two prescribed rows exactly. It verifies the permutation transport to all 35 triples. Changing an eight-label group to a disjoint group with the same cardinality preserves total mass but fails on sixteen labels.

The first row has 1,607,040 unit planes and the second has 1,557,360. With \(W=\sum p_U p_U^\dagger\), their exact values are
\[
              W_+=12960 I+135T(Z),\qquad
              W_-=13410 I-135T(Z).
\]
In particular their primitive parts are opposite. [Receipt 91](receipts/91_triples.json) also counts the geometric repetitions needed to keep a common central bundle as the coordinate choices change. The calculation uses the same marking on the two rows. Neither the finite mass equation nor the equality of projector sums would by itself lift the bundle.
